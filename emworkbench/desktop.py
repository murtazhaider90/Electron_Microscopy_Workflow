"""Entry point of the desktop application (``emw``).

Starts the Qt workbench in this process. Simulations run in a spawned worker,
and the legacy ASE/Tk plugin, when asked for, runs in its own process so that
the Qt and Tk event loops never meet. Nothing here calculates anything.
"""

import argparse
import importlib.util
import json
import logging
import multiprocessing
import os
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

from .runtime import APP_ID, APP_NAME, allow_script_folder, configure_runtime, use_software_opengl

SMOKE_TIMEOUT_SECONDS = 600


class MissingDesktopPackages(RuntimeError):
    """PySide6 or VisPy is not installed."""


def version():
    from abtem_ase_workbench import __version__

    return __version__


def child_command(*args):
    """Command that runs this same application again with other arguments."""
    if getattr(sys, "frozen", False):
        return [sys.executable, *args]
    return [sys.executable, "-m", "emworkbench.desktop", *args]


def ase_workbench(files, smoke=False):
    """Run the legacy ASE GUI plugin in this process until its window closes."""
    from ase import Atoms
    from ase.gui.gui import GUI
    from ase.io import read

    from abtem_ase_workbench.launcher import register_tool

    register_tool()
    atoms = [read(filename) for filename in files] if files else [Atoms()]
    gui = GUI(images=atoms)
    # Open the scientific controls immediately, rather than requiring menu discovery.
    tool = gui.abtem_tem_window()
    # A structure sent from the main window opens at the same angle.
    axes = atoms[0].info.get("specimen_view_axes")
    if axes is not None:
        import numpy as np

        gui.axes = np.asarray(axes, float)
        gui.set_frame()
    if smoke:
        gui.window.win.update()
        tool.win.win.update()
        assert tool._notebook.tabs(), "Scientific workbench failed to construct"
        tool.win.close()
        gui.window.win.destroy()
    else:
        # Tk callback errors otherwise print a traceback into a nonexistent console.
        def callback_error(kind, value, tb):
            logging.error("Workbench callback failed", exc_info=(kind, value, tb))
            from tkinter import messagebox

            from .runtime import user_paths

            messagebox.showerror(
                APP_NAME, f"This operation could not be completed. Details are in {user_paths()['logs']}"
            )

        gui.window.win.report_callback_exception = callback_error
        tool.win.win.report_callback_exception = callback_error
        gui.run()


def script_mode(script, files, folder, log_file):
    """Run a user's script and print where its results went. Its own errors are shown to its author in full."""
    import traceback

    if log_file:  # a windowed Windows build has no console, so output goes to a file
        sys.stdout = sys.stderr = open(log_file, "w", encoding="utf-8", buffering=1)
    from abtem_ase_workbench.core.errors import WorkbenchError
    from abtem_ase_workbench.scripting import main as run

    allow_script_folder()
    if log_file:  # started by the window: stop when it is gone, together with what the script started
        from abtem_ase_workbench.application.processes import OwnGroup, end_with_parent

        group = OwnGroup()
        end_with_parent()

    folder = folder or Path.cwd() / f"{Path(script).stem}-results"
    if folder.exists() and any(folder.iterdir()):
        print(f"The folder {folder} already contains files. Choose another one with --output.", file=sys.stderr)
        return 2
    try:
        return run(script, files[0] if files else None, folder)
    except SystemExit as exc:
        return exc.code if isinstance(exc.code, int) else int(exc.code is not None)
    except WorkbenchError as exc:
        print(f"{exc.summary} {exc.action}".strip(), file=sys.stderr)
        return 1
    except Exception:
        traceback.print_exc()
        return 1
    finally:
        if log_file:
            group.release()


def create_application():
    """The ``QApplication`` with the product's name, version and icon."""
    try:
        from PySide6.QtGui import QIcon
        from PySide6.QtWidgets import QApplication
    except ImportError as exc:
        raise MissingDesktopPackages(str(exc)) from exc
    import abtem_ase_workbench

    app = QApplication.instance() or QApplication([sys.argv[0]])
    app.setApplicationName(APP_NAME)
    app.setOrganizationName(APP_ID)
    app.setApplicationVersion(version())
    # __file__ of the package itself: reading it does not import the Qt window.
    icon = Path(abtem_ase_workbench.__file__).parent / "gui_qt" / "resources" / "icon.png"
    app.setWindowIcon(QIcon(str(icon)))
    return app


def create_window(paths, settings=None):
    """The workbench window. Imported here so that this file needs no Qt."""
    try:
        import vispy  # noqa: F401
    except ImportError as exc:
        raise MissingDesktopPackages(str(exc)) from exc
    from abtem_ase_workbench.gui_qt.main_window import MainWindow

    return MainWindow(settings=settings, log_folder=paths["logs"])


def install_error_dialog(window, logs):
    """Log unexpected errors and tell the user, without showing a traceback."""
    showing = []

    def hook(kind, value, tb):
        if issubclass(kind, KeyboardInterrupt):
            sys.__excepthook__(kind, value, tb)
            return
        logging.error("Unexpected error", exc_info=(kind, value, tb))
        if showing or threading.current_thread() is not threading.main_thread():
            return  # one dialog at a time; the log has every error
        from PySide6.QtWidgets import QMessageBox

        # Expected errors carry their own explanation (core.errors.WorkbenchError).
        text = getattr(value, "summary", None) or "That action could not be completed."
        advice = getattr(value, "action", None) or (
            "Your specimen and settings are still open. Save your project, then try again."
        )
        showing.append(True)
        try:
            box = QMessageBox(QMessageBox.Icon.Warning, APP_NAME, text, QMessageBox.StandardButton.Ok, window)
            box.setInformativeText(f"{advice}\n\nTechnical details are in {logs}")
            box.exec()
        finally:
            showing.clear()

    sys.excepthook = hook
    threading.excepthook = lambda args: hook(args.exc_type, args.exc_value, args.exc_traceback)
    return hook


def run_desktop(files, paths):
    app = create_application()
    window = create_window(paths)
    install_error_dialog(window, paths["logs"])
    window.show()
    if files:
        from PySide6.QtCore import QTimer

        if len(files) > 1:
            logging.warning("Only the first of %d files is opened", len(files))
        # After the event loop starts, so that a file problem is shown over the window.
        QTimer.singleShot(0, lambda: window.open_document(Path(files[0])))
    try:
        return app.exec()
    finally:
        window.jobs_adapter.shutdown()


# -- acceptance check of an installed or frozen copy -------------------------
def _smoke_specimen():
    """Four different elements without symmetry, finite, tilted off every axis."""
    from ase import Atoms
    from ase.utils import rotate

    from abtem_ase_workbench.core.specimen_tools import fit_tilt_safe_box

    atoms = Atoms("AuCuSiC", positions=[[0, 0, 0], [2.7, 0.6, 1.1], [-1.4, 2.9, 0.4], [0.7, -2.1, 2.6]])
    return fit_tilt_safe_box(atoms, 4.0), rotate("31x,-17y,63z")


SMOKE_SCRIPT = """import ase.optimize, ase.md, abtem
assert len(atoms) and abtem.GridScan and ase.optimize.BFGS
workbench.add(workbench.simulate())
"""


def signal_blocks(array, blocks=8):
    """Mean of raw values over 8×8 blocks: small enough for a report, and any wrong pattern changes it."""
    import numpy as np

    return [[float(np.mean(part)) for part in np.array_split(row, blocks, 1)] for row in np.array_split(array, blocks)]


def _check_file_packages(result, folder):
    """Reading microscope files and writing figures load packages by name, which a bundle can miss."""
    import numpy as np

    from abtem_ase_workbench.application.figures import picture_for, save_figure, save_numbers
    from abtem_ase_workbench.application.measured import SimulatedData, load_measured

    data, checked = SimulatedData.from_result(result, "Intensity"), []
    # Rows in a file for HyperSpy and back: HDF5, RosettaSciIO and the calibration.
    # Both packages are optional from source. A bundle must have them.
    if getattr(sys, "frozen", False) or all(importlib.util.find_spec(name) for name in ("h5py", "rsciio")):
        read = load_measured(save_numbers(data, folder / "numbers.hspy"))
        same = np.array_equal(read.array, data.array)
        if not same or not np.allclose(read.calibration.pixel, data.calibration.pixel):
            raise RuntimeError("a HyperSpy file did not round-trip")
        checked.append("hspy")
    if save_figure(picture_for(data), folder / "figure.pdf").read_bytes()[:5] != b"%PDF-":
        raise RuntimeError("the figure for print is not a PDF file")
    return [*checked, "pdf"]


def _run_smoke(paths, report):
    import numpy as np
    from ase.io import write
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication

    from abtem_ase_workbench.application.jobs import JobService
    from abtem_ase_workbench.application.project_store import ProjectState, load_project, save_project, save_request
    from abtem_ase_workbench.core import NumericalSettings, ProbeSettings, SimulationRequest, SpecimenSnapshot
    from abtem_ase_workbench.core.api import preset_settings

    app = create_application()
    report["qt_platform"] = app.platformName()
    atoms, axes = _smoke_specimen()
    with tempfile.TemporaryDirectory(prefix="emw-smoke-") as directory:
        folder = Path(directory)
        specimen = folder / "asymmetric particle.extxyz"
        write(specimen, atoms)
        # Private settings: the check must not change the user's preferences.
        settings = QSettings(str(folder / "settings.ini"), QSettings.Format.IniFormat)
        window = create_window(paths, settings)
        service = JobService()
        try:
            window.show()
            QApplication.processEvents()
            if window.open_document(specimen) is False:
                raise RuntimeError("the window could not open a structure file")
            QApplication.processEvents()

            tem = SimulationRequest(
                SpecimenSnapshot.from_atoms(atoms, source=specimen.name),
                axes,
                microscope=preset_settings("lv80"),
                numerics=NumericalSettings(64),
            )
            results = {}
            for request in (tem, tem.with_changes(mode="diffraction")):
                events = service.wait(service.submit(request), timeout=SMOKE_TIMEOUT_SECONDS)
                last = events[-1]
                if last.state != "succeeded":
                    reason = last.error.summary if last.error else "no explanation was given"
                    raise RuntimeError(f"{request.mode} run {last.state}: {reason}")
                image = last.result.image
                if not np.all(np.isfinite(image)) or np.ptp(image) == 0:
                    raise RuntimeError(f"{request.mode} run returned an empty image")
                if not np.array_equal(last.result.metadata["ase_view_axes"], axes):
                    raise RuntimeError(f"{request.mode} run changed the orientation matrix")
                results[request.mode] = last.result
            probe = tem.with_changes(mode="cbed", probe=ProbeSettings(semiangle_mrad=15, minimum_box_angstrom=5))
            script = folder / "script.py"
            script.write_text(SMOKE_SCRIPT, encoding="utf-8")
            save_request(probe, folder / "input.emwrun")
            finished = subprocess.run(
                child_command(
                    "--script",
                    str(script),
                    "--output",
                    str(folder / "script"),
                    "--script-log",
                    str(folder / "log.txt"),
                    str(folder / "input.emwrun"),
                ),
                timeout=SMOKE_TIMEOUT_SECONDS,
            )
            if finished.returncode:
                raise RuntimeError("script run failed: " + (folder / "log.txt").read_text(encoding="utf-8")[-200:])
            patterns = load_project(folder / "script" / "result-0001.emw").results
            if not 0.5 < patterns[0].named("Pattern").array.sum() <= 1.0001:
                raise RuntimeError("the CBED pattern does not hold the beam")
            report["signals"] = {  # compared with stored values by packaging/windows/build.py
                "tem": signal_blocks(results["tem"].named("No noise").array),
                "diffraction": signal_blocks(results["diffraction"].named("Intensity").array),
                "cbed from a script": signal_blocks(patterns[0].named("Pattern").array),
            }
            report["script"] = [result.request.mode for result in patterns]
            report["image_shape"] = list(results["tem"].image.shape)
            report["diffraction_shape"] = list(results["diffraction"].image.shape)
            report["engines"] = {
                "ase": results["tem"].metadata.get("ase_version"),
                "abtem": results["tem"].metadata.get("abtem_version"),
            }

            report["file_packages"] = _check_file_packages(results["diffraction"], folder)
            project = save_project(ProjectState(tem, list(results.values())), folder / "smoke.emw")
            loaded = load_project(project)
            if not (
                np.array_equal(loaded.setup.view_axes, axes)
                and loaded.setup.specimen.checksum == tem.specimen.checksum
                and np.array_equal(loaded.results[0].image, results["tem"].image)
            ):
                raise RuntimeError("the project file did not round-trip exactly")
            if window.open_document(project) is False:
                raise RuntimeError("the window could not open a project file")
            QApplication.processEvents()
        finally:
            service.shutdown()
            window.jobs_adapter.shutdown()
            window.hide()
            settings.sync()


def smoke_test(destination, paths):
    """Use the real product once and write a JSON report. Returns an exit code."""
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    report = {
        "status": "failed",
        "reason": "the check did not finish",
        "version": version(),
        "frozen": bool(getattr(sys, "frozen", False)),
        "qt_platform": None,
        "engines": {},
        "image_shape": None,
        "diffraction_shape": None,
        "python": sys.version.split()[0],
        "paths": {key: str(path) for key, path in paths.items()},
    }
    if not report["frozen"]:  # a frozen application always uses Numba's own per-user folder
        report["numba_cache"] = os.environ.get("NUMBA_CACHE_DIR")

    def write():
        report["elapsed_seconds"] = round(time.monotonic() - started, 1)
        destination.write_text(json.dumps(report, indent=2), encoding="utf-8")

    def give_up():  # for example a dialog that nobody can close
        report["reason"] = f"no result after {SMOKE_TIMEOUT_SECONDS} seconds"
        write()
        os._exit(1)

    watchdog = threading.Timer(SMOKE_TIMEOUT_SECONDS, give_up)
    watchdog.daemon = True
    watchdog.start()
    try:
        _run_smoke(paths, report)
        report["status"] = "ok"
        del report["reason"]
    except Exception as exc:
        logging.exception("Smoke test failed")
        report["reason"] = f"{type(exc).__name__}: {exc}"[:300]
    finally:
        watchdog.cancel()
        write()
    return 0 if report["status"] == "ok" else 1


def report_startup_failure(message):
    """Last resort: must work when Qt could not be imported or started."""
    if sys.platform == "win32" and getattr(sys, "frozen", False):
        import ctypes

        ctypes.windll.user32.MessageBoxW(None, message, APP_NAME, 0x10)
    else:
        print(message, file=sys.stderr)


def main(argv=None):
    multiprocessing.freeze_support()  # first: a frozen worker never gets past this line
    parser = argparse.ArgumentParser(prog="emw", description=f"{APP_NAME}: simulate TEM images and diffraction.")
    parser.add_argument("files", nargs="*", metavar="FILE", help="structure file or .emw project to open")
    parser.add_argument("--version", action="version", version=f"{APP_NAME} {version()}")
    parser.add_argument(
        "--smoke-test", type=Path, metavar="REPORT", help="check this installation, write a JSON report and exit"
    )
    parser.add_argument(
        "--software-opengl", action="store_true", help="draw the 3D view without the graphics driver, if it stays blank"
    )
    parser.add_argument("--ase-workbench", action="store_true", help="open the legacy ASE GUI plugin instead")
    parser.add_argument(
        "--script",
        type=Path,
        metavar="SCRIPT.py",
        help="run your own Python script with ASE, abTEM and FILE as the specimen, without a window",
    )
    parser.add_argument("--output", type=Path, metavar="FOLDER", help="new folder for the results of --script")
    parser.add_argument("--script-log", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--ase-smoke", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    paths = configure_runtime()
    if args.software_opengl:
        try:
            use_software_opengl()
        except ImportError:
            pass  # explained below, when the window cannot be created
    if args.smoke_test:
        return smoke_test(args.smoke_test, paths)
    if args.script:
        return script_mode(args.script, args.files, args.output, args.script_log)
    try:
        if args.ase_workbench or args.ase_smoke:
            ase_workbench(args.files, smoke=args.ase_smoke)
            return 0
        return run_desktop(args.files, paths)
    except MissingDesktopPackages as exc:
        logging.error("Desktop packages missing: %s", exc)
        report_startup_failure(
            "The desktop window needs PySide6 and VisPy. From a copy of the source "
            f'code, install them with: pip install ".[qt]"  ({exc})'
        )
        return 1
    except Exception:
        logging.exception("Application failed")
        if not args.ase_smoke:
            report_startup_failure(f"{APP_NAME} could not start. Details are in {paths['logs']}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
