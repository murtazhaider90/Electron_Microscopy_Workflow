"""Distribution behavior checks; scientific calculations remain separate."""

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.skipif(importlib.util.find_spec("platformdirs") is None, reason="desktop extra not installed")


def test_user_paths_are_writable_outside_install_tree(tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "data"))
    monkeypatch.setenv("XDG_STATE_HOME", str(tmp_path / "state"))
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "local"))
    if sys.platform == "win32":
        import platformdirs.windows

        monkeypatch.setattr(platformdirs.windows, "get_win_folder", lambda name: str(tmp_path / "local"))
    from emworkbench.runtime import user_paths

    paths = user_paths()
    for path in paths.values():
        assert path.is_dir()
        assert path.is_relative_to(tmp_path)
        (path / "probe").write_text("writable")
    assert user_paths() == paths  # stable across launches/upgrades


def test_child_command_uses_same_frozen_executable(monkeypatch):
    from emworkbench.desktop import child_command

    monkeypatch.setattr(sys, "frozen", True, raising=False)
    assert child_command("--ase-workbench", "specimen with spaces.cif") == [
        sys.executable,
        "--ase-workbench",
        "specimen with spaces.cif",
    ]


def test_core_does_not_import_qt():
    result = subprocess.run(
        [
            sys.executable,
            "-c",
            "import sys, abtem_ase_workbench; assert not any(m.startswith('PySide6') for m in sys.modules)",
        ],
        check=True,
        capture_output=True,
    )
    assert result.returncode == 0


def _isolated_environment(tmp_path):
    env = {key: value for key, value in os.environ.items() if key != "NUMBA_CACHE_DIR"}
    return dict(
        env,
        XDG_CONFIG_HOME=str(tmp_path / "config"),
        XDG_DATA_HOME=str(tmp_path / "data"),
        XDG_STATE_HOME=str(tmp_path / "state"),
        XDG_CACHE_HOME=str(tmp_path / "cache"),
        LOCALAPPDATA=str(tmp_path / "local"),
    )


def test_version_option_needs_no_window(tmp_path):
    from emworkbench.desktop import version

    out = subprocess.run(
        [sys.executable, "-m", "emworkbench.desktop", "--version"],
        check=True,
        capture_output=True,
        text=True,
        env=_isolated_environment(tmp_path),
    ).stdout
    assert out.strip() == f"Electron Microscopy Workbench {version()}"


def test_entry_point_imports_without_qt():
    code = (
        "import sys, emworkbench.desktop\n"
        "assert not {m.split('.')[0] for m in sys.modules} & {'PySide6', 'vispy', 'tkinter', 'abtem'}"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_missing_qt_is_explained(tmp_path):
    code = "import sys; sys.modules['PySide6'] = None\nfrom emworkbench.desktop import main; raise SystemExit(main([]))"
    done = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, env=_isolated_environment(tmp_path)
    )
    assert done.returncode == 1
    assert '".[qt]"' in done.stderr and "Traceback" not in done.stderr


def test_failed_smoke_test_is_reported(tmp_path, monkeypatch):
    from emworkbench import desktop

    def broken(paths, report):
        raise RuntimeError("no engine")

    monkeypatch.setattr(desktop, "_run_smoke", broken)
    target = tmp_path / "new folder" / "report.json"
    assert desktop.smoke_test(target, {"logs": tmp_path}) == 1
    report = json.loads(target.read_text(encoding="utf-8"))
    assert report["status"] == "failed" and report["reason"] == "RuntimeError: no engine"


def test_old_process_logs_are_removed(tmp_path):
    from emworkbench.runtime import KEEP_PROCESS_LOGS, _remove_old_logs

    for number in range(KEEP_PROCESS_LOGS + 5):
        path = tmp_path / f"workbench-{number}.log"
        path.write_text("")
        os.utime(path, (number, number))
    (tmp_path / "crash.log").write_text("keep")
    _remove_old_logs(tmp_path)
    assert not (tmp_path / "workbench-4.log").exists()
    assert (tmp_path / "workbench-5.log").exists() and (tmp_path / "crash.log").exists()


@pytest.mark.gui
def test_source_desktop_smoke(tmp_path):
    if importlib.util.find_spec("PySide6") is None:
        pytest.skip("desktop extra not installed")
    report = tmp_path / "smoke.json"
    subprocess.run(
        [sys.executable, "-m", "emworkbench.desktop", "--smoke-test", str(report)],
        check=True,
        timeout=600,
        env=_isolated_environment(tmp_path),
    )
    result = json.loads(report.read_text())
    assert result["status"] == "ok"
    assert result["frozen"] is False
    assert result["version"]
    assert result["image_shape"] == [64, 64] and min(result["diffraction_shape"]) > 16
    assert result["engines"]["abtem"] and result["engines"]["ase"]
    # The numbers that the Windows build compares with; both supported engine versions must give them.
    path = Path(__file__).resolve().parents[1] / "packaging/windows/build.py"
    spec = importlib.util.spec_from_file_location("windows_build", path)
    build = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(build)
    assert build.signal_problems(result["signals"]) == []
    # Compiled code goes to the user's cache, also from the simulation worker.
    if sys.platform == "linux":
        assert result["numba_cache"] == str(tmp_path / "cache" / "ElectronMicroscopyWorkbench" / "numba")
    # abTEM 1.0.10 caches no compiled code that this run uses.
    if tuple(int(part) for part in result["engines"]["abtem"].split(".")[:2]) >= (1, 1):
        assert any(Path(result["numba_cache"]).rglob("*.nbi"))


@pytest.mark.gui
def test_unexpected_error_dialog_hides_the_traceback(qtbot, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    from abtem_ase_workbench.core import WorkbenchError
    from emworkbench.desktop import install_error_dialog

    monkeypatch.setattr(sys, "excepthook", sys.excepthook)
    monkeypatch.setattr("threading.excepthook", sys.__excepthook__)
    shown = []
    monkeypatch.setattr(QMessageBox, "exec", lambda box: shown.append(box.text() + box.informativeText()))
    hook = install_error_dialog(None, tmp_path)
    hook(RuntimeError, RuntimeError("/secret/path"), None)
    hook(WorkbenchError, WorkbenchError("x", "Plain summary.", "Do this."), None)
    assert len(shown) == 2 and "secret" not in shown[0] and str(tmp_path) in shown[0]
    assert "Plain summary.Do this." in shown[1]
