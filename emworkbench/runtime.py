"""Writable per-user paths and diagnostics, independent of scientific engines."""

import faulthandler
import logging
import os
import shutil
import sys
import tempfile
import time
from logging.handlers import RotatingFileHandler
from pathlib import Path

from platformdirs import PlatformDirs

APP_NAME = "Electron Microscopy Workbench"
APP_ID = "ElectronMicroscopyWorkbench"
KEEP_PROCESS_LOGS = 20
TEMPORARY_PREFIXES = ("emw-script-", "emw-ase-", "emw-smoke-")
KEEP_TEMPORARY_DAYS = 7  # an ASE window or a script may still use a younger folder
SAFE_PATH = "emw"  # any text switches PYTHONSAFEPATH on; this one says who did it
_crash_stream = None


def user_paths():
    # No version suffix: preferences survive upgrades. No writes to the install tree.
    dirs = PlatformDirs(APP_ID, appauthor=False, roaming=False)
    paths = {
        "config": Path(dirs.user_config_dir),
        "data": Path(dirs.user_data_dir),
        "cache": Path(dirs.user_cache_dir),
        "logs": Path(dirs.user_log_dir),
    }
    for path in paths.values():
        path.mkdir(parents=True, exist_ok=True)
    return paths


def _remove_old_logs(folder):
    """Every process has its own log, so keep only the most recent ones."""

    def age(path):
        try:
            return path.stat().st_mtime
        except OSError:
            return 0.0

    for path in sorted(folder.glob("workbench-*.log*"), key=age, reverse=True)[KEEP_PROCESS_LOGS:]:
        try:
            path.unlink()
        except OSError:
            pass  # still open in another process


def remove_old_temporary_folders(folder=None):
    """Delete what a crashed window left behind. Only folders of this user, never through a link."""
    oldest = time.time() - KEEP_TEMPORARY_DAYS * 86400
    for prefix in TEMPORARY_PREFIXES:
        for path in Path(folder or tempfile.gettempdir()).glob(prefix + "*"):
            try:
                status = path.lstat()
                own = not hasattr(os, "getuid") or status.st_uid == os.getuid()
                if own and status.st_mtime < oldest and path.is_dir() and not path.is_symlink():
                    shutil.rmtree(path, ignore_errors=True)
            except OSError:
                pass


def protect_module_search():
    """Keep the working directory out of the places from which helpers load code.

    ``python -m`` and the simulation worker would otherwise import, say, a ``numpy.py`` that
    lies in the folder in which the program was started. A frozen copy ignores these variables.
    """
    if os.environ.setdefault("PYTHONSAFEPATH", SAFE_PATH) == SAFE_PATH:
        root = Path(__file__).resolve().parents[1]
        if (root / "pyproject.toml").is_file():  # run from a source folder, perhaps not installed
            known = os.environ.get("PYTHONPATH", "").split(os.pathsep)
            if str(root) not in known:
                os.environ["PYTHONPATH"] = os.pathsep.join([str(root), *filter(None, known)])
    if sys.platform == "win32" and not getattr(sys, "frozen", False):
        import ctypes

        ctypes.windll.kernel32.SetDllDirectoryW("")  # the same for DLLs; PyInstaller sets its own folder


def allow_script_folder():
    """A person's own script gets Python's ordinary rules, also in processes that it starts."""
    if os.environ.get("PYTHONSAFEPATH") == SAFE_PATH:
        del os.environ["PYTHONSAFEPATH"]


def configure_runtime():
    """Prepare logs and caches. Call before anything imports Numba or abTEM."""
    global _crash_stream
    paths = user_paths()
    # Numba's cache must never target the installed package directory. Worker
    # processes inherit this through the environment. A frozen application
    # ignores it: Numba then always uses its own folder in the user's cache.
    os.environ.setdefault("NUMBA_CACHE_DIR", str(paths["cache"] / "numba"))
    protect_module_search()
    _remove_old_logs(paths["logs"])
    remove_old_temporary_folders()
    # Separate processes must not rotate the same file concurrently.
    handler = RotatingFileHandler(
        paths["logs"] / f"workbench-{os.getpid()}.log", maxBytes=2_000_000, backupCount=3, encoding="utf-8"
    )
    logging.basicConfig(
        level=logging.INFO, handlers=[handler], format="%(asctime)s %(levelname)s %(name)s: %(message)s", force=True
    )
    _crash_stream = (paths["logs"] / "crash.log").open("a", encoding="utf-8")
    faulthandler.enable(_crash_stream)
    # Windowed PyInstaller applications have no stdout/stderr.
    if sys.stdout is None:
        sys.stdout = _crash_stream
    if sys.stderr is None:
        sys.stderr = _crash_stream
    logging.info("Starting %s; frozen=%s", APP_NAME, getattr(sys, "frozen", False))
    return paths


def use_software_opengl():
    """Draw the 3D view without the graphics driver. Call before importing Qt.

    Needed where the driver offers no OpenGL 2, for example over Remote Desktop,
    in virtual machines and on build servers.
    """
    if sys.platform == "win32":
        # Qt and VisPy load OpenGL separately; point both at the renderer Qt ships.
        import PySide6

        os.environ["QT_OPENGL"] = "software"
        os.environ["VISPY_GL_LIB"] = str(Path(PySide6.__file__).parent / "opengl32sw.dll")
    else:
        os.environ["LIBGL_ALWAYS_SOFTWARE"] = "1"
