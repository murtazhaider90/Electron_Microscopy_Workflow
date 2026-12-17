"""Writable per-user paths and diagnostics, independent of scientific engines."""
import faulthandler
import logging
from logging.handlers import RotatingFileHandler
import os
from pathlib import Path
import sys

from platformdirs import PlatformDirs

APP_NAME = "Electron Microscopy Workbench"
APP_ID = "ElectronMicroscopyWorkbench"
KEEP_PROCESS_LOGS = 20
_crash_stream = None


def user_paths():
    # No version suffix: preferences survive upgrades. No writes to the install tree.
    dirs = PlatformDirs(APP_ID, appauthor=False, roaming=False)
    paths = {"config": Path(dirs.user_config_dir), "data": Path(dirs.user_data_dir),
             "cache": Path(dirs.user_cache_dir), "logs": Path(dirs.user_log_dir)}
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


def configure_runtime():
    """Prepare logs and caches. Call before anything imports Numba or abTEM."""
    global _crash_stream
    paths = user_paths()
    # Numba's cache must never target the installed package directory. Worker
    # processes inherit this through the environment. A frozen application
    # ignores it: Numba then always uses its own folder in the user's cache.
    os.environ.setdefault("NUMBA_CACHE_DIR", str(paths["cache"] / "numba"))
    _remove_old_logs(paths["logs"])
    # Separate processes must not rotate the same file concurrently.
    handler = RotatingFileHandler(paths["logs"] / f"workbench-{os.getpid()}.log",
                                  maxBytes=2_000_000, backupCount=3, encoding="utf-8")
    logging.basicConfig(level=logging.INFO, handlers=[handler],
                        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
                        force=True)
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
