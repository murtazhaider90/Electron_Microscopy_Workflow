"""Installer acceptance check for disposable Windows CI accounts only."""

import ctypes
import json
from pathlib import Path
import subprocess
import tempfile
import time
import winreg

APP_ID = "{C855732D-8F90-44C0-ACF9-66B2F2A70658}_is1"
KEY = rf"Software\Microsoft\Windows\CurrentVersion\Uninstall\{APP_ID}"


def folder(csidl):
    buffer = ctypes.create_unicode_buffer(260)
    if ctypes.windll.shell32.SHGetFolderPathW(None, csidl, None, 0, buffer):
        raise RuntimeError("Could not resolve Windows known folder")
    return Path(buffer.value)


def installed(value="DisplayVersion"):
    try:
        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, KEY) as key:
            return winreg.QueryValueEx(key, value)[0]
    except FileNotFoundError:
        return None


def wait_until(finished, seconds=60):
    """The uninstaller continues in a copy of itself after its own process ends."""
    started = time.monotonic()
    while not finished() and time.monotonic() - started < seconds:
        time.sleep(0.5)
    print(f"Uninstall settled after {time.monotonic() - started:.1f} s: {finished()}", flush=True)


def verify_installer(release, smoke):
    start = folder(2) / "Electron Microscopy Workbench.lnk"  # CSIDL_PROGRAMS
    desktop = folder(16) / "Electron Microscopy Workbench.lnk"
    if installed() or start.exists() or desktop.exists():
        raise RuntimeError("Installer smoke requires a clean disposable Windows account")
    with tempfile.TemporaryDirectory(prefix="EMW install with spaces ") as directory:
        target = Path(directory) / "Application"
        for tasks in ("", "desktopicon"):
            subprocess.run(
                [
                    str(release / "ElectronMicroscopyWorkbench-Setup.exe"),
                    "/VERYSILENT",
                    "/SUPPRESSMSGBOXES",
                    "/NORESTART",
                    "/SP-",
                    f"/DIR={target}",
                    f"/TASKS={tasks}",
                    f"/LOG={release / ('install-' + (tasks or 'default') + '.log')}",
                ],
                check=True,
                timeout=900,
            )
            try:
                assert start.exists(), "Start Menu shortcut missing"
                assert desktop.exists() == bool(tasks), "Desktop shortcut task incorrect"
                assert installed(), "Uninstall registration missing"
                report = release / "installed-smoke.json"
                smoke(target / "ElectronMicroscopyWorkbench.exe", report)
                paths = json.loads(report.read_text(encoding="utf-8"))["paths"]
                marker = Path(paths["data"]) / "installer-smoke-preserve.txt"
                marker.write_text("preserve user data", encoding="utf-8")
            finally:
                # As Windows does, run the registered uninstaller. Its name is not fixed:
                # it becomes unins001.exe if an earlier one is still being removed.
                registered = installed("UninstallString")
                assert registered, "No uninstaller registered"
                uninstaller = Path(registered.strip('"'))
                print(
                    f"Uninstalling with {uninstaller.name}; present: "
                    f"{sorted(path.name for path in target.glob('unins*'))}",
                    flush=True,
                )
                if uninstaller.exists():
                    subprocess.run(
                        [
                            str(uninstaller),
                            "/VERYSILENT",
                            "/SUPPRESSMSGBOXES",
                            "/NORESTART",
                            f"/LOG={release / ('uninstall-' + (tasks or 'default') + '.log')}",
                        ],
                        check=True,
                        timeout=900,
                    )
            executable = target / "ElectronMicroscopyWorkbench.exe"
            wait_until(
                lambda: (
                    not (
                        start.exists() or desktop.exists() or executable.exists() or installed() or uninstaller.exists()
                    )
                )
            )
            assert not start.exists() and not desktop.exists(), "Shortcuts survived uninstall"
            assert installed() is None, "Uninstall registration survived uninstall"
            assert not executable.exists(), "Application survived uninstall"
            assert marker.exists(), "Uninstall deleted user data"
            marker.unlink()
