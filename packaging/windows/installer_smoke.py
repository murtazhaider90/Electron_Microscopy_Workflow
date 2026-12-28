"""Installer acceptance check for disposable Windows CI accounts only."""

import ctypes
import json
import os
import subprocess
import tempfile
import time
import winreg
from pathlib import Path

APP_ID = "{C855732D-8F90-44C0-ACF9-66B2F2A70658}_is1"
KEY = rf"Software\Microsoft\Windows\CurrentVersion\Uninstall\{APP_ID}"
QUIET = ["/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART"]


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


def install(setup, target, tasks, log):
    subprocess.run(
        [str(setup), *QUIET, "/SP-", f"/DIR={target}", f"/TASKS={tasks}", f"/LOG={log}"], check=True, timeout=900
    )


def left_files(target):
    """Everything below ``target``. os.walk, unlike rglob, allows folders to vanish while it reads them."""
    return sorted(
        str((Path(parent) / name).relative_to(target))
        for parent, folders, files in os.walk(target)
        for name in folders + files
    )


def verify_installer(release, smoke, earlier, version):
    """Install twice, the second time over an ``earlier`` version, and uninstall each time."""
    start = folder(2) / "Electron Microscopy Workbench.lnk"  # CSIDL_PROGRAMS
    desktop = folder(16) / "Electron Microscopy Workbench.lnk"
    if installed() or start.exists() or desktop.exists():
        raise RuntimeError("Installer smoke requires a clean disposable Windows account")
    setup = release / "ElectronMicroscopyWorkbench-Setup.exe"
    with tempfile.TemporaryDirectory(prefix="EMW install with spaces ") as directory:
        target = Path(directory) / "Application"
        for tasks in ("", "desktopicon"):
            name = tasks or "default"
            try:
                if tasks:
                    install(earlier, target, "", release / "install-earlier.log")
                    assert installed() == "0.0.1", "The earlier version was not installed"
                    left_over = target / "_internal" / "left_over_library.txt"
                    assert left_over.exists(), "The earlier version is incomplete"
                install(setup, target, tasks, release / f"install-{name}.log")
                assert start.exists(), "Start Menu shortcut missing"
                assert desktop.exists() == bool(tasks), "Desktop shortcut task incorrect"
                assert installed() == version, "Uninstall registration missing or of another version"
                if tasks:
                    assert not left_over.exists(), "A library of the earlier version survived the upgrade"
                    assert len(list(target.glob("unins*.exe"))) == 1, "The upgrade left two uninstallers"
                assert (target / "THIRD_PARTY_NOTICES.txt").stat().st_size > 10_000, "Licence notices missing"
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
                    log = release / f"uninstall-{name}.log"
                    subprocess.run([str(uninstaller), *QUIET, f"/LOG={log}"], check=True, timeout=900)
            wait_until(lambda: not (start.exists() or desktop.exists() or installed() or left_files(target)))
            assert not start.exists() and not desktop.exists(), "Shortcuts survived uninstall"
            assert installed() is None, "Uninstall registration survived uninstall"
            assert not left_files(target), f"Files survived uninstall: {left_files(target)[:20]}"
            assert marker.exists(), "Uninstall deleted user data"
            marker.unlink()
