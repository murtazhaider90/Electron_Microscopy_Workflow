"""Developer/CI build driver; never required on an end user's machine."""

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = Path(__file__).with_name("smoke_reference.json")
# Largest difference from the stored values, as a fraction of the strongest value of each signal.
# abTEM 1.0.10 and 1.1.0 differ by 7e-6 here (tests/test_distribution.py runs both), and the TEM
# picture varies by 6e-3, so a turned, mirrored or wrongly focused picture is far outside.
SIGNAL_TOLERANCE = 2e-5


def run(*command):
    subprocess.run(command, cwd=ROOT, check=True)


def signal_problems(signals, reference=None):
    """Differences between the numbers of a smoke test and the stored ones, as text. Empty if there are none."""
    reference = reference or json.loads(REFERENCE.read_text(encoding="utf-8"))["signals"]
    problems = []
    for name, expected in reference.items():
        found = signals.get(name)
        if found is None or [len(row) for row in found] != [len(row) for row in expected]:
            problems.append(f"{name}: missing or of another size")
            continue
        pairs = [(a, b) for row, other in zip(found, expected, strict=True) for a, b in zip(row, other, strict=True)]
        worst = max(abs(a - b) for a, b in pairs) / max(abs(b) for _, b in pairs)
        if not worst <= SIGNAL_TOLERANCE:  # also true for NaN
            problems.append(f"{name}: differs by {worst:.1e} of the maximum, allowed {SIGNAL_TOLERANCE:.0e}")
    return problems


def smoke(executable, report):
    """Run the product's own check from outside the source tree and read its report."""
    report.unlink(missing_ok=True)
    # Build servers have no GPU driver, so use the software renderer that Qt ships.
    process = subprocess.run(
        [str(executable), "--software-opengl", "--smoke-test", str(report)], cwd=report.parent, timeout=900
    )
    if not report.exists():
        raise RuntimeError(f"Packaged smoke test wrote no report; exit code {process.returncode}")
    result = json.loads(report.read_text(encoding="utf-8"))
    if (
        process.returncode
        or result["status"] != "ok"
        or not result["frozen"]
        or result["qt_platform"] != "windows"
        or result["image_shape"] != [64, 64]
    ):
        raise RuntimeError(f"Packaged smoke test failed ({process.returncode}): {result}")
    problems = signal_problems(result["signals"])
    if problems:
        raise RuntimeError("The packaged engine gives other numbers than the source: " + "; ".join(problems))


def make_installer(iscc, version, bundle, output, *more):
    run(
        iscc,
        f"/DAppVersion={version}",
        f"/DBundleDir={bundle}",
        f"/DOutputDir={output}",
        *more,
        str(ROOT / "packaging/windows/installer.iss"),
    )


def make_earlier_installer(iscc, folder):
    """An installer of the same product with a lower version and a library that the new one no longer has."""
    bundle = folder / "earlier"
    (bundle / "_internal").mkdir(parents=True)
    (bundle / "ElectronMicroscopyWorkbench.exe").write_bytes(b"earlier version, never started")
    (bundle / "_internal" / "left_over_library.txt").write_text("must be gone after the upgrade", encoding="utf-8")
    make_installer(iscc, "0.0.1", bundle, folder)
    return folder / "ElectronMicroscopyWorkbench-Setup.exe"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--iscc", default=shutil.which("ISCC") or r"C:\Program Files (x86)\Inno Setup 6\ISCC.exe")
    args = parser.parse_args()
    if sys.platform != "win32":
        parser.error("Build on Windows x64; PyInstaller does not cross-compile")
    from installer_smoke import verify_installer
    from inventory import write_inventory
    from sign import Signer

    version = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    release = ROOT / "release" / version
    release.mkdir(parents=True, exist_ok=True)
    signer = Signer.from_environment()
    print(signer.description, flush=True)
    run(sys.executable, "-m", "PyInstaller", "--clean", "--noconfirm", "ElectronMicroscopyWorkbench.spec")
    bundle = ROOT / "dist" / "ElectronMicroscopyWorkbench"
    executable = bundle / "ElectronMicroscopyWorkbench.exe"
    # Licences travel inside the bundle; the bill of materials is published next to it.
    write_inventory(
        ROOT / "build" / "ElectronMicroscopyWorkbench",
        version,
        sbom=release / f"ElectronMicroscopyWorkbench-{version}.cdx.json",
        notices_file=bundle / "THIRD_PARTY_NOTICES.txt",
    )
    signer.sign(executable)
    smoke(executable, release / "bundle-smoke.json")
    # The legacy ASE plugin shares the bundle and needs Tk.
    subprocess.run([str(executable), "--ase-smoke"], cwd=release, check=True, timeout=300)
    make_installer(args.iscc, version, bundle, release, *signer.inno_options())
    signer.check(release / "ElectronMicroscopyWorkbench-Setup.exe")
    # Verify upgrade, the installed copy, optional shortcut, uninstall registration and removal.
    earlier = make_earlier_installer(args.iscc, ROOT / "build" / "upgrade-check")
    verify_installer(release, smoke, earlier, version)
    shutil.make_archive(
        str(release / f"ElectronMicroscopyWorkbench-{version}-windows-x64"), "zip", bundle.parent, bundle.name
    )
    with (release / "dependencies.txt").open("w", encoding="utf-8") as output:
        subprocess.run([sys.executable, "-m", "pip", "freeze", "--all"], stdout=output, check=True)
    (release / "signature.txt").write_text(signer.description + "\n", encoding="utf-8")
    write_checksums(release)


def write_checksums(release):
    files = sorted(path for path in release.iterdir() if path.name.endswith((".exe", ".zip", ".cdx.json")))
    lines = []
    for path in files:
        with path.open("rb") as stream:
            lines.append(f"{hashlib.file_digest(stream, 'sha256').hexdigest()}  {path.name}\n")
    (release / "SHA256SUMS.txt").write_bytes("".join(lines).encode())  # the same bytes on every system


if __name__ == "__main__":
    main()
