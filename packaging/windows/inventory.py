"""What is inside the bundle: a CycloneDX bill of materials and the licence texts.

PyInstaller records every collected file. Each one is traced back to the installed
distribution that owns it, so build tools and tests that are not shipped do not appear.
Libraries that a wheel carries inside itself, for example OpenBLAS in NumPy and FFTW in
pyFFTW, are part of that wheel here and are not listed one by one.

    python packaging/windows/inventory.py > THIRD_PARTY_NOTICES.md     direct dependencies, for the repository
"""

import ast
import json
import os
import platform
import re
import sys
import tomllib
import uuid
from datetime import UTC, datetime
from importlib import metadata
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OWN = "abtem-ase-tem-tool"
LICENCE_FILE = re.compile(r"(licen[cs]e|copying|notice|authors|copyright)", re.IGNORECASE)


def normal(name):
    return re.sub(r"[-_.]+", "-", name).lower()


def licence(distribution):
    """``(text, is an SPDX expression)`` exactly as the package states it; never guessed."""
    data = distribution.metadata
    if data.get("License-Expression"):
        return data["License-Expression"], True
    stated = (data.get("License") or "").strip()
    if stated and "\n" not in stated and len(stated) < 80:
        return stated, False
    classifiers = [c for c in data.get_all("Classifier", []) if c.startswith("License ::")]
    known = [c.split(" :: ")[-1] for c in classifiers if c != "License :: OSI Approved"]
    return ("; ".join(known), False) if known else ("not stated in the package metadata", False)


def licence_texts(distribution):
    """``[(file name, text)]`` of the licence files that the wheel carries."""
    out = []
    for file in distribution.files or []:
        inside = ".dist-info" in file.parts[0] if file.parts else False
        if inside and (LICENCE_FILE.search(file.name) or "licenses" in file.parts[1:-1]):
            path = Path(distribution.locate_file(file))
            if path.is_file():
                out.append(("/".join(file.parts[1:]), path.read_text(encoding="utf-8", errors="replace").strip()))
    return out


def collected_files(build_folder):
    """Source paths of everything PyInstaller put into the bundle, from its table-of-contents files."""
    paths = set()
    for name in ("PYZ-00.toc", "COLLECT-00.toc", "EXE-00.toc"):
        # On Windows the last one is no plain literal: it holds a call that builds the version resource.
        tree = ast.parse((Path(build_folder) / name).read_text(encoding="utf-8"), mode="eval")
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and os.path.isabs(node.value):
                paths.add(os.path.normcase(os.path.normpath(node.value)))
    return paths


def bundled_distributions(build_folder):
    shipped = collected_files(build_folder)
    found = {}
    for distribution in metadata.distributions():
        own = (os.path.normcase(os.path.normpath(distribution.locate_file(f))) for f in distribution.files or [])
        # The metadata of a package may be collected for its version number alone; code counts.
        if any(path in shipped for path in own if ".dist-info" not in path):
            found[normal(distribution.metadata["Name"])] = distribution
    found.pop(OWN, None)
    return [found[name] for name in sorted(found)]


def component(distribution):
    name, version = distribution.metadata["Name"], distribution.version
    text, spdx = licence(distribution)
    entry = {
        "type": "library",
        "bom-ref": f"pkg:pypi/{normal(name)}@{version}",
        "name": name,
        "version": version,
        "purl": f"pkg:pypi/{normal(name)}@{version}",
        "licenses": [{"expression": text}] if spdx else [{"license": {"name": text}}],
    }
    return entry


def bill_of_materials(distributions, version, now=None):
    """CycloneDX 1.6 as a dictionary."""
    main = f"pkg:github/murtazhaider90/electron_microscopy_workflow@v{version}"
    python = platform.python_version()
    components = [component(d) for d in distributions]
    components.append(
        {
            "type": "platform",
            "bom-ref": f"pkg:generic/python@{python}",
            "name": "CPython, with its OpenSSL, SQLite, Tcl/Tk and zlib",
            "version": python,
            "purl": f"pkg:generic/python@{python}",
            "licenses": [{"license": {"id": "PSF-2.0"}}],
        }
    )
    return {
        "$schema": "http://cyclonedx.org/schema/bom-1.6.schema.json",
        "bomFormat": "CycloneDX",
        "specVersion": "1.6",
        "serialNumber": f"urn:uuid:{uuid.uuid4()}",
        "version": 1,
        "metadata": {
            "timestamp": (now or datetime.now(UTC)).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "component": {
                "type": "application",
                "bom-ref": main,
                "name": "Electron Microscopy Workbench",
                "version": version,
                "purl": main,
                "licenses": [{"expression": "GPL-3.0-or-later"}],  # of the bundle; its own source is MIT
            },
        },
        "components": components,
        "dependencies": [{"ref": main, "dependsOn": [c["bom-ref"] for c in components]}],
    }


def notices(distributions):
    """Name, version, stated licence and the full licence files of each package."""
    out = [
        "Third-party software in Electron Microscopy Workbench",
        "",
        "The source of the workbench is under the MIT licence (LICENSE). This bundle also contains the",
        "software below, among it abTEM, so the bundle as a whole is distributed under the GNU General",
        "Public License, version 3 or later. Where a package carries no licence file, only the licence",
        "that its metadata states is given.",
    ]
    for distribution in distributions:
        name, version = distribution.metadata["Name"], distribution.version
        out += ["", "=" * 100, f"{name} {version}", f"Licence as stated by the package: {licence(distribution)[0]}"]
        for file, text in licence_texts(distribution):
            out += ["-" * 100, file, "", text]
    python = Path(sys.base_prefix) / "LICENSE.txt"
    if python.is_file():
        out += ["", "=" * 100, f"Python {platform.python_version()}", "", python.read_text("utf-8", "replace").strip()]
    return "\n".join(out) + "\n"


def write_inventory(build_folder, version, sbom, notices_file):
    distributions = bundled_distributions(build_folder)
    if len(distributions) < 20:
        raise RuntimeError(f"Only {len(distributions)} packages were traced in the bundle; the inventory is not usable")
    Path(notices_file).write_text(notices(distributions), encoding="utf-8")
    Path(sbom).write_text(json.dumps(bill_of_materials(distributions, version), indent=1), encoding="utf-8")


def pinned_versions():
    lines = Path(__file__).with_name("constraints.txt").read_text(encoding="utf-8").splitlines()
    return {normal(name): version for name, _, version in (line.partition("==") for line in lines if "==" in line)}


def direct_dependencies():
    """Names of what the application itself requires, from pyproject.toml, without build and test tools."""
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    wanted = [
        *project["dependencies"],
        *project["optional-dependencies"]["qt"],
        *project["optional-dependencies"]["microscopy"],
    ]
    return [re.match(r"[A-Za-z0-9._-]+", entry)[0] for entry in wanted]


def direct_table():
    pinned = pinned_versions()
    rows = []
    for name in direct_dependencies():
        distribution = metadata.distribution(name)
        text = licence(distribution)[0].replace("|", "\\|")
        rows.append(f"| {distribution.metadata['Name']} | {pinned[normal(name)]} | {text} |")
    return "\n".join(rows)


INTRODUCTION = """# Third-party notices

The source code of the workbench is under the [MIT licence](LICENSE). It needs the packages below,
which are not part of this repository. The licence is what each package states in its own metadata.
The version is the one in Windows releases (`packaging/windows/constraints.txt`).

| Package | Version | Licence |
| --- | --- | --- |
"""
AFTERWORD = """
A Windows release contains these packages and everything that they need. Its folder has
`THIRD_PARTY_NOTICES.txt` with the licence texts of every bundled package, and a CycloneDX list of
them (`.cdx.json`) is published next to the installer. Because abTEM is under the GPL, the bundle as
a whole is distributed under GPL-3.0-or-later; see
[Windows distribution](docs/WINDOWS_DISTRIBUTION.md#licences).

This file is generated: `python packaging/windows/inventory.py > THIRD_PARTY_NOTICES.md`
"""

if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    print(INTRODUCTION + direct_table() + "\n" + AFTERWORD, end="")
