"""Release inputs: locked versions, pinned actions, permissions, signing, bill of materials."""

import importlib.util
import json
import os
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
WINDOWS = ROOT / "packaging" / "windows"
WORKFLOWS = sorted((ROOT / ".github" / "workflows").glob("*.yml"))


def load(name):
    spec = importlib.util.spec_from_file_location(f"packaging_{name}", WINDOWS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def pins(text):
    return dict(re.findall(r"^([a-z0-9._-]+)==([^\s\\]+)", text, re.MULTILINE))


def test_lockfile_has_the_constrained_versions_and_a_hash_for_each():
    lock = (WINDOWS / "requirements.lock").read_text(encoding="utf-8")
    assert pins(lock) == pins((WINDOWS / "constraints.txt").read_text(encoding="utf-8"))
    entries = re.split(r"^(?=[a-z0-9._-]+==)", lock, flags=re.MULTILINE)[1:]
    assert len(entries) > 80
    for entry in entries:
        assert re.search(r"--hash=sha256:[0-9a-f]{64}", entry), entry


def test_every_action_is_pinned_to_a_commit():
    uses = [line for path in WORKFLOWS for line in path.read_text(encoding="utf-8").splitlines() if "uses:" in line]
    assert len(uses) > 10
    for line in uses:
        assert re.search(r"uses: [\w.-]+/[\w./-]+@[0-9a-f]{40}  # v\d+\.\d+\.\d+$", line), line


def test_workflows_have_the_least_permissions():
    """Read-only by default. Write access only in jobs that run no third-party package."""
    for path in WORKFLOWS:
        text = path.read_text(encoding="utf-8")
        head, jobs = text.split("\njobs:\n")
        assert "permissions:\n  contents: read" in head and "write" not in head, path.name
        assert "pull_request_target" not in text, path.name
        for job in re.split(r"^  (?=[\w-]+:$)", jobs, flags=re.MULTILINE)[1:]:
            if re.search(r"^\s+[\w-]+: write$", job, re.MULTILINE):
                assert "pip install" not in job, f"{path.name}: {job.splitlines()[0]}"


def test_accepted_pillow_finding_is_still_out_of_reach():
    """CVE-2026-137940 needs ImageMath, which .github/workflows/security.yml gives as the reason to accept it."""
    for folder in ("abtem_ase_workbench", "emworkbench", "examples"):
        for path in (ROOT / folder).rglob("*.py"):
            assert "ImageMath" not in path.read_text(encoding="utf-8"), path


def test_notices_list_every_direct_dependency():
    inventory = load("inventory")
    text = (ROOT / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8").lower()
    pinned = inventory.pinned_versions()
    for name in inventory.direct_dependencies():
        assert f"| {name.lower()} | {pinned[inventory.normal(name)]} |" in text, name


def test_bill_of_materials_describes_what_was_collected(tmp_path):
    inventory = load("inventory")
    from importlib import metadata

    shipped = [str(metadata.distribution(n).locate_file(f"{n}/__init__.py")) for n in ("numpy", "ase")]
    (tmp_path / "PYZ-00.toc").write_text(repr(("x.pyz", [("numpy", shipped[0], "PYMODULE")])), encoding="utf-8")
    (tmp_path / "COLLECT-00.toc").write_text(repr(([("ase", shipped[1], "DATA")],)), encoding="utf-8")
    (tmp_path / "EXE-00.toc").write_text("()", encoding="utf-8")
    found = inventory.bundled_distributions(tmp_path)
    assert [d.metadata["Name"] for d in found] == ["ase", "numpy"]  # and not pytest, which is installed too
    bom = inventory.bill_of_materials(found, "2.2.0")
    assert (bom["bomFormat"], bom["specVersion"]) == ("CycloneDX", "1.6")
    assert bom["components"][0]["purl"] == f"pkg:pypi/ase@{metadata.version('ase')}"
    assert set(bom["dependencies"][0]["dependsOn"]) == {c["bom-ref"] for c in bom["components"]}
    text = inventory.notices(found)
    assert "numpy" in text and "Redistribution and use in source and binary forms" in text
    with pytest.raises(RuntimeError, match="Only 2 packages"):
        inventory.write_inventory(tmp_path, "2.2.0", tmp_path / "a", tmp_path / "b")


def test_nothing_is_signed_without_a_certificate(monkeypatch):
    sign = load("sign")
    monkeypatch.setattr(sign.subprocess, "run", lambda *a, **k: pytest.fail("signtool was started"))
    monkeypatch.delenv("EMW_SIGN_THUMBPRINT", raising=False)
    signer = sign.Signer.from_environment()
    signer.sign("a.exe")
    signer.check("a.exe")
    assert not signer.active and signer.inno_options() == [] and signer.description.startswith("NOT SIGNED")


def test_signing_uses_the_certificate_and_lets_windows_verify_it(monkeypatch):
    sign, calls = load("sign"), []
    monkeypatch.setattr(sign.subprocess, "run", lambda command, check: calls.append((command, check)))
    signer = sign.Signer("ab" * 20, "signtool.exe")
    signer.sign("a.exe")
    assert [command[1] for command, _ in calls] == ["sign", "verify"] and all(check for _, check in calls)
    assert "ab" * 20 in calls[0][0] and "SHA256" in calls[0][0]
    assert signer.inno_options()[0] == "/DSign" and signer.inno_options()[1].endswith("$f")
    with pytest.raises(ValueError):
        sign.Signer("not a thumbprint", "signtool.exe")


def test_packaged_numbers_are_compared_with_stored_ones():
    build = load("build")
    good = json.loads(build.REFERENCE.read_text(encoding="utf-8"))["signals"]
    assert set(good) == {"tem", "diffraction", "cbed from a script"}
    assert build.signal_problems(good) == []
    for name in good:
        for wrong in ([row[::-1] for row in good[name]], good[name][::-1], [[float("nan")] * 8] * 8, None):
            assert len(build.signal_problems({**good, name: wrong})) == 1


def test_checksums_cover_what_is_published(tmp_path):
    for name in ("a.exe", "b.zip", "c.cdx.json", "smoke.json", "x.log"):
        (tmp_path / name).write_bytes(b"abc")
    load("build").write_checksums(tmp_path)
    lines = (tmp_path / "SHA256SUMS.txt").read_bytes().decode().split("\n")
    assert [line.split("  ")[1] for line in lines[:-1]] == ["a.exe", "b.zip", "c.cdx.json"]
    assert lines[0].startswith("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")


def test_contents_of_a_windows_bundle_are_read(tmp_path):
    """PyInstaller writes the version resource of a Windows program as a call among plain tuples."""
    source = str(tmp_path / "package" / "module.py")
    for name in ("PYZ-00.toc", "COLLECT-00.toc"):
        (tmp_path / name).write_text(repr((name, [("module", source, "PYMODULE")])), encoding="utf-8")
    (tmp_path / "EXE-00.toc").write_text(f"('x', VSVersionInfo(ffi=FixedFileInfo(mask=0x3f)), [{source + 'c'!r}])")
    found = load("inventory").collected_files(tmp_path)
    assert {os.path.normcase(source), os.path.normcase(source + "c")} <= found
