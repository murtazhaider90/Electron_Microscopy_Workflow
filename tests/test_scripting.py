"""Scripts run only on request, in their own process, with native ASE and abTEM."""

import json
import os
from pathlib import Path
import subprocess
import sys

from ase.build import bulk
from ase.io import write
import numpy as np
import pytest

from abtem_ase_workbench.application.project_store import ProjectState, load_project, load_request, save_project
from abtem_ase_workbench.core import NumericalSettings, SimulationRequest, SpecimenSnapshot
from abtem_ase_workbench.core.api import run_simulation, validate_request
from abtem_ase_workbench.scripting import returned_files, run_script
from test_core import TILT, particle

ROOT = Path(__file__).parents[1]
EXAMPLES = sorted((ROOT / "examples" / "scripts").glob("*.py"))


def emw(*args, **env):
    return subprocess.run(
        [sys.executable, "-m", "emworkbench.desktop", *map(str, args)],
        capture_output=True,
        text=True,
        encoding="utf-8",
        cwd=ROOT,
        timeout=600,
        env={**os.environ, **env, "PYTHONIOENCODING": "utf-8"},
    )


def setup(grid=64, **changes):
    return SimulationRequest(SpecimenSnapshot.from_atoms(particle()), TILT, numerics=NumericalSettings(grid), **changes)


@pytest.mark.slow
@pytest.mark.parametrize("script", EXAMPLES, ids=lambda p: p.stem)
def test_example_scripts_work(script, tmp_path, monkeypatch):
    folder = tmp_path / "batch"
    folder.mkdir()
    write(folder / "one.extxyz", particle())
    write(folder / "two.cif", bulk("Si", cubic=True))  # cannot be tilted like this: must be reported, not fatal
    monkeypatch.setenv("EMW_BATCH", str(folder))
    run_script(script, setup(), tmp_path / "out")
    results = [
        r for file in returned_files(tmp_path / "out") if file.suffix == ".emw" for r in load_project(file).results
    ]
    if script.stem == "large_4dstem_to_disk":
        import abtem

        data = abtem.from_zarr(str(tmp_path / "out" / "scan.zarr")).compute()
        assert np.allclose(data.array.sum(axis=(-2, -1)), 1, atol=0.05)
    else:
        assert results and all(np.ptp(r.image) > 0 for r in results)
        assert len(results) == {"batch_folder": 1, "focal_series_native": 5}.get(script.stem, 1)


@pytest.mark.slow
def test_native_objects_give_the_same_image_as_the_window(tmp_path):
    """The script route and the window's route agree, including the focus reference."""
    from dataclasses import replace

    request = setup(96)
    request = request.with_changes(microscope=replace(request.microscope, voltage_kv=200, defocus_angstrom=50.0))
    script = tmp_path / "a.py"
    script.write_text(
        """
import abtem
run = workbench.native(request)
wave = run.wave.multislice(run.potential)
extra = run.preparation["specimen_centre_to_exit_face_angstrom"]
workbench.show("image", wave.apply_ctf(abtem.CTF(energy=200e3, defocus=50 + extra)).intensity())
""",
        encoding="utf-8",
    )
    run_script(script, request, tmp_path / "out")
    scripted = load_project(tmp_path / "out" / "result-0001.emw").results[0]
    direct = run_simulation(request)
    np.testing.assert_allclose(scripted.channels[0].array, direct.named("No noise").array, rtol=2e-5, atol=2e-6)
    assert scripted.pixel_size == pytest.approx(direct.pixel_size)


def test_command_line_script(tmp_path):
    specimen, script = tmp_path / "my specimen.extxyz", tmp_path / "my script.py"
    write(specimen, particle())
    script.write_text(
        "import numpy as np\nprint(len(atoms), 'Å')\nworkbench.show('a', np.eye(4), spacing=1)\n", encoding="utf-8"
    )
    done = emw("--script", script, specimen, "--output", tmp_path / "out")
    assert done.returncode == 0, done.stderr
    assert f"{len(particle())} Å" in done.stdout
    assert json.loads(done.stdout.splitlines()[-1])["results"] == ["result-0001.emw"]
    result = load_project(tmp_path / "out" / "result-0001.emw").results[0]
    assert result.request.mode == "script" and len(result.metadata["script_sha256"]) == 64
    assert not validate_request(result.request).ok  # a script's picture cannot be repeated by the window
    again = emw("--script", script, specimen, "--output", tmp_path / "out")
    assert again.returncode == 2 and "already contains files" in again.stderr  # nothing is replaced


def test_script_errors_reach_the_author(tmp_path):
    script = tmp_path / "broken.py"
    script.write_text("def f():\n    return 1 / 0\nf()\n")
    done = emw("--script", script, "--output", tmp_path / "out")
    assert done.returncode == 1 and "ZeroDivisionError" in done.stderr and "line 2" in done.stderr
    script.write_text("import sys\nsys.exit(7)\n")
    assert emw("--script", script, "--output", tmp_path / "out2").returncode == 7
    missing = emw("--script", tmp_path / "none.py", "--output", tmp_path / "out3")
    assert missing.returncode == 1 and "does not exist" in missing.stderr and "Traceback" not in missing.stderr


def test_opening_files_never_runs_code(tmp_path):
    """A project or structure whose text looks like code stays data."""
    marker = tmp_path / "ran"
    code = f"__import__('pathlib').Path({str(marker)!r}).touch()"
    atoms = particle()
    atoms.info["script"] = code
    request = SimulationRequest(SpecimenSnapshot.from_atoms(atoms), TILT, label=code, provenance={"script": code})
    save_project(ProjectState(request), tmp_path / "p.emw")
    assert load_project(tmp_path / "p.emw").setup.label == code
    assert not marker.exists()


def test_show_checks_its_input(tmp_path):
    script = tmp_path / "s.py"
    for code in (
        "workbench.show('a', __import__('numpy').ones((2, 2, 2)), spacing=1)",
        "workbench.show('a', __import__('numpy').ones((2, 2)))",
        "workbench.show('a', 1j * __import__('numpy').ones((2, 2)), spacing=1)",
    ):
        script.write_text(code)
        with pytest.raises(ValueError):
            run_script(script, setup(), tmp_path / "out")


def test_returned_structure_is_exact(tmp_path):
    script = tmp_path / "s.py"
    script.write_text("atoms.positions[0] += 0.123456789\nworkbench.open_atoms(atoms, 'x')\n")
    run_script(script, setup(), tmp_path / "out")
    moved = load_request(tmp_path / "out" / "structure-0001.emwrun").specimen
    expected = particle().positions
    expected[0] += 0.123456789
    np.testing.assert_array_equal(moved.arrays["positions"], expected)
