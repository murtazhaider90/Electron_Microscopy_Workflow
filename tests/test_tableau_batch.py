"""Thickness-defocus ranking and the batch runner."""

import csv

from ase.build import bulk, molecule
from ase.io import write
import numpy as np
import pytest

from abtem_ase_workbench.application import batch, tableau
from abtem_ase_workbench.application.jobs import JobService
from abtem_ase_workbench.application.measured import MeasuredData
from abtem_ase_workbench.application.project_store import save_request
from abtem_ase_workbench.core import NumericalSettings, WorkbenchError
from test_application import fake_runner
from test_core import request


def wave(defocus, thickness, shape=(30, 40)):
    """A periodic picture without symmetry whose pattern depends on both numbers."""
    y, x = np.indices(shape) / np.array(shape)[:, None, None]
    first = np.cos(2 * np.pi * (x + 2 * y)) + 0.6 * np.sin(2 * np.pi * (2 * x - y))
    return 1 + 0.1 * first * np.cos(defocus / 100) + 0.002 * thickness * np.cos(2 * np.pi * (3 * x + y) + 1)


def candidates():
    return [
        tableau.Candidate(wave(d, t), (0.2, 0.25), float(d), float(t), f"{d}/{t}")
        for t in (10, 40)
        for d in (0, 80, 160)
    ]


def measured(defocus, thickness, move=(3, -5), noise=0.0):
    fine = np.tile(wave(defocus, thickness), (3, 3))
    image = np.roll(fine, (move[1], move[0]), axis=(0, 1))[8:70, 15:100]
    image = 250 * image + 90 + np.random.default_rng(1).normal(0, noise, image.shape)
    from abtem_ase_workbench.application.measured import Calibration

    return MeasuredData(image, Calibration((0.2, 0.25), "Å", "measured")).process()


@pytest.mark.parametrize("truth", [(80, 10), (0, 40), (160, 40)])
@pytest.mark.parametrize("metric", ["ncc", "r_contrast"])
def test_the_right_candidate_wins(truth, metric):
    ranking = tableau.rank_candidates(measured(*truth, noise=2), candidates(), metric)
    assert (ranking.best.defocus_angstrom, ranking.best.thickness_angstrom) == truth
    assert ranking.best.ncc > 0.98
    assert ranking.best.scale == pytest.approx(250, rel=0.05)
    assert tableau.NOT_UNIQUE in ranking.warnings
    depths, focuses, table = ranking.table()
    assert (depths, focuses) == ([10, 40], [0, 80, 160])
    pick = np.nanargmax if metric == "ncc" else np.nanargmin
    assert np.unravel_index(pick(table), table.shape) == (depths.index(truth[1]), focuses.index(truth[0]))


def test_ambiguity_is_reported():
    twice = [*candidates(), tableau.Candidate(wave(80, 10), (0.2, 0.25), 999.0, 10.0)]
    ranking = tableau.rank_candidates(measured(80, 10), twice, tolerance=1e-4)
    assert ranking.warnings[0].startswith("2 of 7 candidates match equally well")
    assert [r.indistinguishable for r in ranking.rows] == [True, True] + [False] * 5


def test_inverted_contrast_never_wins():
    # Round spots: their negative cannot be reached by moving the picture.
    y, x = np.indices((40, 40))
    spots = np.exp(-((x - 20.0) ** 2 + (y - 14.0) ** 2) / 20)
    image = tableau.measured_from_array(-np.tile(spots, (3, 3)), 0.2)  # odd, so the middles coincide
    right = tableau.Candidate(1 - spots, (0.2, 0.2), 1.0, None)
    wrong = tableau.Candidate(spots, (0.2, 0.2), 2.0, None)
    ranking = tableau.rank_candidates(image, [wrong, right], "r_contrast", largest_shift_angstrom=0.4)
    assert [r.defocus_angstrom for r in ranking.rows] == [1.0, 2.0]
    assert ranking.rows[1].scale < 0
    alone = tableau.rank_candidates(image, [wrong], "r_contrast", largest_shift_angstrom=0.4)
    assert "inverted contrast" in " ".join(alone.warnings)


def test_other_pixel_size_and_a_flat_border_for_particles():
    particle = np.zeros((40, 50))
    particle[10:20, 12:30] = 1.0
    particle[20:24, 12:18] = 0.5
    fine = particle.repeat(2, axis=0).repeat(2, axis=1)
    image = tableau.measured_from_array(np.roll(particle, (2, 4), axis=(0, 1)), 0.4)
    ranking = tableau.rank_candidates(image, [tableau.Candidate(fine, (0.2, 0.2), 0.0, None, periodic=False)])
    assert ranking.best.shift_right_angstrom == pytest.approx(1.6, abs=0.02)
    assert ranking.best.shift_up_angstrom == pytest.approx(-0.8, abs=0.02)
    assert ranking.best.ncc > 0.97


def test_a_pixel_size_is_required():
    with pytest.raises(WorkbenchError, match="pixel size"):
        tableau.rank_candidates(MeasuredData(np.eye(20)).process(), candidates())
    with pytest.raises(WorkbenchError, match="nothing to compare"):
        tableau.rank_candidates(measured(0, 10), [])


def test_ranking_file(tmp_path):
    ranking = tableau.rank_candidates(measured(80, 10), candidates())
    path = tableau.save_ranking(ranking, tmp_path / "a")
    lines = path.read_text(encoding="utf-8").splitlines()
    assert lines[0].startswith("# ")
    rows = list(csv.DictReader(line for line in lines if not line.startswith("#")))
    assert len(rows) == 6 and float(rows[0]["defocus_angstrom"]) == 80


@pytest.mark.slow
def test_tableau_of_a_real_simulation_finds_itself():
    """The measurement is a simulation with known settings, noise and an unknown position."""
    from abtem_ase_workbench.core import MicroscopeSettings, SimulationRequest, SpecimenSnapshot
    from abtem_ase_workbench.core.api import run_simulation

    crystal = bulk("Au", "fcc", a=4.0786, cubic=True).repeat((2, 2, 10))
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(crystal),
        np.eye(3),
        microscope=MicroscopeSettings(voltage_kv=200, cs_angstrom=5e4),
        numerics=NumericalSettings(128, slice_thickness_angstrom=2.0393),
    )
    requests = tableau.tableau_requests(base, [-60, 0, 60, 120], 4.0786 * 5)
    found = tableau.candidates_from([run_simulation(r) for r in requests])
    assert sorted({round(c.thickness_angstrom) for c in found}) == [20, 41]
    truth = next(c for c in found if c.defocus_angstrom == 60 and round(c.thickness_angstrom) == 41)
    pixel = truth.pixel_angstrom[0]
    image = np.tile(np.roll(truth.array, (7, 11), axis=(0, 1)), (2, 2))[:200, :220]
    image = image + np.random.default_rng(0).normal(0, 0.2 * truth.array.std(), image.shape)
    best = tableau.rank_candidates(tableau.measured_from_array(image, pixel), found).best
    assert (best.defocus_angstrom, round(best.thickness_angstrom)) == (60, 41)


# -------------------------------------------------------------------- batch
@pytest.fixture
def service():
    jobs = JobService(fake_runner)
    yield jobs
    jobs.shutdown()


def summary(folder):
    with (folder / "summary.csv").open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def test_batch_continues_after_errors(tmp_path, service):
    write(tmp_path / "good.xyz", molecule("H2O"))
    write(tmp_path / "crash.xyz", molecule("CO2"))
    (tmp_path / "broken.xyz").write_text("not a structure")
    write(tmp_path / "fail.xyz", molecule("NH3"))
    write(tmp_path / "last.xyz", molecule("CH4"))
    files = [tmp_path / f"{n}.xyz" for n in ("good", "broken", "crash", "fail", "missing", "last")]
    said = []
    rows = batch.run_batch(batch.plan_batch(request(), files), tmp_path / "out", False, service, said.append)
    assert [r.state for r in rows] == ["succeeded", "failed", "interrupted", "failed", "failed", "succeeded"]
    table = summary(tmp_path / "out")
    assert [r["name"] for r in table] == ["good", "broken", "crash", "fail", "missing", "last"]
    assert table[1]["error_code"] == "bad_structure" and table[4]["error_code"] == "missing_file"
    assert "private detail" not in table[3]["message"]
    assert (tmp_path / "out" / table[5]["files"]).is_file()
    assert table[0]["specimen_sha256"] != table[5]["specimen_sha256"]
    assert said[0] == "1 of 6: good"
    with pytest.raises(WorkbenchError, match="already contains"):
        batch.run_batch([], tmp_path / "out")


def test_batch_varies_settings_and_keeps_view_and_box(tmp_path, service):
    base = request(label="Pt")
    items = batch.plan_batch(base, vary={"defocus_angstrom": [0, 200], "voltage_kv": [80]})
    assert [i.request.microscope.defocus_angstrom for i in items] == [0, 200]
    assert all(np.array_equal(i.request.view_axes, base.view_axes) for i in items)
    batch.run_batch(items, tmp_path / "out", False, service)
    assert [float(r["defocus_angstrom"]) for r in summary(tmp_path / "out")] == [0, 200]
    write(tmp_path / "a.xyz", molecule("H2O"))
    boxed = batch.read_specimen(tmp_path / "a.xyz")
    assert abs(np.linalg.det(boxed.cell)) > 1 and boxed.boundary_kind == "finite"


def test_command_line_reports_wrong_input(tmp_path, capsys):
    with pytest.raises(SystemExit):
        batch.main([str(tmp_path / "a.emwrun"), "--output", "x", "--vary", "colour=1"])
    assert "cannot be varied" in capsys.readouterr().err
    assert batch.main([str(tmp_path / "none.emwrun"), "--output", str(tmp_path / "x")]) == 2


@pytest.mark.slow
def test_command_line_runs_the_engine(tmp_path):
    import subprocess
    import sys

    base = request(numerics=NumericalSettings(64))
    save_request(base, tmp_path / "setup.emwrun")
    write(tmp_path / "a.xyz", molecule("H2O"))
    (tmp_path / "b.xyz").write_text("broken")
    command = [sys.executable, "-m", "abtem_ase_workbench.application.batch", str(tmp_path / "setup.emwrun")]
    command += [str(tmp_path / "a.xyz"), str(tmp_path / "b.xyz"), "--output", str(tmp_path / "out")]
    done = subprocess.run(command, capture_output=True, text=True, timeout=300)
    assert done.returncode == 1, done.stderr
    assert "1 of 2 runs succeeded" in done.stdout
    first = summary(tmp_path / "out")[0]
    for name in first["files"].split():
        assert (tmp_path / "out" / name).stat().st_size > 0
    assert any(name.endswith(".npz") for name in first["files"].split())
