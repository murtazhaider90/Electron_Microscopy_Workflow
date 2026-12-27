"""Worker lifecycle, sweeps, project files and replay."""

import json
import os
import subprocess
import sys
import time
import zipfile

import numpy as np
import pytest
from ase.build import bulk

from abtem_ase_workbench.application.export import export_replay_bundle, save_oriented_specimen, save_result
from abtem_ase_workbench.application.jobs import JobService
from abtem_ase_workbench.application.project_store import (
    ProjectState,
    load_project,
    load_request,
    save_project,
    save_request,
)
from abtem_ase_workbench.application.sweeps import SweepPlan, write_sweep_index
from abtem_ase_workbench.backend import apply_view_rotation
from abtem_ase_workbench.core import NumericalSettings, SimulationResult, WorkbenchError

from test_core import TILT, particle, request


# Runners must be importable by the spawned worker.
def fake_runner(req, progress):
    progress("computing")
    if req.label == "crash":
        os._exit(7)
    if req.label == "hang":
        time.sleep(60)
    if req.label == "fail":
        raise RuntimeError("private detail")
    meta = {
        "pid": os.getpid(),
        "gui_modules": sorted({"PySide6", "tkinter", "vispy"} & set(sys.modules)),
        "actual_sampling_angstrom": [0.1, 0.2],
    }
    return SimulationResult(req, np.arange(6.0).reshape(2, 3), meta)


@pytest.fixture
def service():
    jobs = JobService(fake_runner)
    yield jobs
    jobs.shutdown()


def states(events, job_id):
    return [e.state for e in events if e.job_id == job_id and e.kind == "state"]


def test_job_runs_in_another_process_with_exact_inputs(service):
    original = request()
    job = service.submit(original)
    events = service.wait(job)
    assert states(events, job) == ["queued", "running", "succeeded"]
    result = events[-1].result
    assert result.metadata["pid"] != os.getpid() and result.metadata["gui_modules"] == []
    np.testing.assert_array_equal(result.request.view_axes, TILT)
    assert result.request.specimen.checksum == original.specimen.checksum
    assert not service.busy


def test_failure_is_friendly_and_queue_continues(service, caplog):
    bad, good = service.submit(request(label="fail")), service.submit(request())
    events = service.wait(good)
    failure = next(e for e in events if e.job_id == bad and e.state == "failed")
    assert failure.error.code == "unexpected" and "private" not in str(failure.error)
    assert "private detail" in caplog.text  # full detail stays in the log
    assert states(events, good)[-1] == "succeeded"


def test_running_job_can_really_be_cancelled(service):
    hanging, waiting = service.submit(request(label="hang")), service.submit(request())
    events = []
    while not any(e.stage == "computing" for e in events):
        events += service.poll()
        time.sleep(0.01)
    began = time.monotonic()
    assert service.cancel(hanging)
    assert time.monotonic() - began < 5
    assert not service.cancel(hanging)
    events += service.wait(waiting)
    assert states(events, hanging) == ["queued", "running", "cancelled"]
    assert states(events, waiting)[-1] == "succeeded"


def test_worker_crash_is_reported_and_recovered(service):
    crash, after = service.submit(request(label="crash")), service.submit(request())
    events = service.wait(after)
    interrupted = next(e for e in events if e.job_id == crash and e.state == "interrupted")
    assert interrupted.error.code == "worker_crashed"
    assert states(events, after)[-1] == "succeeded"


def test_full_run_precedes_sweeps_and_previews_supersede(service):
    old = service.submit(request(purpose="preview"))
    sweep = service.submit(request(purpose="sweep"))
    new = service.submit(request(purpose="preview"))
    full = service.submit(request())
    events = service.wait(new)
    assert states(events, old) == ["queued", "cancelled"]
    order = [e.job_id for e in events if e.state == "succeeded"]
    assert order == [full, sweep, new]


def test_shutdown_is_idempotent_and_leaves_no_process():
    jobs = JobService(fake_runner)
    job = jobs.submit(request(label="hang"))
    while jobs.job(job).state != "running":
        jobs.poll()
        time.sleep(0.01)
    process = jobs._process
    pid = process.pid
    jobs.shutdown()
    jobs.shutdown()
    assert jobs.job(job).state == "cancelled"
    if os.name == "posix":
        with pytest.raises(ProcessLookupError):
            os.kill(pid, 0)


def test_sweep_varies_only_requested_settings():
    base = request()
    plan = SweepPlan(base, {"defocus_angstrom": [0, 50], "voltage_kv": [80, 200, 300]})
    runs = plan.requests()
    assert len(runs) == len(plan) == 6
    assert [(r.microscope.defocus_angstrom, r.microscope.voltage_kv) for r in runs] == [
        (0, 80),
        (0, 200),
        (0, 300),
        (50, 80),
        (50, 200),
        (50, 300),
    ]
    assert len({r.request_id for r in runs}) == 6
    for run in runs:
        assert run.specimen is base.specimen and run.tem == base.tem
        np.testing.assert_array_equal(run.view_axes, base.view_axes)
    for values in ({}, {"defocus_angstrom": []}, {"dose": [1]}, {"defocus_angstrom": range(501)}):
        with pytest.raises(WorkbenchError):
            SweepPlan(base, values)


def test_sweep_index_files(tmp_path):
    runs = SweepPlan(request(), {"defocus_angstrom": [0, 50]}).requests()
    index = write_sweep_index([fake_runner(r, lambda s: None) for r in runs], tmp_path)
    lines = index.read_text().splitlines()
    assert len(lines) == 3 and lines[2].startswith("sweep_002.png,50")
    assert (tmp_path / "sweep_002.png").exists() and (tmp_path / "sweep_002.json").exists()


def test_project_round_trip_is_lossless(tmp_path):
    atoms = particle()
    atoms.set_array("site_id", np.arange(4))
    setup = request(atoms, provenance={"structure_source": "unit test"})
    result = SimulationResult(setup, np.random.default_rng(0).random((5, 7)), {"a": [1.5]}, "t", 2.0)
    path = save_project(ProjectState(setup, [result], {"theme": "dark"}), tmp_path / "Projekt ä.emw")
    loaded = load_project(path)
    np.testing.assert_array_equal(loaded.setup.view_axes, TILT)
    assert loaded.setup.to_dict() == setup.to_dict()
    assert loaded.setup.specimen.checksum == setup.specimen.checksum
    np.testing.assert_array_equal(loaded.setup.specimen.to_atoms().arrays["site_id"], np.arange(4))
    np.testing.assert_array_equal(loaded.results[0].image, result.image)
    assert loaded.results[0].metadata == {"a": [1.5]} and loaded.ui == {"theme": "dark"}
    assert loaded.results[0].request.specimen is loaded.setup.specimen  # stored once


def test_failed_save_keeps_the_previous_project(tmp_path):
    path = save_project(ProjectState(request()), tmp_path / "p.emw")
    before = path.read_bytes()
    broken = SimulationResult(request(), np.ones((2, 2)), {"not json": object()})
    with pytest.raises(TypeError):
        save_project(ProjectState(request(), [broken]), path)
    assert path.read_bytes() == before
    assert list(tmp_path.iterdir()) == [path]


def test_bad_files_give_readable_errors(tmp_path):
    garbage = tmp_path / "garbage.emw"
    garbage.write_bytes(b"not a zip")
    wrong_kind = save_request(request(), tmp_path / "run.emw")
    for path in (garbage, wrong_kind):
        with pytest.raises(WorkbenchError) as caught:
            load_project(path)
        assert caught.value.code == "bad_file"
    with pytest.raises(WorkbenchError) as caught:
        load_project(tmp_path / "missing.emw")
    assert caught.value.code == "missing_file"
    newer = tmp_path / "newer.emw"
    with zipfile.ZipFile(newer, "w") as archive:
        archive.writestr("manifest.json", json.dumps({"format": "emw-project", "schema": 99}))
    with pytest.raises(WorkbenchError) as caught:
        load_project(newer)
    assert caught.value.code == "newer_version"


def test_project_files_cannot_execute_code(tmp_path, monkeypatch):
    """A pickled array inside an archive is refused, not unpickled."""
    path = save_request(request(), tmp_path / "run.emwrun")
    evil = tmp_path / "evil.emwrun"
    import io

    buffer = io.BytesIO()
    np.save(buffer, np.array([{"x": 1}], dtype=object), allow_pickle=True)
    with zipfile.ZipFile(path) as source, zipfile.ZipFile(evil, "w") as target:
        for name in source.namelist():
            target.writestr(name, buffer.getvalue() if name.endswith("cell.npy") else source.read(name))
    with pytest.raises(WorkbenchError):
        load_request(evil)


def test_oriented_export_is_rotated_once(tmp_path):
    import ase.io

    req = request()
    exported = ase.io.read(save_oriented_specimen(req, tmp_path / "o.extxyz"))
    expected = apply_view_rotation(req.specimen.to_atoms(), TILT)
    np.testing.assert_allclose(exported.positions, expected.positions, atol=1e-7)


@pytest.mark.slow
def test_replay_bundle_reproduces_the_image(tmp_path):
    from abtem_ase_workbench.core.api import run_simulation

    result = run_simulation(request(numerics=NumericalSettings(64)))
    folder = export_replay_bundle(result, tmp_path / "bundle with spaces")
    subprocess.run([sys.executable, str(folder / "replay.py")], check=True, capture_output=True, cwd=tmp_path)
    assert (folder / "replayed.png").read_bytes() == (folder / "result.png").read_bytes()
    record = json.loads((folder / "result.json").read_text())
    assert record["request"]["view_axes"] == TILT.tolist()


@pytest.mark.slow
def test_real_engine_in_the_worker():
    jobs = JobService()
    try:
        jobs.warm_up()
        ok = jobs.submit(request(numerics=NumericalSettings(64)))
        bad = jobs.submit(request(bulk("Si", cubic=True), numerics=NumericalSettings(64)))
        events = jobs.wait(bad)
        results = {e.job_id: e for e in events if e.kind == "state"}
        assert results[ok].result.image.shape == (64, 64)
        assert results[bad].error.code == "orientation_not_periodic"
    finally:
        jobs.shutdown()


def test_save_result_record(tmp_path):
    result = fake_runner(request(), lambda s: None)
    path = save_result(result, tmp_path / "image")
    record = json.loads(path.with_suffix(".json").read_text())
    assert record["request"]["request_id"] == result.request.request_id


def test_oriented_export_turns_the_remembered_lattice_too(tmp_path):
    import ase.io
    from abtem_ase_workbench.core.specimen_tools import zone_axis_view

    crystal = bulk("Si", cubic=True)
    axes = zone_axis_view((1, 1, 1), crystal.cell)
    atoms = particle()
    atoms.info["crystal_cell_angstrom"] = crystal.cell.array.tolist()
    exported = ase.io.read(save_oriented_specimen(request(atoms, axes), tmp_path / "cut.extxyz"))
    direction = np.array([1, 1, 1]) @ np.reshape(exported.info["crystal_cell_angstrom"], (3, 3))
    np.testing.assert_allclose(direction / np.linalg.norm(direction), [0, 0, 1], atol=1e-7)


def _tampered(tmp_path, change):
    """A saved project with its manifest altered."""
    result = SimulationResult(request(), np.ones((3, 4)), {"a": 1})
    path = save_project(ProjectState(request(), [result]), tmp_path / "good.emw")
    bad = tmp_path / "bad.emw"
    with zipfile.ZipFile(path) as source, zipfile.ZipFile(bad, "w") as target:
        for name in source.namelist():
            data = source.read(name)
            if name == "manifest.json":
                manifest = json.loads(data)
                change(manifest)
                data = json.dumps(manifest)
            target.writestr(name, data)
    return bad


@pytest.mark.parametrize(
    "change",
    [
        lambda m: m["setup"]["request"]["microscope"].update(voltage_kv="200"),
        lambda m: m["setup"]["request"]["numerics"].update(grid_points=None),
        lambda m: m["setup"]["request"].update(view_axes=[[1, 0], [0, 1]]),
        lambda m: m["results"][0].update(metadata=[1]),
        lambda m: m["results"][0].update(image="specimens/0/array0.npy"),
        lambda m: m.update(ui="dark"),
        lambda m: m.update(results=None),
    ],
)
def test_malformed_projects_are_refused_before_use(tmp_path, change):
    with pytest.raises(WorkbenchError) as caught:
        load_project(_tampered(tmp_path, change))
    assert caught.value.code == "bad_file"


def test_zip_bomb_is_refused_without_unpacking(tmp_path):
    bomb = tmp_path / "bomb.emw"
    with zipfile.ZipFile(bomb, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("manifest.json", "{}")
        archive.writestr("big.npy", bytes(300 * 1024**2))
    with pytest.raises(WorkbenchError) as caught:
        load_project(bomb)
    assert caught.value.code == "bad_file"


def test_unknown_values_in_file_metadata_do_not_block_saving(tmp_path):
    atoms = particle()
    atoms.info["bandgap"] = float("nan")
    atoms.info["table"] = np.array([1.0, np.inf])
    loaded = load_project(save_project(ProjectState(request(atoms)), tmp_path / "nan.emw"))
    assert loaded.setup.specimen.info["bandgap"] is None and loaded.setup.specimen.info["table"] == [1.0, None]


@pytest.mark.skipif(os.name != "posix", reason="POSIX permissions")
def test_saved_projects_have_ordinary_permissions(tmp_path):
    umask = os.umask(0o022)
    try:
        path = save_project(ProjectState(request()), tmp_path / "p.emw")
        assert path.stat().st_mode & 0o777 == 0o644
        path.chmod(0o664)
        assert save_project(ProjectState(request()), path).stat().st_mode & 0o777 == 0o664
    finally:
        os.umask(umask)
