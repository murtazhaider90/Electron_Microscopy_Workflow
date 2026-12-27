"""Core contract: snapshots, requests, validation, tools and engine parity."""

from dataclasses import replace
import math
import pickle
import subprocess
import sys

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, graphene
from ase.utils import rotate

from abtem_ase_workbench.backend import apply_view_rotation
from abtem_ase_workbench.core import (
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    SimulationRequest,
    SpecimenSnapshot,
    TemSettings,
    WorkbenchError,
    translate_exception,
)
from abtem_ase_workbench.core import api
from abtem_ase_workbench.core.specimen_tools import cut_finite_specimen, fit_tilt_safe_box, zone_axis_view
from abtem_ase_workbench.orientation import set_view_axes, zone_axis_direction
from abtem_ase_workbench.presets import INSTRUMENT_PRESETS

TILT = rotate("31x,-17y,63z")


def particle():
    """Four different elements, no symmetry: any mirror or extra turn shows."""
    return fit_tilt_safe_box(
        Atoms("AuCuSiC", positions=[[0, 0, 0], [2.7, 0.6, 1.1], [-1.4, 2.9, 0.4], [0.7, -2.1, 2.6]]), 4.0
    )


def request(atoms=None, axes=TILT, **changes):
    return SimulationRequest(SpecimenSnapshot.from_atoms(particle() if atoms is None else atoms), axes, **changes)


def test_core_and_application_import_no_gui_or_engine():
    code = (
        "import sys, abtem_ase_workbench.core.api, abtem_ase_workbench.core.specimen_tools, "
        "abtem_ase_workbench.application.jobs, abtem_ase_workbench.application.sweeps, "
        "abtem_ase_workbench.application.project_store, abtem_ase_workbench.application.export\n"
        "bad = {m.split('.')[0] for m in sys.modules} & {'PySide6', 'vispy', 'tkinter', 'abtem'}\n"
        "assert not bad and 'ase.gui' not in sys.modules, bad"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_snapshot_is_detached_read_only_and_lossless():
    atoms = particle()
    atoms.set_array("site_id", np.arange(4))
    atoms.info["note"] = {"values": np.arange(3)}
    snapshot = SpecimenSnapshot.from_atoms(atoms)
    before = snapshot.checksum
    atoms.positions += 1
    atoms.numbers[0] = 1
    assert snapshot.checksum == before
    with pytest.raises(ValueError):
        snapshot.arrays["positions"][0, 0] = 5
    first = snapshot.to_atoms()
    first.positions += 3
    np.testing.assert_array_equal(snapshot.to_atoms().positions, snapshot.arrays["positions"])
    np.testing.assert_array_equal(first.arrays["site_id"], np.arange(4))
    assert first.info["note"] == {"values": [0, 1, 2]}


def test_checksum_tracks_every_physical_input():
    base = SpecimenSnapshot.from_atoms(particle()).checksum
    for change in (
        lambda a: a.positions.__setitem__((0, 0), a.positions[0, 0] + 1e-12),
        lambda a: a.numbers.__setitem__(0, 78),
        lambda a: a.set_pbc([True, False, False]),
        lambda a: a.set_cell(a.cell.array + 1e-9 * np.eye(3)),
    ):
        atoms = particle()
        change(atoms)
        assert SpecimenSnapshot.from_atoms(atoms).checksum != base


def test_matrix_is_exact_through_dict_json_and_pickle():
    import json

    original = request()
    np.testing.assert_array_equal(original.view_axes, TILT)
    np.testing.assert_array_equal(pickle.loads(pickle.dumps(original)).view_axes, TILT)
    restored = SimulationRequest.from_dict(json.loads(json.dumps(original.to_dict())), original.specimen)
    np.testing.assert_array_equal(restored.view_axes, TILT)
    assert restored.to_dict() == original.to_dict()


def test_request_rejects_a_swapped_specimen():
    data = request().to_dict()
    with pytest.raises(WorkbenchError) as caught:
        SimulationRequest.from_dict(data, SpecimenSnapshot.from_atoms(bulk("Si", cubic=True)))
    assert caught.value.code == "specimen_mismatch"


def test_unit_conversions_to_backend():
    settings = MicroscopeSettings(
        voltage_kv=80, defocus_angstrom=60, astigmatism_angle_deg=90, coma_angle_deg=45, angular_spread_mrad=1.2
    )
    values = request(microscope=settings).to_backend_kwargs()
    assert values["voltage"] == 80e3
    assert values["defocus"] == 60
    assert values["astigmatism_angle"] == pytest.approx(math.pi / 2)
    assert values["coma_angle"] == pytest.approx(math.pi / 4)
    assert values["angular_spread"] == pytest.approx(1.2e-3)
    diffraction = request(mode="diffraction", microscope=settings).to_backend_kwargs()
    assert not {"dose", "defocus", "Cs"} & set(diffraction)


@pytest.mark.parametrize("key", sorted(INSTRUMENT_PRESETS))
def test_presets_reach_backend_unchanged(key):
    values = request(microscope=api.preset_settings(key)).to_backend_kwargs()
    source = INSTRUMENT_PRESETS[key]
    assert values["voltage"] == source["voltage"] * 1e3
    assert values["Cs"] == source["cs"]
    assert values["focal_spread"] == source["focal_spread"]
    assert values["angular_spread"] == pytest.approx(source["angular_spread"], rel=1e-12)


@pytest.mark.parametrize(
    "change, code",
    [
        (dict(atoms=Atoms()), "no_specimen"),
        (dict(atoms=Atoms("Au", positions=[[0, 0, 0]])), "no_cell"),
        (dict(atoms=Atoms("Au", cell=[5, 5, 5], pbc=[True, False, False])), "1d_unsupported"),
        (dict(axes=np.diag([1, 1, -1.0])), "bad_orientation"),
        (dict(axes=np.full((3, 3), np.nan)), "bad_orientation"),
        (dict(microscope=MicroscopeSettings(voltage_kv=float("nan"))), "bad_microscope"),
        (dict(microscope=MicroscopeSettings(angular_spread_mrad=-1)), "bad_microscope"),
        (dict(numerics=NumericalSettings(8)), "bad_grid"),
        (dict(numerics=NumericalSettings(128.5)), "bad_grid"),
        (dict(tem=TemSettings(dose_per_angstrom2=-1)), "bad_dose"),
        (dict(mode="diffraction", diffraction=DiffractionSettings(max_angle_mrad=0)), "bad_angle"),
    ],
)
def test_validation_blocks_bad_requests(change, code):
    report = api.validate_request(request(**change))
    assert code in [error.code for error in report.errors]
    with pytest.raises(WorkbenchError):
        api.run_simulation(request(**change))


def test_validation_warns_without_blocking():
    report = api.validate_request(request(numerics=NumericalSettings(16), mode="diffraction"))
    assert report.ok and len(report.warnings) == 2


def test_unexpected_errors_do_not_leak_details():
    error = translate_exception(RuntimeError("/home/secret/path exploded"))
    assert error.code == "unexpected" and "secret" not in error.summary + error.action
    copy = pickle.loads(pickle.dumps(error))
    assert (copy.code, copy.summary, copy.action) == (error.code, error.summary, error.action)


def test_tilt_safe_box_holds_every_orientation_without_moving_atoms_relatively():
    atoms = Atoms("AuCuSiC", positions=[[0, 0, 0], [9, 1, 0], [0, 4, 0], [2, 2, 12]])
    boxed = fit_tilt_safe_box(atoms, 0.0)
    np.testing.assert_allclose(boxed.positions - boxed.positions[0], atoms.positions - atoms.positions[0], atol=1e-12)
    rng = np.random.default_rng(3)
    for _ in range(100):
        axes, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        axes *= np.sign(np.linalg.det(axes))
        apply_view_rotation(boxed, axes)  # raises if any atom leaves the box


def test_cut_matches_independent_lattice_count_and_orientation():
    crystal = bulk("NaCl", "rocksalt", a=5.64, cubic=True)
    axes = zone_axis_view((1, 1, 0), crystal.cell)
    width, height, thickness = 24.3, 17.9, 31.1
    cut = cut_finite_specimen(crystal, axes, width, height, thickness)
    assert not cut.pbc.any()
    # Oracle: brute-force selection from a plain ASE supercell.
    big = crystal.repeat(16)
    big.positions -= 8 * crystal.cell.array.sum(axis=0)
    q = (big.positions - crystal.positions.mean(axis=0)) @ axes
    expected = big[np.all(np.abs(q) <= np.array([width, height, thickness]) / 2, axis=1)]
    key = lambda a: sorted(
        map(tuple, np.round(np.column_stack([a.numbers, a.positions - a.positions.mean(axis=0)]), 5) + 0.0)
    )
    assert key(cut) == key(expected)
    assert np.all(np.ptp(cut.positions @ axes, axis=0) <= [width + 1e-6, height + 1e-6, thickness + 1e-6])


def test_cut_of_a_sheet_never_repeats_through_vacuum():
    sheet = graphene(vacuum=8.0)
    sheet.set_pbc([True, True, False])
    disc = cut_finite_specimen(sheet, np.eye(3), 20, 20, 60, shape="disc")
    assert np.ptp(disc.positions[:, 2]) < 1e-9 and len(disc) > 50
    assert np.linalg.norm(disc.positions[:, :2] - disc.positions[:, :2].mean(axis=0), axis=1).max() < 11.5


@pytest.mark.parametrize("name", ["cubic", "hexagonal", "triclinic"])
def test_zone_axis_view_changes_only_the_roll(name):
    cell = {
        "cubic": np.eye(3) * 4,
        "hexagonal": bulk("Ti").cell.array,
        "triclinic": np.array([[4, 0, 0], [0.7, 5, 0], [0.4, 0.9, 6.3]]),
    }[name]
    for uvw in [(0, 0, 1), (1, 0, 0), (1, 1, 0), (1, 1, 1), (-1, 2, 1)]:
        axes = zone_axis_view(uvw, cell)
        np.testing.assert_allclose(axes.T @ axes, np.eye(3), atol=1e-12)
        assert np.linalg.det(axes) == pytest.approx(1)
        np.testing.assert_allclose(axes[:, 2], set_view_axes(zone_axis_direction(uvw, cell))[:, 2], atol=1e-12)
    with pytest.raises(WorkbenchError):
        zone_axis_view((0, 0, 0), cell)


@pytest.mark.slow
@pytest.mark.parametrize("mode", ["tem", "diffraction"])
def test_run_simulation_equals_direct_backend(mode):
    from abtem_ase_workbench import backend

    atoms = particle()
    before = atoms.positions.copy()
    settings = api.preset_settings("lv80")
    result = api.run_simulation(request(atoms, mode=mode, microscope=settings, numerics=NumericalSettings(96)))
    if mode == "tem":
        direct, meta = backend.simulate_tem_from_atoms(
            atoms,
            view_axes=TILT,
            voltage=80e3,
            defocus=0.0,
            Cs=1200.0,
            C5=0.0,
            astigmatism=0.0,
            coma=0.0,
            focal_spread=8.0,
            angular_spread=1.2e-3,
            dose=5e4,
            rng_seed=12345,
            defocus_reference="specimen_centre",
            wave_resolution=96,
            image_size=96,
        )
    else:
        direct, meta = backend.simulate_diffraction_from_atoms(
            atoms,
            view_axes=TILT,
            voltage=80e3,
            max_angle=None,
            block_direct=True,
            log_scale=False,
            wave_resolution=96,
            image_size=96,
        )
    np.testing.assert_array_equal(result.image, direct)
    np.testing.assert_array_equal(np.array(result.metadata["ase_view_axes"]), TILT)
    np.testing.assert_array_equal(atoms.positions, before)
    assert result.metadata["boundary_kind"] == "finite"
    assert result.pixel_size[0] > 0


@pytest.mark.slow
def test_heaviest_atom_appears_where_the_viewer_shows_it():
    """Off-centre gold on an asymmetric particle: image peak vs. projected position."""
    from abtem_ase_workbench.specimen.model import View

    atoms = fit_tilt_safe_box(Atoms("AuCCC", positions=[[3, 2, 1], [-3, 1, 0], [0, -4, 2], [-1, 0, -3]]), 4)
    grid = 256
    settings = MicroscopeSettings(voltage_kv=200, defocus_angstrom=60)
    result = api.run_simulation(
        request(atoms, microscope=settings, numerics=NumericalSettings(grid), tem=TemSettings(dose_per_angstrom2=1e9))
    )
    oriented = apply_view_rotation(atoms, TILT)
    width, height = result.pixel_size
    expected = np.array([oriented.positions[0, 0] / width, grid - 1 - oriented.positions[0, 1] / height])
    contrast = np.abs(result.image - np.median(result.image))
    row, column = np.unravel_index(np.argmax(contrast), contrast.shape)
    assert np.linalg.norm([column - expected[0], row - expected[1]]) * width < 0.6
    # The viewer puts the same atom in the same direction from the centre.
    view = View()
    view.set_axes(TILT)
    view.pivot = (atoms.positions.min(axis=0) + atoms.positions.max(axis=0)) / 2
    pixel, _ = view.project(atoms.positions[:1], (0, 0))
    centre = (grid - 1) / 2
    assert np.dot(pixel[0], [column - centre, row - centre]) > 0.8 * np.linalg.norm(pixel[0]) * np.linalg.norm(
        [column - centre, row - centre]
    )


@pytest.mark.slow
def test_positive_defocus_is_underfocus():
    """Scherzer-like underfocus makes a light atom dark; overfocus makes it bright."""
    atoms = fit_tilt_safe_box(Atoms("C", positions=[[0, 0, 0]]), 6)
    images = {}
    for defocus in (300.0, -300.0):
        result = api.run_simulation(
            request(
                atoms,
                np.eye(3),
                microscope=MicroscopeSettings(200, defocus),
                numerics=NumericalSettings(128),
                tem=TemSettings(dose_per_angstrom2=1e10),
            )
        )
        images[defocus] = result.image[62:66, 62:66].mean() - np.median(result.image)
    assert images[300.0] < 0 < images[-300.0]


@pytest.mark.slow
def test_unsupported_crystal_tilt_is_explained_and_a_cut_fixes_it():
    crystal = bulk("Si", cubic=True)
    numerics = NumericalSettings(64)
    with pytest.raises(WorkbenchError) as caught:
        api.run_simulation(request(crystal, numerics=numerics))
    assert caught.value.code == "orientation_not_periodic" and "finite" in caught.value.action
    result = api.run_simulation(request(cut_finite_specimen(crystal, TILT, 12, 12, 12), numerics=numerics))
    np.testing.assert_array_equal(np.array(result.metadata["ase_view_axes"]), TILT)


@pytest.mark.slow
def test_vacuum_does_not_change_the_focus():
    """The same atom and defocus in boxes of different height give the same image.

    A real lens is needed: abTEM propagates exactly, whereas defocus is paraxial by
    definition. They differ by pi*lambda^3*k^4*dz/4, which is 0.03 rad at 2.7 1/Å
    for dz = 50 Å and only matters if coherence is switched off.
    """
    lens = replace(api.preset_settings("hr200"), defocus_angstrom=50.0)

    def image(height):
        atoms = Atoms("Au", cell=[12, 12, height])
        atoms.center()
        result = api.run_simulation(
            request(
                atoms,
                np.eye(3),
                microscope=lens,
                numerics=NumericalSettings(128),
                tem=TemSettings(dose_per_angstrom2=1e12),
            )
        )
        assert result.metadata["engine_defocus_angstrom"] == pytest.approx(50 + height / 2)
        return result.image

    reference = image(20)
    np.testing.assert_allclose(image(60), reference, atol=0.01)
    np.testing.assert_allclose(image(120), reference, atol=0.01)


@pytest.mark.slow
def test_sheet_thicker_than_its_cell_is_blocked():
    from ase.build import fcc111
    from abtem_ase_workbench import backend

    slab = fcc111("Au", (1, 1, 8), vacuum=8)
    slab.set_pbc([True, True, False])
    cell = slab.cell.array.copy()
    cell[2] = [0, 0, 8]
    thin = slab.copy()
    thin.set_cell(cell)
    assert "slab_box_too_thin" in [e.code for e in api.validate_request(request(thin, np.eye(3))).errors]
    with pytest.raises(ValueError, match="thicker than its vacuum"):
        backend.simulate_tem_from_atoms(thin, view_axes=np.eye(3), wave_resolution=32, image_size=32)
    assert api.validate_request(request(slab, np.eye(3))).ok


def test_cut_accepts_unwrapped_atoms():
    crystal = bulk("NaCl", "rocksalt", a=5.64, cubic=True)
    far = crystal.copy()
    far.positions[3] += 20 * far.cell.array[0]
    assert len(cut_finite_specimen(far, np.eye(3), 12, 12, 12)) == len(
        cut_finite_specimen(crystal, np.eye(3), 12, 12, 12)
    )
    assert far.positions[3, 0] > 100  # the caller's atoms are untouched
