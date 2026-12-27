"""Exact answers for the mathematics that decides orientation, box and defocus.

Expected values come from geometry worked out by hand or from a brute-force search,
not from the functions under test. tests/mutation_check.py measures how many small
mistakes these tests notice.
"""

from itertools import product
from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.constraints import FixAtoms
from ase.utils import rotate

from abtem_ase_workbench import backend, cells
from abtem_ase_workbench.cells import check_finite_box, check_slab, exact_supercell, rectangular_repeat
from abtem_ase_workbench.imaging import angular_spread_to_engine, focal_distribution
from abtem_ase_workbench.orientation import (
    apply_view_rotation,
    apply_xyz_rotation,
    nearest_zone_axis,
    reduced_triples,
    set_view_axes,
    validated_view_axes,
)
from abtem_ase_workbench.preparation import EngineOptions, _planes_nearest, prepare_potential, thickness_planes

TILT = rotate("17x,31y,-8z")
TRICLINIC = np.array([[4.1, 0, 0], [0.7, 5.3, 0], [-1.1, 0.9, 6.7]])


def particle(vacuum=6.0):
    """Four different atoms without any symmetry in a cubic box."""
    side = 4 + 2 * vacuum
    return Atoms("PtAuCO", np.array([[0, 0, 0], [3, 0, 0.5], [0, 2, 1], [0.7, 1, 3.5]]) + vacuum, cell=[side] * 3)


# ---------------------------------------------------------------- view matrix
def test_view_along_a_direction_keeps_y_up():
    assert np.allclose(set_view_axes([0, 0, 7]), np.eye(3), atol=1e-15)
    axes = set_view_axes([1, 2, 3])
    assert np.allclose(axes.T @ axes, np.eye(3)) and np.linalg.det(axes) > 0
    assert np.allclose(axes[:, 2], np.array([1, 2, 3]) / np.sqrt(14))
    assert axes[1, 0] == 0 and axes[1, 1] > 0  # y has no part to the side, and points up


@pytest.mark.parametrize("cosine, reference", [(0.98, 1), (0.995, 0), (1.0, 0)])
def test_view_near_the_y_axis_takes_x_as_up(cosine, reference):
    axes = set_view_axes([0.6 * np.sqrt(1 - cosine**2), cosine, 0.8 * np.sqrt(1 - cosine**2)])
    assert np.allclose(axes.T @ axes, np.eye(3))
    assert abs(axes[reference, 0]) < 1e-15 and axes[reference, 1] > 0


@pytest.mark.parametrize("limit", [1, 2, 4])
def test_reduced_triples_are_all_directions_once(limit):
    found = reduced_triples(limit)
    every = {t for t in product(range(-limit, limit + 1), repeat=3) if np.gcd.reduce(t) == 1}
    assert len(found) == len(set(found)) == len(every) / 2  # [uvw] and its opposite are one direction
    assert set(found) | {(-u, -v, -w) for u, v, w in found} == every
    assert all(next(i for i in t if i) > 0 for t in found)


def test_nearest_zone_axis_against_a_full_search():
    rng = np.random.default_rng(5)
    for beam in rng.normal(size=(12, 3)) * 7:
        best, angle = nearest_zone_axis(beam, TRICLINIC, 2)
        table = {}
        for uvw in reduced_triples(2):
            direction = np.dot(uvw, TRICLINIC)
            table[uvw] = np.degrees(np.arctan2(np.linalg.norm(np.cross(direction, beam)), abs(np.dot(direction, beam))))
        assert best == min(table, key=table.get)
        assert angle == pytest.approx(table[best], abs=1e-6)


def test_nearest_zone_axis_looks_up_to_index_four_and_measures_degrees():
    assert nearest_zone_axis([1, 0, 0.1], np.eye(3), 1) == ((1, 0, 0), pytest.approx(np.degrees(np.arctan(0.1))))
    assert nearest_zone_axis([1, 4, 0], np.eye(3)) == ((1, 4, 0), pytest.approx(0, abs=1e-5))
    assert nearest_zone_axis([1, 5, 0], np.eye(3))[0] != (1, 5, 0)
    assert nearest_zone_axis([0, 0, 0], np.eye(3)) == nearest_zone_axis([0, 0, 1], np.zeros((3, 3))) == (None, None)
    assert nearest_zone_axis([0, 0, 1e-9], np.eye(3), 1)[0] == (0, 0, 1)


def test_matrix_tolerance_is_one_in_a_million():
    assert np.array_equal(validated_view_axes(TILT * (1 + 1e-7)), TILT * (1 + 1e-7))
    for wrong in (TILT * (1 + 1.5e-6), TILT * 1.2):
        with pytest.raises(ValueError, match="not orthonormal"):
            validated_view_axes(wrong)
    with pytest.raises(ValueError, match="right-handed"):
        validated_view_axes(TILT * [1, 1, -1])


# ---------------------------------------------------------- turning the atoms
def test_a_particle_turns_in_its_box_and_is_centred_unless_told_otherwise():
    atoms = particle()
    atoms.set_constraint(FixAtoms([0, 2]))  # a constraint must not hold atoms back
    turned = apply_view_rotation(atoms, TILT)
    expected = atoms.positions @ TILT
    assert np.allclose(turned.positions - turned.positions[0], expected - expected[0])
    assert np.allclose((turned.positions.min(0) + turned.positions.max(0)) / 2, 8)
    assert np.allclose(turned.cell.array, np.eye(3) * 16)
    assert np.allclose(apply_view_rotation(atoms, TILT, recenter=False).positions, expected)


def test_a_crystal_turns_with_its_cell():
    crystal = Atoms("SiGe", [[0.1, 0.2, 0.3], [1, 2, 3]], cell=TRICLINIC, pbc=True)
    turned = apply_view_rotation(crystal, TILT, recenter=False)
    assert np.allclose(turned.cell.array, TRICLINIC @ TILT) and np.allclose(turned.positions, crystal.positions @ TILT)
    centred = apply_view_rotation(crystal, TILT)
    middle = np.linalg.solve(centred.cell.array.T, centred.positions.T).T.mean(axis=0)
    assert np.allclose(middle, 0.5)


def test_turning_the_box_of_a_particle_is_allowed_when_asked_for():
    """Only the calculation needs an upright box, and it checks that itself."""
    for turned in (
        apply_view_rotation(particle(), TILT, rotate_cell=True),
        apply_xyz_rotation(particle(), 17, 31, -8, rotate_cell=True),
    ):
        assert not np.allclose(turned.cell.array, np.diag(turned.cell.lengths()))
        with pytest.raises(ValueError, match="axis-aligned"):
            check_finite_box(turned)


def test_xyz_rotation_is_x_then_y_then_z():
    atoms = particle()
    turned = apply_xyz_rotation(atoms, 17, 31, -8)
    expected = atoms.positions @ TILT
    assert np.allclose(turned.positions - turned.positions[0], expected - expected[0])
    assert np.allclose((turned.positions.min(0) + turned.positions.max(0)) / 2, 8)
    raw = apply_xyz_rotation(atoms, 17, 31, -8, recenter=False)
    assert np.allclose(raw.positions, expected) and np.allclose(raw.cell.array, atoms.cell.array)
    with pytest.raises(ValueError, match="exceeds"):
        apply_xyz_rotation(Atoms("Pt2", [[1, 1, 1], [9, 9, 9]], cell=[10] * 3), 0, 0, 45)


# ----------------------------------------------------------------------- box
def test_atoms_may_touch_the_faces_of_the_box():
    box = Atoms("Pt2", [[0, 0, 0], [4, 5, 6]], cell=[4, 5, 6])
    check_finite_box(box)
    for atom, axis, step in ((0, 0, -1), (1, 1, 1)):
        outside = box.copy()
        outside.positions[atom, axis] += 0.5e-9 * step
        check_finite_box(outside)  # rounding
        outside.positions[atom, axis] += 2e-9 * step
        with pytest.raises(ValueError, match="exceeds"):
            check_finite_box(outside)


def test_the_box_of_a_particle_must_be_upright():
    for skew, allowed in ((0.5e-9, True), (3e-9, False)):
        box = Atoms("Pt", [[1, 1, 1]], cell=[[4, 0, 0], [skew, 5, 0], [0, 0, 6]])
        if allowed:
            check_finite_box(box)
        else:
            with pytest.raises(ValueError, match="axis-aligned"):
                check_finite_box(box)
    for cell in ([4, 5, 0], [4, -5, 6]):
        with pytest.raises(ValueError, match="axis-aligned"):
            check_finite_box(Atoms("Pt", cell=np.diag(cell)))


def sheet(thickness=3.0, c=(0, 0, 9), a=(4, 0, 0), b=(1, 5, 0), pbc=(1, 1, 0)):
    return Atoms("Pt2", [[1, 1, 1], [1, 1, 1 + thickness]], cell=[a, b, c], pbc=pbc)


def test_sheets_lie_flat_with_vacuum_along_the_beam():
    check_slab(sheet())
    check_slab(sheet(thickness=9))
    check_slab(sheet(c=(5e-9, 0, 9), b=(1, 5, 5e-9)))
    for wrong in (dict(c=(5e-8, 0, 9)), dict(b=(1, 5, 5e-8)), dict(c=(0, 0, -9)), dict(pbc=(1, 0, 1))):
        with pytest.raises(ValueError, match="slab orientation"):
            check_slab(sheet(**wrong))
    with pytest.raises(ValueError, match="thicker"):
        check_slab(sheet(thickness=9 + 5e-9))


def smallest_rectangle(cell, limit=6):
    """Shortest lattice vector along each axis, by trying every combination."""
    indices = np.array(list(product(range(-limit, limit + 1), repeat=3)))
    vectors = indices @ cell
    out = []
    for axis in range(3):
        along = (np.abs(np.delete(vectors, axis, 1)).max(axis=1) < 1e-8) & (vectors[:, axis] > 1e-6)
        out.append(indices[along][np.argmin(vectors[along][:, axis])])
    return np.array(out)


HEXAGONAL = np.array([[3.2, 0, 0], [-1.6, 1.6 * np.sqrt(3), 0], [0, 0, 5.1]])


@pytest.mark.parametrize(
    "cell",
    [HEXAGONAL, HEXAGONAL * [[-1], [1], [1]], bulk("Cu", a=3.6).cell.array, bulk("Fe", a=2.9).cell.array],
    ids=["hexagonal", "reversed-a", "fcc", "bcc"],
)
def test_supercell_is_the_smallest_rectangle(cell):
    found = cells.rectangular_supercell(cell, (True,) * 3)
    assert found.dtype.kind == "i" and np.array_equal(found, smallest_rectangle(cell))


def test_supercell_search_ends_at_index_one_hundred():
    def shifted(count):
        """b moves by 1/count of a, so ``count`` rows are needed until they line up."""
        return np.array([[4.0, 0, 0], [4.0 / count, 5, 0], [0, 0, 6]])

    assert np.array_equal(cells.rectangular_supercell(shifted(100), (True,) * 3)[1], [-1, 100, 0])
    assert cells.rectangular_supercell(shifted(101), (True,) * 3) is None
    # Along a direction without repeats, the vacuum vector stays as it is.
    assert np.array_equal(cells.rectangular_supercell(shifted(101), (True, False, True)), np.eye(3))


def test_supercell_directions_are_exact_to_a_hundred_millionth_of_an_angstrom():
    cell = np.diag([4.0, 5.0, 6.0])
    cell[1, 0] = 5e-9
    assert np.array_equal(cells.rectangular_supercell(cell, (True,) * 3), np.eye(3))
    cell[1, 0] = 5e-8
    assert cells.rectangular_supercell(cell, (True,) * 3) is None


@pytest.mark.parametrize("sign", [1, -1])
def test_exact_supercell_adds_whole_lattice_vectors_only(sign):
    """Also for a left-handed cell, and for an atom that almost lies on a face."""
    cell = HEXAGONAL * [[1], [1], [sign]]
    atoms = Atoms("MoS", [[0.004, 0.001, 0.3], [0.9, 1.7, 1.2]], cell=cell, pbc=True)
    atoms.set_constraint(FixAtoms([0]))
    matrix = cells.rectangular_supercell(cell, (True,) * 3)
    out = exact_supercell(atoms, matrix)
    assert len(out) == 4 and np.linalg.det(out.cell.array) > 0 and not out.constraints
    steps = (out.positions - np.tile(atoms.positions, (2, 1))) @ np.linalg.inv(cell)
    assert np.allclose(steps, np.rint(steps), atol=1e-9)
    # Two copies of an atom in one box are different ones.
    assert not np.allclose(np.linalg.solve(out.cell.array.T, (out.positions[0] - out.positions[2])) % 1, 0)
    assert len(atoms.constraints) == 1
    with pytest.raises(ValueError, match="right-handed"):
        exact_supercell(atoms, matrix * [[-1], [1], [1]])


def test_repeat_is_refused_above_the_atom_limit(monkeypatch):
    crystal = Atoms("MoS", [[0, 0, 0], [0.9, 1.7, 1.2]], cell=HEXAGONAL, pbc=True)
    monkeypatch.setattr(cells, "MAX_PREPARED_ATOMS", 4)
    out = rectangular_repeat(crystal)
    assert len(out) == 4 and out.pbc.all()
    assert np.array_equal(out.cell.array, np.diag(np.diag(out.cell.array)))  # zeros are exactly zero
    assert np.allclose(np.diag(out.cell.array), [3.2, 3.2 * np.sqrt(3), 5.1])
    monkeypatch.setattr(cells, "MAX_PREPARED_ATOMS", 3)
    with pytest.raises(ValueError, match="cell of 4 atoms"):
        rectangular_repeat(crystal)
    flat = Atoms("Mo", cell=HEXAGONAL, pbc=(1, 1, 0))
    assert rectangular_repeat(flat).pbc.tolist() == [True, True, False]


# ------------------------------------------------------------------- defocus
def test_focal_distribution_is_a_gaussian_of_the_given_width():
    offsets, weights = focal_distribution(30.0, 201)
    sigma = 30 / np.sqrt(2)  # 1/e half-width 30 Å
    assert offsets[0] == pytest.approx(-3 * sigma) and offsets[-1] == pytest.approx(3 * sigma)
    assert weights.sum() == pytest.approx(1) and weights @ offsets == pytest.approx(0, abs=1e-12)
    assert weights[0] / weights[100] == pytest.approx(np.exp(-4.5))
    assert np.sqrt(weights @ offsets**2) == pytest.approx(sigma, rel=0.02)
    assert np.allclose(focal_distribution(0, 3), [[0, 0, 0], [1 / 3] * 3])
    assert angular_spread_to_engine(0.0012) == pytest.approx(1.2)


def test_thickness_planes_are_the_slice_faces_nearest_to_the_steps():
    slices = SimpleNamespace(slice_thickness=(0.9,) * 10)  # faces at 0.9, 1.8, ... 9.0
    assert _planes_nearest(slices, 2.0) == (-1, 1, 3, 6, 8, 9)
    assert _planes_nearest(slices, 4.5) == (-1, 4, 9)
    assert _planes_nearest(slices, 50.0) == (-1, 9)
    exits = SimpleNamespace(exit_thicknesses=(0.0, 1.8, 3.6))
    assert thickness_planes(exits, EngineOptions(thickness_step=2.0)) == [(1, 1.8), (2, 3.6)]
    assert thickness_planes(exits, EngineOptions()) == [(None, None)]


@pytest.mark.slow
def test_defocus_is_measured_from_the_middle_of_the_atoms_passed_so_far():
    """Atoms at depth 2, 3 and 7 in a box of 10 Å, seen after 5 and after 10 Å."""
    backend._load_abtem()
    atoms = Atoms("Pt3", [[5, 5, 2], [4, 5, 3], [5, 6, 7]], cell=[10] * 3)
    settings = dict(defocus=100.0, wave_resolution=32, image_size=32, options=EngineOptions(thickness_step=5.0))
    collected = {}
    _, record = backend.simulate_tem_from_atoms(
        atoms, defocus_reference="specimen_centre", collect=collected, **settings
    )
    assert record["preparation"]["entrance_face_to_specimen_centre_angstrom"] == pytest.approx(4.5)
    assert record["preparation"]["specimen_centre_to_exit_face_angstrom"] == pytest.approx(5.5)
    assert [s["thickness_angstrom"] for s in collected["series"]] == pytest.approx([5, 10])
    assert [s["engine_defocus_angstrom"] for s in collected["series"]] == pytest.approx([102.5, 105.5])
    assert record["engine_defocus_angstrom"] == pytest.approx(105.5) and record["defocus"] == 100
    _, record = backend.simulate_tem_from_atoms(atoms, collect=collected, **settings)  # abTEM's own plane
    assert [s["engine_defocus_angstrom"] for s in collected["series"]] == [100, 100]
    one = backend.simulate_tem_from_atoms(
        atoms, defocus=100.0, wave_resolution=32, image_size=32, defocus_reference="specimen_centre"
    )[1]
    assert one["engine_defocus_angstrom"] == pytest.approx(105.5)


@pytest.mark.slow
def test_empty_first_step_of_a_thickness_series():
    potential, _ = prepare_potential(Atoms("Pt", [[5, 5, 8]], cell=[10] * 3), 32, EngineOptions(thickness_step=5.0))
    assert backend._centre_to_plane(potential, 5.0) == 0.0
    assert backend._centre_to_plane(potential, 8.0) == 0.0  # the atom lies in this plane
    assert backend._centre_to_plane(potential, 10.0) == 2.0


@pytest.mark.slow
def test_a_probe_box_holds_whole_repeats():
    silicon = bulk("Si", cubic=True, a=5.0)
    for wanted, repeats in ((None, 1), (4.0, 1), (10.0, 2), (10.1, 3)):
        _, record = prepare_potential(silicon, 32, minimum_extent=wanted)
        assert record["probe_box_repeats_xy"] == [repeats, repeats]
        assert np.allclose(np.diag(record["prepared_cell_angstrom"]), [5 * repeats, 5 * repeats, 5])
        assert record["prepared_atom_count"] == 8 * repeats**2 and record["unit_box_atom_count"] == 8
        assert record["orthogonalization_occurred"] is (repeats > 1) and record["preparation_occurred"] is True
        assert record["specimen_type"] == "3d_periodic" and record["potential_periodic"] is True
        assert record["commensurate_search_max_repetitions"] == 100
    _, record = prepare_potential(particle(), 32, minimum_extent=40.0)  # a particle is never repeated
    assert record["probe_box_repeats_xy"] == [1, 1] and record["specimen_type"] == "finite"
    assert record["preparation_occurred"] is record["orthogonalization_occurred"] is False
    assert record["commensurate_search_max_repetitions"] is None and record["potential_periodic"] is False
    _, record = prepare_potential(sheet(), 32)
    assert record["specimen_type"] == "2d_periodic" and record["prepared_cell_angstrom"][2][2] == 9


def test_a_thickness_series_takes_the_slice_ends_nearest_to_each_step():
    """Eight slices of 1.25 Å end at 1.25, 2.5 … 10 Å; every 3 Å gives 2.5, 6.25, 8.75 and the end."""
    potential = SimpleNamespace(slice_thickness=(1.25,) * 8)
    assert _planes_nearest(potential, 3.0) == (-1, 1, 4, 6, 7)
    assert _planes_nearest(potential, 5.0) == (-1, 3, 7)  # 10 Å is the end, and counted once
    assert _planes_nearest(potential, 40.0) == (-1, 7)
