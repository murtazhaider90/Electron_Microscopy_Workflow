"""Any displayed particle can be simulated at any displayed angle, unchanged."""

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, mx2
from ase.io import read, write
from ase.utils import rotate

from abtem_ase_workbench import backend
from abtem_ase_workbench.particle import as_viewed, empty_gaps, isolated_copy

VIEWS = [rotate(text) for text in ("0x,0y,0z", "90x,0y,0z", "31x,-17y,63z", "-74x,128y,11z")]


def grain():
    """Irregular two-element grain: no mirror, rotation or inversion symmetry."""
    big = bulk("NaCl", "rocksalt", a=5.64, cubic=True).repeat(5)
    centre = big.cell.array.sum(axis=0) * 0.5 + [0.5, 1.1, 1.7]
    keep = np.linalg.norm((big.positions - centre) / [1.0, 0.8, 1.25], axis=1) < 7
    return Atoms(big.numbers[keep], big.positions[keep])


def boxed(vacuum, pbc, cell=None):
    atoms = grain()
    if cell is None:
        atoms.center(vacuum=vacuum)
    else:
        atoms.set_cell(cell)
        atoms.center()
    atoms.pbc = pbc
    return atoms


def across_boundary():
    atoms = boxed(6, True)
    atoms.positions += [3.0, -atoms.cell.lengths()[1] / 2, atoms.cell.lengths()[2] / 2]
    atoms.wrap()
    return atoms


PARTICLES = {
    "no cell": grain,
    "flat cell": lambda: Atoms(grain(), cell=[20, 20, 0]),
    "tight box": lambda: boxed(0.5, False),
    "good box": lambda: boxed(6, False),
    "periodic flags": lambda: boxed(6, True),
    "skewed cell": lambda: boxed(None, True, [[34, 0, 0], [9, 33, 0], [5, 7, 35]]),
    "skewed, not periodic": lambda: boxed(None, False, [[34, 0, 0], [9, 33, 0], [5, 7, 35]]),
    "left-handed cell": lambda: boxed(None, True, np.diag([32.0, 32.0, -32.0])),
    "stored across boundary": across_boundary,
}


def shape(atoms):
    """Sorted element-labelled distances: identical only for the same rigid object."""
    distances = np.linalg.norm(atoms.positions[:, None] - atoms.positions[None], axis=2)
    return np.sort(distances[np.ix_(atoms.numbers == 11, atoms.numbers == 17)].ravel())


@pytest.mark.parametrize("axes", VIEWS)
@pytest.mark.parametrize("name", PARTICLES)
def test_every_way_to_store_a_particle_works_at_every_angle(name, axes):
    source = PARTICLES[name]()
    before = source.copy()
    ready, treatment = as_viewed(source, axes)
    oriented = backend.apply_view_rotation(ready, axes)  # raises if it does not fit
    assert treatment.kind == "isolated" and not ready.pbc.any()
    np.testing.assert_array_equal(ready.numbers, source.numbers)
    np.testing.assert_allclose(shape(oriented), shape(grain()), atol=1e-6)
    # Rigid rotation of the original grain, calculated without the package.
    expected = grain().positions @ axes
    moved = oriented.positions - oriented.positions.mean(axis=0)
    np.testing.assert_allclose(moved, expected - expected.mean(axis=0), atol=1e-6)
    assert source == before


@pytest.mark.parametrize("suffix", ["xyz", "extxyz", "cif", "vasp", "pdb", "traj"])
def test_particle_survives_common_file_formats(tmp_path, suffix):
    path = tmp_path / f"grain.{suffix}"
    write(path, grain() if suffix == "xyz" else boxed(6, True))
    loaded = read(path)
    ready, treatment = as_viewed(loaded, VIEWS[2])
    assert treatment.kind == "isolated"
    np.testing.assert_allclose(shape(ready), shape(grain()), atol=5e-3)  # PDB keeps 3 decimals
    backend.apply_view_rotation(ready, VIEWS[2])


def test_crystals_and_layers_are_not_mistaken_for_particles():
    graphite = Atoms(
        "C4",
        scaled_positions=[(0, 0, 0.25), (0, 0, 0.75), (1 / 3, 2 / 3, 0.25), (2 / 3, 1 / 3, 0.75)],
        cell=[2.46, 2.46, 6.71, 90, 90, 120],
        pbc=True,
    )
    sheet = mx2("MoS2", size=(3, 3, 1), vacuum=8)
    sheet.pbc = True
    for atoms in (bulk("Si", cubic=True), bulk("Ti"), graphite, graphite.repeat((2, 2, 3)), sheet):
        assert isolated_copy(atoms) is None
    gaps, _ = empty_gaps(graphite)
    assert gaps[2] == pytest.approx(6.71 / 2)


@pytest.mark.slow
def test_crystal_repeats_where_exact_and_is_shown_as_is_elsewhere():
    crystal = bulk("Si", cubic=True).repeat(2)
    ready, treatment = as_viewed(crystal, np.eye(3))
    assert treatment.kind == "periodic" and ready == crystal
    ready, treatment = as_viewed(crystal, VIEWS[2])
    assert treatment.kind == "isolated" and "exactly the atoms shown" in treatment.note
    assert len(ready) == len(crystal) and not ready.pbc.any()
    same, treatment = as_viewed(crystal, VIEWS[2], treat="periodic")
    assert same == crystal
    with pytest.raises(ValueError, match="not exactly representable"):
        backend.simulate_tem_from_atoms(same, view_axes=VIEWS[2], wave_resolution=32, image_size=32)


@pytest.mark.slow
@pytest.mark.parametrize("axes", VIEWS[1:])
def test_storage_does_not_change_the_image(axes):
    """The same particle from six kinds of file gives the same micrograph."""
    images = []
    for name in ("no cell", "tight box", "periodic flags", "skewed cell", "stored across boundary"):
        ready, _ = as_viewed(PARTICLES[name](), axes)
        ready.set_cell(np.eye(3) * 32.0)  # equal pixel size, so images can be compared
        image, meta = backend.simulate_tem_from_atoms(
            ready,
            view_axes=axes,
            voltage=200e3,
            defocus=50,
            defocus_reference="specimen_centre",
            astigmatism=0,
            coma=0,
            dose=1e12,
            wave_resolution=160,
            image_size=160,
        )
        assert meta["preparation"]["specimen_type"] == "finite"
        images.append(image)
    for image in images[1:]:
        np.testing.assert_allclose(image, images[0], atol=0.02)


@pytest.mark.parametrize(
    "change", [lambda a: a.positions.__setitem__((0, 0), np.nan), lambda a: a.__delitem__(slice(None))]
)
def test_impossible_input_is_explained(change):
    atoms = grain()
    change(atoms)
    with pytest.raises(ValueError, match=r"atoms|positions"):
        as_viewed(atoms, np.eye(3))


@pytest.mark.parametrize(
    "turn", [lambda a: backend.apply_view_rotation(a, VIEWS[2]), lambda a: backend.apply_xyz_rotation(a, 31, -17, 63)]
)
def test_fixed_atoms_turn_with_the_rest(turn):
    """Relaxed structures often carry FixAtoms; it used to hold atoms in place."""
    from ase.constraints import FixAtoms

    free = boxed(10, False)
    fixed = free.copy()
    fixed.set_constraint(FixAtoms(indices=range(len(free) // 2)))
    np.testing.assert_allclose(turn(fixed).positions, turn(free).positions, atol=1e-10)
    assert len(fixed.constraints) == 1
