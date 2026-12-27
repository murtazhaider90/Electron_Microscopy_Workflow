"""Audit of the specimen layer against ASE itself. See docs/audit/ASE_LAYER_AUDIT.md.

Every expected value comes from an ASE call or from plain arithmetic written out
here, never from the code under test. Specimens have several elements, no
symmetry and, where a cell matters, a triclinic one.
"""

from itertools import product
from math import remainder, tau

import ase.build
import ase.io
import numpy as np
import pytest
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.cluster import Decahedron, Icosahedron, Octahedron
from ase.constraints import FixAtoms, FixBondLength
from ase.data import atomic_masses, atomic_numbers
from ase.utils import irotate, rotate
from scipy.spatial import cKDTree

from abtem_ase_workbench.application.project_store import ProjectState, load_project, save_project
from abtem_ase_workbench.backend import apply_view_rotation
from abtem_ase_workbench.core import SimulationRequest, SpecimenSnapshot
from abtem_ase_workbench.core import specimen_tools as tools
from abtem_ase_workbench.core.errors import WorkbenchError
from abtem_ase_workbench.particle import as_viewed, isolated_copy
from abtem_ase_workbench.specimen import model as recipes
from abtem_ase_workbench.specimen.model import Specimen, View, measure

TILT = rotate("31x,-17y,63z")
CELL = np.array([[7.0, 0.0, 0.0], [1.1, 8.0, 0.0], [0.4, 0.9, 9.0]])


def specimen(constraint=True):
    """Five different elements, triclinic, with every kind of per-atom data."""
    atoms = Atoms(
        "AuCuSiCO",
        positions=[[0.3, 0.2, 0.1], [2.7, 0.6, 1.1], [1.4, 2.9, 0.4], [0.7, 5.1, 2.6], [1, 1, 3]],
        cell=CELL,
        pbc=True,
        celldisp=[0.1, 0.2, 0.3],
    )
    atoms.set_tags([1, 2, 3, 4, 5])
    atoms.set_initial_magnetic_moments([0.1, 0.2, 0.3, 0.4, 0.5])
    atoms.set_initial_charges([1, -1, 0, 0.5, -0.5])
    atoms.set_masses([200, 60, 28, 12, 18])
    atoms.set_momenta(np.arange(15).reshape(5, 3) / 7)
    atoms.set_array("site_b", np.arange(5) * 0.1)
    atoms.info["name"] = "probe"
    if constraint:
        atoms.set_constraint(FixAtoms([0, 3]))
    return atoms


def with_results(atoms):
    atoms.calc = SinglePointCalculator(atoms, energy=-3.25, forces=np.arange(3.0 * len(atoms)).reshape(-1, 3))
    return atoms


def fixed(atoms):
    return np.flatnonzero(tools.fixed_mask(atoms)).tolist()


def assert_same(a, b, tolerance=1e-12):
    assert np.array_equal(a.numbers, b.numbers) and np.array_equal(a.pbc, b.pbc)
    np.testing.assert_allclose(a.positions, b.positions, atol=tolerance)
    np.testing.assert_allclose(a.cell.array, b.cell.array, atol=tolerance)
    assert a.arrays.keys() == b.arrays.keys()
    for name in set(a.arrays) - {"positions"}:
        if a.arrays[name].dtype.kind in "fiu":
            np.testing.assert_allclose(a.arrays[name], b.arrays[name], atol=tolerance)
        else:
            assert np.array_equal(a.arrays[name], b.arrays[name])


# -- orientation ---------------------------------------------------------------
def ase_gui_drag(axes, right, up):
    """The rotation in ``ase.gui.view.View.move``, copied as arithmetic."""
    t = np.hypot(right, up)
    a, b = right / t, up / t
    c, s = np.cos(0.01 * t), -np.sin(0.01 * t)
    return axes @ np.array(
        [[c * a * a + b * b, (c - 1) * b * a, s * a], [(c - 1) * a * b, c * b * b + a * a, s * b], [-s * a, -s * b, c]]
    )


def test_drag_is_the_rotation_of_ase_gui():
    rng, view = np.random.default_rng(1), View()
    view.set_axes(TILT)
    for _ in range(500):
        right, up = rng.uniform(-300, 300, 2)
        expected = ase_gui_drag(view.axes, right, up)
        view.rotate(0.01 * right, -0.01 * up)
        np.testing.assert_allclose(view.axes, expected, atol=1e-13)


def test_view_matrix_is_ase_rotation_and_turns_atoms_like_atoms_rotate():
    rng, atoms = np.random.default_rng(2), specimen()
    for angles in rng.uniform(-180, 180, (50, 3)):
        axes = rotate("{:.17g}x,{:.17g}y,{:.17g}z".format(*angles))
        turned = specimen(constraint=False)
        for angle, axis in zip(angles, "xyz"):
            turned.rotate(angle, axis, rotate_cell=True)
        ours = apply_view_rotation(atoms, axes, recenter=False)  # fixed atoms turn as well
        np.testing.assert_allclose(ours.positions, turned.positions, atol=1e-12)
        np.testing.assert_allclose(ours.cell.array, turned.cell.array, atol=1e-12)
        np.testing.assert_allclose(rotate("{:.17g}x,{:.17g}y,{:.17g}z".format(*irotate(axes))), axes, atol=1e-7)


def test_many_small_turns_do_not_drift():
    """20 000 increments equal one turn by the sum, and stay orthonormal."""
    view, once = View(), View()
    for view_ in (view, once):
        view_.set_axes(TILT)
    for _ in range(20_000):
        view.rotate(0.013, -0.007)
    angle = remainder(20_000 * np.hypot(0.013, 0.007), tau)
    once.rotate(*(np.array([0.013, -0.007]) / np.hypot(0.013, 0.007) * angle))
    np.testing.assert_allclose(view.axes, once.axes, atol=1e-11)
    np.testing.assert_allclose(view.axes.T @ view.axes, np.eye(3), atol=1e-14)
    assert np.linalg.det(view.axes) == pytest.approx(1, abs=1e-14)


def test_drift_correction_returns_the_nearest_rotation():
    """SVD correction moves a slightly wrong matrix less than its own error."""
    rng = np.random.default_rng(3)
    for _ in range(50):
        noise = rng.normal(scale=1e-6, size=(3, 3))
        view = View()
        view._axes = TILT + noise
        view._turn(np.eye(3))
        assert np.linalg.norm(view.axes - (TILT + noise)) <= np.linalg.norm(noise) + 1e-15


def test_projection_matches_ase_gui_without_mirroring():
    """``ase.gui`` draws at ``positions @ (scale * axes * (1, -1, 1))``."""
    atoms, view = specimen(), View()
    view.set_axes(TILT)
    xy, depth = view.project(atoms.positions, (400, 300))
    ase_xyz = atoms.positions @ (view.scale * TILT * (1, -1, 1))
    np.testing.assert_allclose(xy - xy[0], ase_xyz[:, :2] - ase_xyz[0, :2], atol=1e-10)
    np.testing.assert_allclose(view.scale * (depth - depth[0]), ase_xyz[:, 2] - ase_xyz[0, 2], atol=1e-10)
    # Handedness: the signed volume of four atoms survives projection and turning.
    p, q = atoms.positions, np.column_stack([xy * [1, -1], depth * view.scale]) / view.scale
    assert np.linalg.det(q[1:4] - q[0]) == pytest.approx(np.linalg.det(p[1:4] - p[0]), rel=1e-10)
    # Without perspective, moving everything towards the observer changes nothing.
    np.testing.assert_allclose(view.project(p + 50 * TILT[:, 2], (400, 300))[0], xy, atol=1e-9)


def test_picking_takes_the_atom_ase_draws_in_front():
    view = View()
    view.set_axes(TILT)
    positions = np.array([[0, 0, 0], 3 * TILT[:, 2], -3 * TILT[:, 2], 5 * TILT[:, 0]])
    pixel = view.project(positions, (400, 300))[0][0]
    drawn_last = max(range(3), key=lambda i: (positions @ TILT)[i, 2])  # ase.gui draws in order of z
    assert view.pick(positions, (400, 300), pixel) == drawn_last == 1


def test_orientation_is_applied_exactly_once(tmp_path):
    from abtem_ase_workbench.application.export import save_oriented_specimen

    model = Specimen(specimen())
    model.orient(TILT)
    assert np.array_equal(model.backend_inputs()["atoms"].positions, specimen().positions)
    request = SimulationRequest(SpecimenSnapshot.from_atoms(model.atoms), model.view.axes)
    assert np.array_equal(request.specimen.to_atoms().positions, specimen().positions)
    expected = (specimen().positions - specimen().positions[0]) @ TILT
    once = apply_view_rotation(request.specimen.to_atoms(), request.view_axes)
    np.testing.assert_allclose(once.positions - once.positions[0], expected, atol=1e-12)
    saved = ase.io.read(save_oriented_specimen(request, tmp_path / "o.extxyz"))
    np.testing.assert_allclose(saved.positions - saved.positions[0], expected, atol=1e-7)


# -- structure edits against the ASE call ----------------------------------------
P = np.array([[1, 1, 0], [-1, 2, 0], [0, 1, 1]])
OPERATIONS = {
    "delete": (lambda s: (s.select([1, 2]), s.delete()), lambda a: a.__delitem__([1, 2])),
    "move": (
        lambda s: (s.select([0, 1]), s.move([0.1, 0.2, 0.3])),
        lambda a: a.positions.__setitem__([0, 1], a.positions[[0, 1]] + [0.1, 0.2, 0.3]),
    ),
    "set_cell": (lambda s: s.set_cell(CELL * 1.1), lambda a: a.set_cell(CELL * 1.1)),
    "scale_cell": (lambda s: s.set_cell(CELL * 1.1, True), lambda a: a.set_cell(CELL * 1.1, scale_atoms=True)),
    "pbc": (lambda s: s.set_pbc([1, 0, 1]), lambda a: a.set_pbc([1, 0, 1])),
    "repeat": (lambda s: s.repeat([2, 1, 3]), lambda a: a.repeat((2, 1, 3))),
    "supercell": (lambda s: s.supercell(P), lambda a: ase.build.make_supercell(a, P)),
    "wrap": (
        lambda s: (s.select([4]), s.move([20, -30, 11]), s.wrap()),
        lambda a: (a.positions.__setitem__(4, a.positions[4] + [20, -30, 11]), a.wrap()),
    ),
    "centre": (lambda s: s.center(3.0), lambda a: a.center(vacuum=3.0)),
    "add": (lambda s: s.add("Ne", [4, 4, 4]), lambda a: a.append("Ne") or a.positions.__setitem__(-1, [4, 4, 4])),
}


@pytest.mark.parametrize("name", OPERATIONS)
def test_edit_equals_native_ase(name):
    ours, native = OPERATIONS[name]
    model, expected = Specimen(specimen()), specimen()
    ours(model)
    expected = native(expected) if isinstance(native(specimen()), Atoms) else (native(expected), expected)[1]
    assert_same(model.atoms, expected)
    assert model.undo() if name != "wrap" else (model.undo(), model.undo())
    assert_same(model.atoms, specimen())
    assert fixed(model.atoms) == [0, 3] and model.atoms.info == {"name": "probe"}


def test_fixed_atoms_follow_the_atoms():
    model = Specimen(specimen())
    model.supercell(P)
    n = round(abs(np.linalg.det(P)))
    assert len(model) == 5 * n and set(model.atoms.numbers[fixed(model.atoms)]) == {79, 6}
    assert len(fixed(model.atoms)) == 2 * n
    assert not ase.build.make_supercell(specimen(), P).constraints  # what ASE alone does
    model = Specimen(specimen())
    model.select([1])
    model.delete()
    assert fixed(model.atoms) == [0, 2]


def test_fixed_atoms_can_be_moved_by_hand_as_in_ase_gui():
    """``ase.gui`` adds to ``positions`` directly; only optimisers respect FixAtoms."""
    model = Specimen(specimen())
    model.select([0])
    model.move([1, 0, 0])
    assert model.atoms.positions[0, 0] == pytest.approx(1.3)


def test_edits_that_ase_calls_equal_are_still_edits():
    """``Atoms.__eq__`` ignores constraints, tags and info."""
    model = Specimen(specimen())
    assert model.edit("Tags", lambda a: a.set_tags([9, 9, 9, 9, 9])) and set(model.atoms.get_tags()) == {9}
    assert model.edit("Release", lambda a: a.set_constraint()) and not model.atoms.constraints
    assert model.edit("Info", lambda a: a.info.update(name="other"))
    assert not model.edit("Nothing", lambda a: None)
    model.undo(), model.undo()
    assert fixed(model.atoms) == [0, 3]


def test_fix_and_release_selected():
    model = Specimen(specimen())
    model._atoms.set_constraint([FixAtoms([0, 3]), FixBondLength(1, 2)])
    model.select([1, 3])
    model.set_fixed(True)
    assert fixed(model.atoms) == [0, 1, 3]
    model.set_fixed(False)
    assert fixed(model.atoms) == [0]
    assert tools.other_constraints(model.atoms) == [type(FixBondLength(1, 2)).__name__]
    model.undo()
    assert fixed(model.atoms) == [0, 1, 3]


def test_new_element_gets_its_own_mass():
    model = Specimen(specimen())
    model.select([1, 4])
    model.change("O")
    masses = model.atoms.get_masses()
    assert masses[1] == pytest.approx(atomic_masses[8]) and masses[4] == 18  # an oxygen isotope stays
    assert np.array_equal(masses[[0, 2, 3]], [200, 28, 12])


def test_rotating_part_of_a_specimen_uses_ase_rotation():
    model = Specimen(specimen())
    model.select([1, 2, 4])
    model.rotate_selected(37.0, [1, 2, -1])
    part = specimen(constraint=False)[[1, 2, 4]]
    part.rotate(37.0, [1, 2, -1], center=part.positions.mean(axis=0))
    np.testing.assert_allclose(model.atoms.positions[[1, 2, 4]], part.positions, atol=1e-12)
    assert np.array_equal(model.atoms.positions[[0, 3]], specimen().positions[[0, 3]])
    with pytest.raises(WorkbenchError):
        model.rotate_selected(10, [0, 0, 0])


def test_measurements_are_ase_values():
    atoms = specimen()
    atoms.positions[3] += CELL[0]
    text = measure(atoms, [1, 3])
    assert f"{atoms.get_distance(1, 3):.3f} Å" in text and f"copies {atoms.get_distance(1, 3, mic=True):.3f}" in text
    text = measure(atoms, [0, 1, 2])
    for a, b, c in ((1, 0, 2), (0, 1, 2), (0, 2, 1)):
        assert f"{atoms.get_angle(a, b, c):.1f}°" in text
    model = Specimen(atoms)
    for chosen in ([2], [2, 0], [2, 0, 4], [2, 0, 4, 1]):  # clicked one after another
        model.select(chosen)
    assert model.selection_order == [2, 0, 4, 1]
    dihedral = measure(atoms, model.selection_order)
    assert f"{atoms.get_dihedral(2, 0, 4, 1):.1f}°" in dihedral and "Si3–Au1–O5–Cu2" in dihedral
    assert "fixed" in measure(atoms, [0]) and "tag 1" in measure(atoms, [0])
    line = Atoms("H3", positions=[[0, 0, 0], [0, 0, 0], [1, 0, 0]])
    assert "no angle" in measure(line, [0, 1, 2])


# -- nothing disappears without a word ---------------------------------------------
def test_snapshot_and_project_keep_everything(tmp_path):
    atoms = with_results(specimen())
    atoms.set_constraint([FixAtoms([0, 3]), FixBondLength(1, 2)])
    snapshot = SpecimenSnapshot.from_atoms(atoms)
    path = save_project(ProjectState(SimulationRequest(snapshot, TILT)), tmp_path / "a.emw")
    for back in (snapshot.to_atoms(), load_project(path).setup.specimen.to_atoms()):
        assert_same(back, atoms, 0)
        assert [c.todict() for c in back.constraints] == [c.todict() for c in atoms.constraints]
        np.testing.assert_allclose(back.get_celldisp().ravel(), [0.1, 0.2, 0.3])
        assert back.get_potential_energy() == -3.25
        np.testing.assert_array_equal(back.get_forces(apply_constraint=False), atoms.get_forces(apply_constraint=False))


def test_extra_data_does_not_change_the_geometry_checksum():
    bare = Atoms(specimen().numbers, specimen().positions, cell=CELL, pbc=True)
    full = SpecimenSnapshot.from_atoms(with_results(specimen()))
    assert SpecimenSnapshot.from_atoms(bare).checksum == full.checksum
    # Written by version 2.0; a stored project must keep matching.
    assert full.checksum == "1173ad54fd8cc5506dd83eab875c7a1846c45661fedd4e230aa4b3c96aecd2db"
    assert SpecimenSnapshot.from_atoms(bare).content_key != full.content_key


def test_project_keeps_specimens_that_differ_in_tags_only(tmp_path):
    from abtem_ase_workbench.core import SimulationResult

    one, two = specimen(), specimen()
    two.set_tags([7] * 5)
    requests = [SimulationRequest(SpecimenSnapshot.from_atoms(a), np.eye(3)) for a in (one, two)]
    path = save_project(ProjectState(requests[0], [SimulationResult(requests[1], np.eye(4), {})]), tmp_path / "a.emw")
    state = load_project(path)
    assert set(state.results[0].request.specimen.to_atoms().get_tags()) == {7}
    assert state.setup.specimen.to_atoms().get_tags().tolist() == [1, 2, 3, 4, 5]


def test_damaged_constraints_are_reported_when_opening(tmp_path):
    import json
    import zipfile

    path = save_project(
        ProjectState(SimulationRequest(SpecimenSnapshot.from_atoms(specimen()), np.eye(3))), tmp_path / "a.emw"
    )
    for bad in ({"name": "FixAtoms", "kwargs": {"indices": [99]}}, {"name": "os.system", "kwargs": {}}):
        broken = tmp_path / "b.emw"
        with zipfile.ZipFile(path) as source, zipfile.ZipFile(broken, "w") as target:
            for member in source.namelist():
                data = source.read(member)
                if member.endswith("specimen.json"):
                    header = json.loads(data)
                    header["extras"]["constraints"] = [bad]
                    data = json.dumps(header)
                target.writestr(member, data)
        with pytest.raises(WorkbenchError, match="could not be opened"):
            load_project(broken)


def test_stored_energy_is_dropped_when_it_no_longer_applies(tmp_path):
    """ASE's extended XYZ writer saves old results unchanged, or fails if an atom is gone."""
    model = Specimen(with_results(specimen()))
    model.edit("Tags", lambda a: a.set_tags([0] * 5))
    assert model.atoms.get_potential_energy() == -3.25  # geometry unchanged
    model.select([1])
    model.move([0.5, 0, 0])
    assert model.atoms.calc is None
    model.save(tmp_path / "moved.extxyz")
    assert ase.io.read(tmp_path / "moved.extxyz").calc is None
    model.undo()
    assert model.atoms.get_potential_energy() == -3.25
    model.delete()
    model.save(tmp_path / "deleted.extxyz")
    assert len(ase.io.read(tmp_path / "deleted.extxyz")) == 4


def test_cut_keeps_atom_data():
    piece = recipes.cut_piece(specimen(), TILT, 22, 18, 15, 4, "block", CELL)
    kinds = {n: i for i, n in enumerate(specimen().numbers)}
    source = np.array([kinds[n] for n in piece.numbers])
    for name in ("tags", "initial_magmoms", "masses", "momenta", "site_b"):
        assert np.array_equal(piece.arrays[name], specimen().arrays[name][source]), name
    assert set(piece.numbers[fixed(piece)]) == {79, 6} and len(fixed(piece)) == np.isin(source, [0, 3]).sum()
    assert piece.info["name"] == "probe" and not piece.pbc.any() and not piece.get_celldisp().any()


def test_particle_treatment_keeps_atom_data():
    atoms = specimen()
    atoms.set_cell(CELL * 3)
    for treat in ("auto", "isolated"):
        work, treatment = as_viewed(atoms, TILT, treat)
        assert treatment.kind == "isolated"
        for name in set(atoms.arrays) - {"positions"}:
            assert np.array_equal(work.arrays[name], atoms.arrays[name])


# -- partly occupied sites -----------------------------------------------------------
PARTIAL = """data_x
_cell_length_a 4.0
_cell_length_b 5.0
_cell_length_c 6.0
_cell_angle_alpha 90
_cell_angle_beta 100
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
"""


@pytest.mark.parametrize(
    "rows, words",
    [
        ("Fe1 Fe 0 0 0 0.6\nCo1 Co 0 0 0 0.4\nO1 O 0.5 0.5 0.5 1.0\n", ["Co/Fe"]),
        ("Fe1 Fe 0 0 0 1.0\nO1 O 0.5 0.5 0.5 0.8\n", ["not always filled"]),
        ("Fe1 Fe 0 0 0 1.0\nO1 O 0.5 0.5 0.5 1.0\n", None),
    ],
)
def test_partial_occupancy_is_explained(tmp_path, rows, words):
    path = tmp_path / "x.cif"
    path.write_text(PARTIAL + rows)
    atoms = ase.io.read(path)
    snapshot = SpecimenSnapshot.from_atoms(atoms)
    model = Specimen(atoms)
    model.supercell([[1, 1, 0], [-1, 1, 0], [0, 0, 1]])
    piece = tools.cut_finite_specimen(atoms, np.eye(3), 12, 12, 12)
    for item in (atoms, atoms.info, snapshot, snapshot.to_atoms(), atoms.repeat(2), model.atoms, piece):
        text = tools.occupancy_problem(item)
        assert text is None if words is None else all(w in text for w in words)


def test_pdb_occupancy_and_other_inputs():
    atoms = specimen()
    assert tools.occupancy_problem(atoms) is None and tools.occupancy_problem({}) is None
    atoms.set_array("occupancy", np.array([1, 1, 0.5, 1, 1.0]))
    assert "not always filled" in tools.occupancy_problem(atoms)
    assert tools.occupancy_problem({"occupancy": "nonsense"}) is None


# -- builders ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "shape, native, sizes",
    [
        ("icosahedron", Icosahedron, [(1,), (2,), (4,)]),
        ("octahedron", Octahedron, [(4, 0), (5, 1), (7, 3)]),
        ("decahedron", Decahedron, [(3, 2, 0), (4, 3, 1), (3, 1, 2)]),
    ],
)
def test_particles_are_ase_clusters(shape, native, sizes):
    for size in sizes:
        expected = native("Au", *size, latticeconstant=4.08)
        ours = recipes.make_particle(shape, "Au", 4.08, size, 5.0)
        assert len(ours) == len(expected) == recipes.particle_count(shape, *size)
        np.testing.assert_allclose(
            ours.positions - ours.positions[0], expected.positions - expected.positions[0], atol=1e-10
        )


def test_crystals_slabs_sheets_and_tubes_are_ase_builds():
    zincblende = recipes.crystal_unit("GaAs", "zincblende", 5.653)
    assert_same(zincblende, ase.build.bulk("GaAs", "zincblende", a=5.653, cubic=True))
    slab = recipes.make_surface(zincblende, (2, 1, 1), 3, (2, 1), 6.0)
    expected = ase.build.surface(ase.build.bulk("GaAs", "zincblende", a=5.653, cubic=True), (2, 1, 1), 3, vacuum=6.0)
    expected = expected.repeat((2, 1, 1))
    np.testing.assert_allclose(slab.positions, expected.positions, atol=1e-10)
    assert slab.pbc.tolist() == [True, True, False]
    sheet = recipes.make_sheet("MoS2", 3.16, 3.17, (2, 3), 7.0)
    expected = ase.build.mx2("MoS2", "2H", 3.16, 3.17, (2, 3, 1), 7.0)
    np.testing.assert_allclose(sheet.positions, expected.positions, atol=1e-10)
    for n, m in ((6, 0), (5, 5), (4, 2)):
        tube = recipes.make_nanotube(n, m, 2, 1.42, 4.0)
        expected = ase.build.nanotube(n, m, length=2, bond=1.42)
        assert len(tube) == len(expected) == recipes.nanotube_count(n, m, 2)
        np.testing.assert_allclose(
            np.sort(tube.get_all_distances().ravel()), np.sort(expected.get_all_distances().ravel()), atol=1e-9
        )


def test_perovskite_is_a_real_perovskite():
    """The one builder that is not an ASE call: compare with ASE's space group builder."""
    from ase.spacegroup import crystal

    expected = crystal(
        ["Sr", "Ti", "O"], [(0, 0, 0), (0.5, 0.5, 0.5), (0.5, 0.5, 0)], spacegroup=221, cellpar=[3.905] * 3 + [90] * 3
    )
    ours = recipes.crystal_unit("SrTiO3", "perovskite", 3.905)
    order, theirs = (np.lexsort((*a.positions.round(6).T, a.numbers)) for a in (ours, expected))
    assert np.array_equal(ours.numbers[order], expected.numbers[theirs])
    np.testing.assert_allclose(ours.positions[order], expected.positions[theirs], atol=1e-9)


# -- cutting, boxes and joining ------------------------------------------------------------
def crystals():
    return {
        "cubic, atoms on faces": ase.build.bulk("NaCl", "rocksalt", 5.64, cubic=True),
        "triclinic": specimen(),
        "hexagonal": ase.build.bulk("ZnO", "wurtzite", 3.25, 5.2),
        "sheet": recipes.make_sheet("MoS2", 3.16, 3.17, (1, 1), 6.0),
    }


@pytest.mark.parametrize("name", list(crystals()))
@pytest.mark.parametrize("shape", ["block", "disc", "sphere"])
def test_cut_contains_every_atom_exactly_once(name, shape):
    """Oracle: every lattice translation in a far larger range, tested one by one."""
    atoms, size = crystals()[name], np.array([17.3, 14.1, 11.9])
    if shape == "sphere":
        size[:] = size[0]
    moved = atoms.copy()  # stored many cells away, as in an unwrapped trajectory
    moved.positions += np.random.default_rng(5).integers(-9, 9, (len(atoms), 3)) * atoms.pbc @ atoms.cell.array
    wrapped = moved.copy()
    wrapped.wrap()
    centre, expected = wrapped.positions.mean(axis=0), []
    reach = [range(-14, 15) if p else (0,) for p in atoms.pbc]
    for shift in product(*reach):
        q = (wrapped.positions + np.array(shift) @ atoms.cell.array - centre) @ TILT
        a = np.abs(q) / (size / 2)
        inside = {
            "block": (a <= 1).all(1),
            "sphere": (a**2).sum(1) <= 1,
            "disc": ((a[:, :2] ** 2).sum(1) <= 1) & (a[:, 2] <= 1),
        }[shape]
        expected += [(wrapped.numbers[i], *q[i]) for i in np.flatnonzero(inside)]
    expected = np.array(expected)
    cut = tools.cut_finite_specimen(moved, TILT, *size, shape=shape)
    ours = cut.positions @ TILT
    assert len(cut) == len(expected)
    ours += expected[:, 1:].mean(axis=0) - ours.mean(axis=0)
    distance, partner = cKDTree(expected[:, 1:]).query(ours)
    assert distance.max() < 1e-8 and len(set(partner)) == len(cut)
    assert np.array_equal(expected[partner, 0].astype(int), cut.numbers)


def test_box_holds_the_specimen_at_every_angle():
    piece = tools.cut_finite_specimen(specimen(), np.eye(3), 25, 8, 5, vacuum=4.0)
    rng = np.random.default_rng(6)
    for _ in range(200):
        axes, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        axes[:, 2] *= np.sign(np.linalg.det(axes))
        turned = apply_view_rotation(piece, axes)
        assert turned.positions.min() >= 4.0 - 1e-9
        assert (turned.cell.lengths() - turned.positions.max(axis=0)).min() >= 4.0 - 1e-9


def test_particle_is_joined_across_a_triclinic_boundary():
    whole = Atoms(Icosahedron("Au", 3).numbers, Icosahedron("Au", 3).positions)
    whole.numbers[:7] = 47
    distances = whole.get_all_distances()
    for shift in np.random.default_rng(7).uniform(0, 1, (20, 3)):
        stored = whole.copy()
        stored.set_cell(CELL * 3.2)
        stored.pbc = True
        stored.positions += shift @ stored.cell.array
        stored.wrap()
        joined = isolated_copy(stored)
        np.testing.assert_allclose(joined.get_all_distances(), distances, atol=1e-9)
        assert np.linalg.det(joined.positions[1:4] - joined.positions[0]) == pytest.approx(
            np.linalg.det(whole.positions[1:4] - whole.positions[0]), abs=1e-8
        )


def test_supercell_atom_count_is_the_determinant():
    rng = np.random.default_rng(8)
    for _ in range(25):
        matrix = rng.integers(-3, 4, (3, 3))
        volume = round(abs(np.linalg.det(matrix)))
        if volume:
            out = tools.make_supercell(specimen(), matrix)
            assert len(out) == 5 * volume
            assert out.get_all_distances(mic=True)[np.triu_indices(len(out), 1)].min() > 0.5  # no duplicates


# -- file formats ----------------------------------------------------------------------------
@pytest.mark.parametrize(
    "suffix, tolerance",
    [
        ("cif", 1e-6),
        ("extxyz", 1e-9),
        ("vasp", 1e-9),
        ("traj", 0),
        ("pdb", 1e-3),
        ("xsf", 1e-9),
        ("json", 1e-9),
        ("db", 1e-9),
        ("cube", 1e-4),
        ("gen", 1e-6),
    ],
)
def test_formats_return_the_same_structure(tmp_path, suffix, tolerance):
    """Distances, elements and handedness after ASE writes and reads each format."""
    atoms, path = specimen(), tmp_path / f"a.{suffix}"
    ase.io.write(path, atoms)
    back = ase.io.read(path)
    assert sorted(back.numbers) == sorted(atoms.numbers)
    order = [int(np.flatnonzero(back.numbers == n)[0]) for n in atoms.numbers]
    np.testing.assert_allclose(
        back.get_all_distances(mic=True)[np.ix_(order, order)],
        atoms.get_all_distances(mic=True),
        atol=max(3 * tolerance, 1e-12),
    )
    assert np.sign(np.linalg.det(back.cell.array)) == 1
    model = Specimen()
    model.open(path)
    assert_same(model.atoms, back)


def test_all_elements_keep_their_symbol():
    for symbol in ("H", "Og", "Au"):
        assert recipes.element_number(symbol) == atomic_numbers[symbol]


def test_cell_is_drawn_where_ase_puts_it():
    atoms = specimen()
    atoms.set_celldisp([0, 0, 0])
    plain = Specimen(atoms).geometry(bonds=False, cell=True)[1]
    atoms.set_celldisp([1.0, -2.0, 0.5])
    shifted = Specimen(atoms).geometry(bonds=False, cell=True)[1]
    np.testing.assert_allclose(shifted - plain, np.tile([1.0, -2.0, 0.5], (24, 1)), atol=1e-12)
