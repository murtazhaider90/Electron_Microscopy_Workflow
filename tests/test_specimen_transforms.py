"""Constraints, elements and identities of atoms when a specimen is turned, saved or relabelled.

Constraints are compared by what they do: the same pull on every atom must give the same
restricted motion and the same energy before and after turning. Nothing is compared by repr.
"""

import io
import warnings

import ase.io
import numpy as np
import pytest
from ase import Atoms
from ase import constraints as c
from ase.calculators.lj import LennardJones
from hypothesis import given, settings
from hypothesis import strategies as st

from abtem_ase_workbench import backend
from abtem_ase_workbench.application.export import save_oriented_specimen
from abtem_ase_workbench.core import SimulationRequest, SpecimenSnapshot, WorkbenchError
from abtem_ase_workbench.core import specimen_tools as tools
from abtem_ase_workbench.specimen.model import Specimen

unit = st.floats(-1, 1, allow_nan=False)


@st.composite
def rotations(draw):
    """Any proper rotation, from a quaternion."""
    q = np.array(draw(st.tuples(unit, unit, unit, unit).filter(lambda v: np.linalg.norm(v) > 0.1)))
    w, x, y, z = q / np.linalg.norm(q)
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    )


POSITIONS = np.array([[5.0, 5.2, 4.9], [7.4, 5.9, 5.3], [4.1, 7.6, 6.2], [6.3, 4.4, 8.1], [8.0, 8.2, 7.0]])


def cluster(constraints, cell=(14, 14, 14)):
    atoms = Atoms("AuCuSiCO", POSITIONS, cell=cell)
    atoms.set_constraint(constraints)
    return atoms


MODE = np.arange(15.0).reshape(5, 3) - 6
TURNABLE = {
    "plane": lambda: c.FixedPlane([0, 2], [1, 2, -1]),
    "line": lambda: c.FixedLine([1, 3], [0.3, -1, 2]),
    "cartesian, one": lambda: c.FixCartesian([0, 4], [True, False, False]),
    "cartesian, two": lambda: c.FixCartesian([0, 4], [True, False, True]),
    "cartesian, all": lambda: c.FixCartesian([1], [True, True, True]),
    "scaled": lambda: c.FixScaled([2], [False, True, False]),
    "mode": lambda: c.FixedMode(MODE),
    "atoms": lambda: c.FixAtoms([1, 4]),
    "bond": lambda: c.FixBondLength(0, 1),
    "centre of mass": lambda: c.FixCom(),
    "spring between atoms": lambda: c.Hookean(0, 1, k=3.0, rt=1.0),
    "spring to a point": lambda: c.Hookean(2, [1.0, 9.0, 3.0], k=2.0, rt=0.5),
    "spring to a plane": lambda: c.Hookean(3, (1.0, 2.0, 0.5, -9.0), k=2.0),
    "external force": lambda: c.ExternalForce(0, 3, 1.5),
}


def restricted(atoms, forces, step):
    """What the constraints leave of ``forces``, of a small ``step``, and the energy they add."""
    kept = forces.copy()
    for constraint in atoms.constraints:
        constraint.adjust_forces(atoms, kept)
    moved = atoms.positions + step
    for constraint in atoms.constraints:
        constraint.adjust_positions(atoms, moved)
    energy = sum(
        constraint.adjust_potential_energy(atoms)
        for constraint in atoms.constraints
        if hasattr(constraint, "adjust_potential_energy")
    )
    return kept, moved - atoms.positions, energy


@pytest.mark.parametrize("name", TURNABLE)
@settings(deadline=None, max_examples=40)
@given(rotation=rotations())
def test_turned_constraints_restrict_the_same_motion(name, rotation):
    before = cluster([TURNABLE[name]()])
    after = before.copy()
    after.set_constraint()
    after.positions = before.positions @ rotation + [0.3, -1.1, 2.0]  # the box stays, as for a particle
    tools.carry_constraints(before, after, rotation)
    assert "constraints_not_turned" not in after.info and len(after.constraints) == 1
    rng = np.random.default_rng(5)
    forces, step = rng.normal(size=(5, 3)), 1e-3 * rng.normal(size=(5, 3))
    f0, s0, e0 = restricted(before, forces, step)
    f1, s1, e1 = restricted(after, forces @ rotation, step @ rotation)
    # 64-bit arithmetic on numbers of order 10; the bond length constraint iterates to 1e-13.
    assert np.allclose(f1, f0 @ rotation, atol=1e-9) and np.allclose(s1, s0 @ rotation, atol=1e-9)
    assert e1 == pytest.approx(e0, abs=1e-8)


def test_leaving_constraints_unturned_would_be_noticed():
    """The comparison above can fail: with the old axes the allowed motion is another one."""
    before = cluster([TURNABLE["plane"]()])
    rotation = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1.0]])
    after = before.copy()
    forces = np.ones((5, 3))
    f0 = restricted(before, forces, forces * 0)[0]
    f1 = restricted(after, forces @ rotation, forces * 0)[0]
    assert not np.allclose(f1, f0 @ rotation, atol=0.1)


def test_crystal_constraints_in_cell_coordinates_follow_the_cell():
    cell = np.array([[6, 0, 0], [-2, 7, 0], [1, 1, 8.0]])
    rotation = tools.zone_axis_view([1, 1, 2], cell)
    before = cluster([c.FixScaled([0, 3], [True, False, False])], cell)
    before.pbc = True
    after = backend.apply_view_rotation(before, rotation)
    tools.carry_constraints(before, after, rotation)
    assert type(after.constraints[0]) is c.FixScaled
    step = np.random.default_rng(2).normal(size=(5, 3))
    s0, s1 = (restricted(a, s * 0, s)[1] for a, s in ((before, step), (after, step @ rotation)))
    assert np.allclose(s1, s0 @ rotation, atol=1e-9)
    # On a rectangular cell a plane does the same, for forces too. ASE's own rule for the forces
    # of FixScaled fails there, which is why the constraint is replaced.
    before = cluster([c.FixScaled([0, 3], [True, False, False])], [9, 10, 11])
    before.pbc = True
    after = backend.apply_view_rotation(before, rotation)
    unchanged = after.copy()
    unchanged.set_constraint(before.constraints)
    tools.carry_constraints(before, after, rotation)
    f0, f1, f2 = (
        restricted(a, f, f * 0)[0] for a, f in ((before, step), (after, step @ rotation), (unchanged, step @ rotation))
    )
    assert np.allclose(f1, f0 @ rotation, atol=1e-9)
    assert not np.allclose(f2, f0 @ rotation, atol=0.01)


def test_right_angles_keep_the_kind_of_constraint():
    rotation = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0.0]])  # x -> z, y -> x, z -> y
    kept, lost = tools.turn_constraints([c.FixCartesian([1], [True, False, False])], rotation)
    assert type(kept[0]) is c.FixCartesian and kept[0].mask.tolist() == [False, False, True] and not lost


class Homemade:
    """A constraint class that ASE does not know."""

    index = [0]  # noqa: RUF012

    def adjust_positions(self, atoms, new): ...

    def adjust_forces(self, atoms, forces): ...


def test_what_cannot_be_turned_is_left_out_and_named():
    oblique = cluster(
        [c.FixScaled([0], [True, False, False]), Homemade(), c.FixAtoms([2])], [[14, 0, 0], [3, 14, 0], [0, 0, 14]]
    )
    after = oblique.copy()
    after.positions = oblique.positions @ np.eye(3)[[1, 2, 0]]
    with pytest.warns(UserWarning, match="FixScaled, Homemade"):
        tools.carry_constraints(oblique, after, np.eye(3)[[1, 2, 0]])
    assert after.info["constraints_not_turned"] == ["FixScaled", "Homemade"]
    assert [type(k) for k in after.constraints] == [c.FixAtoms]  # the rest is kept
    with pytest.raises(ValueError, match="not related"):
        tools.carry_constraints(oblique, oblique.copy(), np.eye(3)[[1, 2, 0]])


def test_exported_oriented_specimen_relaxes_to_the_turned_result(tmp_path):
    """End to end: relax with a plane and a tether before turning, and after export and reading back."""
    from ase.optimize import BFGS

    axes = np.linalg.qr(np.array([[1.0, 0.2, 0.1], [-0.3, 1.0, 0.4], [0.2, -0.1, 1.0]]))[0]
    axes[:, 2] *= np.sign(np.linalg.det(axes))
    atoms = cluster([c.FixedPlane([0], [1, 2, -1]), c.FixCartesian([1], [True, True, False]), c.FixAtoms([4])])
    atoms.set_tags([3, 1, 4, 1, 5])
    atoms.set_array("identity", np.array([11, 22, 33, 44, 55]))
    request = SimulationRequest(SpecimenSnapshot.from_atoms(atoms), axes)
    saved = ase.io.read(save_oriented_specimen(request, tmp_path / "o.traj"))
    assert saved.get_tags().tolist() == [3, 1, 4, 1, 5]
    finished = []
    for structure in (atoms.copy(), saved):
        structure.calc = LennardJones(sigma=2.2, epsilon=0.1, rc=20.0)
        BFGS(structure, logfile=None).run(steps=15)
        finished.append(structure.positions)
    expected = finished[0] @ axes
    shift = (finished[1] - expected)[4]  # the fixed atom
    # Fifteen steps amplify rounding of the turned coordinates; it stays far below 1e-6 Å.
    assert np.allclose(finished[1], expected + shift, atol=1e-6)
    assert np.abs(finished[0] - atoms.positions).max() > 0.05  # something did move


# -- constraints on the paths that do not export -------------------------------
def test_turning_a_selection_keeps_directions_as_ase_does():
    """Part of a specimen moves against the rest: its plane belongs to the laboratory, as in ``Atoms.rotate``."""
    model = Specimen(cluster([c.FixedPlane([0], [0, 0, 1])]))
    model.selection = {0, 1}
    model.rotate_selected(40, [1, 0, 0])
    assert np.allclose(model.atoms.constraints[0].dir, [0, 0, 1])


def test_turning_every_atom_turns_the_constraints():
    model = Specimen(cluster([c.FixedPlane([0], [0, 0, 1])]))
    model.selection = set(range(5))
    model.rotate_selected(40, [1, 0, 0])
    reference = Atoms("H", [[0, 0, 1.0]])
    reference.rotate(40, "x")
    assert np.allclose(model.atoms.constraints[0].dir, reference.positions[0])


# -- LAMMPS types --------------------------------------------------------------
LAMMPS = """made for this test

4 atoms
3 atom types

0 10 xlo xhi
0 10 ylo yhi
0 10 zlo zhi
{masses}
Atoms # atomic

1 3 1 1 1
2 1 3 3 3
3 2 5 5 5
4 2 7 7 7
"""


def lammps(masses=""):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ase.io.read(io.StringIO(LAMMPS.format(masses=masses)), format="lammps-data", units="metal")


def test_types_without_masses_get_the_elements_given():
    atoms = lammps()
    assert tools.types_name_no_elements(atoms) and tools.lammps_types(atoms) == [1, 2, 3]
    named = tools.assign_elements_by_type(atoms, {1: "Si", 2: "O", 3: "Au"})
    assert named.get_chemical_symbols() == ["Au", "Si", "O", "O"]
    assert not tools.types_name_no_elements(named)
    assert np.array_equal(named.positions, atoms.positions) and np.array_equal(named.arrays["id"], atoms.arrays["id"])
    assert atoms.numbers.tolist() == [3, 1, 2, 2]  # the original is untouched
    assert named.get_masses() == pytest.approx([196.967, 28.085, 15.999, 15.999], abs=0.001)


def test_types_with_masses_are_already_known_and_can_be_corrected():
    masses = "\nMasses\n\n1 28.0855\n2 18.0\n3 196.96657\n"
    atoms = lammps(masses)
    assert not tools.types_name_no_elements(atoms)
    assert atoms.get_chemical_symbols()[1] == "Si"
    named = tools.assign_elements_by_type(atoms, {"1": "Si", "2": "O", "3": "Pt"})
    # An oxygen-18 mass is no oxygen of the table within 0.5 u, so the standard mass is used; gold becomes platinum.
    assert named.get_masses() == pytest.approx([195.084, 28.0855, 15.999, 15.999], abs=0.001)


def test_wrong_assignments_are_explained():
    atoms = lammps()
    for table, code in (({1: "Si", 2: "O"}, "missing_element"), ({1: "Si", 2: "O", 3: "Qq"}, "bad_element")):
        with pytest.raises(WorkbenchError) as caught:
            tools.assign_elements_by_type(atoms, table)
        assert caught.value.code == code
    with pytest.raises(WorkbenchError) as caught:
        tools.assign_elements_by_type(Atoms("H"), {1: "Si"})
    assert caught.value.code == "no_types"
