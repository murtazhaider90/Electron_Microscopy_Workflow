"""Zone axes, exact boxes and accumulated turns for lattices without right angles.

Expected values come from the metric tensor, from lattices built backwards from a known
rectangular one, and from 80-bit arithmetic; never from the functions under test.
"""

import numpy as np
import pytest
from ase import Atoms
from ase.geometry import cellpar_to_cell
from hypothesis import assume, given, settings
from hypothesis import strategies as st

from abtem_ase_workbench import backend
from abtem_ase_workbench.backend import rectangular_supercell
from abtem_ase_workbench.core import WorkbenchError
from abtem_ase_workbench.core.specimen_tools import zone_axis_view
from abtem_ase_workbench.orientation import plane_normal_direction
from abtem_ase_workbench.specimen.model import View, plane_normal_view

length = st.floats(2.5, 9)
index = st.integers(-4, 4)
triple = st.tuples(index, index, index).filter(any)


@st.composite
def cells(draw):
    """Hexagonal, monoclinic, triclinic, and any of them turned in space."""
    kind = draw(st.sampled_from(["hexagonal", "rhombohedral", "monoclinic", "triclinic"]))
    a, b, c = draw(length), draw(length), draw(length)
    if kind == "hexagonal":
        parameters = [a, a, c, 90, 90, 120]
    elif kind == "rhombohedral":
        parameters = [a, a, a] + [draw(st.floats(50, 110))] * 3
    elif kind == "monoclinic":
        parameters = [a, b, c, 90, draw(st.floats(65, 125)), 90]
    else:
        parameters = [a, b, c] + [draw(st.floats(65, 115)) for _ in range(3)]
        assume(abs(np.linalg.det(cellpar_to_cell(parameters))) > 0.3 * a * b * c)
    turn, _ = np.linalg.qr(np.random.default_rng(draw(st.integers(0, 999))).normal(size=(3, 3)))
    return parameters, cellpar_to_cell(parameters) @ (turn * np.sign(np.linalg.det(turn)))


def metric(parameters):
    a, b, c = parameters[:3]
    alpha, beta, gamma = np.cos(np.radians(parameters[3:]))
    return np.array(
        [
            [a * a, a * b * gamma, a * c * beta],
            [a * b * gamma, b * b, b * c * alpha],
            [a * c * beta, b * c * alpha, c * c],
        ]
    )


@settings(deadline=None)
@given(cells(), triple)
def test_beam_is_the_zone_axis_and_the_picture_is_not_mirrored(cell, uvw):
    parameters, vectors = cell
    axes = zone_axis_view(uvw, vectors)
    assert np.allclose(axes.T @ axes, np.eye(3), atol=1e-10) and np.linalg.det(axes) == pytest.approx(1)
    seen = np.asarray(uvw) @ vectors @ axes
    # Length from the lattice parameters alone; the whole of it must lie along the beam.
    size = np.sqrt(np.asarray(uvw) @ metric(parameters) @ np.asarray(uvw))
    assert np.allclose(seen, [0, 0, size], atol=1e-8 * size)


@settings(deadline=None)
@given(cells(), triple, triple)
def test_plane_normals_follow_the_zone_law(cell, hkl, uvw):
    """(hkl) contains [uvw] exactly when hu + kv + lw = 0, in any lattice; spacing from the metric."""
    parameters, vectors = cell
    normal = plane_normal_view(hkl, vectors)[:, 2]
    along = np.asarray(uvw) @ vectors @ normal
    spacing = 1 / np.sqrt(np.asarray(hkl) @ np.linalg.inv(metric(parameters)) @ np.asarray(hkl))
    assert along == pytest.approx(np.dot(hkl, uvw) * spacing, abs=1e-8 * np.linalg.norm(vectors))


def test_a_normal_and_a_direction_with_equal_indices_differ_without_right_angles():
    cell = cellpar_to_cell([3, 3, 5, 90, 90, 120])
    normal = plane_normal_direction([1, 0, 0], np.linalg.inv(cell).T)
    cosine = normal @ cell[0] / np.linalg.norm(normal) / 3
    assert np.degrees(np.arccos(cosine)) == pytest.approx(30)  # hexagonal (100) and [100]


@st.composite
def disguised_boxes(draw):
    """A rectangular lattice described by an oblique cell, and the integers that did it."""
    sides = np.array(draw(st.tuples(length, length, length)))
    numbers = draw(st.lists(st.integers(-2, 2), min_size=6, max_size=6))
    lower, upper = np.eye(3, dtype=int), np.eye(3, dtype=int)
    lower[[1, 2, 2], [0, 0, 1]], upper[[0, 0, 1], [1, 2, 2]] = numbers[:3], numbers[3:]
    return sides, lower @ upper


@settings(deadline=None)
@given(disguised_boxes())
def test_a_disguised_rectangular_lattice_is_found_again(box):
    sides, mixing = box
    assume(np.abs(np.linalg.inv(mixing)).max() < 90)
    found = rectangular_supercell(mixing @ np.diag(sides), (True, True, True))
    assert found is not None
    cell = found @ mixing @ np.diag(sides)
    assert np.allclose(cell, np.diag(sides), atol=1e-8)  # the smallest box, with no extra repeats


@settings(deadline=None, max_examples=60)
@given(cells(), triple)
def test_a_box_is_exact_or_there_is_none(cell, uvw):
    _, vectors = cell
    turned = vectors @ zone_axis_view(uvw, vectors)
    found = rectangular_supercell(turned, (True, True, True))
    if found is None:
        return
    box = found @ turned
    assert np.allclose(box, np.diag(np.diag(box)), atol=2e-8) and np.all(np.diag(box) > 0)
    assert abs(np.linalg.det(found)) >= 1 - 1e-9


@settings(deadline=None, max_examples=25)
@given(st.floats(2.5, 5), st.floats(3, 9), st.sampled_from([(0, 0, 1), (1, 0, 0), (1, 1, 0), (2, 1, 0), (1, 2, 0)]))
def test_hexagonal_main_axes_always_have_an_exact_box(a, c, uvw):
    """These need no special ratio c/a. Density and nearest distances are kept."""
    cell = cellpar_to_cell([a, a, c, 90, 90, 120])
    atoms = Atoms("AuCSi", scaled_positions=[[0.1, 0.2, 0.3], [0.45, 0.8, 0.6], [0.7, 0.35, 0.9]], cell=cell, pbc=True)
    turned = backend.apply_view_rotation(atoms, zone_axis_view(uvw, cell))
    matrix = rectangular_supercell(turned.cell.array, (True, True, True))
    assert matrix is not None
    box = backend._exact_supercell(turned, matrix)
    assert len(box) / box.get_volume() == pytest.approx(3 / atoms.get_volume(), rel=1e-9)
    small, large = (x.get_all_distances(mic=True) for x in (atoms.repeat(3), box.repeat(3)))
    assert np.sort(large[large > 1e-6])[0] == pytest.approx(np.sort(small[small > 1e-6])[0], abs=1e-7)


def test_a_general_direction_of_a_triclinic_crystal_is_refused_not_strained():
    cell = cellpar_to_cell([4.1, 5.3, 6.7, 81, 97, 104])
    atoms = Atoms("Au", cell=cell, pbc=True)
    with pytest.raises((ValueError, WorkbenchError), match="not exactly representable"):
        backend._prepare_potential(backend.apply_view_rotation(atoms, zone_axis_view([1, 2, 3], cell)), 16)


def test_ten_thousand_mixed_turns_lose_nothing():
    """A drag is many small turns about changing axes. Reference: the same product in 80-bit numbers."""
    rng = np.random.default_rng(12)
    steps = rng.normal(scale=0.01, size=(10_000, 3))
    view, exact = View(), np.eye(3, dtype=np.longdouble)
    for right, down, turn in steps:
        view.rotate(right, down)
        view.roll(turn)
        # The near side moves right and down: axis (down, right, 0) seen from the front, left-handed here.
        for vector in (np.array([-down, -right, 0]), np.array([0, 0, turn])):
            vector = vector.astype(np.longdouble)
            angle = np.sqrt((vector**2).sum())
            x, y, z = vector / angle
            k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]], dtype=np.longdouble)
            exact = exact @ (np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * (k @ k))
    axes = view.axes
    # One turn (sines, a 3 x 3 product and an SVD) is rounded by about 1e-15 in all. Over 20 000 turns
    # that grows to 1.4e-13 if the signs are random and to 2e-11 if they all agree.
    assert np.abs(axes - exact.astype(float)).max() < 1e-12
    assert np.abs(axes.T @ axes - np.eye(3)).max() < 1e-15 * 4 and np.linalg.det(axes) == pytest.approx(1, abs=1e-14)
    # On a specimen of 1000 Å that is far below a picometre.
    assert 1000 * np.abs(axes - exact.astype(float)).max() < 1e-9
