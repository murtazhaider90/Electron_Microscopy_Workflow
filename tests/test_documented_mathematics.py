"""Every number and statement in the two mathematics pages, computed here.

``docs/MATHEMATICAL_FOUNDATIONS.md`` and ``docs/CRYSTALLOGRAPHY.md`` mark numbers
with an invisible comment: ``3.136<!--=si_d111-->`` must equal the quantity of that
name to the printed digits, and ``1e-11<!--<drift_plain-->`` must be an upper bound.
Matrices are compared as text. A change of code or of the page fails the test.
"""

import re
from functools import cache
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.cell import Cell
from ase.cluster import Icosahedron
from ase.utils import irotate, rotate

from abtem_ase_workbench import backend
from abtem_ase_workbench.core.specimen_tools import cut_finite_specimen, fit_tilt_safe_box, zone_axis_view
from abtem_ase_workbench.orientation import plane_normal_direction, set_view_axes, zone_axis_direction
from abtem_ase_workbench.particle import as_viewed, empty_gaps, isolated_copy
from abtem_ase_workbench.specimen.model import View, bonded_pairs

DOCS = Path(__file__).resolve().parents[1] / "docs"
PAGES = {
    name: (DOCS / f"{name}.md").read_text(encoding="utf-8") for name in ("MATHEMATICAL_FOUNDATIONS", "CRYSTALLOGRAPHY")
}
MARK = re.compile(r"([−-]?\d+(?:\.\d+)?(?:e[−-]?\d+)?)<!--([=<])(\w+)-->")

# -- shared examples ---------------------------------------------------------
MARKER = Atoms("AuCuSiC", positions=[[0, 0, 0], [2.7, 0.6, 1.1], [-1.4, 2.9, 0.4], [0.7, -2.1, 2.6]])
VIEW = rotate("31x,-17y,63z")
SILICON = bulk("Si", "diamond", 5.431, cubic=True)
TITANIUM = bulk("Ti", "hcp", a=2.951, c=4.684)
RUTILE = Atoms(
    "Ti2O4",
    cell=[4.594, 4.594, 2.959],
    pbc=True,
    scaled_positions=[
        [0, 0, 0],
        [0.5, 0.5, 0.5],
        [0.305, 0.305, 0],
        [0.695, 0.695, 0],
        [0.195, 0.805, 0.5],
        [0.805, 0.195, 0.5],
    ],
)
BODY_CENTRED = Atoms("Sn", pbc=True, cell=np.array([[-4, 4, 5], [4, -4, 5], [4, 4, -5]]) / 2)


def angle(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b)), a @ b))


def prepare(atoms, axes, grid=16):
    """The engine's atoms for this view, or None where the program refuses."""
    backend._load_abtem()
    try:
        potential, info = backend._prepare_potential(backend.apply_view_rotation(atoms, axes), grid)
    except ValueError:
        return None
    return potential.get_transformed_atoms(), info


def orthonormality(a):
    return np.abs(a.T @ a - np.eye(3)).max()


@cache
def drift():
    """100 000 small drags: plain products against the program's correction."""
    rng, view, plain, worst = np.random.default_rng(1), View(), np.eye(3), 0.0
    for step in rng.normal(0, 0.02, (100_000, 2)):
        single = View()
        single.rotate(*step)
        plain = plain @ single.axes
        view.rotate(*step)
        worst = max(worst, orthonormality(view.axes))
    return orthonormality(plain), worst, np.abs(plain - view.axes).max()


@cache
def rounding():
    """Coordinate and distance errors of positions @ A for atoms within 200 Å."""
    rng = np.random.default_rng(2)
    r = rng.uniform(-200, 200, (100_000, 3))
    turned = r @ VIEW
    exact = np.asarray(r, np.longdouble) @ np.asarray(VIEW, np.longdouble)
    before = np.linalg.norm(np.diff(r, axis=0), axis=1)
    return float(np.abs(turned - exact).max()), np.abs(np.linalg.norm(np.diff(turned, axis=0), axis=1) - before).max()


def rounded_angles():
    """Largest shift 50 Å from the centre if angles go through 0.1 degree fields."""
    rng, worst = np.random.default_rng(3), 0.0
    for _ in range(1000):
        axes = set_view_axes(rng.normal(size=3)) @ rotate(f"{rng.uniform(-180, 180)}z")
        again = rotate(",".join(f"{value:.1f}{name}" for value, name in zip(irotate(axes), "xyz")))
        worst = max(worst, 50 * np.linalg.norm(axes - again, 2))
    return worst


def disturbed():
    """A rotation with noise, and its distance to two orthonormal corrections."""
    noisy = VIEW + 1e-3 * np.random.default_rng(4).normal(size=(3, 3))
    u, _, vt = np.linalg.svd(noisy)
    q, r = np.linalg.qr(noisy)
    return np.linalg.norm(noisy - u @ vt), np.linalg.norm(noisy - q * np.sign(np.diag(r)))


def cut_example():
    gold = bulk("Au", "fcc", 4.078, cubic=True)
    axes = zone_axis_view([1, 1, 0], gold.cell.array)
    piece = cut_finite_specimen(gold, axes, 30, 30, 12)
    # Independent count: every lattice point of a much larger block.
    big = gold.repeat((24, 24, 24))
    origin = gold.positions.mean(axis=0) + 12 * gold.cell.array.sum(axis=0)
    q = (big.positions - origin) @ axes
    return (
        len(piece),
        int(np.sum(np.all(np.abs(q) <= np.array([15, 15, 6]) + 1e-9, axis=1))),
        30 * 30 * 12 * 4 / 4.078**3,
    )


def split_particle():
    grain = Atoms(Icosahedron("Au", 3, latticeconstant=4.078))
    grain.set_cell([25, 25, 25])
    grain.center()
    extent = np.ptp(grain.positions[:, 0])
    grain.positions += 12.5
    grain.pbc = True
    grain.wrap()
    return grain, extent


def c_diagonal():
    diagonal = np.array([2, -2, 2.5]) / np.linalg.norm([2, -2, 2.5])
    beam = np.array([1, 1, 0]) / np.sqrt(2)
    return np.column_stack([diagonal, np.cross(beam, diagonal), beam])


def forced_turn():
    """Turn that the engine applies to silicon tilted by 5 degrees if it may transform."""
    turned = backend.apply_view_rotation(SILICON, rotate("5y"))
    _, matrix = backend._load_abtem().orthogonalize_cell(turned.copy(), return_transform_matrix=True)
    assert np.allclose(np.linalg.svd(matrix)[1], 1)  # no strain: the tilt is simply undone
    return angle([0, 0, 1] @ np.asarray(matrix), [0, 0, 1])


QUANTITIES = {
    "bct_short_atoms": lambda: len(prepare(BODY_CENTRED, c_diagonal())[0]),
    # orientation
    "cu_right": lambda: (MARKER.positions @ VIEW)[1, 0],
    "cu_up": lambda: (MARKER.positions @ VIEW)[1, 1],
    "cu_depth": lambda: (MARKER.positions @ VIEW)[1, 2],
    "au_cu": lambda: np.linalg.norm((MARKER.positions @ VIEW)[1]),
    "cu_au_si": lambda: angle(*(MARKER.positions @ VIEW)[1:3]),
    "volume": lambda: np.linalg.det((MARKER.positions @ VIEW)[1:]),
    "order_angle": lambda: np.degrees(np.arccos((np.trace(rotate("90x,90y").T @ rotate("90y,90x")) - 1) / 2)),
    "drag_x": lambda: np.sin(0.3),
    "drag_z": lambda: np.cos(0.3),
    "round_shift": rounded_angles,
    "drift_plain": lambda: drift()[0],
    "drift_svd": lambda: drift()[1],
    "drift_apart": lambda: drift()[2],
    "error_position": lambda: rounding()[0],
    "error_distance": lambda: rounding()[1],
    "polar_distance": lambda: 1e3 * disturbed()[0],
    "schmidt_distance": lambda: 1e3 * disturbed()[1],
    # crystallography
    "si_d111": lambda: 1 / np.linalg.norm(plane_normal_direction([1, 1, 1], SILICON.cell.reciprocal())),
    "ti_volume": TITANIUM.get_volume,
    "ti_d101": lambda: 1 / np.linalg.norm(plane_normal_direction([1, 0, 1], TITANIUM.cell.reciprocal())),
    "ti_g101": lambda: np.linalg.norm(plane_normal_direction([1, 0, 1], TITANIUM.cell.reciprocal())),
    "ti_zone_normal": lambda: angle(
        zone_axis_direction([1, 0, 1], TITANIUM.cell), plane_normal_direction([1, 0, 1], TITANIUM.cell.reciprocal())
    ),
    "si112_x": lambda: prepare(SILICON, zone_axis_view([1, 1, 2], SILICON.cell))[0].cell[0, 0],
    "si112_y": lambda: prepare(SILICON, zone_axis_view([1, 1, 2], SILICON.cell))[0].cell[1, 1],
    "si112_z": lambda: prepare(SILICON, zone_axis_view([1, 1, 2], SILICON.cell))[0].cell[2, 2],
    "si112_atoms": lambda: len(prepare(SILICON, zone_axis_view([1, 1, 2], SILICON.cell))[0]),
    "ti001_y": lambda: prepare(TITANIUM, np.eye(3))[0].cell[1, 1],
    "ti001_atoms": lambda: len(prepare(TITANIUM, np.eye(3))[0]),
    "rutile_ratio": lambda: (2.959 / 4.594) ** 2,
    "bct_atoms": lambda: len(prepare(BODY_CENTRED, c_horizontal())[0]),
    "forced_turn": forced_turn,
    "marker_radius": lambda: (fit_tilt_safe_box(MARKER, 5.0).cell[0, 0] - 10) / 2,
    "marker_side": lambda: fit_tilt_safe_box(MARKER, 5.0).cell[0, 0],
    "cut_atoms": lambda: cut_example()[0],
    "cut_density": lambda: cut_example()[2],
    "split_extent": lambda: split_particle()[1],
    "split_gap": lambda: empty_gaps(split_particle()[0])[0][0],
    "split_naive": lambda: np.ptp(split_particle()[0].positions[:, 0]),
    "split_joined": lambda: np.ptp(isolated_copy(split_particle()[0]).positions[:, 0]),
}


def c_horizontal():
    beam = np.array([1, 1, 0]) / np.sqrt(2)
    right = np.array([0, 0, 1.0])
    return np.column_stack([right, np.cross(beam, right), beam])


def marks():
    return [(page, *match) for page, text in PAGES.items() for match in MARK.findall(text)]


def printed(value, like):
    """``value`` with as many digits as the number in the page."""
    if "e" in like:
        return f"{value:.{len(like.split('e')[0].partition('.')[2])}e}"
    return f"{value:.{len(like.partition('.')[2])}f}"


@pytest.mark.slow
@pytest.mark.parametrize("page,number,kind,name", marks(), ids=lambda value: str(value)[:30])
def test_number(page, number, kind, name):
    number, value = number.replace("−", "-"), float(QUANTITIES[name]())
    if kind == "<":
        assert value <= float(number)
    else:
        assert printed(value, number) == number


def test_every_quantity_is_used():
    assert {mark[3] for mark in marks()} == set(QUANTITIES)


def latex(matrix, digits=4):
    rows = (
        " & ".join(f"{v + 0.0:.{digits}f}" if digits else f"{round(v)}" for v in row) for row in np.atleast_2d(matrix)
    )
    return r"\begin{bmatrix} " + r" \\ ".join(rows) + r" \end{bmatrix}"


@pytest.mark.parametrize(
    "page,matrix,digits",
    [
        ("MATHEMATICAL_FOUNDATIONS", VIEW, 4),
        ("MATHEMATICAL_FOUNDATIONS", rotate("90x,90y"), 0),
        ("MATHEMATICAL_FOUNDATIONS", rotate("90y,90x"), 0),
        ("CRYSTALLOGRAPHY", zone_axis_view([1, 1, 2], SILICON.cell), 4),
    ],
)
def test_matrix_as_printed(page, matrix, digits):
    assert latex(matrix, digits) in PAGES[page]


# -- statements --------------------------------------------------------------
def test_ase_string_rotations_are_successive_atoms_rotations():
    turned = MARKER.copy()
    for degrees, axis in ((31, "x"), (-17, "y"), (63, "z")):
        turned.rotate(degrees, axis)
    assert np.allclose(turned.positions, MARKER.positions @ VIEW, atol=1e-13)


def test_atoms_rotate_is_rodrigues_formula():
    axis, t = np.array([0.3, -0.7, 0.4]), np.radians(37)
    n = axis / np.linalg.norm(axis)
    k = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    column = np.eye(3) + np.sin(t) * k + (1 - np.cos(t)) * k @ k
    turned = MARKER.copy()
    turned.rotate(37, axis)
    assert np.allclose(turned.positions, MARKER.positions @ column.T, atol=1e-13)


def test_drag_moves_the_near_side_with_the_pointer():
    view = View()
    view.rotate(0.3, 0)
    assert np.allclose([0, 0, 1] @ view.axes, [np.sin(0.3), 0, np.cos(0.3)], atol=1e-15)
    view = View()
    view.rotate(0, 0.3)  # pointer moves down
    assert ([0, 0, 1] @ view.axes)[1] < 0
    view = View()
    view.roll(0.3)  # clockwise: what points up turns to the right
    assert ([0, 1, 0] @ view.axes)[0] > 0
    # The rotation used by ASE's own window for a drag of (a, b) pixels, y up.
    a, b, t = 0.6, 0.8, 0.5
    c, s = np.cos(t), -np.sin(t)
    ase_drag = np.array(
        [[c * a * a + b * b, (c - 1) * a * b, s * a], [(c - 1) * a * b, c * b * b + a * a, s * b], [-s * a, -s * b, c]]
    )
    view = View()
    view.rotate(t * a, -t * b)
    assert np.allclose(view.axes, ase_drag, atol=1e-15)


def test_gimbal_lock_has_many_angle_triples_for_one_view():
    assert np.allclose(rotate("25x,90y,0z"), rotate("0x,90y,-25z"), atol=1e-15)


def test_polar_factor_is_the_nearest_rotation():
    polar, schmidt = disturbed()
    assert polar < schmidt
    noisy = VIEW + 1e-3 * np.random.default_rng(4).normal(size=(3, 3))
    rng = np.random.default_rng(5)
    for _ in range(200):
        trial = VIEW @ rotate(",".join(f"{v}{n}" for v, n in zip(rng.normal(0, 0.1, 3), "xyz")))
        assert np.linalg.norm(noisy - trial) >= polar


@pytest.mark.parametrize("change", [np.diag([1, 1, -1.0]), np.diag([1.00001, 1, 1]), np.full((3, 3), np.nan)])
def test_matrices_that_are_not_rotations_are_refused(change):
    with pytest.raises(ValueError):
        backend._validated_view_axes(change)


def test_translation_is_the_only_other_change():
    atoms = fit_tilt_safe_box(MARKER, 4.0)
    turned = backend.apply_view_rotation(atoms, VIEW)
    shift = turned.positions - atoms.positions @ VIEW
    assert np.allclose(shift, shift[0], atol=1e-13)


@pytest.mark.slow
def test_image_row_and_column_of_an_atom():
    """The worked example: x = 3.0 Å, y = 7.4 Å, box 12.8 Å, 64 points."""
    backend._load_abtem()
    atoms = Atoms("Au", positions=[[3.0, 7.4, 5.0]], cell=[12.8, 12.8, 10])
    potential, _ = backend._prepare_potential(atoms, 64)
    array = np.asarray(potential.build().compute().array).sum(axis=0)
    assert np.unravel_index(array.argmax(), array.shape) == (15, 37)
    screen = backend.abtem_array_to_ase_screen(array)
    assert np.unravel_index(screen.argmax(), screen.shape) == (26, 15)
    assert np.array_equal(screen, np.rot90(array))
    assert "(26, 15)" in PAGES["MATHEMATICAL_FOUNDATIONS"]


def test_exact_and_refused_periodic_views():
    assert prepare(SILICON, zone_axis_view([1, 2, 3], SILICON.cell)) is not None
    # The third edge of the box for [1 3 4] is [7 -5 2], beyond the engine's own search.
    assert np.dot([7, -5, 2], [1, 3, 4]) == np.dot([1, 1, -1], [1, 3, 4]) == np.dot([1, 1, -1], [7, -5, 2]) == 0
    prepared, info = prepare(SILICON, zone_axis_view([1, 3, 4], SILICON.cell))
    edges = np.sort(np.diag(info["prepared_cell_angstrom"])) / 5.431
    assert np.allclose(edges**2, [3, 26, 78])
    turned = backend.apply_view_rotation(SILICON, zone_axis_view([1, 3, 4], SILICON.cell))
    out = backend._load_abtem().orthogonalize_cell(turned.copy(), allow_transform=False)
    assert not np.allclose(out.cell.array, np.diag(np.diag(out.cell.array)), atol=1e-6)
    assert prepare(SILICON, rotate("5y")) is None
    assert prepare(RUTILE, zone_axis_view([1, 1, 0], RUTILE.cell)) is not None
    assert prepare(RUTILE, zone_axis_view([1, 0, 1], RUTILE.cell)) is None
    # Same beam, two rolls: the program picks the one with the small box.
    chosen = zone_axis_view(
        np.rint(np.array([4, 4, 0]) @ np.linalg.inv(BODY_CENTRED.cell.array)).astype(int), BODY_CENTRED.cell
    )
    assert len(prepare(BODY_CENTRED, chosen)[0]) == len(prepare(BODY_CENTRED, c_horizontal())[0]) == 4


def test_atom_count_follows_the_determinant():
    for atoms, axes in ((SILICON, zone_axis_view([1, 1, 2], SILICON.cell)), (TITANIUM, np.eye(3))):
        prepared, info = prepare(atoms, axes)
        p = np.asarray(info["prepared_cell_angstrom"]) @ np.linalg.inv(info["oriented_cell_angstrom"])
        assert np.allclose(p, np.rint(p), atol=1e-8)
        assert len(prepared) == round(abs(np.linalg.det(p))) * len(atoms)
        assert prepared.get_volume() == pytest.approx(round(abs(np.linalg.det(p))) * atoms.get_volume())


def test_engine_may_move_atoms_at_a_cell_face_by_its_tolerance():
    """abTEM 1.1.0 puts atoms within 0.01 Å of a face onto it; 1.0.10 does not."""
    engine = backend._load_abtem()
    atoms = Atoms("Ti", positions=[[0.006, 0.006, 0.006]], cell=TITANIUM.cell, pbc=True)
    out = engine.orthogonalize_cell(atoms.copy(), allow_transform=False, return_transform_matrix=True)[0]
    moved = Cell(out.cell).scaled_positions(out.positions - atoms.positions[0])
    fractions = (out.positions - atoms.positions[0]) @ np.linalg.inv(TITANIUM.cell.array)
    distance = np.linalg.norm((fractions - np.rint(fractions)) @ TITANIUM.cell.array, axis=1).max()
    assert distance <= 0.01 * np.sqrt(3) and np.isfinite(moved).all()
    recent = tuple(int(v) for v in engine.__version__.split(".")[:2]) >= (1, 1)
    assert (distance > 0.005) == recent


def test_tilt_safe_box_holds_every_view():
    box, rng = fit_tilt_safe_box(MARKER, 5.0), np.random.default_rng(6)
    for _ in range(200):
        axes = set_view_axes(rng.normal(size=3)) @ rotate(f"{rng.uniform(0, 360)}z")
        turned = backend.apply_view_rotation(box, axes).positions
        assert turned.min() > 5 - 1e-9 and turned.max() < box.cell[0, 0] - 5 + 1e-9


def test_cut_holds_every_atom_once():
    found, counted, _ = cut_example()
    assert found == counted
    gold = bulk("Au", "fcc", 4.078, cubic=True)
    piece = cut_finite_specimen(gold, zone_axis_view([1, 1, 0], gold.cell), 30, 30, 12)
    i, _, _ = bonded_pairs(piece, np.full(len(piece), 1.0))  # pairs closer than 2 Å
    assert len(i) == 0


def test_joined_particle_is_whole_and_views_do_not_depend_on_storage():
    split, extent = split_particle()
    joined = isolated_copy(split)
    assert np.ptp(joined.positions[:, 0]) == pytest.approx(extent)
    fractions = (joined.positions - split.positions) / 25
    assert np.allclose(fractions, np.rint(fractions), atol=1e-12)
    assert as_viewed(split, VIEW)[1].kind == "isolated"


def test_gap_rule_fails_as_described():
    """Two particles in one cell count as one, and so does a crystal with very distant atoms."""
    pair = Atoms("Au2", positions=[[2, 2, 2], [10, 2, 2]], cell=[20, 20, 20], pbc=True)
    assert len(isolated_copy(pair)) == 2
    sparse = Atoms("Xe", cell=[6, 6, 6], pbc=True)  # a crystal with only distant atoms
    assert isolated_copy(sparse) is not None
    assert isolated_copy(bulk("Cs", "bcc", 6.14)) is None and isolated_copy(bulk("Cs", "bcc", 6.14, cubic=True)) is None
    wire = Atoms("Au", cell=[15, 15, 2.9], pbc=True)
    assert isolated_copy(wire) is None
