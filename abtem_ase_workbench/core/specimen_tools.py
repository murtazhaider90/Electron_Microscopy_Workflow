"""Deliberate specimen preparation: boxes, finite cuts and aligned orientations.

Each function returns new objects. Nothing here runs implicitly before a
simulation; frontends call these only when the user asks for them.
"""

from itertools import product

import numpy as np
from ase.constraints import FixAtoms

from ..backend import rectangular_supercell
from ..orientation import set_view_axes, zone_axis_direction
from .errors import WorkbenchError

MAX_CUT_ATOMS = 400_000
CELL_INFO = ("spacegroup", "unit_cell")  # true of the original cell only


def fixed_mask(atoms):
    """True for every atom held by a ``FixAtoms`` constraint."""
    mask = np.zeros(len(atoms), bool)
    for constraint in atoms.constraints:
        if isinstance(constraint, FixAtoms):
            mask[constraint.index] = True
    return mask


def other_constraints(atoms):
    """Names of the constraints that are not ``FixAtoms``."""
    return sorted({type(c).__name__ for c in atoms.constraints if not isinstance(c, FixAtoms)})


def with_fixed(atoms, mask):
    """Replace the constraints of ``atoms`` by ``FixAtoms`` on ``mask``. In place."""
    atoms.set_constraint(FixAtoms(mask=np.asarray(mask, bool)) if np.any(mask) else None)
    return atoms


def make_supercell(atoms, matrix):
    """``ase.build.make_supercell`` that keeps what ASE drops: fixed atoms and info.

    Atom positions, order and per-atom arrays are ASE's own. Constraints other
    than ``FixAtoms`` cannot be carried over; see :func:`other_constraints`.
    """
    from ase.build import make_supercell as ase_supercell

    work = atoms.copy()
    work.set_constraint()
    work.set_array("_fixed", fixed_mask(atoms))
    out = ase_supercell(work, matrix)
    mask = out.arrays.pop("_fixed")
    out.info.update({k: v for k, v in work.info.items() if k not in CELL_INFO})
    return with_fixed(out, mask)


def occupancy_problem(atoms_or_info):
    """Explain partly occupied sites, or return ``None`` if there are none.

    ASE loads each such site as one full atom of its main element and only
    records the occupancy. Accepts ``Atoms``, a snapshot, or an ``info`` dict.
    """
    info = getattr(atoms_or_info, "info", atoms_or_info) or {}
    arrays = getattr(atoms_or_info, "arrays", {})
    sites = info.get("occupancy")
    mixed, vacant = set(), 0
    if isinstance(sites, dict):
        kinds = arrays.get("spacegroup_kinds")
        present = None if kinds is None else {str(k) for k in np.unique(kinds)}
        for kind, site in sites.items():
            if not isinstance(site, dict) or (present is not None and str(kind) not in present):
                continue
            values = [float(v) for v in site.values() if v is not None]
            if len(values) > 1:
                mixed.add("/".join(sorted(map(str, site))))
            elif values and values[0] < 1 - 1e-3:
                vacant += 1
    column = arrays.get("occupancy")  # PDB
    if column is not None and np.asarray(column).dtype.kind == "f":
        vacant += int(np.sum(np.asarray(column) < 1 - 1e-3))
    if not mixed and not vacant:
        return None
    what = []
    if mixed:
        what.append(f"sites shared by {', '.join(sorted(mixed))}")
    if vacant:
        what.append("sites that are not always filled")
    return (
        f"This structure has {' and '.join(what)}. Each was loaded as a full atom of its main element, so "
        "the simulated contrast is not that of the real mixture."
    )


def fit_tilt_safe_box(atoms, vacuum=5.0):
    """Centre a finite specimen in a cube that contains it at every orientation.

    The side is the specimen's largest diameter about its bounding-box centre
    plus ``vacuum`` on both sides, so tilting can never push atoms outside.
    """
    if len(atoms) == 0:
        raise WorkbenchError("no_specimen", "There are no atoms to place in a box.")
    if not np.isfinite(vacuum) or vacuum < 0:
        raise WorkbenchError("bad_vacuum", "Vacuum must be zero or more, in Å.")
    if np.any(atoms.pbc):
        raise WorkbenchError(
            "periodic_specimen",
            "This specimen repeats, so its cell cannot be replaced by a box.",
            "Cut a finite specimen first.",
        )
    out = atoms.copy()
    centre = (out.positions.min(axis=0) + out.positions.max(axis=0)) / 2
    # At any orientation the bounding box is at most 2*radius wide, and the
    # backend recentres that box, so this side always contains every atom.
    radius = float(np.linalg.norm(out.positions - centre, axis=1).max())
    side = max(2 * radius + 2 * vacuum, 1.0)
    out.positions += side / 2 - centre
    out.set_cell(np.eye(3) * side, scale_atoms=False)
    out.set_celldisp(np.zeros(3))
    return out


def cut_finite_specimen(atoms, view_axes, width, height, thickness, vacuum=5.0, shape="block"):
    """Carve a finite piece of a periodic crystal in the current orientation.

    ``width`` and ``height`` are measured on screen and ``thickness`` along the
    beam, in Å. ``shape`` is ``"block"``, ``"disc"`` (round on screen) or
    ``"sphere"`` (diameter = ``width``). Positions stay in the crystal frame, so
    the same view matrix still applies, and the box allows any later tilt.
    Per-atom data, fixed atoms and ``info`` are kept; other constraints are not.
    """
    size = np.array([width, height, thickness], float)
    if not np.all(np.isfinite(size)) or np.any(size <= 0):
        raise WorkbenchError("bad_size", "Width, height and thickness must be greater than zero.")
    if shape not in ("block", "disc", "sphere"):
        raise ValueError("Unknown shape.")
    if shape == "sphere":
        size[:] = width
    axes, cell = np.asarray(view_axes, float), np.array(atoms.cell)
    pbc = np.asarray(atoms.pbc, bool)
    if abs(np.linalg.det(cell)) < 1e-9:
        raise WorkbenchError("no_cell", "A crystal cell is needed to cut a finite specimen.")
    mask = fixed_mask(atoms)
    atoms = atoms.copy()
    atoms.set_constraint()
    if np.any(pbc):  # unwrapped trajectories can hold atoms many cells away
        atoms.wrap()
    reach = float(np.linalg.norm(size) / 2) + float(np.linalg.norm(cell, axis=1).sum())
    spacing = 1 / np.linalg.norm(np.linalg.inv(cell), axis=0)  # distance between lattice planes
    counts = np.where(pbc, np.ceil(reach / spacing).astype(int), 0)
    density = len(atoms) / abs(np.linalg.det(cell))
    if np.prod(size) * density > MAX_CUT_ATOMS:
        raise WorkbenchError(
            "cut_too_large",
            f"This cut would contain more than {MAX_CUT_ATOMS:,} atoms.",
            "Choose a smaller width, height or thickness.",
        )
    shifts = np.array(list(product(*(range(-n, n + 1) for n in counts)))) @ cell
    # Discard whole cells that cannot reach the cut before expanding to atoms.
    origin = atoms.positions.mean(axis=0)
    cell_radius = float(np.linalg.norm(atoms.positions - origin, axis=1).max())
    shifts = shifts[np.all(np.abs(shifts @ axes) <= size / 2 + cell_radius + 1e-9, axis=1)]
    positions = (atoms.positions[None] + shifts[:, None]).reshape(-1, 3)
    owners = np.tile(np.arange(len(atoms)), len(shifts))
    q = (positions - origin) @ axes
    if shape == "sphere":
        keep = np.linalg.norm(q, axis=1) <= width / 2 + 1e-9
    elif shape == "disc":
        keep = ((q[:, 0] / size[0]) ** 2 + (q[:, 1] / size[1]) ** 2 <= 0.25 + 1e-9) & (
            np.abs(q[:, 2]) <= size[2] / 2 + 1e-9
        )
    else:
        keep = np.all(np.abs(q) <= size / 2 + 1e-9, axis=1)
    if not np.any(keep):
        raise WorkbenchError("empty_cut", "No atoms fall inside this cut.", "Choose a larger size.")
    out = atoms[owners[keep]]
    out.positions, out.pbc = positions[keep], False
    for key in CELL_INFO:
        out.info.pop(key, None)
    return fit_tilt_safe_box(with_fixed(out, mask[owners[keep]]), vacuum)


def zone_axis_view(uvw, cell, max_index=4):
    """View matrix along [u v w] with a lattice direction along screen-right.

    The beam direction is identical to ``orientation.set_view_axes``; only the
    in-plane roll is chosen so that a short lattice vector perpendicular to the
    beam is horizontal: the one for which the crystal repeats in the smallest exact
    rectangular box, and the shortest among equals. If none of the short vectors
    gives such a box, the shortest vector is used, and if there is none
    perpendicular to the beam, the standard roll.
    """
    cell = np.asarray(cell, float)
    beam = zone_axis_direction(uvw, cell)
    length = float(np.linalg.norm(beam))
    if length < 1e-9:
        raise WorkbenchError("bad_direction", "A zone axis needs at least one non-zero index.")
    beam = beam / length
    indices = np.array([t for t in product(range(-max_index, max_index + 1), repeat=3) if any(t)])
    vectors = indices @ cell
    norms = np.linalg.norm(vectors, axis=1)
    norms[norms < 1e-9] = np.inf
    candidates = vectors[np.abs(vectors @ beam) / norms < 1e-7]
    if not len(candidates):
        return set_view_axes(beam)
    lengths = np.round(np.linalg.norm(candidates, axis=1), 6)
    views = []
    for length in np.unique(lengths)[:12]:
        # Deterministic choice among equally short vectors: the most positive one.
        right = max(candidates[lengths == length], key=lambda v: tuple(np.round(v, 6)))
        right = right / np.linalg.norm(right)
        up = np.cross(beam, right)
        views.append(np.column_stack([right, up / np.linalg.norm(up), beam]))
    boxes = [rectangular_supercell(cell @ view, (True, True, True)) for view in views]
    sizes = [np.inf if box is None else round(abs(np.linalg.det(box))) for box in boxes]
    return views[int(np.argmin(sizes))]
