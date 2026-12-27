"""Deliberate specimen preparation: boxes, finite cuts and aligned orientations.

Each function returns new objects. Nothing here runs implicitly before a
simulation; frontends call these only when the user asks for them.
"""

from copy import deepcopy
from itertools import product
import warnings

import numpy as np
from ase import constraints as ase_constraints
from ase.constraints import FixAtoms, FixCartesian, FixedLine, FixedMode, FixedPlane, FixScaled, Hookean
from ase.data import atomic_masses, atomic_numbers, chemical_symbols

from ..backend import rectangular_supercell
from ..orientation import set_view_axes, zone_axis_direction
from .errors import WorkbenchError

MAX_CUT_ATOMS = 400_000
CELL_INFO = ("spacegroup", "unit_cell")  # true of the original cell only
# Constraints written in terms of distances, angles, centres of mass or cell-free
# combinations of them. A rigid motion of the whole specimen leaves them true.
TURN_WITH_ATOMS = tuple(
    getattr(ase_constraints, name)
    for name in (
        "FixAtoms",
        "FixBondLengths",
        "FixLinearTriatomic",
        "FixInternals",
        "FixCom",
        "FixSubsetCom",
        "ExternalForce",
        "MirrorForce",
        "MirrorTorque",
    )
    if hasattr(ase_constraints, name)
)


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


def _free_directions(indices, held, directions):
    """The constraint that holds the unit ``directions`` flagged in ``held``, on any axes."""
    count = int(np.sum(held))
    if count == 0:
        return []
    if count == 3:
        return [FixAtoms(indices=indices)]
    if count == 1:
        return [FixedPlane(indices, directions[held][0])]
    return [FixedLine(indices, directions[~held][0])]


def _turned_constraint(constraint, rotation, shift, cell, cell_turned):
    """List of constraints equal to ``constraint`` after x -> x @ rotation + shift, or ``None``.

    ``cell`` is the cell before the motion, ``cell_turned`` whether it moved with the atoms.
    """
    kind = type(constraint)
    if kind in TURN_WITH_ATOMS:
        return [deepcopy(constraint)]
    if kind in (FixedPlane, FixedLine):
        return [kind(constraint.index, constraint.dir @ rotation)]
    if kind is FixedMode:
        return [FixedMode(constraint.mode.reshape(-1, 3) @ rotation)]
    if kind is FixCartesian:
        turned = np.eye(3) @ rotation  # where x, y and z point now
        if np.allclose(turned, np.rint(turned), atol=1e-12, rtol=0):  # they are axes again
            mask = np.zeros(3, bool)
            mask[np.abs(turned).argmax(axis=1)] = constraint.mask
            return [FixCartesian(constraint.index, mask)]
        return _free_directions(constraint.index, constraint.mask, turned)
    if kind is FixScaled:
        if np.all(constraint.mask):
            return [deepcopy(constraint)]
        lengths = np.linalg.norm(cell, axis=1)
        if np.any(lengths < 1e-9) or not np.allclose(
            cell @ cell.T, np.diag(lengths**2), atol=1e-9 * lengths.max() ** 2
        ):
            # Oblique. No other ASE constraint divides a motion along oblique axes.
            return [deepcopy(constraint)] if cell_turned else None
        # ASE's force rule for FixScaled holds only while the cell lies along x, y and z
        # (3.29 and 3.30: it multiplies by the cell where it needs the transpose).
        return _free_directions(constraint.index, constraint.mask, (cell / lengths[:, None]) @ rotation)
    if kind is Hookean:
        settings = constraint.todict()["kwargs"]
        target = settings["a2"]
        if np.ndim(target) and len(target) == 3:  # a fixed point
            settings["a2"] = np.asarray(target, float) @ rotation + shift
        elif np.ndim(target):  # a plane A x + B y + C z + D = 0
            normal = np.asarray(target[:3], float) @ rotation
            settings["a2"] = (*normal, target[3] - normal @ shift)
        return [Hookean(**settings)]
    return None


def turn_constraints(constraints, rotation, shift=(0.0, 0.0, 0.0), cell=None, cell_turned=True):
    """``(turned, lost)`` for a rigid motion of the whole specimen, x -> x @ rotation + shift.

    ``turned`` holds the same restrictions in the new frame. ``lost`` names the constraints
    that ASE cannot express there: ``FixSymmetry`` and the parametric relations, which are
    written in the old axes, ``FixScaled`` on an oblique cell that did not turn, and classes
    that ASE does not define. ``FixCartesian``, and ``FixScaled`` on a rectangular cell, become
    a plane or a line, which hold the same direction, unless the new axes are the old ones again.
    """
    rotation, shift = np.asarray(rotation, float), np.asarray(shift, float)
    cell = np.zeros((3, 3)) if cell is None else np.asarray(cell, float)
    turned, lost = [], set()
    for constraint in constraints:
        found = _turned_constraint(constraint, rotation, shift, cell, cell_turned)
        if found is None:
            lost.add(type(constraint).__name__)
        else:
            turned += found
    return turned, sorted(lost)


def carry_constraints(source, turned, rotation):
    """Give ``turned`` the constraints of ``source``, of which it is a rigidly moved copy. In place.

    The shift is measured from the atoms, so it includes any centring. Constraints that
    cannot follow are left out, named in ``info["constraints_not_turned"]`` and in a warning.
    """
    if not source.constraints:
        return turned
    moved = source.positions @ rotation
    shift = (turned.positions - moved).mean(axis=0)
    if not np.allclose(moved + shift, turned.positions, atol=1e-6, rtol=0):
        raise ValueError("The two structures are not related by this rotation.")
    cell_turned = np.allclose(source.cell.array @ rotation, turned.cell.array, atol=1e-6, rtol=0)
    kept, lost = turn_constraints(source.constraints, rotation, shift, source.cell.array, cell_turned)
    turned.set_constraint(kept)
    if lost:
        turned.info["constraints_not_turned"] = lost
        warnings.warn(f"These constraints cannot be turned and were left out: {', '.join(lost)}.", stacklevel=2)
    return turned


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


def site_occupancies(atoms_or_info):
    """``[(atoms of the site kind, {element: fraction}), ...]`` for partly occupied sites.

    Read from what ASE stores: ``info["occupancy"]`` with the array ``spacegroup_kinds``
    (CIF), and the array ``occupancy`` (PDB). The fractions are those of the file; what is
    missing to 1 is empty. Sites that are full of one element are not listed.
    """
    arrays, info = atoms_or_info.arrays, atoms_or_info.info or {}
    found, table, kinds = [], info.get("occupancy"), arrays.get("spacegroup_kinds")
    if isinstance(table, dict) and kinds is not None:
        for kind in np.unique(kinds):
            site = table.get(str(kind), table.get(int(kind)))
            if not isinstance(site, dict):
                continue
            fractions = {str(k): float(v) for k, v in site.items() if v is not None and float(v) > 0}
            if fractions and (len(fractions) > 1 or min(fractions.values()) < 1 - 1e-3):
                found.append((np.flatnonzero(kinds == kind), fractions))
    column = arrays.get("occupancy")
    if column is not None and np.asarray(column).dtype.kind == "f":
        for value in np.unique(column):
            for number in np.unique(arrays["numbers"][column == value]):
                if 0 <= value < 1 - 1e-3:
                    members = np.flatnonzero((column == value) & (arrays["numbers"] == number))
                    found.append((members, {chemical_symbols[number]: float(value)}))
    return found


def occupied_copies(atoms, copies, seed, sites=None):
    """Random arrangements of a specimen with partly occupied sites.

    Every site is filled independently, with the probabilities of the file: this is a
    random alloy without short-range order. Averaging the *intensities* of many copies
    gives the sharp spots of the mean structure and the diffuse scattering between them.
    The choice is made for each atom of ``atoms``, so repeat a small cell first. Copy
    ``i`` depends on ``seed`` and ``i`` only. ``sites`` defaults to :func:`site_occupancies`.
    """
    sites = site_occupancies(atoms) if sites is None else sites
    out = []
    for index in range(int(copies)):
        rng = np.random.default_rng([int(seed), index])
        copy, keep = atoms.copy(), np.ones(len(atoms), bool)
        copy.set_constraint()
        for members, fractions in sites:
            symbols, values = list(fractions), np.array(list(fractions.values()))
            unknown = [name for name in symbols if name not in atomic_numbers or name == "X"]
            if unknown:
                raise WorkbenchError(
                    "bad_occupancy",
                    f"“{unknown[0]}” on a shared site is not an element.",
                    "Correct the element names in the structure file.",
                )
            if values.sum() > 1 + 1e-2:
                raise WorkbenchError(
                    "bad_occupancy",
                    f"The occupancies of {'/'.join(symbols)} add up to {values.sum():.3g}, which is more than 1.",
                    "Correct them in the structure file.",
                )
            # Rounded thirds in a file may add up to a little more than 1.
            steps = np.cumsum(values / max(1.0, values.sum()))
            if abs(steps[-1] - 1) < 1e-2:
                steps[-1] = 1.0
            chosen = np.searchsorted(steps, rng.random(len(members)), side="right")
            keep[members] = chosen < len(symbols)
            filled = members[keep[members]]
            copy.numbers[filled] = [atomic_numbers[symbols[i]] for i in chosen[chosen < len(symbols)]]
            if copy.has("masses"):
                copy.arrays["masses"][filled] = atomic_masses[copy.numbers[filled]]
        out.append(copy[keep])
    return out


def lammps_types(atoms):
    """Sorted type numbers of a structure read from LAMMPS, or an empty list."""
    types = atoms.arrays.get("type")
    if types is None or np.asarray(types).dtype.kind not in "iu":
        return []
    return [int(value) for value in np.unique(types)]


def types_name_no_elements(atoms):
    """Whether ASE used the type number as the atomic number, for want of masses in the file."""
    return bool(lammps_types(atoms)) and not atoms.has("masses") and np.array_equal(atoms.arrays["type"], atoms.numbers)


def assign_elements_by_type(atoms, elements):
    """Copy of ``atoms`` in which each LAMMPS type is the element given, ``{1: "Si", 2: "O"}``.

    Every type of the structure needs an element. Masses that the file gave are kept
    where they fit the element within 0.5 u and are otherwise reset to the standard mass.
    """
    types = lammps_types(atoms)
    if not types:
        raise WorkbenchError("no_types", "This structure has no type numbers.", "Set the elements atom by atom.")
    elements = {int(kind): str(symbol) for kind, symbol in elements.items()}
    missing = [str(kind) for kind in types if kind not in elements]
    if missing:
        raise WorkbenchError("missing_element", f"No element is given for type {', '.join(missing)}.")
    wrong = sorted({s for s in elements.values() if s not in atomic_numbers or s == "X"})
    if wrong:
        raise WorkbenchError("bad_element", f"“{wrong[0]}” is not an element.", "Enter a symbol such as Si.")
    out = atoms.copy()
    out.numbers[:] = [atomic_numbers[elements[int(kind)]] for kind in atoms.arrays["type"]]
    if out.has("masses"):
        standard = atomic_masses[out.numbers]
        given = out.arrays["masses"]
        out.arrays["masses"] = np.where(np.abs(given - standard) <= 0.5, given, standard)
    return out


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
