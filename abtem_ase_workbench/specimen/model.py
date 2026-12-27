"""ASE editing and orthographic view contract, independent of any GUI/physics."""

from copy import deepcopy
from itertools import product
from math import gcd

import numpy as np
from ase import Atom, Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.constraints import FixAtoms
from ase.data import atomic_masses, atomic_numbers, chemical_symbols, covalent_radii, reference_states
from ase import build, io
from ase.cell import Cell
from ase.cluster import Icosahedron, Decahedron, Octahedron
from ase.neighborlist import natural_cutoffs
from scipy.spatial import cKDTree
from ..core.errors import WorkbenchError
from ..core.specimen_tools import (
    carry_constraints,
    cut_finite_specimen,
    fit_tilt_safe_box,
    fixed_mask,
    make_supercell,
    with_fixed,
    zone_axis_view,
)
from ..orientation import set_view_axes, zone_axis_direction, plane_normal_direction

MAX_ATOMS = 200_000  # refuse to build or repeat beyond this
HISTORY_ATOM_BUDGET = 4_000_000  # atoms kept alive by undo history
NONMETALS = np.isin(
    np.arange(len(covalent_radii)),
    [1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 32, 33, 34, 35, 36, 51, 52, 53, 54, 85, 86],
)
CRYSTAL_CELL_KEY = "crystal_cell_angstrom"  # info entry: lattice a finite piece was cut from


def element_number(symbol):
    if symbol not in atomic_numbers:
        raise ValueError("Enter a valid element symbol, for example C, Si or Au.")
    return atomic_numbers[symbol]


def bonded_pairs(atoms, cutoffs):
    """``(i, j, shifts)`` with distance below ``cutoffs[i] + cutoffs[j]``.

    Same result as ``ase.neighborlist.neighbor_list("ijS", ...)``, which lays a
    grid over the whole cell and so needs huge time and memory once a cell is
    mostly vacuum. The cost here depends on the atoms only.
    """
    empty = np.empty(0, int), np.empty(0, int), np.empty((0, 3), int)
    if not len(atoms):
        return empty
    cutoffs = np.asarray(cutoffs, float)
    reach = 2 * float(cutoffs.max())
    lengths = np.linalg.norm(atoms.cell.array, axis=1)
    periodic = np.asarray(atoms.pbc, bool) & (lengths > 1e-9)
    cell = atoms.cell.complete().array
    inverse = np.linalg.inv(cell)
    home = np.floor(atoms.positions @ inverse).astype(int) * periodic
    positions = atoms.positions - home @ cell
    spacing = 1 / np.linalg.norm(inverse, axis=0)
    counts = np.where(periodic, np.ceil(reach / spacing).astype(int), 0)
    low, high = positions.min(axis=0) - reach, positions.max(axis=0) + reach
    ghosts, owners, images = [], [], []
    for image in product(*(range(-n, n + 1) for n in counts)):
        moved = positions + np.asarray(image) @ cell
        near = np.flatnonzero(np.all((moved >= low) & (moved <= high), axis=1))
        ghosts.append(moved[near])
        owners.append(near)
        images.append(np.tile(image, (len(near), 1)))
    ghosts, owners, images = np.vstack(ghosts), np.concatenate(owners), np.vstack(images)
    pairs = cKDTree(positions).sparse_distance_matrix(cKDTree(ghosts), reach, output_type="ndarray")
    i, ghost = pairs["i"].astype(int), pairs["j"].astype(int)
    j, shifts = owners[ghost], images[ghost]
    keep = (pairs["v"] < cutoffs[i] + cutoffs[j]) & ((i != j) | shifts.any(axis=1))
    i, j, shifts = i[keep], j[keep], shifts[keep]
    return i, j, shifts - home[j] + home[i]


def same_structure(a, b):
    """Whether two structures agree in everything stored with them.

    ``Atoms.__eq__`` compares elements, positions, cell and boundaries only, so
    an edit of tags, moments or fixed atoms would count as "nothing changed".
    """

    def described(atoms):
        out = []
        for constraint in atoms.constraints:
            try:
                out.append(constraint.todict())
            except (AttributeError, NotImplementedError):
                out.append(repr(constraint))
        return repr(out)

    return (
        a == b
        and a.arrays.keys() == b.arrays.keys()
        and all(np.array_equal(v, b.arrays[k]) for k, v in a.arrays.items())
        and np.array_equal(a.get_celldisp(), b.get_celldisp())
        and described(a) == described(b)
        and repr(a.info) == repr(b.info)
    )


def change_elements(atoms, indices, numbers):
    """Assign atomic numbers in place, as ASE does, and reset masses set by hand.

    ASE keeps an explicit mass when the element changes. A mass of gold on a
    carbon atom would silently spoil later dynamics or vibration amplitudes.
    """
    indices = np.asarray(indices, int)
    numbers = np.broadcast_to(np.asarray(numbers, int), indices.shape)
    changed = atoms.numbers[indices] != numbers
    atoms.numbers[indices] = numbers
    if atoms.has("masses"):
        atoms.arrays["masses"][indices[changed]] = atomic_masses[numbers[changed]]


def measure(atoms, indices):
    """Text for one to four atoms in the order given; distances in Å, angles in degrees.

    Values are ASE's ``get_distance``, ``get_angle`` and ``get_dihedral`` for the
    atoms as drawn (``mic=False``). In a repeating specimen the value between the
    nearest copies (``mic=True``) is added where it differs.
    """
    i = [int(k) for k in indices]
    names = [f"{chemical_symbols[atoms.numbers[k]]}{k + 1}" for k in i]
    if len(i) == 1:
        text = "{} at ({:.3f}, {:.3f}, {:.3f}) Å".format(names[0], *atoms.positions[i[0]])
        for name, array in (("tag", "tags"), ("moment", "initial_magmoms"), ("charge", "initial_charges")):
            if atoms.has(array) and np.any(atoms.arrays[array][i[0]]):
                text += f", {name} {np.array2string(np.asarray(atoms.arrays[array][i[0]]), precision=3)}"
        return text + (", fixed" if fixed_mask(atoms)[i[0]] else "")
    if not 2 <= len(i) <= 4:
        return ""
    nearest = bool(atoms.pbc.any()) and atoms.cell.rank == 3

    def value(function, *args, unit):
        drawn = function(*args)
        digits = 3 if unit == " Å" else 1
        text = f"{drawn:.{digits}f}{unit}"
        if nearest:
            close = function(*args, mic=True)
            if abs(close - drawn) > 0.5 * 10**-digits:
                text += f" (nearest copies {close:.{digits}f}{unit})"
        return text

    try:
        if len(i) == 2:
            return f"{names[0]}–{names[1]} {value(atoms.get_distance, *i, unit=' Å')}"
        if len(i) == 3:
            corners = [(1, 0, 2), (0, 1, 2), (0, 2, 1)]
            return "Angles " + ", ".join(
                f"at {names[b]} {value(atoms.get_angle, i[a], i[b], i[c], unit='°')}" for a, b, c in corners
            )
        return f"Dihedral {'–'.join(names)} {value(atoms.get_dihedral, *i, unit='°')}"
    except (ZeroDivisionError, ValueError):  # coincident or collinear atoms
        return "–".join(names) + ": no angle is defined"


def validated_axes(value):
    a = np.asarray(value, dtype=float)
    if (
        a.shape != (3, 3)
        or not np.isfinite(a).all()
        or not np.allclose(a.T @ a, np.eye(3), atol=1e-10, rtol=0)
        or not np.isclose(np.linalg.det(a), 1, atol=1e-10, rtol=0)
    ):
        raise ValueError("View matrix must be a finite right-handed orthonormal 3×3 matrix.")
    return a.copy()


class View:
    """Columns are screen right/up/beam. Row positions project as positions @ axes.

    Because right, up and beam form a right-handed set, the beam axis points at
    the observer: the atom with the largest beam coordinate is drawn in front.
    Pan, scale and pivot affect presentation only, never simulation orientation.
    """

    def __init__(self):
        self._axes = np.eye(3)
        self.pivot = np.zeros(3)
        self.pan = np.zeros(2)
        self.scale = 40.0  # logical pixels / Å

    @property
    def axes(self):
        return self._axes.copy()

    def set_axes(self, value):
        self._axes = validated_axes(value)

    def rotate(self, dx, dy):
        """Turn the specimen in radians; its near side moves by (right, down)."""
        # Rodrigues rotation in screen coordinates; no Euler extraction.
        vector = -np.array([dy, dx, 0.0], dtype=float)
        angle = np.linalg.norm(vector)
        if not np.isfinite(angle):
            raise ValueError("Rotation must be finite.")
        if angle == 0:
            return
        x, y, z = vector / angle
        k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        self._turn(np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * (k @ k))

    def roll(self, angle):
        """Turn clockwise on screen about the beam, in radians."""
        if not np.isfinite(angle):
            raise ValueError("Rotation must be finite.")
        c, s = np.cos(angle), np.sin(angle)
        self._turn(np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]]))

    def _turn(self, r):
        # Re-orthogonalize drift while retaining the canonical matrix itself.
        u, _, vt = np.linalg.svd(self._axes @ r)
        self.set_axes(u @ vt)

    def project(self, positions, size):
        q = (np.asarray(positions) - self.pivot) @ self._axes
        pixels = q[:, :2] * [self.scale, -self.scale]
        return pixels + np.asarray(size) / 2 + self.pan, q[:, 2]

    def fit(self, atoms, size, extra=None):
        """Frame the atoms, and optionally further points such as cell corners."""
        points = atoms.positions
        if extra is not None and len(extra):
            points = np.vstack([points, extra])
        self.pan[:] = 0
        if not len(points):
            self.pivot = np.zeros(3)
            extent = np.ones(2) * 3
        else:
            self.pivot = (points.min(axis=0) + points.max(axis=0)) / 2
            q = (points - self.pivot) @ self._axes
            extent = np.ptp(q[:, :2], axis=0) + 3
            middle = (q[:, :2].min(axis=0) + q[:, :2].max(axis=0)) / 2
        self.scale = float(np.min(np.asarray(size) * 0.8 / extent))
        if len(points):
            self.pan = middle * [-self.scale, self.scale]

    def pick(self, positions, size, pixel, radius=12):
        """Front-most atom under ``pixel``; ``radius`` in pixels, one value or one per atom."""
        xy, z = self.project(positions, size)
        distance = np.linalg.norm(xy - np.asarray(pixel), axis=1)
        candidates = np.flatnonzero(distance <= radius)
        if not len(candidates):
            return None
        depth = z[candidates]
        if np.ndim(radius):  # height of each sphere surface under the pointer
            depth = depth * self.scale + np.sqrt(np.asarray(radius)[candidates] ** 2 - distance[candidates] ** 2)
        # Positive beam depth is nearest the observer in this display convention.
        return int(candidates[np.argmax(depth)])


class Specimen:
    """Transactional snapshots of ASE Atoms, selection and exact view matrix.

    Public atoms are defensive copies. Failed operations never change state or
    history. Observers are called after successful commits/undo/redo. A stored
    structure is never modified in place, so history entries can share it.
    """

    def __init__(self, atoms=None, history_limit=100):
        self._atoms = deepcopy(atoms if atoms is not None else Atoms())
        self._selection, self._order = set(), []
        self.view = View()
        if not isinstance(history_limit, int) or history_limit < 1:
            raise ValueError("History limit must be a positive integer.")
        self.history_limit = history_limit
        self.revision = 0  # changes with the structure, not with the view
        self.orientation_source = {"orientation_source": "default"}
        self.edits = ()  # labels of the structure edits since reset()
        self._undo, self._redo = [], []
        self.observers = []

    @property
    def selection(self):
        return self._selection

    @selection.setter
    def selection(self, indices):
        chosen = set(indices)
        kept = [i for i in self._order if i in chosen]
        self._order = kept + sorted(chosen.difference(kept))
        self._selection = chosen

    @property
    def selection_order(self):
        """Selected atoms in the order they were chosen (needed for dihedrals)."""
        return list(self._order)

    def __len__(self):
        return len(self._atoms)

    def __bool__(self):
        return True

    @property
    def atoms(self):
        return deepcopy(self._atoms)

    @property
    def structure(self):
        """The live structure without copying. Strictly read-only: for display code."""
        return self._atoms

    def _snapshot(self):
        return (self._atoms, set(self.selection), self.view.axes, dict(self.orientation_source), self.edits)

    def notify(self):
        for callback in tuple(self.observers):
            callback()

    def _remember(self, label, snapshot):
        self._undo.append((label, snapshot))
        self._undo = self._undo[-self.history_limit :]
        self._redo.clear()
        # Large structures: drop the oldest steps rather than exhaust memory.
        seen, total = set(), 0
        for index in range(len(self._undo) - 1, -1, -1):
            atoms = self._undo[index][1][0]
            if id(atoms) not in seen:
                seen.add(id(atoms))
                total += len(atoms)
            if total > HISTORY_ATOM_BUDGET and index < len(self._undo) - 1:
                del self._undo[: index + 1]
                break

    @staticmethod
    def _validated(candidate):
        if (
            not isinstance(candidate, Atoms)
            or not np.isfinite(candidate.positions).all()
            or not np.isfinite(candidate.cell.array).all()
        ):
            raise ValueError("Structure must contain finite ASE atom positions.")
        return candidate

    def reset(self, atoms=None, axes=None, orientation_source=None):
        """Start a new document: replaces everything and clears the history."""
        candidate = self._validated(deepcopy(atoms) if atoms is not None else Atoms())
        axes = np.eye(3) if axes is None else validated_axes(axes)
        self._atoms = candidate
        self.view.set_axes(axes)
        self.selection, self.edits = set(), ()
        self.orientation_source = dict(orientation_source or {"orientation_source": "default"})
        self._undo, self._redo = [], []
        self.revision += 1
        self.notify()

    def edit(self, label, operation, selection=None, force=False):
        """Apply ``operation`` to a copy and commit it as one undo step.

        Returns False, without touching the history, if nothing changed.
        """
        before = self._snapshot()
        candidate = deepcopy(self._atoms)
        result = operation(candidate)
        if result is not None:
            candidate = result
        self._validated(candidate)
        if not force and same_structure(candidate, self._atoms):
            return False
        # Stored energies and forces belong to the old geometry. ASE's writers
        # would save them as if they were true of the new one.
        if isinstance(candidate.calc, SinglePointCalculator) and candidate.calc.calculation_required(candidate, []):
            candidate.calc = None
        self._atoms = candidate
        self.revision += 1
        keep = self.selection if selection is None else selection
        self.selection = {int(i) for i in keep if i < len(candidate)}
        if not self.edits or self.edits[-1] != label:
            self.edits += (label,)
        self._check_orientation_source()
        self._remember(label, before)
        self.notify()
        return True

    def _check_orientation_source(self):
        """Recorded indices refer to a lattice; drop them if they no longer hold."""
        source = self.orientation_source
        uvw, hkl = source.get("zone_axis_uvw"), source.get("plane_hkl")
        if uvw is None and hkl is None:
            return
        lattice = self.crystal_cell()
        if lattice is not None:
            direction = (
                zone_axis_direction(uvw, lattice)
                if uvw is not None
                else plane_normal_direction(hkl, lattice.reciprocal())
            )
            if np.linalg.norm(np.cross(direction, self.view.axes[:, 2])) < 1e-7 * np.linalg.norm(direction):
                return
        self.orientation_source = {"orientation_source": "kept_after_cell_change", "previous": source}

    @property
    def undo_label(self):
        return self._undo[-1][0] if self._undo else None

    @property
    def redo_label(self):
        return self._redo[-1][0] if self._redo else None

    def _restore(self, source, destination):
        if not source:
            return False
        label, snapshot = source.pop()
        destination.append((label, self._snapshot()))
        atoms, self.selection, axes, self.orientation_source, self.edits = snapshot
        if atoms is not self._atoms:
            self._atoms = atoms
            self.revision += 1
        self.view.set_axes(axes)
        self.notify()
        return True

    def undo(self):
        return self._restore(self._undo, self._redo)

    def redo(self):
        return self._restore(self._redo, self._undo)

    def orient(self, axes, source=None, merge=False):
        """Set the view matrix as one undo step.

        ``source`` records how it was chosen. ``merge`` extends the previous
        orientation step, for example while an arrow key is held down.
        """
        axes = validated_axes(axes)
        if not (merge and self._undo and self._undo[-1][0] == "Orient" and not self._redo):
            self._remember("Orient", self._snapshot())
        self.view.set_axes(axes)
        self.orientation_source = dict(source or {"orientation_source": "matrix"})
        self.notify()

    def crystal_cell(self):
        """Lattice that zone-axis indices refer to, or None.

        Repeating specimens use their own cell. A piece cut from a crystal uses
        the lattice recorded when it was cut. Any other box is not a lattice.
        """
        cell = self._atoms.cell
        if not np.any(self._atoms.pbc):
            recorded = np.asarray(self._atoms.info.get(CRYSTAL_CELL_KEY, 0), dtype=float)
            cell = Cell(recorded) if recorded.shape == (3, 3) else None
        return cell if cell is not None and cell.rank == 3 else None

    def zone_axis(self, uvw, cell=None):
        cell = self._atoms.cell if cell is None else cell
        if np.linalg.matrix_rank(cell) < 3:
            axes = set_view_axes(zone_axis_direction(uvw, cell))
        else:
            axes = zone_axis_view(uvw, cell)
        self.orient(axes, {"orientation_source": "zone_axis", "zone_axis_uvw": [int(i) for i in uvw]})

    def plane_normal(self, hkl, cell=None):
        cell = self._atoms.cell if cell is None else cell
        self.orient(
            plane_normal_view(hkl, cell), {"orientation_source": "plane_normal", "plane_hkl": [int(i) for i in hkl]}
        )

    def select(self, indices):
        indices = set(int(i) for i in indices)
        if any(i < 0 or i >= len(self._atoms) for i in indices):
            raise ValueError("Atom index outside structure.")
        self.selection = indices
        self.notify()

    def add(self, symbol, position):
        number = element_number(symbol)
        self.edit("Add atom", lambda a: a.append(Atom(number, position)))

    def delete(self):
        indices = sorted(self.selection)

        def remove(a):
            del a[indices]

        self.edit("Delete atoms", remove, selection=())

    def move(self, displacement):
        indices = sorted(self.selection)

        def move(a):
            a.positions[indices] += np.asarray(displacement, dtype=float)

        self.edit("Move atoms", move)

    def change(self, symbol):
        indices = sorted(self.selection)
        number = element_number(symbol)
        self.edit("Change element", lambda a: change_elements(a, indices, number))

    def rotate_selected(self, angle, axis, center=None):
        """Turn the selected atoms by ``angle`` degrees (right-hand rule) about
        ``axis`` through ``center``, by default their mean position. Uses ASE.

        Constraints that hold a direction keep it, as in ``Atoms.rotate``: a part of a
        specimen moves against the rest. If every atom is turned, they turn too.
        """
        indices = sorted(self.selection)
        axis = np.asarray(axis, dtype=float)
        if not np.isfinite(axis).all() or np.linalg.norm(axis) < 1e-9 or not np.isfinite(angle):
            raise WorkbenchError("bad_direction", "The rotation needs an angle and a direction that is not zero.")

        def rotate(a):
            if indices:
                part = Atoms(numbers=a.numbers[indices], positions=a.positions[indices])
                part.rotate(angle, axis, center=part.positions.mean(axis=0) if center is None else center)
                before = a.copy()
                a.positions[indices] = part.positions
                if len(indices) == len(a) and a.constraints:
                    turned = Atoms(numbers=[0] * 3, positions=np.eye(3))
                    turned.rotate(angle, axis)
                    carry_constraints(before, a, turned.positions)

        self.edit("Rotate atoms", rotate)

    def set_fixed(self, fixed):
        """Add the selected atoms to the ``FixAtoms`` constraint, or release them.

        Fixed atoms matter to relaxation and dynamics only. As in ASE's own
        window, they can still be moved by hand and never affect an image.
        """
        indices = sorted(self.selection)

        def edit(a):
            mask = fixed_mask(a)
            mask[indices] = fixed
            others = [c for c in a.constraints if not isinstance(c, FixAtoms)]
            with_fixed(a, mask)
            a.set_constraint([*a.constraints, *others])

        self.edit("Fix atoms" if fixed else "Release atoms", edit)

    def set_cell(self, cell, scale_atoms=False):
        self.edit("Cell", lambda a: a.set_cell(cell, scale_atoms=scale_atoms))

    def set_pbc(self, pbc):
        self.edit("Periodicity", lambda a: a.set_pbc(pbc))

    def repeat(self, repeats):
        r = np.asarray(repeats)
        if r.shape != (3,) or np.any(r < 1) or np.any(r != r.astype(int)):
            raise ValueError("Repeat counts must be three positive integers.")
        self.edit("Repeat", lambda a: a.repeat(r.astype(int)))

    def supercell(self, matrix):
        p = np.asarray(matrix)
        if p.shape != (3, 3) or not np.isfinite(p).all() or np.any(p != np.rint(p)) or abs(np.linalg.det(p)) < 0.5:
            raise ValueError("Supercell matrix must be nonsingular integer 3×3.")
        self.edit("Supercell", lambda a: make_supercell(a, p.astype(int)), selection=())

    def wrap(self):
        self.edit("Wrap", lambda a: a.wrap())

    def center(self, vacuum=None, axis=(0, 1, 2)):
        if vacuum is not None and (not np.isfinite(vacuum) or vacuum < 0):
            raise ValueError("Vacuum must be a nonnegative distance in Å.")
        self.edit("Center", lambda a: a.center(vacuum=vacuum, axis=axis))

    def replace(self, atoms):
        self.edit("Replace specimen", lambda a: deepcopy(atoms), selection=(), force=True)

    def open(self, path, index=-1):
        atoms = io.read(path, index=index)
        axes = atoms.info.get("specimen_view_axes")
        if axes is not None:
            axes = validated_axes(axes)
        self.replace(atoms)
        if axes is not None:
            self.view.set_axes(axes)
            self.notify()

    def save(self, path, **kwargs):
        a = self.atoms
        a.info["specimen_view_axes"] = self.view.axes.tolist()
        io.write(path, a, **kwargs)

    def backend_inputs(self):
        """Pass directly as **kwargs to existing simulate_*_from_atoms APIs."""
        return {"atoms": self.atoms, "view_axes": self.view.axes}

    def geometry(self, bonds=True, cell=True, tidy=False):
        """World coordinates for display only; periodic bond images use ASE offsets.

        ``tidy`` leaves out metal-metal contacts in compounds and draws a bond
        that crosses the cell boundary as a half bond at each of its two atoms.
        """
        a = self._atoms
        segments = np.empty((0, 3))
        if bonds and len(a):
            i, j, shifts = bonded_pairs(a, natural_cutoffs(a, mult=1.15))
            # Each bond is listed from both ends; keep one direction.
            x, y, z = shifts.T
            forward = (x > 0) | ((x == 0) & ((y > 0) | ((y == 0) & (z > 0))))
            keep = (i < j) | ((i == j) & forward)
            i, j, shifts = i[keep], j[keep], shifts[keep]
            if tidy and not only_metals(a):
                keep = NONMETALS[a.numbers[i]] | NONMETALS[a.numbers[j]]
                i, j, shifts = i[keep], j[keep], shifts[keep]
            start, offset = a.positions[i], shifts @ a.cell.array
            end = a.positions[j] + offset
            if tidy:
                crossing = shifts.any(axis=1)
                middle = (start[crossing] + end[crossing]) / 2
                start = np.vstack([start[~crossing], start[crossing], middle - offset[crossing]])
                end = np.vstack([end[~crossing], middle, a.positions[j][crossing]])
            segments = np.stack([start, end], axis=1).reshape(-1, 3)
        edges = []
        if cell and a.cell.array.any():
            origin = a.get_celldisp().ravel()  # ASE draws the cell from here
            for corner in product((0, 1), repeat=3):
                for axis in range(3):
                    if corner[axis] == 0:
                        other = list(corner)
                        other[axis] = 1
                        edges.extend(
                            [origin + np.asarray(corner) @ a.cell.array, origin + np.asarray(other) @ a.cell.array]
                        )
        return segments, np.asarray(edges, dtype=float).reshape(-1, 3)


def plane_normal_view(hkl, cell):
    """View matrix along the (h k l) normal, with a lattice row of that plane
    horizontal where a short one exists."""
    cell = Cell(np.asarray(cell, dtype=float))
    if cell.rank != 3:
        raise ValueError("Plane normals require a full-rank cell.")
    if not np.any(hkl):
        raise WorkbenchError("bad_direction", "A plane normal needs at least one non-zero index.")
    normal = plane_normal_direction(hkl, cell.reciprocal())
    standard = set_view_axes(normal)
    aligned = zone_axis_view(normal @ np.linalg.inv(cell.array), cell.array)
    # Same beam to the last digit as the standard view; only the roll differs.
    right = aligned[:, 0] - standard[:, 2] * (standard[:, 2] @ aligned[:, 0])
    right /= np.linalg.norm(right)
    return np.column_stack([right, np.cross(standard[:, 2], right), standard[:, 2]])


def build_specimen(kind, **parameters):
    """Explicit ASE builder registry, no Python evaluation or physics duplication."""
    builders = {
        "bulk": build.bulk,
        "surface": build.surface,
        "fcc111": build.fcc111,
        "bcc110": build.bcc110,
        "hcp0001": build.hcp0001,
        "graphene": build.graphene,
        "mx2": build.mx2,
        "nanotube": build.nanotube,
        "icosahedron": Icosahedron,
        "decahedron": Decahedron,
        "octahedron": Octahedron,
    }
    if kind not in builders:
        raise ValueError("Unknown ASE builder.")
    return builders[kind](**parameters)


# -- recipes used by the build dialog ---------------------------------------
# Each one checks the number of atoms before building anything.

# name: (symbols, ASE structure, a in Å). Room-temperature literature values.
COMPOUNDS = {
    "Silicon (Si)": ("Si", "diamond", 5.431),
    "Germanium (Ge)": ("Ge", "diamond", 5.658),
    "Diamond (C)": ("C", "diamond", 3.567),
    "Gallium arsenide (GaAs)": ("GaAs", "zincblende", 5.653),
    "Sodium chloride (NaCl)": ("NaCl", "rocksalt", 5.640),
    "Magnesium oxide (MgO)": ("MgO", "rocksalt", 4.212),
    "Strontium titanate (SrTiO3)": ("SrTiO3", "perovskite", 3.905),
}
# name: (formula, a in Å, distance between outer atomic planes in Å)
SHEETS = {
    "Graphene": ("C2", 2.460, 0.0),
    "Boron nitride (hBN)": ("BN", 2.504, 0.0),
    "MoS2": ("MoS2", 3.160, 3.17),
    "WS2": ("WS2", 3.153, 3.14),
    "MoSe2": ("MoSe2", 3.289, 3.34),
    "WSe2": ("WSe2", 3.282, 3.34),
}


def check_atom_count(count):
    if count > MAX_ATOMS:
        raise WorkbenchError(
            "too_many_atoms",
            f"This would contain {count:,} atoms; the limit is {MAX_ATOMS:,}.",
            "Choose a smaller size.",
        )
    return count


def positive_integers(values, names):
    values = [int(v) for v in values]
    if any(v < 1 for v in values):
        raise WorkbenchError("bad_size", f"{names} must be 1 or more.")
    return values


def reference_lattice(symbol):
    """(structure, a, c) from ASE's reference data, or None if it has none."""
    data = reference_states[element_number(symbol)] or {}
    if data.get("symmetry") not in ("fcc", "bcc", "hcp", "diamond", "sc") or "a" not in data:
        return None
    ratio = data.get("c/a", 1.0) if data["symmetry"] == "hcp" else 1.0
    return data["symmetry"], float(data["a"]), float(data["a"] * ratio)


def crystal_unit(formula, structure, a, c=None, conventional=True):
    """One crystal cell, cubic (or rectangular for hcp) when ``conventional``."""
    if not np.isfinite(a) or a <= 0 or (structure == "hcp" and not (c and c > 0)):
        raise WorkbenchError("bad_lattice", "Lattice constants must be greater than zero.")
    if structure == "perovskite":
        symbols = Atoms(formula).get_chemical_symbols()
        return Atoms(
            symbols,
            scaled_positions=[[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]],
            cell=[a, a, a],
            pbc=True,
        )
    if structure == "hcp":
        return build.bulk(formula, "hcp", a=a, c=c, orthorhombic=conventional)
    return build.bulk(formula, structure, a=a, cubic=conventional and structure != "sc")


def make_crystal(unit, repeats):
    repeats = positive_integers(repeats, "Repeats")
    check_atom_count(len(unit) * int(np.prod(repeats)))
    return unit.repeat(repeats)


def make_surface(unit, indices, layers, repeats, vacuum):
    """Slab that repeats in its plane only, with its normal along z."""
    layers, nx, ny = positive_integers([layers, *repeats], "Layers and repeats")
    if not any(indices):
        raise WorkbenchError("bad_direction", "A surface needs at least one non-zero index.")
    if vacuum <= 0:
        raise WorkbenchError("bad_vacuum", "A surface needs some vacuum above and below.")
    check_atom_count(len(unit) * layers * nx * ny)
    slab = build.surface(unit, tuple(int(i) for i in indices), layers, vacuum=vacuum)
    slab = slab.repeat((nx, ny, 1))
    slab.set_pbc([True, True, False])
    return slab


def particle_count(shape, *size):
    """Exact atom count of ASE's closed-shell clusters, without building them."""
    if shape == "icosahedron":
        (n,) = size
        return (10 * n**3 - 15 * n**2 + 11 * n - 3) // 3
    if shape == "octahedron":
        n, cut = size
        return n * (2 * n * n + 1) // 3 - cut * (cut + 1) * (2 * cut + 1)
    if shape == "decahedron":
        p, q, r = size
        height, g = p + q + 2 * r - 1, p + 2 * r
        rings = 0
        for n in range(1, min(g, height)):
            columns = max(0, min(n - 1, g - r - 1) - max(0, n - g + r + 1) + 1)
            rings += 5 * (height - n) * columns
        return height + rings
    raise ValueError("Unknown particle shape.")


def make_particle(shape, symbol, a, size, vacuum):
    """Finite FCC cluster in a box that allows any tilt."""
    if not np.isfinite(a) or a <= 0:
        raise WorkbenchError("bad_lattice", "Lattice constants must be greater than zero.")
    if shape == "octahedron" and size[0] < 2 * size[1] + 1:
        raise WorkbenchError(
            "bad_size",
            "The corner cut is too deep for this edge length.",
            "Use at most half of the edge length minus one.",
        )
    check_atom_count(particle_count(shape, *size))
    maker = {"icosahedron": Icosahedron, "decahedron": Decahedron, "octahedron": Octahedron}[shape]
    cluster = maker(symbol, *size, latticeconstant=a)
    atoms = Atoms(cluster.numbers, cluster.positions, pbc=False)
    if shape == "octahedron":
        atoms.info[CRYSTAL_CELL_KEY] = (np.eye(3) * a).tolist()
    return fit_tilt_safe_box(atoms, vacuum)


def sphere_count_estimate(unit, diameter):
    return int(round(len(unit) / unit.get_volume() * np.pi / 6 * diameter**3))


def cut_piece(atoms, view_axes, width, height, thickness, vacuum, shape, lattice=None):
    """``cut_finite_specimen`` that also records the lattice it was cut from."""
    out = cut_finite_specimen(atoms, view_axes, width, height, thickness, vacuum, shape)
    check_atom_count(len(out))
    if lattice is not None:
        out.info[CRYSTAL_CELL_KEY] = np.asarray(lattice, dtype=float).tolist()
    return out


def make_sheet(formula, a, thickness, repeats, vacuum, phase="2H"):
    nx, ny = positive_integers(repeats, "Repeats")
    if a <= 0 or thickness < 0:
        raise WorkbenchError("bad_lattice", "Lattice constants must be greater than zero.")
    if vacuum <= 0:
        raise WorkbenchError("bad_vacuum", "A 2D material needs some vacuum above and below.")
    flat = thickness == 0
    check_atom_count((2 if flat else 3) * nx * ny)
    if flat:
        sheet = build.graphene(formula=formula, a=a, size=(nx, ny, 1), vacuum=vacuum)
    else:
        sheet = build.mx2(formula=formula, kind=phase, a=a, thickness=thickness, size=(nx, ny, 1), vacuum=vacuum)
    sheet.set_pbc([True, True, False])
    return sheet


def nanotube_count(n, m, length):
    return 4 * (n * n + n * m + m * m) // gcd(2 * n + m, 2 * m + n) * length


def make_nanotube(n, m, length, bond, vacuum, periodic=False, symbol="C"):
    (length,) = positive_integers([length], "Length")
    if n < 1 or m < 0 or m > n:
        raise WorkbenchError("bad_size", "Use chiral indices with n of at least 1 and m between 0 and n.")
    if bond <= 0 or vacuum < 0:
        raise WorkbenchError("bad_lattice", "Bond length must be above zero and vacuum cannot be negative.")
    check_atom_count(nanotube_count(n, m, length))
    tube = build.nanotube(n, m, length=length, bond=bond, symbol=symbol, vacuum=max(vacuum, 0.1))
    if periodic:
        tube.set_pbc([False, False, True])
        return tube
    tube.set_pbc(False)
    return fit_tilt_safe_box(tube, vacuum)


def largest_gap(atoms, axis):
    """(gap in Å, fractional position where it ends) along one cell axis."""
    height = atoms.get_volume() / np.linalg.norm(np.cross(*np.delete(atoms.cell.array, axis, axis=0)))
    f = np.sort(atoms.cell.scaled_positions(atoms.positions)[:, axis] % 1.0)
    gaps = np.diff(np.append(f, f[0] + 1))
    index = int(np.argmax(gaps))
    return float(gaps[index] * height), float((f[index] + gaps[index]) % 1.0)


def isolate_layer(atoms, vacuum):
    """Make a layer repeat in its plane only and centre it with vacuum.

    Databases often store 2D materials as fully repeating cells, sometimes with
    the layer split across the boundary. The layer normal is the cell axis with
    the widest empty gap.
    """
    if atoms.cell.rank != 3:
        raise WorkbenchError("no_cell", "This entry has no usable cell.")
    out = atoms.copy()
    gaps = [largest_gap(out, axis) for axis in range(3)]
    axis = max((2, 1, 0), key=lambda i: round(gaps[i][0], 6))
    fractional = out.cell.scaled_positions(out.positions)
    # Start counting just after the gap, so the layer is in one piece.
    fractional[:, axis] = (fractional[:, axis] - gaps[axis][1] + 1e-9) % 1.0
    out.positions = out.cell.cartesian_positions(fractional)
    out.set_pbc([i != axis for i in range(3)])
    out.center(vacuum=vacuum, axis=axis)
    return out


def only_metals(atoms):
    return len(atoms) > 0 and not NONMETALS[atoms.numbers].any()


def display_radii(atoms, bonds=True):
    """Sphere radius of every atom in Å, for display and picking.

    A fraction of the covalent radius: small enough to see bonds and dumbbells,
    nearly touching in metals shown without bonds.
    """
    fraction = 0.9 if only_metals(atoms) and not bonds else 0.6
    return covalent_radii[atoms.numbers] * fraction
