"""Make any displayed structure simulable at exactly the displayed angle.

File formats say little about what a specimen is. XYZ has no cell, while CIF and
POSCAR always claim to repeat in all three directions, even for one particle in
an empty box. Taken literally, a particle then fails ("no cell", "box too
small") or is treated as a crystal that cannot be tilted freely.

:func:`as_viewed` decides from the atoms themselves and returns a copy that can
be simulated with the same view matrix. Relative atom positions never change,
the view matrix is never changed, and a finite specimen never becomes periodic.
"""

from dataclasses import asdict, dataclass

import numpy as np
from ase import Atoms
from numpy.typing import ArrayLike

from . import backend
from .core.specimen_tools import fit_tilt_safe_box

# Atoms (centre to centre) further apart than this across a whole lattice plane
# are separate objects. Layered crystals have gaps of 3 to 3.5 Å.
EMPTY_GAP = 5.0
VACUUM = 5.0


@dataclass(frozen=True)
class Treatment:
    """``kind`` is ``"isolated"`` or ``"periodic"``; ``note`` says what was done and why."""

    kind: str
    note: str = ""
    joined: bool = False
    boxed: bool = False

    def to_dict(self) -> dict:
        """For a result's record."""
        return asdict(self)


def empty_gaps(atoms: Atoms) -> tuple[np.ndarray, np.ndarray]:
    """Widest atom-free gap [Å] along each lattice direction, and where it ends.

    Returns ``(gaps, starts)``. A gap is measured between lattice planes, across
    the periodic boundary. ``starts`` is the fractional coordinate of the first
    atom after the gap, where the structure can be opened without cutting it.
    """
    cell = np.asarray(atoms.cell)
    inverse = np.linalg.inv(cell)
    spacing = 1 / np.linalg.norm(inverse, axis=0)
    fractional = (atoms.positions @ inverse) % 1.0
    gaps, starts = np.zeros(3), np.zeros(3)
    for axis in range(3):
        ordered = np.sort(fractional[:, axis])
        steps = np.diff(np.append(ordered, ordered[0] + 1.0))
        widest = int(np.argmax(steps))
        gaps[axis] = steps[widest] * spacing[axis]
        starts[axis] = ordered[(widest + 1) % len(ordered)]
    return gaps, starts


def isolated_copy(atoms: Atoms, gap: float = EMPTY_GAP) -> Atoms | None:
    """One particle in an empty periodic box, as a whole finite object, or ``None``.

    ``None`` means that the structure really continues into its neighbours along
    at least one periodic direction. A particle stored across the cell boundary
    is joined, using whole lattice translations only.
    """
    pbc = np.asarray(atoms.pbc, bool)
    if not len(atoms) or not pbc.any() or abs(np.linalg.det(atoms.cell.array)) < 1e-9:
        return None
    gaps, starts = empty_gaps(atoms)
    if np.any(gaps[pbc] < gap):
        return None
    out = atoms.copy()
    fractional = atoms.positions @ np.linalg.inv(atoms.cell.array)
    shifts = np.where(pbc, -np.floor(fractional - starts + 1e-9), 0)
    out.positions += shifts @ atoms.cell.array
    out.pbc = False
    return out


def _fits(atoms, axes):
    try:
        backend.apply_view_rotation(atoms, axes)
    except ValueError:
        return False
    return abs(np.linalg.det(atoms.cell.array)) > 1e-9


def _exactly_periodic(atoms, axes):
    """Whether the engine can represent this crystal orientation without strain."""
    backend._load_abtem()
    try:
        backend._prepare_potential(backend.apply_view_rotation(atoms, axes), 16)
    except ValueError:
        return False
    return True


def as_viewed(
    atoms: Atoms, view_axes: ArrayLike, treat: str = "auto", vacuum: float = VACUUM
) -> tuple[Atoms, Treatment]:
    """Return ``(copy, Treatment)`` ready for the backend with the same ``view_axes``.

    ``treat="auto"``
        A single particle is simulated as one particle, whatever its file said.
        A crystal or sheet is simulated as repeating where that is exact, and
        otherwise as exactly the atoms shown.
    ``treat="isolated"``
        Always exactly the atoms shown, without neighbours.
    ``treat="periodic"``
        The structure unchanged. Orientations that cannot be exact are refused.
    """
    if treat not in ("auto", "isolated", "periodic"):
        raise ValueError("treat must be 'auto', 'isolated' or 'periodic'.")
    if not len(atoms):
        raise ValueError("There are no atoms to simulate.")
    if not np.all(np.isfinite(atoms.positions)) or not np.all(np.isfinite(atoms.cell.array)):
        raise ValueError("Some atom positions or cell vectors are not valid numbers.")
    if np.any(atoms.numbers == 0):
        raise ValueError(
            f"{np.sum(atoms.numbers == 0)} atoms have no element (symbol X). Give them an element or delete them."
        )
    axes = backend._validated_view_axes(view_axes)
    work, notes, joined = atoms.copy(), [], False
    # ASE constraints (fixed atoms) block set_positions, so part or all of the
    # specimen would stay unrotated. They have no meaning for an image.
    work.set_constraint()
    if treat == "periodic":
        return work, Treatment("periodic" if work.pbc.any() else "isolated")

    if work.pbc.any():
        particle = isolated_copy(work)
        if particle is not None:
            joined = not np.allclose(particle.positions, work.positions)
            notes.append(
                "Single particle in an empty box: simulated without repeating neighbours."
                + (" Its parts were joined across the cell boundary." if joined else "")
            )
            work = particle
        elif treat == "isolated":
            notes.append("Simulated as exactly the atoms shown, without repeating neighbours.")
            work.pbc = False
        elif _exactly_periodic(work, axes):
            return work, Treatment("periodic", "Simulated as a repeating structure.")
        else:
            notes.append(
                "A repeating structure cannot be exact at this angle, so exactly the atoms shown were "
                "simulated. Edges are visible; repeat the cell for a larger piece."
            )
            work.pbc = False

    boxed = not _fits(work, axes)
    if boxed:
        work = fit_tilt_safe_box(work, vacuum)
        side = work.cell.lengths()[0]
        notes.append(f"Placed in a {side:.1f} Å empty box that fits every angle.")
    elif not np.isclose(work.cell.array[0, 0], work.cell.array[1, 1], rtol=1e-9):
        # Pixels are only square in a square box. Without this, the saved PNG
        # would be stretched and show wrong angles. Only vacuum is added.
        side = work.cell.lengths()[:2].max()
        work.set_cell([side, side, work.cell.array[2, 2]])
        notes.append(f"Empty box widened to {side:.1f} × {side:.1f} Å, so that pixels are square.")
    return work, Treatment("isolated", " ".join(notes), joined, boxed)
