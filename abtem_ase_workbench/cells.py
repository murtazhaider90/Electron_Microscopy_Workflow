"""Calculation boxes: exact repeats for crystals, a check for particles.

abTEM calculates in a rectangular box along x, y and z. A crystal gets such a box
only from whole lattice vectors, never by stretching it. No abTEM and no window
toolkit is imported here. Lengths are in Å; cell rows are the lattice vectors.
See docs/CRYSTALLOGRAPHY.md for the mathematics.
"""

import numpy as np
from ase import Atoms
from numpy.typing import ArrayLike

MAX_LATTICE_INDEX = 100  # largest repeat of a lattice vector along a box axis
MAX_PREPARED_ATOMS = 500_000  # larger boxes are refused instead of exhausting memory


def check_finite_box(work: Atoms) -> None:
    """Reject insufficient vacuum; never resize or tile implicitly."""
    if np.any(work.pbc):
        return
    cell = np.asarray(work.cell)
    # The physical rotation helper may return a skewed cell when explicitly
    # requested. Only the calculation boundary requires an axis-aligned box.
    if not np.allclose(cell, np.diag(np.diag(cell)), atol=1e-9, rtol=0) or np.any(np.diag(cell) <= 0):
        raise ValueError(
            "Finite specimens require a positive axis-aligned calculation box; keep rotate_cell=False and add vacuum."
        )
    if not np.all(np.isfinite(work.positions)):
        raise ValueError("Specimen positions must be finite.")
    if np.any(work.positions < -1e-9) or np.any(work.positions > np.diag(cell) + 1e-9):
        raise ValueError(
            "Oriented finite specimen exceeds its calculation box. Expand the vacuum box before simulation."
        )


def check_slab(work: Atoms) -> None:
    """A specimen repeating in some directions only must repeat in x and y, with vacuum along z."""
    cell = np.asarray(work.cell)
    if (
        not np.array_equal(work.pbc, [True, True, False])
        or not np.allclose(cell[:2, 2], 0, atol=1e-8, rtol=0)
        or not np.allclose(cell[2, :2], 0, atol=1e-8, rtol=0)
        or cell[2, 2] <= 0
    ):
        raise ValueError(
            "Periodic slab orientation is not exactly representable: periodic directions must lie in xy and the "
            "nonperiodic vacuum vector along z. Use an aligned slab or an explicitly finite specimen."
        )
    # A sheet thicker than its vacuum vector would wrap onto itself.
    if len(work) and np.ptp(work.positions[:, 2]) > cell[2, 2] + 1e-9:
        raise ValueError("Periodic slab is thicker than its vacuum cell vector. Add vacuum along z before simulation.")


def rectangular_supercell(cell: ArrayLike, pbc: ArrayLike) -> np.ndarray | None:
    """Integer matrix ``P`` with ``P @ cell`` exactly rectangular along x, y and z.

    Returns ``None`` if there is none with indices up to ``MAX_LATTICE_INDEX``.
    A box axis e needs a lattice vector n @ cell parallel to it, so n must be
    proportional to ``e @ inverse(cell)``. The smallest integer multiple is found by
    trying denominators, and accepted only if the vector is parallel to 1e-8 Å.
    """
    cell, pbc = np.asarray(cell, float), np.asarray(pbc, bool)
    out = np.eye(3, dtype=int)
    inverse = np.linalg.inv(cell)
    for axis in range(3):
        if not pbc[axis]:
            continue  # the vacuum vector is used once, as it is
        ratio = inverse[axis] / inverse[axis][np.argmax(np.abs(inverse[axis]))]
        for scale in range(1, MAX_LATTICE_INDEX + 1):
            vector = np.rint(ratio * scale).astype(int)
            along = vector @ cell
            if abs(along[axis]) > 1e-6 and np.all(np.abs(np.delete(along, axis)) <= 1e-8):
                out[axis] = vector if along[axis] > 0 else -vector
                break
        else:
            return None
    return out


def exact_supercell(work: Atoms, matrix: np.ndarray) -> Atoms:
    """The atoms of ``matrix @ cell``, made only by adding lattice vectors.

    abTEM 1.1.0 moves atoms that lie within 0.01 Å of a face onto it when it makes
    such a cell, which changes distances. ASE's own supercell does not.
    """
    from ase.build import make_supercell

    source = work.copy()
    source.set_constraint()
    if np.linalg.det(matrix) * np.linalg.det(source.cell.array) < 0:
        raise ValueError("The supercell must be right-handed; simulation blocked.")
    if np.linalg.det(matrix) < 0:  # left-handed input cell: describe the same lattice with c reversed
        source.set_cell(source.cell.array * [[1], [1], [-1]], scale_atoms=False)
        matrix = matrix * [1, 1, -1]
    out = make_supercell(source, matrix, wrap=True)
    shift = (out.positions - np.tile(work.positions, (len(out) // len(work), 1))) @ np.linalg.inv(work.cell.array)
    if not np.allclose(shift, np.rint(shift), atol=1e-6, rtol=0):
        raise ValueError("The supercell moved atoms off their lattice positions; simulation blocked.")
    return out


def rectangular_repeat(work: Atoms) -> Atoms:
    """The oriented crystal or sheet ``work`` in its smallest exact rectangular box."""
    cell, pbc = np.asarray(work.cell), work.pbc.copy()
    if not np.all(pbc):
        check_slab(work)
    matrix = rectangular_supercell(cell, pbc)
    if matrix is None:
        raise ValueError(
            "Periodic orientation is not exactly representable by an axis-aligned commensurate cell within the "
            "bounded search. Simulation blocked to prevent affine strain; choose an exactly commensurate "
            "orientation or an explicitly finite specimen."
        )
    needed = round(abs(np.linalg.det(matrix))) * len(work)
    if needed > MAX_PREPARED_ATOMS:
        raise ValueError(
            f"This orientation repeats exactly only in a cell of {needed:,} atoms, beyond the bounded search; "
            "simulation blocked."
        )
    out = exact_supercell(work, matrix)
    diagonal = np.diag(np.diag(out.cell.array))
    if not np.allclose(out.cell.array, diagonal, atol=1e-8, rtol=0) or np.any(np.diag(diagonal) <= 0):
        raise ValueError("The prepared cell is not rectangular; simulation blocked.")
    integer_lattice = np.rint(out.cell.array @ np.linalg.inv(cell))
    if not np.allclose(integer_lattice @ cell, out.cell.array, atol=1e-8, rtol=0):
        raise ValueError("The cell cut is not an exact integer supercell of the oriented lattice; simulation blocked.")
    if not np.all(pbc) and (not np.array_equal(integer_lattice[2], [0, 0, 1]) or np.any(integer_lattice[:2, 2])):
        raise ValueError("abTEM preparation would replicate the nonperiodic vacuum direction; simulation blocked.")
    if len(out) != needed:
        raise ValueError("The commensurate cut changed the expected atom count; simulation blocked.")
    # Only round numerical zero terms; never scale positions.
    out.set_cell(diagonal, scale_atoms=False)
    out.set_pbc(pbc)
    return out
