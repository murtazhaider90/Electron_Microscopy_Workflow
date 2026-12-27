"""View matrices, crystal directions, and turning a copy of the atoms.

No Tk, no abTEM: only NumPy and ASE. The view matrix is the 3x3 matrix ``axes`` of
the ASE window: ``positions @ axes`` gives screen right, screen up and the beam
direction. abTEM's beam runs along +z, so turning the atoms with this matrix makes
the calculation see what was on screen. Lengths are in Å, angles in degrees.
"""

from functools import lru_cache
from itertools import product
from math import gcd

import numpy as np
from ase import Atoms
from numpy.typing import ArrayLike

from .cells import check_finite_box


def _norm(v):
    v = np.asarray(v, dtype=float)
    n = float(np.linalg.norm(v))
    if n < 1e-9:
        raise ValueError("direction has zero length")
    return v / n


def set_view_axes(direction_cart: ArrayLike) -> np.ndarray:
    """Build the ASE-GUI 3×3 view-axes matrix for a given beam direction.

    Column 2 of the returned matrix is the normalized beam direction. The
    matrix is a proper rotation (det = +1); a sensible screen-up is picked
    automatically.

    Raises
    ------
    ValueError
        If ``direction_cart`` has zero length.
    """
    z = _norm(direction_cart)
    up_ref = np.array([0.0, 1.0, 0.0])
    if abs(float(up_ref @ z)) > 0.99:
        up_ref = np.array([1.0, 0.0, 0.0])
    x = _norm(np.cross(up_ref, z))
    y = _norm(np.cross(z, x))
    return np.column_stack([x, y, z])


def zone_axis_direction(uvw: ArrayLike, cell: ArrayLike) -> np.ndarray:
    """Cartesian direction of a crystal zone axis [u v w].

    direction = ``[u, v, w] @ cell`` (cell rows are the lattice vectors a, b, c).
    """
    return np.asarray(uvw, dtype=float) @ np.asarray(cell, dtype=float)


def plane_normal_direction(hkl: ArrayLike, cell_reciprocal: ArrayLike) -> np.ndarray:
    """Cartesian direction of a plane normal (h k l) via the reciprocal cell.

    normal = ``[h, k, l] @ cell.reciprocal().array``. For non-cubic cells this
    is NOT the same as ``[hkl] @ cell``.
    """
    return np.asarray(hkl, dtype=float) @ np.asarray(cell_reciprocal, dtype=float)


@lru_cache(maxsize=16)
def _reduced_triples(limit):
    found: dict[tuple[int, int, int], None] = {}  # a dictionary keeps the order of discovery
    for triple in product(range(-limit, limit + 1), repeat=3):
        if any(triple):
            divisor = gcd(*triple)
            first = next(index for index in triple if index)
            sign = -1 if first < 0 else 1
            u, v, w = (sign * index // divisor for index in triple)
            found[u, v, w] = None
    return tuple(found)


def reduced_triples(max_index: int) -> list[tuple[int, int, int]]:
    """All gcd-reduced, sign-canonical [uvw] triples with |u|,|v|,|w| ≤ N."""
    return list(_reduced_triples(int(max_index)))


def nearest_zone_axis(
    beam_cart: ArrayLike, cell: ArrayLike, max_index: int = 4
) -> tuple[tuple[int, int, int], float] | tuple[None, None]:
    """Return (best [uvw], angle_deg) for the integer triple whose crystal
    direction best matches a Cartesian beam direction (sign-flip insensitive).

    Returns ``(None, None)`` if ``beam_cart`` or the whole cell has zero length.
    """
    beam = np.asarray(beam_cart, dtype=float)
    bn = float(np.linalg.norm(beam))
    if bn < 1e-12:
        return None, None
    beam = beam / bn
    cell = np.asarray(cell, dtype=float)
    best, best_ang = (0, 0, 0), 1e9
    for tri in _reduced_triples(int(max_index)):
        d = np.array(tri, dtype=float) @ cell
        nd = float(np.linalg.norm(d))
        if nd < 1e-12:
            continue
        cos = abs(float((d / nd) @ beam))
        cos = max(-1.0, min(1.0, cos))
        ang = float(np.degrees(np.arccos(cos)))
        if ang < best_ang:
            best_ang, best = ang, tri
    return (best, best_ang) if any(best) else (None, None)


def validated_view_axes(view_axes: ArrayLike) -> np.ndarray:
    """Return ``view_axes`` as a validated proper 3x3 rotation matrix.

    ASE GUI stores its current camera/view orientation in ``gui.axes`` and
    projects Cartesian row-vectors with ``positions @ gui.axes``.  The GUI
    matrix should therefore be orthonormal with determinant +1.  Rejecting a
    malformed matrix here is substantially safer than silently feeding a
    shear/reflection into the simulation geometry.
    """
    axes = np.asarray(view_axes, dtype=float)
    if axes.shape != (3, 3):
        raise ValueError("ASE view matrix must have shape (3, 3).")
    if not np.all(np.isfinite(axes)):
        raise ValueError("ASE view matrix contains non-finite values.")
    if not np.allclose(axes.T @ axes, np.eye(3), atol=1e-6, rtol=0.0):
        raise ValueError("ASE view matrix is not orthonormal.")
    det = float(np.linalg.det(axes))
    if not np.isclose(det, 1.0, atol=1e-6, rtol=0.0):
        raise ValueError("ASE view matrix must be a right-handed rotation (determinant +1).")
    return axes.copy()


def resolve_rotate_cell(atoms: Atoms, rotate_cell: bool | None) -> bool:
    """Resolve the rotate_cell policy (single source of truth).

    ``None`` -> Auto: rotate the cell only for periodic structures. A finite
    particle / cluster / nanoparticle (no PBC) keeps its vacuum box fixed so
    abTEM does not tile skewed periodic copies. Explicit True/False overrides.
    Returns a plain ``bool``.
    """
    if rotate_cell is None:
        return bool(np.any(atoms.pbc))
    return bool(rotate_cell)


def rotation_mode_name(rotate_cell_bool: bool) -> str:
    """Name of the rotation policy in a result's record."""
    return "periodic_crystal" if rotate_cell_bool else "finite_particle"


def apply_view_rotation(
    atoms: Atoms, view_axes: ArrayLike, recenter: bool = True, rotate_cell: bool | None = None
) -> Atoms:
    """Orient a copied structure using ASE GUI's *exact* current view matrix.

    This is the canonical ASE -> abTEM adapter.  ASE draws/project coordinates
    using ``positions @ gui.axes``.  abTEM propagates along +z, so applying the
    very same matrix to the copied atom coordinates makes the simulation x/y
    projection equal to ASE's current x/y projection, without reconstructing
    the orientation through Euler angles.

    The chemistry/species does not matter; this transform is universal.  The
    only policy branch concerns the simulation cell:

    * finite particle (``rotate_cell=False``): transform atoms only, preserve
      the original vacuum box/PBC, then recenter and reject insufficient boxes;
    * periodic crystal/slab (``rotate_cell=True``): transform both atoms and
      lattice vectors by the same matrix.

    The input ``atoms`` is never mutated.
    """
    axes = validated_view_axes(view_axes)
    work = atoms.copy()
    rotate_cell = resolve_rotate_cell(work, rotate_cell)

    original_cell = work.cell.copy()
    original_pbc = work.pbc.copy()

    # ASE uses row-vector coordinates and displays X @ axes.  Keep exactly
    # that convention here so the transformed structure is the ASE view made
    # physical under abTEM's fixed +z beam.
    # Constraints (fixed atoms) are for relaxation and must not stop the rotation.
    work.set_positions(np.asarray(work.get_positions(), dtype=float) @ axes, apply_constraint=False)

    if rotate_cell:
        work.set_cell(np.asarray(original_cell.array, dtype=float) @ axes, scale_atoms=False)
    else:
        # Finite-particle anti-tiling rule: the vacuum box is not a specimen
        # orientation and must remain fixed/orthogonal.
        work.set_cell(original_cell, scale_atoms=False)
        work.set_pbc(original_pbc)

    if recenter:
        work.center()
        if not rotate_cell and not np.any(work.pbc):
            check_finite_box(work)
    return work


def apply_xyz_rotation(
    atoms: Atoms, x_deg: float, y_deg: float, z_deg: float, recenter: bool = True, rotate_cell: bool | None = None
) -> Atoms:
    """Legacy helper: rotate a copied structure in fixed X -> Y -> Z order.

    ``rotate_cell`` policy (single source of truth via :func:`resolve_rotate_cell`):
      * None  -> Auto: rotate the cell for periodic crystals, keep the vacuum
                 box fixed for finite particles.
      * True  -> rotate atoms and cell together (periodic crystal).
      * False -> rotate atoms only; the original orthogonal vacuum/simulation
                 box and PBC are restored so a finite particle stays a single
                 particle in one fixed box (fixes the tiled-copies bug).

    New ASE-GUI runs use :func:`apply_view_rotation` with the exact ``gui.axes``
    matrix instead; this function remains for backwards-compatible scripts and
    explicit Euler workflows. The input ``atoms`` is never mutated.
    """
    work = atoms.copy()
    rotate_cell = resolve_rotate_cell(work, rotate_cell)

    original_cell = work.cell.copy()
    original_pbc = work.pbc.copy()

    work.rotate(float(x_deg), "x", rotate_cell=rotate_cell)
    work.rotate(float(y_deg), "y", rotate_cell=rotate_cell)
    work.rotate(float(z_deg), "z", rotate_cell=rotate_cell)

    # For particles, keep the original orthogonal vacuum/simulation box.
    if not rotate_cell:
        work.set_cell(original_cell, scale_atoms=False)
        work.set_pbc(original_pbc)

    if recenter:
        work.center()
        if not rotate_cell and not np.any(work.pbc):
            check_finite_box(work)
    return work


__all__ = [
    "set_view_axes",
    "zone_axis_direction",
    "plane_normal_direction",
    "reduced_triples",
    "nearest_zone_axis",
    "validated_view_axes",
    "resolve_rotate_cell",
    "rotation_mode_name",
    "apply_view_rotation",
    "apply_xyz_rotation",
]
