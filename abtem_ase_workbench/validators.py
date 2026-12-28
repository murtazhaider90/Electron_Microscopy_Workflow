"""Checks before a run in the ASE window's plugin.

The Qt window and scripts use ``core.validation``, which checks a complete request.
The plugin has no request: its fields allow separate image and wave grids, a
sampling, and a sweep. So only these advisory checks are made here, and the limits
of physics and geometry are left to the backend, which both share.
"""

import numpy as np
from ase import Atoms


def validate_run(
    atoms: Atoms | None,
    *,
    kind: str = "image",
    have_abtem: bool = True,
    rotate_cell_effective: bool | None,
    image_size: int = 512,
    wave_resolution: int = 512,
    sampling: float = 0.05,
    sweep_total: int = 0,
) -> tuple[list[str], list[str]]:
    """``(errors, warnings)`` as sentences: errors stop the run, warnings ask first.

    Parameters
    ----------
    atoms : ase.Atoms or None
    kind : one of ``"image"``, ``"diffraction"``, ``"sweep"``, ``"preview"``.
    have_abtem : whether abTEM is importable (the caller already knows).
    rotate_cell_effective : the resolved rotate_cell choice (True / False /
        None for Auto); only used to warn about finite-particle mix-ups.
    image_size, wave_resolution, sampling : current grid/sampling settings.
    sweep_total : for ``kind="sweep"``, the number of combinations.
    """
    hard: list[str] = []
    soft: list[str] = []

    if not have_abtem:
        hard.append("abTEM is not installed (pip install abtem).")

    if atoms is None or len(atoms) == 0:
        hard.append("No structure is loaded.")
        return hard, soft

    if abs(np.linalg.det(atoms.cell.array)) < 1e-9:
        hard.append("The cell has zero volume — abTEM needs a valid box.")

    is_periodic = bool(np.any(atoms.pbc))
    if (not is_periodic) and rotate_cell_effective is True:
        soft.append(
            'Finite particle with "periodic crystal" rotation selected — '
            "this can tile copies. Consider Auto or Finite particle."
        )

    if atoms.pbc.tolist() == [True, True, False] and atoms.cell.lengths()[2] < 2.0:
        soft.append("2D slab has little/no vacuum along z.")

    if kind != "preview" and max(image_size, wave_resolution) > 2048:
        soft.append(
            f"Large grid ({image_size}×{image_size} / {wave_resolution} gpts) — this may be slow and memory-heavy."
        )
    if sampling > 0.3:
        soft.append(f"Sampling {sampling:.3g} Å/pixel is coarse — high angles may alias.")
    elif sampling < 0.01:
        soft.append(f"Sampling {sampling:.3g} Å/pixel is very fine — slow.")

    if kind == "diffraction" and not is_periodic:
        soft.append("Diffraction of a non-periodic structure gives a diffuse pattern rather than sharp spots.")

    if kind == "sweep" and sweep_total > 200:
        soft.append(f"Sweep will produce {sweep_total} images — this may take a long time.")

    return hard, soft


__all__ = ["validate_run"]
