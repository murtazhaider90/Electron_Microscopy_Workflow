"""From an abTEM measurement to counts, a picture, its record and its files.

Nothing here changes the physics: the array is cropped, scaled for display and
turned to match the specimen view. abTEM stores ``array[x, y]``; a picture is
``picture[row from the top, column]``.
"""

import json
import os
from collections.abc import Mapping
from typing import Any

import numpy as np
from numpy.typing import ArrayLike


def validate_dose(dose: float) -> float:
    """``dose`` [e/Å²] as a float; zero is allowed and gives zero counts."""
    try:
        if isinstance(dose, (bool, np.bool_)) or np.ndim(dose) != 0:
            raise ValueError("Dose must be a scalar number.")
        value = float(dose)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("Electron dose must be finite and nonnegative (electrons/Å²).") from exc
    if not np.isfinite(value) or value < 0:
        raise ValueError("Electron dose must be finite and nonnegative (electrons/Å²).")
    return value


def poisson_noise(measurement: Any, dose: float, rng: np.random.Generator) -> np.ndarray:
    """Electron counts per pixel with shot noise, for an abTEM image measurement.

    ``dose`` is in electrons/Å². The expected count per pixel is
    ``intensity * dose * pixel_area``; values are clipped non-negative before
    ``rng.poisson`` (which rejects negative lambda). Returns a plain float array
    in abTEM's order (x first); the measurement is not changed.
    """
    dose = validate_dose(dose)
    sx, sy = measurement.sampling
    pixel_area = float(sx) * float(sy)
    expected = np.asarray(measurement.array, dtype=float) * float(dose) * pixel_area
    expected = np.clip(expected, 0.0, None)
    return rng.poisson(expected).astype(float)


def safe_normalize(img: ArrayLike) -> np.ndarray:
    """Normalize to [0, 1] without dividing by zero on a flat image."""
    img = np.asarray(img, dtype=float)
    mn = float(img.min())
    mx = float(img.max())
    if mx > mn:
        return (img - mn) / (mx - mn)
    return np.zeros_like(img)


def abtem_array_to_ase_screen(array: ArrayLike) -> np.ndarray:
    """Convert an abTEM x-first array to a normal image matching ASE GUI.

    abTEM stores 2D arrays as ``array[x, y]`` and its documented projection
    convention differs from ASE's viewer.  A standard image array is
    ``image[row=y_from_top, col=x]``.  Transpose x/y and flip the vertical
    direction so saving/displaying with ordinary top-left image conventions
    preserves the same left/right and up/down orientation the user saw in
    ASE.

    This is a *presentation* transform only; it never changes the physics or
    the structure sent to abTEM.
    """
    arr = np.asarray(array)
    if arr.ndim != 2:
        raise ValueError("Expected a 2D abTEM array.")
    return np.flipud(arr.T).copy()


def center_crop(arr: np.ndarray, n: int) -> np.ndarray:
    """Center-crop a 2D array to n×n (return as-is if already smaller)."""
    h, w = arr.shape
    if n >= h and n >= w:
        return arr
    y0 = max(0, (h - n) // 2)
    x0 = max(0, (w - n) // 2)
    return arr[y0 : y0 + n, x0 : x0 + n]


def save_gray_png(img01: ArrayLike, path: str | os.PathLike) -> str:
    """Save a [0, 1] float image as 8-bit grayscale PNG; returns the library used.

    matplotlib's ``imsave`` writes the file without pyplot, so no window toolkit
    is involved. Pillow is used where matplotlib is not installed. A file that
    cannot be written raises the ``OSError`` of the operating system.
    """
    try:
        from matplotlib import image as mpimg
    except ImportError:
        from PIL import Image

        arr8 = np.clip(np.asarray(img01) * 255.0, 0, 255).astype(np.uint8)
        Image.fromarray(arr8).save(path)
        return "PIL"
    mpimg.imsave(path, img01, cmap="gray", vmin=0.0, vmax=1.0)
    return "matplotlib"


def save_with_record(img01: np.ndarray, output_file: str, metadata: dict) -> None:
    """Write the PNG and ``NAME.json`` next to it, and note its name in ``metadata``."""
    save_gray_png(img01, output_file)
    meta_path = os.path.splitext(output_file)[0] + ".json"
    with open(meta_path, "w") as fh:
        json.dump(metadata, fh, indent=2)
    metadata["metadata_file"] = os.path.basename(meta_path)


def grid_record(
    measurement: Any, img: np.ndarray, crop_origin: tuple[int, ...], requested_sampling: float, reciprocal: bool = False
) -> dict:
    """Pixel sizes and crop of ``img``, taken from the engine's measurement."""
    spacing = [float(v) for v in measurement.sampling]
    raw_shape = [int(v) for v in measurement.array.shape]
    # Raw crop dimensions remain x,y even for the subsequent screen transpose.
    crop_shape = [min(raw_shape[i] - crop_origin[i], img.shape[i]) for i in range(2)]
    result = {
        "requested_sampling_angstrom": float(requested_sampling),
        "sampling_semantics": "legacy_requested_real_space_sampling",
        "grid_control": "potential_gpts",
        "measurement_shape_xy": raw_shape,
        "crop_origin_xy_pixels": list(crop_origin),
        "crop_shape_xy": crop_shape,
        "measurement_axis_order": ["kx", "ky"] if reciprocal else ["x", "y"],
        "display_normalization": "min_max_to_0_1",
    }
    if reciprocal:
        result.update(
            reciprocal_sampling_inverse_angstrom=spacing,
            angular_sampling_mrad=[float(v) for v in measurement.angular_sampling],
            reciprocal_crop_extent_inverse_angstrom=[crop_shape[i] * spacing[i] for i in range(2)],
            reciprocal_crop_offset_inverse_angstrom=[
                float(measurement.offset[i]) + crop_origin[i] * spacing[i] for i in range(2)
            ],
        )
    else:
        result.update(
            actual_sampling_angstrom=spacing,
            pixel_area_angstrom2=float(np.prod(spacing)),
            field_of_view_angstrom=[crop_shape[i] * spacing[i] for i in range(2)],
        )
    return result


# Notes that also appear at the top level of a record, as in version 1. Physical
# PBC, cell, orientation and settings come from the calculation, never from notes.
DESCRIPTIVE_NOTES = (
    "orientation_source",
    "zone_axis_uvw",
    "plane_hkl",
    "nearest_zone_axis",
    "structure_source",
    "structure_database_id",
    "structure_formula",
)


def add_annotations(metadata: dict, extra_metadata: Mapping | None) -> None:
    """Add the caller's notes to a record under ``user_metadata``. In place."""
    if extra_metadata:
        annotations = dict(extra_metadata)
        metadata["user_metadata"] = annotations
        for key in DESCRIPTIVE_NOTES:
            if key in annotations:
                metadata[key] = annotations[key]
