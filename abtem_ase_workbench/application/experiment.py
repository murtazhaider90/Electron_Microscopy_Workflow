"""Experimental images next to simulations: reading, calibration, alignment and profiles.

Nothing here needs a GUI and nothing modifies its inputs. Arrays are indexed
``[row, column]`` with row 0 at the top. Points are ``(column, row)`` measured
at pixel centres. Physical axes point right and up, so a positive rotation is
counter-clockwise on screen.

"Simulation units" are Å for TEM images and 1/Å for diffraction patterns.
This module makes pictures easier to compare by eye, with normalised values. For numbers use
:mod:`.measured` (raw data and their history), :mod:`.registration` and :mod:`.analysis`.
"""

import hashlib
import json
import math
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from scipy import ndimage

from ..core.errors import WorkbenchError

COMPARISON_SCHEMA = 1
READABLE = (".png", ".jpg", ".jpeg", ".tif", ".tiff")
MICROSCOPE_FORMATS = (".dm3", ".dm4", ".mrc", ".mrcs", ".ser", ".emi", ".emd", ".tvips", ".hspy")
PRINT_RESOLUTION_NM = 1e4  # 10 µm or more per pixel is a printer setting, not a magnification


def _read_only(array):
    array = np.asarray(array)
    array.setflags(write=False)
    return array


# ------------------------------------------------------------------ reading
@dataclass(frozen=True, eq=False)
class ExperimentImage:
    """A detached, read-only experimental image.

    ``pixel_nm`` is nm per pixel for an image and 1/nm per pixel for a
    diffraction pattern, or ``None`` when unknown.
    """

    array: np.ndarray
    path: str = ""
    pixel_nm: float | None = None
    calibration_source: str = "unknown"  # entered | from file | fitted (to a simulation) | unknown
    notes: tuple = ()

    def __post_init__(self):
        if self.calibration_source not in ("entered", "from file", "fitted", "unknown"):
            raise ValueError("Unknown calibration source.")
        if self.array.flags.writeable:
            object.__setattr__(self, "array", _read_only(np.array(self.array, copy=True)))

    def with_calibration(self, pixel_nm, source="entered"):
        """Copy with another pixel size; ``None`` or 0 means unknown."""
        if not pixel_nm:
            return replace(self, pixel_nm=None, calibration_source="unknown")
        if not (math.isfinite(pixel_nm) and pixel_nm > 0):
            raise WorkbenchError("bad_calibration", "The pixel size must be greater than zero.")
        return replace(self, pixel_nm=float(pixel_nm), calibration_source=source)


def _tiff_pixel_nm(image):
    """Pixel size from TIFF resolution tags, only if they carry a real length unit."""
    tags = getattr(image, "tag_v2", None)
    if tags is None:
        return None
    unit_nm = {2: 2.54e7, 3: 1e7}.get(tags.get(296, 2))  # inch is the TIFF default
    try:
        x, y = float(tags[282]), float(tags[283])
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return None
    if unit_nm is None or not (math.isfinite(x) and math.isfinite(y) and x > 0 and y > 0):
        return None
    if abs(x - y) > 1e-3 * x or unit_nm / x >= PRINT_RESOLUTION_NM:
        return None
    return unit_nm / x


def load_experiment(path, reciprocal=False):
    """Read a PNG, JPEG or TIFF as luminance values without rescaling them.

    A pixel size stored in a TIFF is kept as "from file"; it is not verified.
    Pass ``reciprocal=True`` for a diffraction pattern, where such a length
    has no meaning and is ignored.
    """
    from PIL import Image, ImageOps, UnidentifiedImageError

    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in MICROSCOPE_FORMATS:
        raise WorkbenchError(
            "unsupported_image",
            f"{suffix[1:].upper()} files cannot be opened here.",
            "Export the image as TIFF from your microscope software, then open the TIFF.",
        )
    if suffix not in READABLE:
        raise WorkbenchError(
            "unsupported_image", f"“{path.name}” is not a supported image type.", "Open a TIFF, PNG or JPEG file."
        )
    notes = []
    try:
        with Image.open(path) as image:
            pixel = None if reciprocal else _tiff_pixel_nm(image)
            if (frames := getattr(image, "n_frames", 1)) > 1:
                notes.append(f"Only the first of {frames} images in the file is used.")
            image.load()
            image = ImageOps.exif_transpose(image)
            if image.mode in ("P", "PA", "CMYK", "YCbCr", "LAB", "HSV", "RGBA", "RGBX", "RGBa"):
                image = image.convert("RGB")
            elif image.mode in ("1", "LA", "La"):
                image = image.convert("L")
            data = np.asarray(image)
    except FileNotFoundError as exc:
        raise WorkbenchError("missing_file", f"“{path.name}” no longer exists.", "Choose another file.") from exc
    except Image.DecompressionBombError as exc:
        raise WorkbenchError(
            "image_too_large", f"“{path.name}” is too large to open.", "Crop or bin the image first."
        ) from exc
    except (UnidentifiedImageError, OSError, ValueError, SyntaxError, TypeError, KeyError) as exc:
        raise WorkbenchError(
            "bad_image",
            f"“{path.name}” could not be read.",
            "The file may be damaged or use an unusual variant. Export it again as TIFF or PNG.",
        ) from exc
    # float32 is exact for 8-bit, 16-bit and 32-bit float files; 32-bit integers need float64.
    data = np.array(data, dtype=np.float64 if data.dtype.kind in "iu" and data.dtype.itemsize > 2 else np.float32)
    if data.ndim == 3:
        data = data[..., :3] @ np.array([0.299, 0.587, 0.114], dtype=data.dtype)
        notes.append("Colour was converted to brightness.")
    if data.ndim != 2 or min(data.shape) < 2:
        raise WorkbenchError("bad_image", f"“{path.name}” is not a two-dimensional image.", "Choose another file.")
    finite = np.isfinite(data)
    if not finite.all():
        if not finite.any():
            raise WorkbenchError("bad_image", f"“{path.name}” contains no valid pixel values.", "Choose another file.")
        data[~finite] = data[finite].min()
        notes.append("Invalid pixel values were replaced by the darkest value.")
    return ExperimentImage(_read_only(data), str(path), pixel, "from file" if pixel else "unknown", tuple(notes))


# -------------------------------------------------------------- calibration
def pixel_in_simulation_units(pixel_nm, mode):
    """nm → Å for an image, 1/nm → 1/Å for a diffraction pattern."""
    return pixel_nm * (0.1 if mode == "diffraction" else 10.0)


def fit_pixel(experiment_shape, shape, pixel_size):
    """Pixel size that makes an uncalibrated image just fit the simulation frame."""
    return min(shape[1] * pixel_size[0] / experiment_shape[1], shape[0] * pixel_size[1] / experiment_shape[0])


@dataclass(frozen=True)
class DiffractionCalibration:
    """Where zero spatial frequency lies in a displayed pattern, and its scale.

    Spatial frequency is ``|g| = 1/d`` (no factor of 2π), as used by abTEM.
    """

    centre: tuple  # (column, row) of g = 0
    spacing: tuple  # 1/Å per pixel (horizontal, vertical)
    mrad_per_inverse_angstrom: float | None

    @classmethod
    def from_result(cls, result):
        """Read the calibration stored by the engine, or ``None`` if incomplete.

        The stored offset is the frequency of the first kept (kx, ky) sample.
        The display puts kx along columns and reverses ky, so the last ky
        sample is the top row.
        """
        data = result.metadata
        spacing = data.get("reciprocal_sampling_inverse_angstrom")
        zero = data.get("zero_angle_index")  # convergent-beam patterns: index of the undeflected direction
        if zero and spacing and result.is_reciprocal:
            angular = data.get("angular_sampling_mrad")
            return cls(
                centre=(float(zero[0]), result.image.shape[0] - 1 - float(zero[1])),
                spacing=(float(spacing[0]), float(spacing[1])),
                mrad_per_inverse_angstrom=float(angular[0] / spacing[0]) if angular else None,
            )
        offset = data.get("reciprocal_crop_offset_inverse_angstrom")
        if not spacing or not offset or list(data.get("returned_axis_order", ())) != ["ky_down", "kx"]:
            return None
        rows = result.image.shape[0]
        centre = (-offset[0] / spacing[0], (rows - 1) + offset[1] / spacing[1])
        angular = data.get("angular_sampling_mrad")
        return cls(
            centre=tuple(round(float(v), 9) for v in centre),
            spacing=(float(spacing[0]), float(spacing[1])),
            mrad_per_inverse_angstrom=float(angular[0] / spacing[0]) if angular else None,
        )

    def at(self, column, row):
        """``(gx, gy, |g|, d, mrad)``; ``d`` is infinite at the centre."""
        gx = (column - self.centre[0]) * self.spacing[0]
        gy = (self.centre[1] - row) * self.spacing[1]
        g = math.hypot(gx, gy)
        angle = None if self.mrad_per_inverse_angstrom is None else g * self.mrad_per_inverse_angstrom
        return gx, gy, g, (1 / g if g > 1e-9 else math.inf), angle


def nice_length(longest):
    """Largest of 1, 2 or 5 × 10ⁿ that does not exceed ``longest``."""
    if not (math.isfinite(longest) and longest > 0):
        return 0.0
    power = 10.0 ** math.floor(math.log10(longest))
    for factor in (5, 2, 1):
        if factor * power <= longest * (1 + 1e-9):
            return float(f"{factor * power:.6g}")
    return float(f"{power / 2:.6g}")


def format_length(value, unit="Å", digits=3):
    """Å up to 10 Å, nm above; reciprocal lengths read Å⁻¹, as "1 1/Å" looks like 11."""
    if unit == "Å" and abs(value) >= 10:
        value, unit = value / 10, "nm"
    unit = "Å⁻¹" if unit == "1/Å" else unit
    return f"{value:.{digits}g} {unit}"


# ---------------------------------------------------------------- alignment
@dataclass(frozen=True)
class Alignment:
    """How the experiment is laid over the simulation. Shifts are in simulation units.

    The experiment is turned about ``centre`` (column, row; the middle of the
    image if ``None``), which lands on the middle of the simulated image or on
    the central beam of the simulated pattern, and is then shifted.
    """

    shift_right: float = 0.0
    shift_up: float = 0.0
    rotation_deg: float = 0.0
    mirror: bool = False
    centre: tuple | None = None

    def matrix(self):
        angle = math.radians(self.rotation_deg)
        c, s = math.cos(angle), math.sin(angle)
        return np.array([[c, -s], [s, c]]) @ np.diag([-1.0 if self.mirror else 1.0, 1.0])


def image_centre(shape):
    return ((shape[1] - 1) / 2, (shape[0] - 1) / 2)


def resample_to_frame(array, alignment, shape, pixel_size, experiment_pixel, anchor=None):
    """Draw ``array`` in another pixel frame. Returns ``(new_array, record)``.

    ``pixel_size`` is the (width, height) of a frame pixel and
    ``experiment_pixel`` the size of an experiment pixel, both in simulation
    units. ``anchor`` is the frame point that receives the experiment's centre.
    Pixels outside the experiment are NaN. ``array`` is never modified.
    """
    anchor = image_centre(shape) if anchor is None else tuple(anchor)
    centre = image_centre(array.shape) if alignment.centre is None else tuple(alignment.centre)
    width, height = pixel_size
    if not all(math.isfinite(v) and v > 0 for v in (width, height, experiment_pixel)):
        raise WorkbenchError("bad_calibration", "The pixel size must be greater than zero.")
    # (right, up) position of frame index (row, column), undone through shift, turn and mirror.
    to_position = np.array([[0.0, width], [-height, 0.0]])
    origin = np.array([-width * anchor[0] - alignment.shift_right, height * anchor[1] - alignment.shift_up])
    # Average whole blocks of pixels first: fast, and it prevents aliasing when shrinking.
    reduction = min(width, height) / experiment_pixel
    if reduction > max(array.shape):
        raise WorkbenchError(
            "pixel_too_small",
            "With this pixel size the experimental image would be smaller than one pixel of the simulation.",
            "Check the pixel size and its unit.",
        )
    binning = max(1, min(int(reduction + 1e-9), min(array.shape) // 2))
    source, step = array, experiment_pixel * binning
    if binning > 1 and min(array.shape) >= 2 * binning:
        rows, columns = (n // binning for n in array.shape)
        source = array[: rows * binning, : columns * binning].reshape(rows, binning, columns, binning).mean(axis=(1, 3))
    else:
        binning, step = 1, experiment_pixel
    start = [(c - (binning - 1) / 2) / binning for c in (centre[1], centre[0])]  # centre in averaged pixels
    to_index = np.array([[0.0, -1.0], [1.0, 0.0]]) / step
    undo = to_index @ np.linalg.inv(alignment.matrix())
    # Rounding removes 1e-16 noise that would push exact edge pixels outside.
    matrix = np.round(undo @ to_position, 12)
    offset = np.round(undo @ origin + np.array(start), 9)
    ratio = min(width, height) / step
    blur = 0.5 * math.sqrt(ratio**2 - 1) if ratio > 1.1 else 0.0
    if blur:
        source = ndimage.gaussian_filter(source, blur, mode="nearest")
    out = ndimage.affine_transform(
        source, matrix, offset, output_shape=tuple(shape), output=float, order=1, mode="constant", cval=np.nan
    )
    record = {
        **asdict(alignment),
        "centre": list(centre),
        "anchor_column_row": list(anchor),
        "frame_shape": [int(v) for v in shape],
        "frame_pixel_size": [float(width), float(height)],
        "experiment_pixel_size": float(experiment_pixel),
        "interpolation": "bilinear",
        "averaged_block_pixels": binning,
        "smoothing_sigma_blocks": blur,
        "order": "mirror left-right, rotate counter-clockwise, shift",
    }
    return out, record


def experiment_frame(shape, alignment, experiment_pixel, max_side=2048):
    """Smallest frame showing the whole aligned experiment: ``(shape, pixel, anchor)``.

    Keeps the experiment's own sampling unless that would exceed ``max_side``.
    """
    centre = image_centre(shape) if alignment.centre is None else alignment.centre
    corners = np.array([[(c - centre[0]), (centre[1] - r)] for c in (0, shape[1] - 1) for r in (0, shape[0] - 1)])
    placed = np.round(corners @ alignment.matrix().T, 9)
    low, high = placed.min(axis=0), placed.max(axis=0)
    reduction = max(1.0, (high - low + 1).max() / max_side)
    size = np.floor(np.round((high - low) / reduction, 9)).astype(int) + 1
    # The anchor is where the simulation's origin falls: the opposite of the shift.
    pixel = experiment_pixel * reduction
    anchor = (
        float(-low[0] / reduction - alignment.shift_right / pixel),
        float(high[1] / reduction + alignment.shift_up / pixel),
    )
    return (int(size[1]), int(size[0])), (pixel, pixel), anchor


# ------------------------------------------------------------------ display
def compress_brightness(array, decades=4.0):
    """Logarithmic display: the maximum maps to 1 and ``decades`` below it to 0.

    For looking at weak and strong spots together. It returns display values;
    the linear data stays the result. NaN stays NaN.
    """
    array = np.asarray(array, float)
    finite = array[np.isfinite(array)]
    top = float(finite.max()) if finite.size else 0.0
    if top <= 0:
        return np.where(np.isfinite(array), 0.0, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        logs = np.log10(np.where(array > 0, array, np.where(np.isfinite(array), 0.0, np.nan)) / top)
    return np.clip(1.0 + logs / decades, 0.0, 1.0)


def reduce_keeping_peaks(array, shape):
    """Shrink to ``shape`` taking the brightest value of each block, so single-pixel spots survive."""
    for axis in (0, 1):
        size, target = array.shape[axis], min(array.shape[axis], max(1, int(shape[axis])))
        if target < size:
            array = np.maximum.reduceat(array, np.arange(target) * size // target, axis=axis)
    return array


def auto_limits(array, mode="tem"):
    """Contrast limits ignoring the few most extreme pixels.

    Diffraction spots fill a tiny part of a pattern, so its upper limit never
    drops below a tenth of the full range.
    """
    values = array[np.isfinite(array)]
    if values.size == 0:
        return 0.0, 1.0
    low, high = float(values.min()), float(values.max())
    if mode == "diffraction":
        return low, max(float(np.percentile(values, 99.9)), low + 0.1 * (high - low))
    a, b = (float(v) for v in np.percentile(values, (0.5, 99.5)))
    return (a, b) if b > a else (low, high)


def apply_limits(array, low, high):
    """Map ``low..high`` to 0..1 for display. NaN stays NaN."""
    if not high > low:
        high = low + 1e-12
    return np.clip((np.asarray(array, float) - low) / (high - low), 0.0, 1.0)


def blend(simulation, experiment, opacity):
    """Overlay two display images; where there is no experiment, only the simulation shows."""
    opacity = min(1.0, max(0.0, float(opacity)))
    mixed = (1 - opacity) * simulation + opacity * experiment
    return np.where(np.isfinite(experiment), mixed, simulation)


def line_profile(array, start, end, pixel_size=None):
    """Bilinear values along a line between two ``(column, row)`` points.

    Returns ``(distance, values)``. Distance is in the units of ``pixel_size``,
    or in pixels without it. Points outside the image are NaN.
    """
    steps = max(2, math.ceil(math.hypot(end[0] - start[0], end[1] - start[1])) + 1)
    t = np.linspace(0.0, 1.0, steps)
    columns, rows = (start[i] + t * (end[i] - start[i]) for i in (0, 1))
    width, height = pixel_size or (1.0, 1.0)
    length = math.hypot((end[0] - start[0]) * width, (end[1] - start[1]) * height)
    values = ndimage.map_coordinates(np.asarray(array, float), [rows, columns], order=1, mode="constant", cval=np.nan)
    return t * length, values


# ------------------------------------------------------------------- record
def comparison_record(result, experiment, transform, *, calibrated, contrast, view, profile=None):
    """JSON-safe description that lets someone repeat a comparison by hand."""
    request = result.request
    unit = "1/nm per pixel" if result.is_reciprocal else "nm per pixel"
    return {
        "format": "emw-comparison",
        "schema": COMPARISON_SCHEMA,
        "simulation": {
            "request_id": request.request_id,
            "mode": request.mode,
            "channel": result.channel,
            "label": request.label,
            "specimen_checksum_sha256": request.specimen.checksum,
            "started_utc": result.started,
            "shape": list(result.image.shape),
            "pixel_size": list(result.pixel_size) if result.pixel_size else None,
            "unit": result.unit,
        },
        "experiment": {
            "path": experiment.path,
            "shape": list(experiment.array.shape),
            "values_sha256": hashlib.sha256(experiment.array.tobytes()).hexdigest(),
            "pixel_size": experiment.pixel_nm,
            "pixel_size_unit": unit,
            "calibration_source": experiment.calibration_source,
            "notes": list(experiment.notes),
        },
        "transform": {
            **transform,
            "applied_to": "a copy of the experiment",
            "length_unit": result.unit,
            "scale_source": "pixel sizes" if calibrated else "fitted to the frame, uncalibrated",
        },
        "contrast": contrast,
        "view": view,
        "line_profile": profile,
        "note": "Contrast and line profile describe the display, where simulated values run from 0 to 1. "
        "Numbers under “measurement” use unscaled values.",
    }


def save_comparison_record(record, path):
    path = Path(path)
    path.write_text(json.dumps(record, indent=2, allow_nan=False, ensure_ascii=False), encoding="utf-8")
    return path


def load_comparison_record(path):
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        valid = data["format"] == "emw-comparison" and data["schema"] <= COMPARISON_SCHEMA
    except (OSError, ValueError, KeyError, TypeError, RecursionError) as exc:
        raise WorkbenchError(
            "bad_file", f"“{Path(path).name}” could not be opened.", "Choose a comparison saved by this program."
        ) from exc
    if not valid:
        raise WorkbenchError(
            "bad_file",
            f"“{Path(path).name}” is not a comparison this version can read.",
            "Update Electron Microscopy Workbench, or choose another file.",
        )
    return data


def alignment_from_record(record):
    """The :class:`Alignment` stored in a comparison."""
    t = record["transform"]
    return Alignment(t["shift_right"], t["shift_up"], t["rotation_deg"], t["mirror"], tuple(t["centre"]))


def free_stem(folder, stem, endings):
    """``stem``, or ``stem_2``, ``stem_3``… so that no ``stem + ending`` exists yet."""
    folder, name, number = Path(folder), stem, 1
    while any((folder / f"{name}{ending}").exists() for ending in endings):
        number += 1
        name = f"{stem}_{number}"
    return name
