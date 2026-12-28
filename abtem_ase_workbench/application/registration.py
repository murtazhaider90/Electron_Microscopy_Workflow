"""Calibration and image registration, with the transformation written out.

A registration returns a 3 x 3 matrix that turns a point ``(column, row, 1)`` of the reference picture
into the point ``(column, row, 1)`` of the measured picture that shows the same thing. Points are
measured at pixel centres, row 0 is the top. Angles are positive counter-clockwise on screen.

A high correlation does not prove that a registration is unique: a periodic image fits equally well
after a shift by any lattice vector.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
from numpy import fft
from scipy import ndimage, optimize

from ..core.errors import WorkbenchError
from .measured import Calibration, ProcessedData

MODELS = {"translation": 2, "rigid": 3, "similarity": 4, "affine": 6}
_ORDERS = {"nearest": 0, "bilinear": 1, "cubic": 3}


# ---------------------------------------------------------------- transforms
def matrix_from(shift_right_px=0.0, shift_down_px=0.0, rotation_deg=0.0, scale=1.0, about=(0.0, 0.0)) -> np.ndarray:
    """Matrix of a turn (counter-clockwise on screen) and magnification about ``about``, then a shift."""
    angle = math.radians(rotation_deg)
    c, s = scale * math.cos(angle), scale * math.sin(angle)
    linear = np.array([[c, s], [-s, c]])  # rows point down, so the signs differ from the usual matrix
    centre = np.asarray(about, float)
    out = np.eye(3)
    out[:2, :2] = linear
    out[:2, 2] = centre - linear @ centre + (shift_right_px, shift_down_px)
    return out


def describe_matrix(matrix: np.ndarray, about=(0.0, 0.0)) -> dict[str, float]:
    """Rotation [°], scale, shear and the shift [px] of the point ``about``.

    ``scale`` is the square root of the area ratio. ``shear`` is the difference of the two principal
    magnifications divided by their mean; it is zero for a turn with magnification.
    """
    linear = matrix[:2, :2]
    u, sizes, vt = np.linalg.svd(linear)
    turn = u @ np.diag([1, np.sign(np.linalg.det(linear))]) @ vt
    centre = np.asarray(about, float)
    shift = linear @ centre + matrix[:2, 2] - centre
    return {
        "shift_right_px": float(shift[0]),
        "shift_down_px": float(shift[1]),
        "rotation_deg": math.degrees(math.atan2(turn[0, 1], turn[0, 0])),
        "scale": float(math.sqrt(sizes[0] * sizes[1])),
        "shear": float(2 * (sizes[0] - sizes[1]) / (sizes[0] + sizes[1])),
    }


def resample(image: np.ndarray, matrix: np.ndarray, shape: tuple[int, int], interpolation="bilinear") -> np.ndarray:
    """Draw ``image`` in the frame of the reference. Points outside it, or beside an invalid pixel, are NaN."""
    image = np.asarray(image, float)
    swap = np.array([[0, 1], [1, 0]])  # (column, row) to (row, column)
    linear, offset = swap @ matrix[:2, :2] @ swap, swap @ matrix[:2, 2]
    valid = np.isfinite(image)
    order = _ORDERS[interpolation]
    # Rounding keeps a point that lies on the border, except for a 1e-13 error, inside the image.
    options = {"offset": np.round(offset, 9), "output_shape": tuple(shape), "mode": "constant"}
    linear = np.round(linear, 12)
    filled = image if valid.all() else np.where(valid, image, 0.0)
    out = ndimage.affine_transform(filled, linear, order=order, cval=np.nan if order < 2 else 0.0, **options)
    if order >= 2 or not valid.all():
        inside = ndimage.affine_transform(valid.astype(float), linear, order=min(order, 1), cval=0.0, **options)
        out[inside < 1 - 1e-9] = np.nan
    return out


def resample_measured(data: ProcessedData, matrix, shape, calibration: Calibration, interpolation="bilinear"):
    """:func:`resample` as a recorded step. ``calibration`` is that of the reference frame."""
    return data.apply(
        "resample",
        resample(data.array, np.asarray(matrix, float), shape, interpolation),
        calibration=calibration,
        matrix_reference_to_measured=np.asarray(matrix, float),
        shape=list(shape),
        interpolation=interpolation,
    )


# --------------------------------------------------------------- correlation
def correlation(a: np.ndarray, b: np.ndarray) -> float:
    """Normalised cross-correlation (Pearson) of the pixels that are valid in both. 0 for a flat image."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    valid = np.isfinite(a) & np.isfinite(b)
    if np.count_nonzero(valid) < 3:
        return 0.0
    x, y = a[valid] - a[valid].mean(), b[valid] - b[valid].mean()
    size = math.sqrt(float(x @ x) * float(y @ y))
    return float(x @ y) / size if size > 0 else 0.0


@dataclass(frozen=True)
class Shift:
    """How far the measured picture is moved to the right and down from the reference, in pixels."""

    right_px: float
    down_px: float
    peak: float  # height of the correlation peak: 1 for identical images
    second_peak: float  # next independent peak; close to ``peak`` means that the shift is ambiguous


def _prepared(image: np.ndarray, window: bool) -> np.ndarray:
    image = np.asarray(image, float)
    valid = np.isfinite(image)
    if not valid.any():
        raise WorkbenchError("no_overlap", "The image has no valid pixels.")
    out = np.where(valid, image, image[valid].mean())
    out = out - out.mean()
    if window:
        out = out * np.outer(np.hanning(out.shape[0] + 2)[1:-1], np.hanning(out.shape[1] + 2)[1:-1])
    return out


def find_shift(
    reference: np.ndarray, measured: np.ndarray, method="phase", upsampling=100, window=True, largest_px=None
) -> Shift:
    """Translation from the peak of a correlation, refined by an upsampled Fourier sum.

    ``method="phase"`` keeps only phases (sharp peak, for images with many different features);
    ``"cross"`` weights by amplitude (for noisy lattice images). ``largest_px`` limits the search.
    The refinement is that of Guizar-Sicairos et al., Opt. Lett. 33, 156 (2008).
    """
    if np.shape(reference) != np.shape(measured):
        raise WorkbenchError("shape_mismatch", "Both images must have the same number of pixels.", "Resample one.")
    if method not in ("phase", "cross"):
        raise ValueError("method must be 'phase' or 'cross'")
    a, b = (fft.fft2(_prepared(v, window)) for v in (reference, measured))
    product = b * a.conj()
    size = np.abs(product)
    if not size.max() > 0:
        raise WorkbenchError("flat_image", "An image without contrast cannot be aligned.")
    norm = 1.0
    if method == "phase":
        product = np.where(size > 1e-12 * size.max(), product / np.where(size > 0, size, 1), 0)
        norm = float(np.count_nonzero(product))
    else:
        norm = math.sqrt(float(np.sum(np.abs(a) ** 2)) * float(np.sum(np.abs(b) ** 2)))
    surface = np.real(fft.ifft2(product)) * product.size / norm
    rows, columns = (np.round(fft.fftfreq(n) * n) for n in surface.shape)
    if largest_px is not None:
        surface = np.where(np.hypot(rows[:, None], columns[None]) <= largest_px, surface, -np.inf)
    top = np.unravel_index(int(np.argmax(surface)), surface.shape)
    local = surface == ndimage.maximum_filter(surface, size=3, mode="wrap")
    local[top] = False
    second = float(surface[local].max()) if local.any() else 0.0
    down, right = rows[top[0]], columns[top[1]]
    peak = float(surface[top])
    if upsampling > 1:
        step = np.arange(-math.ceil(0.75 * upsampling), math.ceil(0.75 * upsampling) + 1) / upsampling
        frequencies = [fft.fftfreq(n) for n in surface.shape]
        left = np.exp(2j * np.pi * np.outer(down + step, frequencies[0]))
        fine = np.real(left @ product @ np.exp(2j * np.pi * np.outer(frequencies[1], right + step))) / norm
        i, j = np.unravel_index(int(np.argmax(fine)), fine.shape)
        down, right, peak = down + step[i], right + step[j], float(fine[i, j])
    return Shift(float(right), float(down), peak, second)


# -------------------------------------------------------------- registration
@dataclass(frozen=True, eq=False)
class Registration:
    """Result of :func:`register`.

    ``uncertainty`` has one standard deviation for every entry of :attr:`parameters`. It covers noise
    only, allowing for noise that is shared by neighbouring pixels, not a wrong model or a wrong match.
    ``residual_rms`` is in units of the reference picture, after ``gain`` and ``offset``.
    """

    matrix: np.ndarray
    model: str
    parameters: dict[str, float]
    uncertainty: dict[str, float]
    residual_rms: float
    ncc: float
    overlap: float  # fraction of the reference pixels that took part in the fit
    gain: float
    offset: float
    converged: bool

    def record(self) -> dict[str, Any]:
        out = {**vars(self), "matrix": self.matrix.tolist()}
        return {**out, "maps": "reference (column, row, 1) to measured (column, row, 1)"}


def _noise_area(residual: np.ndarray) -> float:
    """Number of neighbouring pixels that share one independent noise value, at least 1."""
    power = np.abs(fft.fft2(_prepared(residual, False))) ** 2
    if not power.sum() > 0:
        return 1.0
    return max(1.0, float(np.sum(power**2) / np.sum(power) ** 2 * power.size))


def _shifted_start(reference, measured, matrix):
    """``matrix`` and the shift that belongs to it, found by correlation."""
    shape = reference.shape
    placed = resample(measured, matrix, shape)
    if np.isfinite(placed).mean() < 0.05:
        raise WorkbenchError("no_overlap", "The images do not overlap at the starting position.")
    tries = [find_shift(reference, placed, method) for method in ("phase", "cross")]
    options = [matrix] + [matrix @ matrix_from(t.right_px, t.down_px) for t in tries]
    # Only starts that keep a fair overlap can be compared with each other.
    scores = []
    for option in options:
        trial_picture = resample(measured, option, shape)
        covered = np.isfinite(trial_picture).mean() > 0.2
        scores.append(correlation(reference, trial_picture) if covered else -1.0)
    return options[int(np.argmax(scores))]


def _least_squares(residual, count, max_iterations):
    """Levenberg-Marquardt from zero: ``(parameters, residuals, normal matrix, whether it converged)``.

    Every parameter is in pixels, so one absolute step suits all derivatives.
    """
    p, damping, converged = np.zeros(count), 1e-3, False
    normal = np.eye(len(p))
    left, step = residual(p), 0.02
    for _ in range(max_iterations):
        slopes = [(residual(p + d) - residual(p - d)) / (2 * step) for d in np.eye(len(p)) * step]
        jacobian = np.stack(slopes, axis=1)
        normal, downhill = jacobian.T @ jacobian, jacobian.T @ left
        move = np.zeros(len(p))
        while damping < 1e8:
            move = -np.linalg.lstsq(normal + damping * np.diag(np.diag(normal)), downhill, rcond=None)[0]
            trial = residual(p + move)
            if trial @ trial <= left @ left:
                p, left, damping = p + move, trial, max(damping / 10, 1e-9)
                break
            damping *= 10
        converged = damping >= 1e8 or float(np.abs(move).max()) < 1e-5
        if converged:
            break
    return p, left, normal, converged


def register(
    reference: np.ndarray,
    measured: np.ndarray,
    model: str = "translation",
    start: np.ndarray | None = None,
    find_start: bool = True,
    smoothing_px: float = 1.5,
    max_iterations: int = 50,
) -> Registration:
    """Align a measured picture with a reference by least squares on all overlapping pixels.

    ``model``: ``translation``, ``rigid`` (and rotation), ``similarity`` (and scale) or ``affine`` (and
    shear, as caused by scan distortion or drift). Brightness is matched by one gain and one offset,
    which are returned. Rotation and scale must be known to a few degrees and per cent beforehand:
    give them in ``start``, for example from :func:`matrix_from` or :func:`matrix_from_lattices`.
    With ``find_start`` the shift that belongs to ``start`` is found by correlation first.

    Both pictures are blurred by ``smoothing_px`` (standard deviation) for the fit only. Interpolating a
    noisy picture between its pixels averages the noise, so without blurring the fit prefers half-pixel
    shifts. ``ncc``, ``gain``, ``offset`` and ``residual_rms`` belong to the original values.
    """
    if model not in MODELS:
        raise ValueError(f"model must be one of {', '.join(MODELS)}")
    reference, measured = np.asarray(reference, float), np.asarray(measured, float)
    shape = reference.shape
    matrix = np.eye(3) if start is None else np.array(start, float)
    if find_start:
        matrix = _shifted_start(reference, measured, matrix)

    about = np.array([(shape[1] - 1) / 2, (shape[0] - 1) / 2])
    reach = max(shape) / 2  # so that every parameter is a displacement in pixels at the image border

    def build(p: np.ndarray) -> np.ndarray:
        change = np.eye(3)
        if model == "affine":
            change[:2, :2] += p[2:6].reshape(2, 2) / reach
        elif len(p) > 2:
            change = matrix_from(rotation_deg=math.degrees(p[2] / reach), scale=1 + (p[3] / reach if len(p) > 3 else 0))
        change[:2, 2] = about - change[:2, :2] @ about + p[:2]
        return matrix @ change

    def smooth(picture: np.ndarray, valid: np.ndarray) -> np.ndarray:
        filled = np.where(valid, picture, 0.0)
        if smoothing_px <= 0:
            return filled
        weight = ndimage.gaussian_filter(valid.astype(float), smoothing_px, mode="nearest")
        return ndimage.gaussian_filter(filled, smoothing_px, mode="nearest") / np.maximum(weight, 1e-9)

    valid, valid_reference = np.isfinite(measured), np.isfinite(reference)
    spline = ndimage.spline_filter(smooth(measured, valid), order=3)
    usable = ndimage.minimum_filter(valid, size=3).astype(float)
    rows, columns = np.indices(shape, dtype=float)
    points = np.stack([columns.ravel(), rows.ravel(), np.ones(rows.size)])
    ok_reference = valid_reference.ravel()
    target = smooth(reference, valid_reference).ravel()
    base = build(np.zeros(MODELS[model])) @ points
    # Fixed set of pixels with a margin, so that the sum does not jump while the image moves.
    # It also leaves out the borders, where the blur of the two pictures sees different surroundings.
    margin = min(2 + 3 * max(0.0, smoothing_px), min(*shape, *measured.shape) / 8)
    inside = (base[0] >= margin) & (base[0] <= measured.shape[1] - 1 - margin)
    inside &= (base[1] >= margin) & (base[1] <= measured.shape[0] - 1 - margin) & ok_reference
    inside &= (points[0] >= margin) & (points[0] <= shape[1] - 1 - margin)
    inside &= (points[1] >= margin) & (points[1] <= shape[0] - 1 - margin)
    inside &= ndimage.map_coordinates(usable, base[1::-1], order=1, mode="constant") > 1 - 1e-9
    if np.count_nonzero(inside) < 30:
        raise WorkbenchError("no_overlap", "The images do not overlap enough to be aligned.", "Check the pixel sizes.")
    points, target = points[:, inside], target[inside]

    def drawn(p: np.ndarray) -> np.ndarray:
        where = build(p) @ points
        return ndimage.map_coordinates(spline, where[1::-1], order=3, mode="nearest", prefilter=False)

    def brightness(values: np.ndarray) -> tuple[float, float]:
        centred = values - values.mean()
        power = float(centred @ centred)
        gain = float(centred @ target) / power if power > 0 else 0.0
        return gain, float(target.mean() - gain * values.mean())

    def residual(p: np.ndarray) -> np.ndarray:
        values = drawn(p)
        gain, offset = brightness(values)
        return gain * values + offset - target

    p, left, normal, converged = _least_squares(residual, MODELS[model], max_iterations)
    final = build(p)
    picture = resample(measured, final, shape, "cubic")
    both = np.isfinite(picture) & valid_reference
    centred = picture[both] - picture[both].mean()
    power = float(centred @ centred)
    gain = float(centred @ reference[both]) / power if power > 0 else 0.0
    offset = float(reference[both].mean() - gain * picture[both].mean())
    misfit = gain * picture[both] + offset - reference[both]
    residual_map = np.full(rows.size, np.nan)
    residual_map[inside] = left
    variance = float(left @ left) / max(1, len(target) - len(p) - 2)
    names = describe_matrix(final, about)
    try:
        covariance = np.linalg.inv(normal) * variance * _noise_area(residual_map.reshape(shape))
        steps = np.eye(len(p)) * 1e-4
        slopes = {
            k: np.array([(describe_matrix(build(p + s), about)[k] - names[k]) / 1e-4 for s in steps]) for k in names
        }
        free = {"translation": 2, "rigid": 3, "similarity": 4, "affine": 5}[model]
        errors = {
            k: float(math.sqrt(max(0.0, slopes[k] @ covariance @ slopes[k]))) if i < free else 0.0
            for i, k in enumerate(names)
        }
    except np.linalg.LinAlgError:
        errors = dict.fromkeys(names, math.inf)
    return Registration(
        matrix=final,
        model=model,
        parameters=names,
        uncertainty=errors,
        residual_rms=float(math.sqrt(np.mean(misfit**2))),
        ncc=correlation(reference, picture),
        overlap=float(np.count_nonzero(inside) / inside.size),
        gain=gain,
        offset=offset,
        converged=converged,
    )


# --------------------------------------------------------------- calibration
@dataclass(frozen=True)
class Lattice:
    """Two lattice vectors of a periodic picture, (right, down) in pixels, and what they are worth.

    ``frequencies`` are the two Fourier peaks they came from, in cycles per pixel, (right, down).
    ``uncertainty_px`` is one standard deviation of a vector component, from the scatter between the
    four quarters of the picture; it includes scan distortion.
    """

    a: tuple[float, float]
    b: tuple[float, float]
    frequencies: tuple[tuple[float, float], tuple[float, float]]
    uncertainty_px: float

    @property
    def vectors(self) -> np.ndarray:
        """Vectors as columns."""
        return np.array([self.a, self.b]).T

    def lengths_and_angle(self) -> tuple[float, float, float]:
        a, b = np.array(self.a), np.array(self.b)
        la, lb = float(np.linalg.norm(a)), float(np.linalg.norm(b))
        return la, lb, math.degrees(math.acos(np.clip(a @ b / la / lb, -1, 1)))


def _refine_frequency(image: np.ndarray, start: np.ndarray) -> np.ndarray:
    """Maximum of the windowed Fourier sum near ``start`` (right, down), cycles per pixel."""
    rows, columns = (np.arange(n) - (n - 1) / 2 for n in image.shape)

    def height(f: np.ndarray) -> float:
        inner = image @ np.exp(-2j * np.pi * f[0] * columns)
        return -abs(np.exp(-2j * np.pi * f[1] * rows) @ inner)

    step = 0.5 / np.array(image.shape[::-1])
    simplex = start + np.array([[0, 0], [step[0], 0], [0, step[1]]])
    fit = optimize.minimize(
        height, start, method="Nelder-Mead", options={"initial_simplex": simplex, "xatol": 1e-9, "fatol": 1e-9}
    )
    return fit.x


def spatial_frequencies(image: np.ndarray, count: int = 6, smallest: float | None = None) -> np.ndarray:
    """The strongest Fourier peaks as rows (right, down, amplitude) in cycles per pixel, one of each ± pair."""
    data = _prepared(image, True)
    spectrum = np.abs(fft.fftshift(fft.fft2(data)))
    rows, columns = (fft.fftshift(fft.fftfreq(n)) for n in data.shape)
    radius = np.hypot(rows[:, None], columns[None])
    smallest = 4 / min(data.shape) if smallest is None else smallest
    half = (rows[:, None] < 0) | ((rows[:, None] == 0) & (columns[None] > 0))
    peaks = (spectrum == ndimage.maximum_filter(spectrum, size=7)) & (radius >= smallest) & half
    where = np.argwhere(peaks)
    where = where[np.argsort(-spectrum[tuple(where.T)])][:count]
    out = []
    for i, j in where:
        f = _refine_frequency(data, np.array([columns[j], rows[i]]))
        out.append((*f, spectrum[i, j]))
    return np.array(out).reshape(-1, 3)


def measure_lattice(image: np.ndarray, first=None, second=None) -> Lattice:
    """Lattice vectors from two Fourier peaks. ``first`` and ``second`` are approximate frequencies
    (right, down) in cycles per pixel; by default the two strongest that are not parallel."""
    image = np.asarray(image, float)
    if first is None or second is None:
        found = spatial_frequencies(image, 8)
        if len(found) == 0:
            raise WorkbenchError("no_lattice", "No periodic pattern was found in this image.")
        first = found[0, :2]
        cross = np.abs(found[:, 0] * first[1] - found[:, 1] * first[0])
        turned = cross > 0.2 * np.linalg.norm(first) * np.hypot(found[:, 0], found[:, 1])
        if not turned.any():
            raise WorkbenchError("no_lattice", "Only one set of lattice lines was found in this image.")
        second = found[np.argmax(turned), :2]
    guesses = np.array([first, second], float)

    def vectors(part: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        f = np.array([_refine_frequency(_prepared(part, True), g) for g in guesses])
        return np.linalg.inv(f), f

    whole, frequencies = vectors(image)
    r, c = image.shape[0] // 2, image.shape[1] // 2
    quarters = [vectors(p)[0] for p in (image[:r, :c], image[:r, c:], image[r:, :c], image[r:, c:])]
    spread = float(np.sqrt(np.mean((np.array(quarters) - whole) ** 2)) / 2)
    return Lattice(tuple(whole[:, 0]), tuple(whole[:, 1]), (tuple(frequencies[0]), tuple(frequencies[1])), spread)


def matrix_from_lattices(reference: np.ndarray, measured: np.ndarray, point=(0.0, 0.0), image=(0.0, 0.0)) -> np.ndarray:
    """Matrix that takes the lattice ``reference`` (vectors as columns, px) to ``measured``, ``point`` to ``image``."""
    out = np.eye(3)
    out[:2, :2] = np.asarray(measured, float) @ np.linalg.inv(np.asarray(reference, float))
    out[:2, 2] = np.asarray(image, float) - out[:2, :2] @ np.asarray(point, float)
    return out


@dataclass(frozen=True)
class CalibrationFit:
    """``residuals`` are relative deviations of each distance from the fitted scale."""

    calibration: Calibration
    residuals: tuple[float, ...]

    @property
    def largest_residual(self) -> float:
        return max(abs(r) for r in self.residuals)


def _fit_scale(pixels: Any, known: Any, unit: str, uncertainty_px: Any) -> CalibrationFit:
    p, k = np.atleast_1d(np.asarray(pixels, float)), np.atleast_1d(np.asarray(known, float))
    if p.shape != k.shape or p.size == 0 or not (np.all(p > 0) and np.all(k > 0)):
        raise WorkbenchError("bad_calibration", "Give one known value, greater than zero, for every distance.")
    sigma = np.broadcast_to(np.asarray(uncertainty_px if uncertainty_px is not None else 1.0, float), p.shape)
    # Weighted fit of k = s p through the origin, with the error in p.
    pixel = 1 / (np.sum(p * k / sigma**2) / np.sum(k * k / sigma**2))
    left = p - k / pixel
    formal = 1 / math.sqrt(np.sum((k / pixel / sigma) ** 2))
    chi = math.sqrt(np.sum((left / sigma) ** 2) / (p.size - 1)) if p.size > 1 else 1.0
    if uncertainty_px is None:  # noqa: SIM108
        # One distance alone says nothing about its error.
        relative = formal * chi if p.size > 1 else None
    else:
        relative = formal * max(1.0, chi)
    calibration = Calibration((float(pixel), float(pixel)), unit, "measured", relative)
    return CalibrationFit(calibration, tuple(float(v) for v in left * pixel / k))


def calibrate_real(distances_px, spacings_angstrom, uncertainty_px=None) -> CalibrationFit:
    """Pixel size [Å] from distances measured on an image and the known lengths [Å]."""
    return _fit_scale(distances_px, spacings_angstrom, "Å", uncertainty_px)


def calibrate_reciprocal(radii_px, d_spacings_angstrom, uncertainty_px=None) -> CalibrationFit:
    """Pixel size [1/Å] from ring radii or spot distances [px] and the known lattice spacings [Å]."""
    return _fit_scale(radii_px, 1 / np.atleast_1d(np.asarray(d_spacings_angstrom, float)), "1/Å", uncertainty_px)


def with_calibration(data: ProcessedData, calibration: Calibration) -> ProcessedData:
    """Give processed data another pixel size, as a recorded step."""
    return data.apply("calibrate", data.array, calibration, **vars(replace(calibration)))


@dataclass(frozen=True, eq=False)
class AverageCell:
    """Mean unit cell of a lattice image. ``mean[row, column]`` runs along ``b`` (row) and ``a`` (column).

    ``error`` is the standard error of the mean from the scatter between cells, ``count`` the number of
    measured pixels in every bin.
    """

    mean: np.ndarray
    error: np.ndarray
    count: np.ndarray


def average_cell(image: np.ndarray, origin, a, b, shape: tuple[int, int]) -> AverageCell:
    """Fold every pixel of an image into one cell with ``shape`` (rows, columns) bins.

    ``origin`` is any lattice point (column, row); ``a`` and ``b`` are lattice vectors (right, down) in
    pixels. Bin ``[0, 0]`` is centred on the origin. No pixel is interpolated.
    """
    image = np.asarray(image, float)
    rows, columns = np.indices(image.shape, dtype=float)
    inverse = np.linalg.inv(np.array([a, b], float).T)
    x, y = columns - origin[0], rows - origin[1]
    along_a, along_b = inverse[0, 0] * x + inverse[0, 1] * y, inverse[1, 0] * x + inverse[1, 1] * y
    j = np.floor(np.mod(along_a, 1) * shape[1] + 0.5).astype(int) % shape[1]
    i = np.floor(np.mod(along_b, 1) * shape[0] + 0.5).astype(int) % shape[0]
    use = np.isfinite(image)
    index, values, size = (i * shape[1] + j)[use], image[use], shape[0] * shape[1]
    count = np.bincount(index, minlength=size)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.bincount(index, values, size) / count
        spread = np.bincount(index, (values - mean[index]) ** 2, size) / (count - 1)
        error = np.sqrt(spread / count)
    return AverageCell(mean.reshape(shape), error.reshape(shape), count.reshape(shape))


def draw_periodic(cell: np.ndarray, matrix: np.ndarray, shape: tuple[int, int], blur_px=(0.0, 0.0)) -> np.ndarray:
    """Repeat a periodic picture without limit and draw it in another frame.

    ``matrix`` takes ``(column, row, 1)`` of the cell to the new frame. ``blur_px`` is a Gaussian standard
    deviation (rows, columns) in pixels of the cell, for example for the size of the electron source.
    """
    cell = np.asarray(cell, float)
    if max(blur_px) > 0:
        cell = ndimage.gaussian_filter(cell, blur_px, mode="wrap")
    rows, columns = np.indices(shape, dtype=float)
    where = np.linalg.inv(matrix) @ np.stack([columns.ravel(), rows.ravel(), np.ones(rows.size)])
    return ndimage.map_coordinates(cell, where[1::-1], order=3, mode="grid-wrap").reshape(shape)


@dataclass(frozen=True, eq=False)
class PeriodicMatch:
    """``model`` is the simulation drawn in the measured frame, in its own unscaled values.

    ``matrix`` takes pixels of the simulated cell to measured pixels. ``fit`` is the last registration:
    its uncertainties are those of the final small correction, and its model must not be read as the total.
    ``pixel_angstrom`` is the (width, height) that the measured pixel gets from the simulated lattice.
    """

    matrix: np.ndarray
    model: np.ndarray
    fit: Registration
    rotation_deg: float
    pixel_angstrom: tuple[float, float]
    shear: float


def register_periodic(
    cell: np.ndarray,
    cell_pixel_angstrom: tuple[float, float],
    measured: np.ndarray,
    measured_pixel_angstrom: tuple[float, float],
    rotation_deg: float = 0.0,
    blur_angstrom: float = 0.0,
    model: str = "affine",
) -> PeriodicMatch:
    """Lay a periodic simulation over a measured lattice image.

    ``rotation_deg`` is how far the measured lattice is turned counter-clockwise against the simulation.
    It must be right to about 3°, and the pixel sizes to about 5 %. The fit starts with a few cells in the
    middle and grows to the whole image, so that a wrong pixel size cannot jump to a neighbouring row of
    atoms. The position is found only up to a lattice vector.
    """
    cell, measured = np.asarray(cell, float), np.asarray(measured, float)
    scale = np.diag([c / m for c, m in zip(cell_pixel_angstrom, measured_pixel_angstrom, strict=True)])
    matrix = np.eye(3)
    matrix[:2, :2] = matrix_from(rotation_deg=rotation_deg)[:2, :2] @ scale
    middle = (np.array(measured.shape[::-1]) - 1) / 2
    inside = (np.array(cell.shape[::-1]) - 1) / 2
    matrix[:2, 2] = middle - matrix[:2, :2] @ inside
    blur = (blur_angstrom / cell_pixel_angstrom[1], blur_angstrom / cell_pixel_angstrom[0])
    period = float(max(np.linalg.norm(matrix[:2, 0]) * cell.shape[1], np.linalg.norm(matrix[:2, 1]) * cell.shape[0]))
    side, first = max(3.5 * period, 32.0), True
    while True:
        part = tuple(
            slice(max(0, int(m - side / 2)), min(n, math.ceil(m + side / 2) + 1))
            for m, n in zip(middle[::-1], measured.shape, strict=True)
        )
        corner = matrix_from(part[1].start, part[0].start)
        local = np.linalg.inv(corner) @ matrix
        piece = measured[part]
        if first:
            drawn = draw_periodic(cell, local, piece.shape, blur)
            shift = find_shift(
                drawn, np.where(np.isfinite(piece), piece, np.nanmean(piece)), "cross", largest_px=period
            )
            local, first = matrix_from(shift.right_px, shift.down_px) @ local, False
        fit = register(draw_periodic(cell, local, piece.shape, blur), piece, model, find_start=False)
        matrix = corner @ fit.matrix @ local
        if piece.shape == measured.shape:
            break
        side *= 1.6
    per_angstrom = matrix[:2, :2] @ np.diag([1 / v for v in cell_pixel_angstrom])
    about = describe_matrix(np.block([[per_angstrom, np.zeros((2, 1))], [np.zeros((1, 2)), np.ones((1, 1))]]))
    lengths = np.linalg.norm(per_angstrom, axis=0)
    return PeriodicMatch(
        matrix,
        draw_periodic(cell, matrix, measured.shape, blur),
        fit,
        about["rotation_deg"],
        (float(1 / lengths[0]), float(1 / lengths[1])),
        about["shear"],
    )
