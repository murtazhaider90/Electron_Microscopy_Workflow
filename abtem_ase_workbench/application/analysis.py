"""Numbers that compare a measurement with a simulation: backgrounds, profiles, metrics, diffraction.

Every choice that changes a number (background model, scaling, mask) is an argument and is returned
with the result. Points are ``(column, row)`` at pixel centres. Invalid pixels (NaN) are left out.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import math
from typing import Any

import numpy as np
from scipy import ndimage, optimize

from ..core.errors import WorkbenchError
from .measured import ProcessedData
from .registration import correlation

SCALINGS = ("fixed", "scale", "scale and offset")


# --------------------------------------------------------------- background
def background(image: np.ndarray, method: str, *, value=0.0, percentile=1.0, order=1, sigma_px=None) -> np.ndarray:
    """Background of an image.

    ``constant``: ``value``. ``percentile``: the given percentile of all pixels. ``plane``: least-squares
    polynomial of ``order`` in both directions (1 is a plane). ``gaussian``: the image blurred with
    ``sigma_px``, which also removes real contrast wider than that.
    """
    image = np.asarray(image, float)
    valid = np.isfinite(image)
    if method == "constant":
        return np.full(image.shape, float(value))
    if method == "percentile":
        return np.full(image.shape, float(np.percentile(image[valid], percentile)))
    if method == "plane":
        y, x = (np.linspace(-1, 1, n) for n in image.shape)
        terms = [np.outer(y**i, x**j) for i in range(order + 1) for j in range(order + 1 - i)]
        design = np.stack([t[valid] for t in terms], axis=1)
        weights = np.linalg.lstsq(design, image[valid], rcond=None)[0]
        return np.tensordot(weights, np.stack(terms), axes=1)
    if method == "gaussian":
        if not sigma_px or sigma_px <= 0:
            raise ValueError("sigma_px must be greater than zero")
        weight = ndimage.gaussian_filter(valid.astype(float), sigma_px)
        filled = ndimage.gaussian_filter(np.where(valid, image, 0.0), sigma_px)
        return np.where(weight > 1e-6, filled / np.maximum(weight, 1e-6), np.nan)
    raise ValueError("method must be 'constant', 'percentile', 'plane' or 'gaussian'")


def subtract_background(data: ProcessedData, method: str, **options: Any) -> ProcessedData:
    """:func:`background` subtracted as a recorded step."""
    return data.apply(
        "subtract background", data.array - background(data.array, method, **options), method=method, **options
    )


# ------------------------------------------------------------------ profiles
@dataclass(frozen=True, eq=False)
class Profile:
    """``values`` is the mean across the width of the line and ``error`` its standard error (NaN for width 1)."""

    distance: np.ndarray
    values: np.ndarray
    error: np.ndarray
    unit: str
    width_px: int


def wide_profile(image: np.ndarray, start, end, width_px: int = 1, pixel=(1.0, 1.0), unit="px") -> Profile:
    """Bilinear values along a line, averaged over ``width_px`` parallel lines one pixel apart.

    The width is measured at right angles to the line in pixels. ``pixel`` is (width, height) in ``unit``.
    """
    start, end = np.asarray(start, float), np.asarray(end, float)
    length = float(np.linalg.norm(end - start))
    if length <= 0 or width_px < 1:
        raise WorkbenchError("bad_line", "A line needs two different ends and a width of at least one pixel.")
    count = math.ceil(length) + 1
    along = (end - start) / length
    across = np.array([-along[1], along[0]])
    t = np.linspace(0, length, count)
    offsets = np.arange(width_px) - (width_px - 1) / 2
    points = start + t[:, None, None] * along + offsets[None, :, None] * across
    image = np.asarray(image, float)
    lines = ndimage.map_coordinates(image, [points[..., 1], points[..., 0]], order=1, mode="constant", cval=np.nan)
    good = np.isfinite(lines)
    n = good.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(n > 0, np.where(good, lines, 0).sum(axis=1) / n, np.nan)
        spread = np.where(good, (lines - mean[:, None]) ** 2, 0).sum(axis=1)
        error = np.where(n > 1, np.sqrt(spread / (n - 1) / n), np.nan)
    return Profile(t * float(np.hypot(*(along * np.asarray(pixel, float)))), mean, error, unit, int(width_px))


# ------------------------------------------------------------------- metrics
@dataclass(frozen=True, eq=False)
class ImageComparison:
    """Agreement of a measured and a simulated picture in the same frame.

    ``ncc``            normalised cross-correlation: 1 for equal patterns. Blind to scale and offset
    ``r_factor``       sum |measured - model| / sum |measured|. Small for any image with a high background
    ``r_contrast``     sum |measured - model| / sum |measured - mean|. 1 means no better than a flat image
    ``rms``            root mean square of the residual, in measured units
    ``residual``       measured - model, in measured units; NaN where either is invalid
    ``ratio_median``   median of measured / model where the model is above 5 % of its maximum
    ``scale``, ``offset``  model = scale x simulated + offset, with ``scaling`` telling which were fitted
    """

    ncc: float
    r_factor: float
    r_contrast: float
    rms: float
    ratio_median: float
    scale: float
    offset: float
    scaling: str
    pixels: int
    residual: np.ndarray

    def record(self) -> dict[str, Any]:
        return {k: v for k, v in vars(self).items() if k != "residual"}


def fit_scale(measured: np.ndarray, simulated: np.ndarray, scaling: str, scale=1.0, offset=0.0) -> tuple[float, float]:
    """(scale, offset) of the model. ``fixed`` returns the given ones, ``scale`` keeps the given offset."""
    if scaling not in SCALINGS:
        raise ValueError(f"scaling must be one of {', '.join(SCALINGS)}")
    m, s = np.asarray(measured, float).ravel(), np.asarray(simulated, float).ravel()
    if scaling == "fixed":
        return float(scale), float(offset)
    if scaling == "scale":
        power = float(s @ s)
        return (float(s @ (m - offset)) / power if power > 0 else 0.0), float(offset)
    centred = s - s.mean()
    power = float(centred @ centred)
    fitted = float(centred @ m) / power if power > 0 else 0.0
    return fitted, float(m.mean() - fitted * s.mean())


def compare_images(measured, simulated, scaling: str, scale=1.0, offset=0.0, mask=None) -> ImageComparison:
    """Compare two arrays of the same shape. ``scaling`` has no default on purpose:

    ``fixed``             both are on the same absolute scale, or ``scale`` and ``offset`` were measured
    ``scale``             one factor is fitted, ``offset`` is kept (background already subtracted)
    ``scale and offset``  both are fitted; absolute contrast is then not tested
    ``mask`` is True for the pixels to use.
    """
    m, s = np.asarray(measured, float), np.asarray(simulated, float)
    if m.shape != s.shape:
        raise WorkbenchError("shape_mismatch", "Both images must have the same number of pixels.", "Align them first.")
    use = np.isfinite(m) & np.isfinite(s)
    if mask is not None:
        use &= np.asarray(mask, bool)
    if np.count_nonzero(use) < 3:
        raise WorkbenchError("no_overlap", "The images share no valid pixels.")
    a, b = fit_scale(m[use], s[use], scaling, scale, offset)
    model = a * s + b
    residual = np.where(use, m - model, np.nan)
    size, spread = float(np.abs(m[use]).sum()), float(np.abs(m[use] - m[use].mean()).sum())
    total = float(np.abs(residual[use]).sum())
    strong = use & (model > 0.05 * max(float(model[use].max()), 0.0)) & (model > 0)
    return ImageComparison(
        ncc=correlation(m[use], s[use]),
        r_factor=total / size if size else math.inf,
        r_contrast=total / spread if spread else math.inf,
        rms=float(np.sqrt(np.mean(residual[use] ** 2))),
        ratio_median=float(np.median(m[strong] / model[strong])) if strong.any() else math.nan,
        scale=a,
        offset=b,
        scaling=scaling,
        pixels=int(np.count_nonzero(use)),
        residual=residual,
    )


# --------------------------------------------------------------- diffraction
@dataclass(frozen=True, eq=False)
class RadialProfile:
    """Mean over rings around ``centre``. ``radius`` is in ``unit``; ``error`` is the standard error of the
    mean from the scatter round the ring, which includes real spottiness. Empty rings are NaN."""

    radius: np.ndarray
    values: np.ndarray
    error: np.ndarray
    pixels: np.ndarray
    centre: tuple[float, float]
    unit: str


def _radii(shape, centre, pixel) -> np.ndarray:
    y, x = np.indices(shape, dtype=float)
    return np.hypot((x - centre[0]) * pixel[0], (y - centre[1]) * pixel[1])


def radial_average(
    pattern, centre, pixel=(1.0, 1.0), unit="px", mask=None, step=None, statistic="mean"
) -> RadialProfile:
    """Radial average. ``mask`` is True for usable pixels. ``step`` is the ring width in ``unit``,
    one pixel by default. ``statistic="median"`` is robust against bright spots and dead pixels."""
    pattern = np.asarray(pattern, float)
    step = float(step or min(pixel))
    index = np.floor(_radii(pattern.shape, centre, pixel) / step + 0.5).astype(int).ravel()
    use = np.isfinite(pattern).ravel()
    if mask is not None:
        use &= np.asarray(mask, bool).ravel()
    values, index = pattern.ravel()[use], index[use]
    size = int(index.max()) + 1 if index.size else 0
    count = np.bincount(index, minlength=size)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.bincount(index, values, size) / count
        variance = np.bincount(index, (values - mean[index]) ** 2, size) / (count - 1)
        error = np.sqrt(variance / count)
    if statistic == "median":
        mean = np.where(count > 0, 0.0, np.nan)
        present = np.flatnonzero(count)
        mean[present] = ndimage.median(values, index, present)
    elif statistic != "mean":
        raise ValueError("statistic must be 'mean' or 'median'")
    return RadialProfile(np.arange(size) * step, mean, error, count, (float(centre[0]), float(centre[1])), unit)


def find_ring_centre(pattern, guess, radii_px: tuple[float, float], mask=None, largest_move_px=30.0):
    """Centre (column, row) of a ring pattern, and its uncertainty [px].

    Finds the point about which the pattern between the two radii is most nearly a function of radius
    alone. The uncertainty is the scatter of the same search on opposite pairs of sectors.
    """
    pattern = np.asarray(pattern, float)
    use = np.isfinite(pattern) if mask is None else np.isfinite(pattern) & np.asarray(mask, bool)
    y, x = np.indices(pattern.shape, dtype=float)
    around = np.hypot(x - guess[0], y - guess[1])
    use &= (around > radii_px[0]) & (around < radii_px[1])
    sector = np.floor(np.mod(np.arctan2(y - guess[1], x - guess[0]), np.pi) / (np.pi / 4)).astype(int)
    # The logarithm keeps the innermost ring from deciding alone.
    values = np.log(np.maximum(pattern[use], np.percentile(pattern[use], 5)).clip(1e-12))
    px, py, sector = x[use], y[use], sector[use]
    if len(values) > 200_000:  # an even selection is enough for a sum of squares and much faster
        chosen = np.random.default_rng(0).permutation(len(values))[:200_000]
        values, px, py, sector = values[chosen], px[chosen], py[chosen], sector[chosen]
    low, bins = max(0.0, radii_px[0] - largest_move_px), int(radii_px[1] - radii_px[0] + 2 * largest_move_px) + 2

    def spread(centre, chosen) -> float:
        position = np.hypot(px[chosen] - centre[0], py[chosen] - centre[1]) - low
        left = np.clip(position.astype(int), 0, bins - 2)
        part = np.clip(position - left, 0, 1)
        v = values[chosen]
        weight = np.bincount(left, 1 - part, bins) + np.bincount(left + 1, part, bins)
        total = np.bincount(left, (1 - part) * v, bins) + np.bincount(left + 1, part * v, bins)
        mean = total / np.maximum(weight, 1e-9)
        return float(np.mean((v - (1 - part) * mean[left] - part * mean[left + 1]) ** 2))

    def search(chosen, start):
        simplex = np.asarray(start) + np.array([[0, 0], [largest_move_px / 4, 0], [0, largest_move_px / 4]])
        return optimize.minimize(
            spread,
            start,
            args=(chosen,),
            method="Nelder-Mead",
            options={"initial_simplex": simplex, "xatol": 1e-3, "fatol": 0} | {"maxfev": 120},
        ).x

    best = search(np.ones(len(values), bool), np.asarray(guess, float))
    if np.linalg.norm(best - np.asarray(guess)) > largest_move_px:
        raise WorkbenchError("no_rings", "The centre of the rings was not found near the given point.")
    halves = [search(np.isin(sector, pair), best) for pair in ((0, 2), (1, 3))]
    error = float(np.linalg.norm(halves[0] - halves[1]) / 2)
    return (float(best[0]), float(best[1])), error


def beam_stop_mask(pattern, threshold: float, grow_px: int = 3) -> np.ndarray:
    """True for usable pixels: everything except connected regions below ``threshold``, grown by ``grow_px``."""
    dark = ndimage.binary_opening(np.asarray(pattern, float) < threshold, iterations=2)
    return np.logical_not(ndimage.binary_dilation(dark, iterations=grow_px) if grow_px else dark)


@dataclass(frozen=True, eq=False)
class PeakFit:
    """Rings fitted in a radial profile on a smooth background.

    ``positions`` and ``widths`` (full width at half maximum) are in the unit of the profile. ``areas`` is
    the intensity of the whole ring, 2 pi g x area under the peak. Errors are one standard deviation of
    the fit, scaled to its scatter; they do not cover a wrong peak shape or background, which often
    matter more: compare fits with other choices. ``misfit`` is the rms relative deviation of the model.
    """

    positions: np.ndarray
    position_errors: np.ndarray
    widths: np.ndarray
    areas: np.ndarray
    area_errors: np.ndarray
    lorentzian_part: float
    background: np.ndarray
    model: np.ndarray
    radius: np.ndarray
    misfit: float


def fit_rings(
    profile: RadialProfile,
    positions: Sequence[float],
    window: tuple[float, float],
    width: float,
    background_order: int = 3,
    shape: str = "pseudo-voigt",
) -> PeakFit:
    """Fit all rings near ``positions`` at once between the radii ``window``.

    All rings share one ``width`` (starting value, full width at half maximum) and one shape: ``gaussian``
    or ``pseudo-voigt``, a mixture of Gaussian and Lorentzian with fitted weight. The background is
    exp(polynomial of ``background_order`` in log radius). Positions may move by one width. Every point
    has the same relative weight. Overlapping rings are separated only as well as the peak shape is right.
    """
    if shape not in ("gaussian", "pseudo-voigt"):
        raise ValueError("shape must be 'gaussian' or 'pseudo-voigt'")
    use = (profile.radius >= window[0]) & (profile.radius <= window[1]) & np.isfinite(profile.values)
    r, v = profile.radius[use], profile.values[use]
    guess = np.asarray(positions, float)
    n, order = len(guess), background_order
    if len(r) < 2 * n + order + 4 or np.any(v <= 0):
        raise WorkbenchError("bad_profile", "The profile has too few points, or values that are not positive.")
    x = np.log(r / math.sqrt(window[0] * window[1]))
    distance = np.min(np.abs(r[:, None] - guess[None]), axis=1)
    far = distance > width
    far = far if np.count_nonzero(far) > order + 2 else np.ones(len(r), bool)
    poly = np.polynomial.polynomial.polyfit(x[far], np.log(v[far]), order)
    smooth = np.exp(np.polynomial.polynomial.polyval(x, poly))
    level = np.interp(guess, r, v)  # heights are fitted as fractions of the profile at each ring
    heights = np.clip(np.interp(guess, r, v - smooth) / level, 1e-3, 1)
    first = order + 1

    def unpack(p):
        return p[:first], p[first : first + n], p[first + n : first + 2 * n], p[first + 2 * n], p[first + 2 * n + 1]

    def parts(p):
        c, centre, height, full, mix = unpack(p)
        u2 = ((r[:, None] - centre) / (full / 2)) ** 2
        peaks = level * height * ((1 - mix) * np.exp(-math.log(2) * u2) + mix / (1 + u2))
        return np.exp(np.polynomial.polynomial.polyval(x, c)), peaks

    def residual(p):
        base, peaks = parts(p)
        return (base + peaks.sum(axis=1)) / v - 1

    lorentz = shape == "pseudo-voigt"
    start = np.concatenate([poly, guess, heights, [width, 0.3 if lorentz else 0.0]])
    low = np.concatenate([np.full(first, -np.inf), guess - width, np.zeros(n), [width / 5, 0.0]])
    high = np.concatenate(
        [np.full(first, np.inf), guess + width, np.full(n, 3.0), [width * 5, 1.0 if lorentz else 1e-9]]
    )
    fit = optimize.least_squares(residual, start, bounds=(low, high), x_scale="jac", max_nfev=3000)
    scatter = float(fit.fun @ fit.fun) / max(1, len(r) - len(fit.x))
    covariance = np.linalg.pinv(fit.jac.T @ fit.jac) * scatter

    def area(p):
        _, centre, height, full, mix = unpack(p)
        under = (1 - mix) * math.sqrt(math.pi / math.log(2)) + mix * math.pi
        return 2 * math.pi * centre * level * height * full / 2 * under

    steps = 1e-6 * np.maximum(np.abs(fit.x), 1e-6)
    slopes = np.stack([(area(fit.x + d) - area(fit.x)) / d.sum() for d in np.diag(steps)], axis=1)
    _, centre, _, full, mix = unpack(fit.x)
    base, peaks = parts(fit.x)
    return PeakFit(
        positions=centre,
        position_errors=np.sqrt(np.diag(covariance)[first : first + n]),
        widths=np.full(n, full),
        areas=area(fit.x),
        area_errors=np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", slopes, covariance, slopes), 0)),
        lorentzian_part=float(mix),
        background=base,
        model=base + peaks.sum(axis=1),
        radius=r,
        misfit=float(np.sqrt(np.mean(fit.fun**2))),
    )


@dataclass(frozen=True)
class Spot:
    """One integrated diffraction spot. ``position`` is the centre of mass (column, row)."""

    position: tuple[float, float]
    intensity: float
    error: float
    saturated: bool = False


def measure_spots(pattern, positions, radius_px: float, saturation: float | None = None) -> list[Spot]:
    """Sum of each spot within ``radius_px`` above the median of the surrounding ring (1.5 to 2.5 radii).

    ``error`` comes from the scatter of that ring. Spots closer than 2.5 radii to another one or to the
    border are not reliable. Positions are refined to the centre of mass of the values above background.
    """
    pattern = np.asarray(pattern, float)
    spots = []
    y, x = np.indices(pattern.shape, dtype=float)
    for start in positions:
        column, row, moves = float(start[0]), float(start[1]), 0
        while True:
            distance = np.hypot(x - column, y - row)
            inside = (distance <= radius_px) & np.isfinite(pattern)
            ring = (distance > 1.5 * radius_px) & (distance <= 2.5 * radius_px) & np.isfinite(pattern)
            if np.count_nonzero(inside) < 1 or np.count_nonzero(ring) < 4:
                raise WorkbenchError("spot_outside", "A diffraction spot lies outside the image.")
            level = float(np.median(pattern[ring]))
            above = np.maximum(pattern[inside] - level, 0)
            if moves == 3 or above.sum() <= 0:
                break
            column, row = float(above @ x[inside] / above.sum()), float(above @ y[inside] / above.sum())
            moves += 1
        n, m = np.count_nonzero(inside), np.count_nonzero(ring)
        noise = float(np.std(pattern[ring]))
        spots.append(
            Spot(
                (float(column), float(row)),
                float(np.sum(pattern[inside] - level)),
                noise * math.sqrt(n + n * n * math.pi / 2 / m),  # the median is noisier than the mean by pi/2
                saturation is not None and bool(np.any(pattern[inside] >= saturation)),
            )
        )
    return spots


@dataclass(frozen=True, eq=False)
class ReflectionComparison:
    """Integrated intensities, measured against simulated.

    ``r_factor`` is sum |I_measured - scale x I_simulated| / sum I_measured. It uses intensities;
    crystallographers usually quote amplitudes, for which it is about half as large (``r_amplitude``).
    """

    labels: tuple[str, ...]
    measured: np.ndarray
    scaled_simulation: np.ndarray
    ratio: np.ndarray
    scale: float
    scaling: str
    r_factor: float
    r_amplitude: float


def compare_reflections(labels, measured, simulated, scaling="scale", scale=1.0) -> ReflectionComparison:
    """Compare lists of intensities. ``scaling``: ``scale`` fits one factor so that both sums are equal;
    ``fixed`` uses ``scale``."""
    m, s = np.asarray(measured, float), np.asarray(simulated, float)
    if m.shape != s.shape or m.ndim != 1 or len(labels) != len(m) or not (m.sum() > 0 and s.sum() > 0):
        raise WorkbenchError("bad_reflections", "Give one measured and one simulated intensity for every reflection.")
    if scaling not in ("scale", "fixed"):
        raise ValueError("scaling must be 'scale' or 'fixed'")
    factor = float(m.sum() / s.sum()) if scaling == "scale" else float(scale)
    model = factor * s
    fm, fs = np.sqrt(np.maximum(m, 0)), np.sqrt(np.maximum(s, 0))
    amplitude = fm.sum() / fs.sum() if scaling == "scale" else math.sqrt(factor)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(model > 0, m / model, np.nan)
    return ReflectionComparison(
        tuple(str(v) for v in labels),
        m,
        model,
        ratio,
        factor,
        scaling,
        float(np.abs(m - model).sum() / m.sum()),
        float(np.abs(fm - amplitude * fs).sum() / fm.sum()),
    )
