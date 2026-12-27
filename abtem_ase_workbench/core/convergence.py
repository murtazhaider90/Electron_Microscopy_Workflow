"""How much a result depends on the numerical settings, and on chance.

:func:`convergence_check` repeats a request with a finer grid, thinner slices and other
random copies, one change at a time, and compares the unscaled channels.
:func:`copies_for` turns the measured error into a number of copies. Both run whole
simulations: each line of the table costs at least as much as the request itself.
"""

import math
from dataclasses import dataclass, replace

import numpy as np

from .api import MAX_GRID, run_simulation
from .engine import copies_needed


@dataclass(frozen=True)
class Change:
    """One line of the table. Changes are root mean square differences between pictures.

    ``channels``: ``{name: {"rms_of_mean", "rms_of_contrast", "mean"}}``. The first two divide
    the difference by the mean and by the standard deviation of the finer picture; ``mean`` is
    the relative change of the picture's average, with its sign. ``None`` if the divisor is 0.
    """

    setting: str
    used: object
    compared_with: object
    channels: dict
    seconds: float


def _unscaled(result):
    """Channels without counting noise, which would hide small changes."""
    return [c for c in result.channels if c.quantity != "electrons"]


def _xy(channel):
    return np.asarray(channel.array, float)[::-1].T  # undo the picture's order: [x, y], both ascending


def _middle(array, shape):
    """Central part of a pattern whose zero frequency is at ``size // 2``."""
    start = [size // 2 - want // 2 for size, want in zip(array.shape, shape, strict=True)]
    return array[tuple(slice(s, s + want) for s, want in zip(start, shape, strict=True))]


def _band(array, shape):
    """A periodic picture at ``shape`` points, with the frequencies that both grids hold."""
    spectrum = np.fft.fftshift(np.fft.fft2(array)) / array.size
    spectrum = _middle(spectrum, shape).copy()
    for axis, size in enumerate(shape):
        if size % 2 == 0:  # the highest frequency has no partner of the other sign
            np.moveaxis(spectrum, axis, 0)[0] = 0
    return np.fft.ifft2(np.fft.ifftshift(spectrum)).real * math.prod(shape)


def on_common_points(one, two) -> tuple[np.ndarray, np.ndarray]:
    """The arrays ``[x, y]`` of two channels at the same points.

    Images on different grids of one box are compared at the frequencies that both hold,
    patterns over the angles that both reach. Scans of one area already share their points.
    """
    a, b = _xy(one), _xy(two)
    if a.shape == b.shape:
        return a, b
    shape = tuple(min(sizes) for sizes in zip(a.shape, b.shape, strict=True))
    if one.unit == "1/Å":
        if not np.allclose(one.spacing, two.spacing, rtol=1e-6):
            raise ValueError("The patterns have different scales.")
        return _middle(a, shape), _middle(b, shape)
    extents = [np.multiply(array.shape, channel.spacing) for array, channel in ((a, one), (b, two))]
    if not np.allclose(*extents, rtol=1e-6):
        raise ValueError("The images show different areas.")
    return _band(a, shape), _band(b, shape)


def difference(one, two) -> dict:
    """Change from channel ``one`` to ``two``, relative to ``two``; see :class:`Change`."""
    a, b = on_common_points(one, two)
    rms, mean, contrast = float(np.sqrt(np.mean((a - b) ** 2))), float(b.mean()), float(b.std())
    return {
        "rms_of_mean": rms / abs(mean) if mean else None,
        "rms_of_contrast": rms / contrast if contrast else None,
        "mean": float(a.mean() - mean) / abs(mean) if mean else None,
    }


def _compare(result, other):
    pairs = list(zip(_unscaled(result), _unscaled(other), strict=True))
    # Labels of a thickness series name the true depth, which can move with the slices.
    return {one.name: difference(one, two) for one, two in pairs}


def _same_detectors(request, result):
    """Open detectors end where the grid ends. Keep that angle when the grid changes."""
    if request.mode != "stem":
        return request
    limit = result.metadata["largest_angle_mrad"]
    detectors = tuple(replace(d, outer_mrad=limit) if d.outer_mrad is None else d for d in request.scan.detectors)
    return request.with_changes(scan=replace(request.scan, detectors=detectors))


def convergence_check(
    request, grid=1.5, slices=0.5, copies=True, prism=True, run=run_simulation, progress=None
) -> list:
    """``[Change, ...]`` for a request: finer grid, thinner slices, other random copies, exact scan.

    ``grid`` and ``slices`` multiply the settings; ``None`` leaves that test out. Random copies
    keep their seed while the grid and the slices change, so these lines hold no chance.
    The line ``seed`` compares two independent averages: its differences are sqrt(2) times
    one standard error, and are divided by sqrt(2) here. ``run`` is called with each request.
    ``progress(text)`` is told which run starts.
    """
    tell = progress or (lambda text: None)
    tell("settings as given")
    base = run(request)
    fixed = _same_detectors(request, base)
    n, out = request.numerics, []

    def compare(setting, used, other, changed, scale=1.0):
        tell(f"{setting} {other}")
        result = run(changed)
        channels = {
            name: {k: None if v is None else v * scale for k, v in row.items()}
            for name, row in _compare(base, result).items()
        }
        out.append(Change(setting, used, other, channels, result.elapsed_seconds))

    if grid:
        points = min(MAX_GRID, math.ceil(n.grid_points * grid / 16) * 16)
        if points > n.grid_points:
            compare("grid", n.grid_points, points, fixed.with_changes(numerics=replace(n, grid_points=points)))
    if slices:
        thickness = n.slice_thickness_angstrom * slices
        changed = replace(n, slice_thickness_angstrom=thickness)
        compare("slices", n.slice_thickness_angstrom, thickness, fixed.with_changes(numerics=changed))
    if copies and max(request.thermal.configurations, request.occupancy.configurations):
        thermal = replace(request.thermal, seed=request.thermal.seed + 1_000_003)
        occupancy = replace(request.occupancy, seed=request.occupancy.seed + 1_000_003)
        changed = fixed.with_changes(thermal=thermal, occupancy=occupancy)
        compare("seed", request.thermal.seed, thermal.seed, changed, 1 / math.sqrt(2))
    if prism and request.mode in ("stem", "4dstem") and request.scan.prism_interpolation:
        changed = fixed.with_changes(scan=replace(fixed.scan, prism_interpolation=0))
        compare("prism", request.scan.prism_interpolation, 0, changed)
    return out


def copies_for(request, changes, target) -> dict:
    """``{channel: copies}`` that bring the error of a point to ``target`` (0.05 for 5 %).

    Uses the line ``seed`` of :func:`convergence_check`.
    """
    row = next((change for change in changes if change.setting == "seed"), None)
    if row is None:
        raise ValueError("The check holds no comparison of random copies.")
    used = max(request.thermal.configurations, request.occupancy.configurations)
    return {
        name: copies_needed(used, values["rms_of_mean"], target)
        for name, values in row.channels.items()
        if values["rms_of_mean"] is not None
    }


def as_text(changes) -> str:
    """The table in plain text, in percent."""

    def percent(value):
        return "     –" if value is None else f"{100 * value:5.2f}%"

    lines = ["Setting, used, compared with | channel | change (of mean) | (of contrast) | of the average"]
    for change in changes:
        for name, row in change.channels.items():
            values = " | ".join(percent(row[k]) for k in ("rms_of_mean", "rms_of_contrast", "mean"))
            lines.append(f"{change.setting} {change.used} → {change.compared_with} | {name} | {values}")
    return "\n".join(lines)
