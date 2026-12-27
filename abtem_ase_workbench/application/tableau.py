"""Thickness-defocus tableau against a measured image.

Every simulated picture of a set of runs is laid over the measurement, moved to its best position and
scored. The result is a ranking, not a measurement of thickness or defocus: different combinations often
give nearly the same picture, and the ranking says how many do.
"""

from __future__ import annotations

import csv
import math
from collections.abc import Iterable
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np

from ..core.errors import WorkbenchError
from ..core.models import SimulationRequest, SimulationResult
from .analysis import SCALINGS, compare_images
from .measured import Calibration, ProcessedData
from .registration import correlation, find_shift
from .sweeps import SweepPlan

METRICS = ("ncc", "r_contrast")
NOT_UNIQUE = (
    "The best match is not proof of thickness or defocus. Pictures can repeat with both, and wrong tilt, aberrations "
    "or structure can be hidden by them. Check with an independent thickness and a focal series."
)


def tableau_requests(base: SimulationRequest, defocus_angstrom, thickness_step_angstrom: float) -> list:
    """One TEM run per defocus; each gives every thickness up to that of the specimen in steps.

    Defocus is counted from the middle of the part of the specimen that is present at each thickness.
    """
    if base.mode != "tem":
        raise WorkbenchError("bad_tableau", "A tableau needs TEM images.", "Choose the TEM simulation type.")
    plan = SweepPlan(
        replace(base, thickness_step_angstrom=float(thickness_step_angstrom)),
        {"defocus_angstrom": [float(v) for v in defocus_angstrom]},
    )
    return plan.requests()


@dataclass(frozen=True, eq=False)
class Candidate:
    """One simulated picture with the settings that made it. ``periodic``: it repeats at its borders."""

    array: np.ndarray
    pixel_angstrom: tuple[float, float]
    defocus_angstrom: float | None
    thickness_angstrom: float | None
    request_id: str = ""
    periodic: bool = True
    label: str = ""


def candidates_from(results: Iterable[SimulationResult], channel: str = "No noise") -> list[Candidate]:
    """All pictures whose channel name starts with ``channel``, for every thickness of every result."""
    out = []
    for result in results:
        depths = list(reversed(result.metadata.get("thicknesses_angstrom") or [None]))
        chosen = [c for c in result.channels if c.name == channel or c.name.startswith(f"{channel}, ")]
        if len(chosen) != len(depths):
            depths = [None] * len(chosen)
        for item, depth in zip(chosen, depths, strict=True):
            out.append(
                Candidate(
                    np.asarray(item.array),
                    (float(item.spacing[0]), float(item.spacing[1])),
                    float(result.request.microscope.defocus_angstrom),
                    depth,
                    result.request.request_id,
                    result.request.specimen.boundary_kind != "finite",
                    item.name,
                )
            )
    if not out:
        raise WorkbenchError("no_candidates", f"The results have no picture called “{channel}”.")
    return out


@dataclass(frozen=True)
class RankedCandidate:
    rank: int
    defocus_angstrom: float | None
    thickness_angstrom: float | None
    ncc: float
    r_contrast: float
    scale: float
    offset: float
    shift_right_angstrom: float
    shift_up_angstrom: float
    indistinguishable: bool
    request_id: str
    index: int  # position in the list of candidates


@dataclass(frozen=True)
class Ranking:
    """Best first. ``tolerance`` is the difference in the metric below which two candidates count as equal."""

    rows: tuple[RankedCandidate, ...]
    metric: str
    tolerance: float
    warnings: tuple[str, ...]

    @property
    def best(self) -> RankedCandidate:
        return self.rows[0]

    def table(self, metric: str | None = None) -> tuple[list, list, np.ndarray]:
        """(thicknesses, defocus values, metric[thickness, defocus]) for a tableau map; NaN where missing."""
        metric = metric or self.metric
        depths = sorted({r.thickness_angstrom for r in self.rows}, key=lambda v: (v is None, v))
        focuses = sorted({r.defocus_angstrom for r in self.rows}, key=lambda v: (v is None, v))
        out = np.full((len(depths), len(focuses)), np.nan)
        for r in self.rows:
            out[depths.index(r.thickness_angstrom), focuses.index(r.defocus_angstrom)] = getattr(r, metric)
        return depths, focuses, out

    def record(self) -> dict[str, Any]:
        return {**vars(self), "rows": [vars(r) for r in self.rows], "warnings": list(self.warnings)}


def _in_frame(candidate: Candidate, shape: tuple[int, int], pixel: tuple[float, float]) -> np.ndarray:
    """The candidate at the pixel size of the measurement, repeated if it is periodic, middle on middle.

    The measurement is usually the coarser one, so the simulation is averaged over a measured pixel first.
    """
    from scipy import ndimage

    array = np.asarray(candidate.array, float)
    ratio = [pixel[1] / candidate.pixel_angstrom[1], pixel[0] / candidate.pixel_angstrom[0]]
    mode = "wrap" if candidate.periodic else "nearest"
    # A square pixel of width w has variance w²/12; the simulated pixel already has its own share.
    blur = [math.sqrt(max(0.0, r * r - 1) / 12) for r in ratio]
    if max(blur) > 0:
        array = ndimage.gaussian_filter(array, blur, mode=mode)
    middle = [(n - 1) / 2 for n in shape]
    where = np.meshgrid(
        *[(np.arange(n) - m) * r + (s - 1) / 2 for n, m, r, s in zip(shape, middle, ratio, array.shape, strict=True)],
        indexing="ij",
    )
    if candidate.periodic:
        return ndimage.map_coordinates(array, where, order=3, mode="grid-wrap")
    return ndimage.map_coordinates(array, where, order=1, mode="constant", cval=np.nan)


def rank_candidates(
    measured: ProcessedData,
    candidates: Iterable[Candidate],
    metric: str = "ncc",
    scaling: str = "scale and offset",
    tolerance: float = 0.02,
    largest_shift_angstrom: float | None = None,
) -> Ranking:
    """Rank simulated pictures by their agreement with a measured one.

    ``measured`` must be calibrated in Å and already turned so that its axes are those of the simulation
    (:func:`registration.register` and :func:`registration.resample_measured`). Only the position is
    fitted here, for every candidate by itself, plus the brightness given by ``scaling``. ``ncc`` ignores
    absolute contrast; ``r_contrast`` with ``scaling="fixed"`` tests it.
    """
    if metric not in METRICS or scaling not in SCALINGS:
        raise ValueError(f"metric must be one of {METRICS} and scaling one of {SCALINGS}")
    if measured.calibration.unit != "Å":
        raise WorkbenchError(
            "no_calibration", "The measured image has no pixel size in Å.", "Enter or measure its pixel size first."
        )
    pixel, target = measured.calibration.pixel, measured.array
    middle = np.where(np.isfinite(target), target, np.nanmean(target))
    limit = None if largest_shift_angstrom is None else largest_shift_angstrom / min(pixel)
    found = []
    for index, candidate in enumerate(candidates):
        drawn = _in_frame(candidate, target.shape, pixel)
        # The taper at the borders pulls a shift towards zero, so what is left is searched for again.
        moved, right, down = drawn, 0.0, 0.0
        for reach in (limit, 1.0, 1.0):
            filled = np.where(np.isfinite(moved), moved, np.nanmean(moved))
            left = find_shift(filled, middle, "cross", largest_px=reach)
            right, down = right + left.right_px, down + left.down_px
            moved = _shifted(candidate, target.shape, pixel, right, down)
            if math.hypot(left.right_px, left.down_px) < 0.02:
                break
        result = compare_images(target, moved, scaling)
        found.append((index, candidate, (right, down), result, correlation(target, moved)))
    if not found:
        raise WorkbenchError("no_candidates", "There is nothing to compare.", "Run a simulation first.")
    # A picture that fits only with inverted contrast is ranked after all others.
    found.sort(key=lambda f: (f[3].scale < 0, -f[4] if metric == "ncc" else f[3].r_contrast))
    values = [f[4] if metric == "ncc" else f[3].r_contrast for f in found]
    rows = tuple(
        RankedCandidate(
            rank=i + 1,
            defocus_angstrom=c.defocus_angstrom,
            thickness_angstrom=c.thickness_angstrom,
            ncc=ncc,
            r_contrast=result.r_contrast,
            scale=result.scale,
            offset=result.offset,
            shift_right_angstrom=shift[0] * pixel[0],
            shift_up_angstrom=-shift[1] * pixel[1],
            indistinguishable=abs(values[i] - values[0]) <= tolerance,
            request_id=c.request_id,
            index=index,
        )
        for i, (index, c, shift, result, ncc) in enumerate(found)
    )
    equal = sum(r.indistinguishable for r in rows)
    warnings = [NOT_UNIQUE]
    if equal > 1:
        warnings.insert(0, f"{equal} of {len(rows)} candidates match equally well, within {tolerance:g} of the best.")
    if rows[0].scale < 0:
        warnings.insert(0, "All candidates fit only with inverted contrast.")
    if metric == "ncc" and rows[0].ncc < 0.5:
        warnings.insert(0, "Even the best match is poor. Check structure, orientation, pixel size and noise.")
    return Ranking(rows, metric, float(tolerance), tuple(warnings))


def _shifted(candidate, shape, pixel, right_px, down_px):
    from .registration import matrix_from, resample

    if not candidate.periodic:
        return resample(_in_frame(candidate, shape, pixel), matrix_from(-right_px, -down_px), shape, "bilinear")
    # Move the periodic picture itself, which needs no border.
    step = (right_px * pixel[0] / candidate.pixel_angstrom[0], down_px * pixel[1] / candidate.pixel_angstrom[1])
    from scipy import ndimage

    array = ndimage.shift(np.asarray(candidate.array, float), (step[1], step[0]), order=3, mode="grid-wrap")
    return _in_frame(replace(candidate, array=array), shape, pixel)


def save_ranking(ranking: Ranking, path: str | Path) -> Path:
    """CSV with one row per candidate and the warnings as comment lines at the top."""
    path = Path(path).with_suffix(".csv")
    with path.open("w", newline="", encoding="utf-8") as stream:
        for text in ranking.warnings:
            stream.write(f"# {text}\n")
        writer = csv.DictWriter(stream, list(vars(ranking.rows[0])))
        writer.writeheader()
        writer.writerows(vars(r) for r in ranking.rows)
    return path


def measured_from_array(array: np.ndarray, pixel_angstrom: float) -> ProcessedData:
    """A calibrated image from an array in memory, for scripts."""
    from .measured import MeasuredData

    calibration = Calibration((pixel_angstrom, pixel_angstrom), "Å", "entered")
    return MeasuredData(np.asarray(array), calibration).process()
