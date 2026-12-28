"""Documented entry points used by the Qt application, workers and scripts.

    from abtem_ase_workbench.core import MicroscopeSettings, SimulationRequest, SpecimenSnapshot
    from abtem_ase_workbench.core.api import run_simulation

    request = SimulationRequest(SpecimenSnapshot.from_atoms(atoms), view_axes)
    result = run_simulation(request)

``run_simulation`` is synchronous and delegates every calculation to
``abtem_ase_workbench.backend``; it adds no physics of its own.
"""

import datetime
import time
from collections.abc import Callable

import numpy as np

from .. import backend
from ..pictures import abtem_array_to_ase_screen as screen
from ..presets import INSTRUMENT_PRESETS, PRESET_LABELS
from .engine import RUNNERS, options_from
from .errors import WorkbenchError, translate_exception
from .models import Channel, MicroscopeSettings, SimulationRequest, SimulationResult
from .validation import (
    MAX_GRID,
    PENG_LIMIT,
    ValidationReport,
    box_extent,
    estimated_pixel_angstrom,
    gpu_available,
    largest_detector_angle,
    probe_pixel_angstrom,
    validate_request,
)

__all__ = [
    "MAX_GRID",
    "MAX_RAW_BYTES",
    "PENG_LIMIT",
    "ValidationReport",
    "box_extent",
    "estimated_pixel_angstrom",
    "gpu_available",
    "largest_detector_angle",
    "preset_choices",
    "preset_defocus",
    "preset_settings",
    "probe_pixel_angstrom",
    "run_simulation",
    "validate_request",
]

MAX_RAW_BYTES = 1024**3  # largest 4D data set that is kept with a result


def preset_settings(preset_id: str) -> MicroscopeSettings:
    """Bundled preset as :class:`MicroscopeSettings` (values unchanged, units converted)."""
    values = INSTRUMENT_PRESETS[preset_id]
    return MicroscopeSettings(
        voltage_kv=values["voltage"],
        defocus_angstrom=values.get("defocus", 0.0),
        cs_angstrom=values["cs"],
        focal_spread_angstrom=values["focal_spread"],
        angular_spread_mrad=round(values["angular_spread"] * 1e3, 12),
        preset_id=preset_id,
    )


def preset_defocus(preset_id: str) -> float | None:
    """Matching defocus [Å] of a preset with an uncorrected lens, else ``None``."""
    return INSTRUMENT_PRESETS[preset_id].get("defocus")


def preset_choices() -> list[tuple[str, str]]:
    """``[(preset_id, label), ...]`` for the bundled presets."""
    return [(key, label) for key, label in PRESET_LABELS if key in INSTRUMENT_PRESETS]


def _load_engine():
    """Load abTEM with repeatable FFT plans.

    FFTW's default "measure" planning times candidate plans and may pick a
    different one each run, which changes the last digits and can flip single
    Poisson counts. "Estimate" always picks the same plan. The mathematics is
    identical; only run-to-run rounding is removed.
    """
    engine = backend._load_abtem()
    engine.config.set({"fftw.planning_effort": "FFTW_ESTIMATE"})
    return engine


def _series_channels(request, metadata, collected):
    """Raw pictures of the imaging modes, one per thickness, last one first."""
    reciprocal = request.mode == "diffraction"
    spacing = tuple(metadata["reciprocal_sampling_inverse_angstrom" if reciprocal else "actual_sampling_angstrom"])
    channels = []
    for item in reversed(collected["series"]):
        depth = item["thickness_angstrom"]
        label = "" if depth is None else f", {depth:.1f} Å"
        if reciprocal:
            channels.append(
                Channel(
                    f"Intensity{label}",
                    screen(item["intensity"]).astype(np.float32),
                    spacing,
                    "1/Å",
                    "fraction of the beam per pixel",
                )
            )
        else:
            channels += [
                Channel(f"Counts{label}", screen(item["counts"]).astype(np.float32), spacing, "Å", "electrons"),
                Channel(
                    f"No noise{label}",
                    screen(item["intensity"]).astype(np.float32),
                    spacing,
                    "Å",
                    "incident intensity = 1",
                ),
            ]
    return channels


def _run_imaging(request, atoms):
    collected = {}
    run = backend.simulate_diffraction_from_atoms if request.mode == "diffraction" else backend.simulate_tem_from_atoms
    image, metadata = run(
        atoms,
        extra_metadata=dict(request.provenance),
        options=options_from(request),
        collect=collected,
        **request.to_backend_kwargs(),
    )
    if request.thickness_step_angstrom:
        metadata["thicknesses_angstrom"] = [item["thickness_angstrom"] for item in collected["series"]]
        if request.mode == "tem":
            metadata["engine_defocus_series_angstrom"] = [i["engine_defocus_angstrom"] for i in collected["series"]]
    return image, metadata, _series_channels(request, metadata, collected), {}


def _run_native(request, progress):
    channels, arrays, metadata = RUNNERS[request.mode](request, progress)
    if sum(array.nbytes for array in arrays.values()) > MAX_RAW_BYTES:
        raise WorkbenchError(
            "too_much_data",
            "This would produce more than 1 GB of raw data.",
            "Use fewer scan positions or a smaller pattern angle, or run it from a script, which can write to disk.",
        )
    backend._add_annotations(metadata, dict(request.provenance))
    first = channels[0]
    image = backend.safe_normalize(first.array)
    metadata.update(returned_array_shape=list(image.shape), display_channel=first.name)
    return image, metadata, channels, arrays


def run_simulation(request: SimulationRequest, progress: Callable[[str], None] | None = None) -> SimulationResult:
    """Run one request and return a :class:`SimulationResult`.

    ``progress(stage)`` is called with ``"preparing"``, ``"computing"`` (scans
    add a percentage) and ``"finishing"``. Every failure is raised as
    :class:`WorkbenchError`, with the original exception chained for the
    diagnostic log.
    """
    progress = progress or (lambda stage: None)
    validate_request(request).raise_for_errors()
    started = datetime.datetime.now(datetime.UTC)
    clock = time.perf_counter()
    try:
        progress("preparing")
        _load_engine()
        progress("computing")
        if request.mode in ("tem", "diffraction"):
            image, metadata, channels, arrays = _run_imaging(request, request.specimen.to_atoms())
        else:
            image, metadata, channels, arrays = _run_native(request, progress)
        progress("finishing")
    except WorkbenchError:
        raise  # already explained; naming it as its own cause would make it impossible to send between processes
    except Exception as exc:  # boundary to the engine: anything it raises is explained, with the cause attached
        raise translate_exception(exc) from exc
    metadata["boundary_kind"] = request.specimen.boundary_kind
    metadata["specimen_checksum_sha256"] = request.specimen.checksum
    metadata["request_id"] = request.request_id
    return SimulationResult(
        request=request,
        image=image,
        metadata=metadata,
        started=started.isoformat(timespec="seconds"),
        elapsed_seconds=round(time.perf_counter() - clock, 3),
        channels=tuple(channels),
        arrays=arrays,
    )
