"""Documented entry points used by the Qt application, workers and scripts.

    from abtem_ase_workbench.core import MicroscopeSettings, SimulationRequest, SpecimenSnapshot
    from abtem_ase_workbench.core.api import run_simulation

    request = SimulationRequest(SpecimenSnapshot.from_atoms(atoms), view_axes)
    result = run_simulation(request)

``run_simulation`` is synchronous and delegates every calculation to
``abtem_ase_workbench.backend``; it adds no physics of its own.
"""

from dataclasses import dataclass, field
import datetime
import math
import time

import numpy as np

from .. import backend
from ..presets import INSTRUMENT_PRESETS, PRESET_LABELS
from .errors import WorkbenchError, translate_exception
from .models import (
    Channel,
    MODES,
    PARAMETRIZATIONS,
    PROBE_MODES,
    PROJECTIONS,
    MicroscopeSettings,
    SimulationResult,
    boundary_kind,
)
from .specimen_tools import occupancy_problem, site_occupancies

MAX_GRID = 4096
PENG_LIMIT = 3.5  # 1/Å; measured, see docs/NUMERICS.md
MAX_RAW_BYTES = 1024**3  # largest 4D data set that is kept with a result


@dataclass
class ValidationReport:
    """``errors`` block a run; ``warnings`` explain a trade-off."""

    errors: list = field(default_factory=list)
    warnings: list = field(default_factory=list)

    @property
    def ok(self):
        return not self.errors

    def raise_for_errors(self):
        if self.errors:
            raise self.errors[0]


def preset_settings(preset_id):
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


def preset_defocus(preset_id):
    """Matching defocus [Å] of a preset with an uncorrected lens, else ``None``."""
    return INSTRUMENT_PRESETS[preset_id].get("defocus")


def preset_choices():
    """``[(preset_id, label), ...]`` for the bundled presets."""
    return [(key, label) for key, label in PRESET_LABELS if key in INSTRUMENT_PRESETS]


def box_extent(specimen):
    """Side lengths [Å] of the calculation box vectors."""
    return np.linalg.norm(specimen.cell, axis=1)


def estimated_pixel_angstrom(specimen, grid_points):
    """Nominal pixel size for a finite or axis-aligned specimen, or ``None``."""
    extent = float(np.max(box_extent(specimen)[:2])) if len(specimen) else 0.0
    return extent / grid_points if extent > 0 else None


def validate_request(request):
    """Cheap checks that need neither abTEM nor a calculation.

    Exact-orientation support for periodic specimens can only be decided by the
    engine's cell preparation, so it is reported by :func:`run_simulation`.
    """
    report = ValidationReport()

    def error(code, summary, action=""):
        report.errors.append(WorkbenchError(code, summary, action))

    specimen = request.specimen
    if len(specimen) == 0:
        error("no_specimen", "There is no specimen to simulate.", "Open or build a specimen first.")
        return report
    if not np.all(np.isfinite(specimen.arrays["positions"])):
        error("bad_positions", "Some atoms have invalid positions.", "Undo the last edit or reopen the file.")
        return report
    if np.any(specimen.arrays["numbers"] < 1):
        error("bad_elements", "Some atoms have no element.", "Select them and set an element.")
    if abs(np.linalg.det(specimen.cell)) < 1e-9:
        error(
            "no_cell",
            "The specimen has no usable calculation box.",
            "Use “Fit box for any tilt” for a particle, or set the cell for a crystal.",
        )
    if boundary_kind(specimen.pbc) == "1d_periodic":
        error(
            "1d_unsupported",
            "Specimens repeating along one direction only are not supported.",
            "Make the specimen finite, for example by cutting a finite specimen.",
        )
    try:
        backend._validated_view_axes(request.view_axes)
    except ValueError as exc:
        error("bad_orientation", str(exc), "Reset the orientation.")
    for text in request.microscope.problems():
        error("bad_microscope", text, "Correct the microscope settings.")

    grid = request.numerics.grid_points
    if isinstance(grid, bool) or not isinstance(grid, (int, np.integer)) or not 16 <= grid <= MAX_GRID:
        error(
            "bad_grid",
            f"The calculation grid must be a whole number from 16 to {MAX_GRID}.",
            "Choose another calculation quality.",
        )
    if request.mode == "tem":
        dose = request.tem.dose_per_angstrom2
        if not (isinstance(dose, (int, float)) and math.isfinite(dose) and dose > 0):
            error("bad_dose", "Electron dose must be greater than zero.", "Enter a dose in e⁻/Å².")
    elif request.diffraction.max_angle_mrad is not None and not (
        math.isfinite(request.diffraction.max_angle_mrad) and request.diffraction.max_angle_mrad > 0
    ):
        error(
            "bad_angle",
            "The largest diffraction angle must be greater than zero.",
            "Enter an angle in mrad, or use the automatic range.",
        )
    _check_new_settings(request, error, report.warnings.append, lambda: report.errors)
    if specimen.boundary_kind == "2d_periodic" and tuple(specimen.pbc) == (True, True, False):
        c = specimen.cell[2]
        height = float(np.linalg.norm(c))
        if height > 0 and np.ptp(specimen.arrays["positions"] @ (c / height)) > height + 1e-9:
            error(
                "slab_box_too_thin",
                "This sheet is thicker than its cell, so it would overlap itself.",
                "Add vacuum along the c axis.",
            )
    if report.errors:
        return report

    pixel = estimated_pixel_angstrom(specimen, grid)
    if pixel and pixel > 0.3:
        report.warnings.append(
            f"Pixels will be about {pixel:.2g} Å, so fine detail may be missing. "
            "Choose a higher calculation quality or a smaller box."
        )
    if grid > 2048:
        report.warnings.append("This is a very fine grid. It may be slow and need a lot of memory.")
    occupancy = occupancy_problem(specimen)
    if occupancy and not request.occupancy.configurations:
        report.warnings.append(occupancy)
    if request.mode == "diffraction" and specimen.boundary_kind == "finite":
        report.warnings.append("A finite specimen gives broadened spots, not the sharp ones of an extended crystal.")
    if specimen.boundary_kind == "2d_periodic" and box_extent(specimen)[2] < 5.0:
        report.warnings.append("This sheet has very little vacuum above and below it.")
    return report


def _check_new_settings(request, error, warn, report_errors):
    """Limits of the settings added in version 2.1."""

    def number(value, low, high):
        return (
            isinstance(value, (int, float))
            and not isinstance(value, bool)
            and math.isfinite(value)
            and low <= value <= high
        )

    if request.mode not in MODES:
        error("script_result", "This result came from a script and cannot be repeated here.", "Run the script again.")
        return
    from .engine import electron_wavelength

    n, thermal, probe, scan = request.numerics, request.thermal, request.probe, request.scan
    if not number(n.slice_thickness_angstrom, 0.1, 10):
        error("bad_slices", "Slice thickness must be between 0.1 and 10 Å.", "Use 1 Å unless you test convergence.")
    elif n.slice_thickness_angstrom > 2:
        warn("Slices above 2 Å are thicker than most atomic layers and make the result less accurate.")
    if n.parametrization not in PARAMETRIZATIONS or n.projection not in PROJECTIONS:
        error("bad_potential", "Unknown potential model.", "Choose one from the list.")
    if n.projection == "finite" and number(n.slice_thickness_angstrom, 0.26, 10):
        warn(
            "Atoms cut by slices need thin slices, or the result depends on where the cuts fall. "
            "Use slices of 0.25 Å or less."
        )
    if n.device not in ("cpu", "gpu"):
        error("bad_device", "The calculation device must be the processor or a graphics card.")
    elif n.device == "gpu" and not gpu_available():
        error(
            "no_gpu",
            "No usable graphics card was found.",
            "Calculate on the processor. A graphics card needs an NVIDIA GPU and the package CuPy.",
        )
    if not (isinstance(n.focal_samples, int) and (n.focal_samples == 0 or 3 <= n.focal_samples <= 101)):
        error("bad_focus_samples", "Use 0, or between 3 and 101 focus steps.")
    if not (isinstance(thermal.configurations, int) and 0 <= thermal.configurations <= 1000):
        error("bad_vibration", "Use between 0 and 1000 vibrating copies.")
    elif thermal.configurations:
        sigmas = thermal.rms_displacement_angstrom
        values = sigmas.values() if isinstance(sigmas, dict) else [sigmas]
        if not all(number(v, 0, 1) for v in values):
            error("bad_vibration", "Vibration amplitudes must be between 0 and 1 Å.")
        elif isinstance(sigmas, dict) and not _elements(request) <= set(sigmas):
            error("bad_vibration", "Give a vibration amplitude for every element of the specimen.")
        if request.mode == "exit_wave":
            error(
                "phase_of_average",
                "An exit wave belongs to one arrangement of atoms, so it has no average.",
                "Turn vibration off for this simulation type.",
            )
        elif thermal.configurations < 8:
            warn("Fewer than 8 vibrating copies give a noisy average. Compare with a larger number.")
    copies = request.occupancy.configurations
    if isinstance(copies, bool) or not (isinstance(copies, int) and 0 <= copies <= 1000):
        error("bad_occupancy", "Use between 0 and 1000 arrangements of partly occupied sites.")
    elif copies and not site_occupancies(request.specimen):
        error(
            "no_shared_sites",
            "This specimen has no partly occupied sites.",
            "Set the number of arrangements to zero.",
        )
    elif copies and request.mode == "exit_wave":
        error(
            "phase_of_average",
            "An exit wave belongs to one arrangement of atoms, so it has no average.",
            "Set the number of arrangements to zero for this simulation type.",
        )
    elif copies and max(copies, thermal.configurations) < 8:
        warn("Fewer than 8 arrangements of a mixed crystal give a noisy average. Compare with a larger number.")
    step = request.thickness_step_angstrom
    if step is not None and not number(step, n.slice_thickness_angstrom, 1e5):
        error("bad_thickness", "The thickness step must be at least one slice.", "Enter a larger step.")
    elif step is not None and request.mode in PROBE_MODES:
        error(
            "bad_thickness",
            "A thickness series is available for TEM images, diffraction and exit waves only.",
            "Turn the thickness series off.",
        )
    if request.mode not in PROBE_MODES:
        return
    if not number(probe.semiangle_mrad, 0.05, 200):
        error("bad_probe", "The probe semi-angle must be between 0.05 and 200 mrad.")
        return
    if not number(probe.source_size_angstrom, 0, 100) or not number(probe.minimum_box_angstrom, 0, 1000):
        error("bad_probe", "Source size and probe box must be zero or more.")
    if request.microscope.focal_spread_angstrom and not n.focal_samples:
        warn(
            "Focus spread is not included in this simulation type unless you set focus steps under Calculation details."
        )
    if request.microscope.objective_aperture_mrad is not None:
        warn("The objective aperture belongs to TEM images and is not used here.")
    if (
        request.specimen.boundary_kind == "finite"
        and np.min(box_extent(request.specimen)[:2]) < probe.minimum_box_angstrom
    ):
        warn(
            f"The box is smaller than {probe.minimum_box_angstrom:g} Å, so the probe may overlap itself. Fit a larger box."
        )
    if request.mode == "cbed":
        return
    if scan.step_angstrom is not None and not number(scan.step_angstrom, 0.01, 100):
        error("bad_scan", "The scan step must be between 0.01 and 100 Å.")
    if scan.region_angstrom is not None and not (
        len(scan.region_angstrom) == 4
        and all(number(v, -1e5, 1e5) for v in scan.region_angstrom)
        and min(scan.region_angstrom[2:]) > 0
    ):
        error("bad_scan", "The scan area needs a width and height greater than zero.")
    if not report_errors():
        positions = _scan_positions(request)
        if positions > 2000:
            warn(
                f"The scan has about {positions:,} probe positions and may take long. A chosen scan area, a larger "
                "step or PRISM is faster."
            )
    if scan.dose_per_angstrom2 is not None and not number(scan.dose_per_angstrom2, 1e-6, 1e15):
        error("bad_dose", "Electron dose must be greater than zero.", "Leave it empty for no noise.")
    if scan.dose_per_angstrom2 is not None and (
        request.mode == "4dstem" or any(d.kind == "quadrant" for d in scan.detectors)
    ):
        warn("Counting noise is added to ring detectors only, not to quadrants or 4D-STEM patterns.")
    if scan.prism_interpolation not in range(0, 9):
        error("bad_prism", "PRISM interpolation must be between 0 and 8.")
    elif scan.prism_interpolation and not backend.prism_is_reliable():
        error(
            "prism_version",
            "The fast scan method (PRISM) gives wrong intensities in this version of abTEM.",
            "Use the exact method, or install abTEM 1.1 or later.",
        )
    elif scan.prism_interpolation and (request.microscope.beam_tilt_right_mrad or request.microscope.beam_tilt_up_mrad):
        error(
            "prism_tilt",
            "The fast scan method (PRISM) cannot tilt the beam.",
            "Use the exact method, or set the beam tilt to zero.",
        )
    elif scan.prism_interpolation > 1:
        warn("PRISM interpolation above 1 is an approximation. Compare one scan with the exact method.")
    if request.mode == "stem":
        names = [d.name for d in scan.detectors]
        if not names or len(set(names)) != len(names):
            error("bad_detectors", "Every detector needs its own name, and there must be at least one.")
        for d in scan.detectors:
            outer = math.inf if d.outer_mrad is None else d.outer_mrad
            if d.kind not in ("annular", "quadrant") or not number(d.inner_mrad, 0, 2000) or not d.inner_mrad < outer:
                error("bad_detectors", f"Detector “{d.name}”: the outer angle must be larger than the inner one.")
        if not report_errors() and n.parametrization == "peng":
            limit = PENG_LIMIT * electron_wavelength(request.microscope.voltage_kv) * 1e3
            if any(d.outer_mrad is None or d.outer_mrad > limit for d in scan.detectors):
                warn(
                    f"Above about {limit:.0f} mrad the Peng atom model differs from the other two by up to 30 % in "
                    "signal. Use Lobato or Kirkland for this detector."
                )
        if not report_errors():
            _warn_about_the_edge(request, warn)
        if not report_errors() and n.projection == "infinite":
            _warn_about_placement(request, warn)


def probe_pixel_angstrom(request):
    """Largest pixel of the box that a probe calculation will use, before tilting."""
    from .engine import probe_room

    sides = box_extent(request.specimen)[:2]
    if request.specimen.boundary_kind != "finite":
        sides = np.ceil(probe_room(request) / sides - 1e-9) * sides
    return float(np.max(sides)) / request.numerics.grid_points


def _warn_about_the_edge(request, warn):
    """A detector needs the potential up to its outer angle plus the semi-angle of the probe."""
    from .engine import largest_angle

    limit = largest_angle(request.microscope.voltage_kv, probe_pixel_angstrom(request))
    edge, alpha = limit - request.probe.semiangle_mrad, request.probe.semiangle_mrad
    for detector in request.scan.detectors:
        if detector.outer_mrad is not None and edge < detector.outer_mrad <= limit:
            grid = math.ceil(request.numerics.grid_points * (detector.outer_mrad + alpha) / limit / 16) * 16
            warn(
                f"The signal of “{detector.name}” beyond {max(edge, 0):.0f} mrad will be too weak, because this grid "
                f"ends at {limit:.0f} mrad. Use at least {grid} grid points."
            )


def _warn_about_placement(request, warn):
    from .engine import placement_loss

    pixel, voltage = probe_pixel_angstrom(request), request.microscope.voltage_kv
    detector = max((d for d in request.scan.detectors if d.kind == "annular"), key=lambda d: d.inner_mrad, default=None)
    if detector is None:
        return
    loss = placement_loss(voltage, pixel, detector.inner_mrad)
    if loss > 0.1:
        needed = next(
            (
                g
                for g in range(256, MAX_GRID + 1, 128)
                if placement_loss(voltage, pixel * request.numerics.grid_points / g, detector.inner_mrad) <= 0.1
            ),
            MAX_GRID,
        )
        warn(
            f"In “{detector.name}”, equal atoms can differ by {100 * loss:.0f} % or more, because atoms fall between "
            f"grid points. About {needed} grid points bring this below 10 %."
        )


def _scan_positions(request):
    """Rough number of probe positions, for a warning before a long run."""
    from .engine import PROBE_MARGIN_ANGSTROM, scan_step

    region, specimen = request.scan.region_angstrom, request.specimen
    if region is not None:
        size = region[2:]
    elif specimen.boundary_kind == "finite":
        size = np.ptp(specimen.arrays["positions"] @ request.view_axes, axis=0)[:2] + 2 * PROBE_MARGIN_ANGSTROM
    else:
        size = np.abs(specimen.cell @ request.view_axes).max(axis=0)[:2]
    return int(np.prod(np.ceil(np.asarray(size) / scan_step(request))))


def _elements(request):
    """Elements that the calculation will contain."""
    from ase.data import chemical_symbols

    found = {chemical_symbols[number] for number in np.unique(request.specimen.arrays["numbers"])}
    if request.occupancy.configurations:
        for _, fractions in site_occupancies(request.specimen):
            found |= set(fractions)
    return found


def gpu_available():
    """Whether abTEM could calculate on a graphics card here."""
    try:
        import cupy

        return cupy.cuda.runtime.getDeviceCount() > 0
    except Exception:  # not installed, no driver, or no card
        return False


def largest_detector_angle(specimen, voltage_kv, grid_points):
    """Largest scattering angle [mrad] a calculation holds, estimated before it runs."""
    from .engine import largest_angle

    pixel = estimated_pixel_angstrom(specimen, grid_points)
    return largest_angle(voltage_kv, pixel) if pixel else None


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
    from ..backend import abtem_array_to_ase_screen as screen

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
    from .engine import options_from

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
    from .engine import RUNNERS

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


def run_simulation(request, progress=None):
    """Run one request and return a :class:`SimulationResult`.

    ``progress(stage)`` is called with ``"preparing"``, ``"computing"`` (scans
    add a percentage) and ``"finishing"``. Every failure is raised as
    :class:`WorkbenchError`, with the original exception chained for the
    diagnostic log.
    """
    progress = progress or (lambda stage: None)
    validate_request(request).raise_for_errors()
    started = datetime.datetime.now(datetime.timezone.utc)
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
    except Exception as exc:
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
