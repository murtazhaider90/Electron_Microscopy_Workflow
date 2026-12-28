"""Which requests are allowed. Cheap checks that need neither abTEM nor a calculation.

Each function looks at one topic and adds to a :class:`ValidationReport`: errors
block a run, warnings explain a trade-off. The limits are those of the program or of
the engine; where a limit was measured, the constant names the page that shows it.
"""

import math
from dataclasses import dataclass, field

import numpy as np

from .. import backend
from ..occupancy import OccupancyError, check_sites, site_occupancies
from ..orientation import validated_view_axes
from .engine import (
    PROBE_MARGIN_ANGSTROM,
    electron_wavelength,
    largest_angle,
    placement_loss,
    probe_room,
    scan_step,
)
from .errors import WorkbenchError
from .models import (
    MODES,
    PARAMETRIZATIONS,
    PROBE_MODES,
    PROJECTIONS,
    SimulationRequest,
    SpecimenSnapshot,
    boundary_kind,
    is_number,
)
from .specimen_tools import occupancy_problem

MIN_GRID, MAX_GRID = 16, 4096
PENG_LIMIT = 3.5  # 1/Å; measured, see docs/NUMERICS.md


@dataclass
class ValidationReport:
    """``errors`` block a run; ``warnings`` explain a trade-off."""

    errors: list[WorkbenchError] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.errors

    def raise_for_errors(self) -> None:
        """Raise the first error, if there is one."""
        if self.errors:
            raise self.errors[0]

    def error(self, code: str, summary: str, action: str = "") -> None:
        self.errors.append(WorkbenchError(code, summary, action))

    def warn(self, text: str) -> None:
        self.warnings.append(text)


def _within(value, low, high):
    return is_number(value) and low <= value <= high


def validate_request(request: SimulationRequest) -> ValidationReport:
    """Check a request without running it.

    Exact-orientation support for periodic specimens can only be decided by the
    engine's cell preparation, so it is reported by ``run_simulation``.
    """
    report = ValidationReport()
    if not _check_atoms(request.specimen, report):
        return report
    _check_boundaries(request.specimen, report)
    _check_view_and_microscope(request, report)
    _check_grid(request.numerics.grid_points, report)
    _check_dose_and_range(request, report)
    if request.mode in MODES:
        _check_slices_and_potential(request.numerics, report)
        _check_device_and_focus(request.numerics, report)
        _check_vibration(request, report)
        _check_occupancy(request, report)
        _check_thickness_series(request, report)
        if request.mode in PROBE_MODES and _check_probe(request, report) and request.mode != "cbed":
            _check_scan_area(request, report)
            _check_scan_noise(request, report)
            _check_prism(request, report)
            if request.mode == "stem":
                _check_detectors(request, report)
    else:
        report.error(
            "script_result", "This result came from a script and cannot be repeated here.", "Run the script again."
        )
    _check_sheet(request.specimen, report)
    if report.ok:
        _warn_about_quality(request, report)
    return report


# ---------------------------------------------------------------- specimen
def _check_atoms(specimen, report):
    """Whether there are atoms at valid positions, without which no other check makes sense."""
    if len(specimen) == 0:
        report.error("no_specimen", "There is no specimen to simulate.", "Open or build a specimen first.")
        return False
    if not np.all(np.isfinite(specimen.arrays["positions"])):
        report.error("bad_positions", "Some atoms have invalid positions.", "Undo the last edit or reopen the file.")
        return False
    if np.any(specimen.arrays["numbers"] < 1):
        report.error("bad_elements", "Some atoms have no element.", "Select them and set an element.")
    return True


def _check_boundaries(specimen, report):
    if abs(np.linalg.det(specimen.cell)) < 1e-9:
        report.error(
            "no_cell",
            "The specimen has no usable calculation box.",
            "Use “Fit box for any tilt” for a particle, or set the cell for a crystal.",
        )
    if boundary_kind(specimen.pbc) == "1d_periodic":
        report.error(
            "1d_unsupported",
            "Specimens repeating along one direction only are not supported.",
            "Make the specimen finite, for example by cutting a finite specimen.",
        )


def _check_sheet(specimen, report):
    """A repeating sheet must fit between its own copies along c."""
    if tuple(specimen.pbc) != (True, True, False):
        return
    c = specimen.cell[2]
    height = float(np.linalg.norm(c))
    if height > 0 and np.ptp(specimen.arrays["positions"] @ (c / height)) > height + 1e-9:
        report.error(
            "slab_box_too_thin",
            "This sheet is thicker than its cell, so it would overlap itself.",
            "Add vacuum along the c axis.",
        )


# --------------------------------------------- settings that every mode has
def _check_view_and_microscope(request, report):
    try:
        validated_view_axes(request.view_axes)
    except ValueError as exc:
        report.error("bad_orientation", str(exc), "Reset the orientation.")
    for text in request.microscope.problems():
        report.error("bad_microscope", text, "Correct the microscope settings.")


def _check_grid(grid, report):
    if isinstance(grid, bool) or not isinstance(grid, (int, np.integer)) or not MIN_GRID <= grid <= MAX_GRID:
        report.error(
            "bad_grid",
            f"The calculation grid must be a whole number from {MIN_GRID} to {MAX_GRID}.",
            "Choose another calculation quality.",
        )


def _check_dose_and_range(request, report):
    limit = request.diffraction.max_angle_mrad
    if request.mode == "tem":
        dose = request.tem.dose_per_angstrom2
        if not (isinstance(dose, (int, float)) and math.isfinite(dose) and dose > 0):
            report.error("bad_dose", "Electron dose must be greater than zero.", "Enter a dose in e⁻/Å².")
    elif limit is not None and not (math.isfinite(limit) and limit > 0):
        report.error(
            "bad_angle",
            "The largest diffraction angle must be greater than zero.",
            "Enter an angle in mrad, or use the automatic range.",
        )


def _check_slices_and_potential(numerics, report):
    slices = numerics.slice_thickness_angstrom
    if not _within(slices, 0.1, 10):
        report.error(
            "bad_slices", "Slice thickness must be between 0.1 and 10 Å.", "Use 1 Å unless you test convergence."
        )
    elif slices > 1:
        report.warn(
            "Slices above 1 Å can hold the atomic layers unevenly, which moves them along the beam and can change "
            "dark-field signals by a quarter. Use 1 Å or less."
        )
    if numerics.parametrization not in PARAMETRIZATIONS or numerics.projection not in PROJECTIONS:
        report.error("bad_potential", "Unknown potential model.", "Choose one from the list.")
    if numerics.projection == "finite" and _within(slices, 0.26, 10):
        report.warn(
            "Atoms cut by slices need thin slices, or the result depends on where the cuts fall. "
            "Use slices of 0.25 Å or less."
        )


def _check_device_and_focus(numerics, report):
    if numerics.device not in ("cpu", "gpu"):
        report.error("bad_device", "The calculation device must be the processor or a graphics card.")
    elif numerics.device == "gpu" and not gpu_available():
        report.error(
            "no_gpu",
            "No usable graphics card was found.",
            "Calculate on the processor. A graphics card needs an NVIDIA GPU and the package CuPy.",
        )
    samples = numerics.focal_samples
    if not (isinstance(samples, int) and (samples == 0 or 3 <= samples <= 101)):
        report.error("bad_focus_samples", "Use 0, or between 3 and 101 focus steps.")


def _check_vibration(request, report):
    copies, sigmas = request.thermal.configurations, request.thermal.rms_displacement_angstrom
    if not (isinstance(copies, int) and 0 <= copies <= 1000):
        report.error("bad_vibration", "Use between 0 and 1000 vibrating copies.")
        return
    if not copies:
        return
    if not all(_within(v, 0, 1) for v in (sigmas.values() if isinstance(sigmas, dict) else [sigmas])):
        report.error("bad_vibration", "Vibration amplitudes must be between 0 and 1 Å.")
    elif isinstance(sigmas, dict) and not _elements(request) <= set(sigmas):
        report.error("bad_vibration", "Give a vibration amplitude for every element of the specimen.")
    if request.mode == "exit_wave":
        report.error(
            "phase_of_average",
            "An exit wave belongs to one arrangement of atoms, so it has no average.",
            "Turn vibration off for this simulation type.",
        )
    elif copies < 8:
        report.warn("Fewer than 8 vibrating copies give a noisy average. Compare with a larger number.")


def _check_occupancy(request, report):
    copies = request.occupancy.configurations
    if isinstance(copies, bool) or not (isinstance(copies, int) and 0 <= copies <= 1000):
        report.error("bad_occupancy", "Use between 0 and 1000 arrangements of partly occupied sites.")
    elif copies and not site_occupancies(request.specimen):
        report.error(
            "no_shared_sites",
            "This specimen has no partly occupied sites.",
            "Set the number of arrangements to zero.",
        )
    elif copies and request.mode == "exit_wave":
        report.error(
            "phase_of_average",
            "An exit wave belongs to one arrangement of atoms, so it has no average.",
            "Set the number of arrangements to zero for this simulation type.",
        )
    elif copies:
        try:
            check_sites(site_occupancies(request.specimen))
        except OccupancyError as exc:
            report.error("bad_occupancy", *exc.args)
            return
        # A number of vibrating copies that is not a number has its own message.
        if max(copies, request.thermal.configurations if is_number(request.thermal.configurations) else 0) < 8:
            report.warn("Fewer than 8 arrangements give a noisy average. Compare with a larger number.")


def _check_thickness_series(request, report):
    step, slices = request.thickness_step_angstrom, request.numerics.slice_thickness_angstrom
    if step is None:
        return
    # A slice thickness that is not a number has its own message.
    if not _within(step, slices if isinstance(slices, (int, float)) else 0, 1e5):
        report.error("bad_thickness", "The thickness step must be at least one slice.", "Enter a larger step.")
    elif request.mode in PROBE_MODES:
        report.error(
            "bad_thickness",
            "A thickness series is available for TEM images, diffraction and exit waves only.",
            "Turn the thickness series off.",
        )


# ---------------------------------------------------------- probe and scan
def _check_probe(request, report):
    """Whether the probe itself is usable, without which its scan needs no checks."""
    probe, microscope = request.probe, request.microscope
    if not _within(probe.semiangle_mrad, 0.05, 200):
        report.error("bad_probe", "The probe semi-angle must be between 0.05 and 200 mrad.")
        return False
    if not _within(probe.source_size_angstrom, 0, 100) or not _within(probe.minimum_box_angstrom, 0, 1000):
        report.error("bad_probe", "Source size and probe box must be zero or more.")
    if microscope.focal_spread_angstrom and not request.numerics.focal_samples:
        report.warn(
            "Focus spread is not included in this simulation type unless you set focus steps under Calculation details."
        )
    if microscope.objective_aperture_mrad is not None:
        report.warn("The objective aperture belongs to TEM images and is not used here.")
    if (
        request.specimen.boundary_kind == "finite"
        and np.min(box_extent(request.specimen)[:2]) < probe.minimum_box_angstrom
    ):
        report.warn(
            f"The box is smaller than {probe.minimum_box_angstrom:g} Å, so the probe may overlap itself. "
            "Fit a larger box."
        )
    return True


def _check_scan_area(request, report):
    step, region = request.scan.step_angstrom, request.scan.region_angstrom
    if step is not None and not _within(step, 0.01, 100):
        report.error("bad_scan", "The scan step must be between 0.01 and 100 Å.")
    if region is not None and not (
        len(region) == 4 and all(_within(v, -1e5, 1e5) for v in region) and min(region[2:]) > 0
    ):
        report.error("bad_scan", "The scan area needs a width and height greater than zero.")
    if report.ok:
        positions = _scan_positions(request)
        if positions > 2000:
            report.warn(
                f"The scan has about {positions:,} probe positions and may take long. A chosen scan area, a larger "
                "step or PRISM is faster."
            )


def _check_scan_noise(request, report):
    dose = request.scan.dose_per_angstrom2
    if dose is None:
        return
    if not _within(dose, 1e-6, 1e15):
        report.error("bad_dose", "Electron dose must be greater than zero.", "Leave it empty for no noise.")
    if request.mode == "4dstem" or any(d.kind == "quadrant" for d in request.scan.detectors):
        report.warn("Counting noise is added to ring detectors only, not to quadrants or 4D-STEM patterns.")


def _check_prism(request, report):
    factor, microscope = request.scan.prism_interpolation, request.microscope
    if factor not in range(9):
        report.error("bad_prism", "PRISM interpolation must be between 0 and 8.")
    elif factor and not backend.prism_is_reliable():
        report.error(
            "prism_version",
            "The fast scan method (PRISM) gives wrong intensities in this version of abTEM.",
            "Use the exact method, or install abTEM 1.1 or later.",
        )
    elif factor and (microscope.beam_tilt_right_mrad or microscope.beam_tilt_up_mrad):
        report.error(
            "prism_tilt",
            "The fast scan method (PRISM) cannot tilt the beam.",
            "Use the exact method, or set the beam tilt to zero.",
        )
    elif factor > 1:
        report.warn("PRISM interpolation above 1 is an approximation. Compare one scan with the exact method.")


def _check_detectors(request, report):
    detectors = request.scan.detectors
    names = [d.name for d in detectors]
    if not names or len(set(names)) != len(names):
        report.error("bad_detectors", "Every detector needs its own name, and there must be at least one.")
    for d in detectors:
        outer = math.inf if d.outer_mrad is None else d.outer_mrad
        if (
            d.kind not in ("annular", "quadrant")
            or not _within(d.inner_mrad, 0, 2000)
            or not isinstance(outer, (int, float))
            or not d.inner_mrad < outer
        ):
            report.error("bad_detectors", f"Detector “{d.name}”: the outer angle must be larger than the inner one.")
    if report.ok and request.numerics.parametrization == "peng":
        limit = PENG_LIMIT * electron_wavelength(request.microscope.voltage_kv) * 1e3
        if any(d.outer_mrad is None or d.outer_mrad > limit for d in detectors):
            report.warn(
                f"Above about {limit:.0f} mrad the Peng atom model differs from the other two by up to 30 % in "
                "signal. Use Lobato or Kirkland for this detector."
            )
    if report.ok:
        _warn_about_the_edge(request, report)
    if report.ok and request.numerics.projection == "infinite":
        _warn_about_placement(request, report)


def _warn_about_the_edge(request, report):
    """A detector needs the potential up to its outer angle plus the semi-angle of the probe."""
    limit, alpha = (
        largest_angle(request.microscope.voltage_kv, probe_pixel_angstrom(request)),
        request.probe.semiangle_mrad,
    )
    edge = limit - alpha
    for detector in request.scan.detectors:
        if detector.outer_mrad is not None and edge < detector.outer_mrad <= limit:
            grid = math.ceil(request.numerics.grid_points * (detector.outer_mrad + alpha) / limit / 16) * 16
            report.warn(
                f"The signal of “{detector.name}” beyond {max(edge, 0):.0f} mrad will be too weak, because this grid "
                f"ends at {limit:.0f} mrad. Use at least {grid} grid points."
            )


def _warn_about_placement(request, report):
    """Atoms between grid points scatter less to high angles; see ``engine.placement_loss``."""
    pixel, voltage = probe_pixel_angstrom(request), request.microscope.voltage_kv
    detector = max((d for d in request.scan.detectors if d.kind == "annular"), key=lambda d: d.inner_mrad, default=None)
    if detector is None:
        return
    loss = placement_loss(voltage, pixel, detector.inner_mrad)
    if loss > 0.1:
        side = pixel * request.numerics.grid_points
        needed = next(
            (
                grid
                for grid in range(256, MAX_GRID + 1, 128)
                if placement_loss(voltage, side / grid, detector.inner_mrad) <= 0.1
            ),
            MAX_GRID,
        )
        report.warn(
            f"In “{detector.name}”, equal atoms can differ by {100 * loss:.0f} % or more, because atoms fall between "
            f"grid points. About {needed} grid points bring this below 10 %."
        )


# --------------------------------------------- quality of an allowed request
def _warn_about_quality(request, report):
    specimen, grid = request.specimen, request.numerics.grid_points
    pixel = estimated_pixel_angstrom(specimen, grid)
    if pixel and pixel > 0.3:
        report.warn(
            f"Pixels will be about {pixel:.2g} Å, so fine detail may be missing. "
            "Choose a higher calculation quality or a smaller box."
        )
    if grid > 2048:
        report.warn("This is a very fine grid. It may be slow and need a lot of memory.")
    occupancy = occupancy_problem(specimen)
    if occupancy and not request.occupancy.configurations:
        report.warn(occupancy)
    if request.mode == "diffraction" and specimen.boundary_kind == "finite":
        report.warn("A finite specimen gives broadened spots, not the sharp ones of an extended crystal.")
    if specimen.boundary_kind == "2d_periodic" and box_extent(specimen)[2] < 5.0:
        report.warn("This sheet has very little vacuum above and below it.")


# --------------------------------------------- estimates before a run
def box_extent(specimen: SpecimenSnapshot) -> np.ndarray:
    """Side lengths [Å] of the calculation box vectors."""
    return np.linalg.norm(specimen.cell, axis=1)


def estimated_pixel_angstrom(specimen: SpecimenSnapshot, grid_points: int) -> float | None:
    """Nominal pixel size for a finite or axis-aligned specimen, or ``None``."""
    extent = float(np.max(box_extent(specimen)[:2])) if len(specimen) else 0.0
    return extent / grid_points if extent > 0 else None


def probe_pixel_angstrom(request: SimulationRequest) -> float:
    """Largest pixel of the box that a probe calculation will use, before tilting."""
    sides = box_extent(request.specimen)[:2]
    if request.specimen.boundary_kind != "finite":
        sides = np.ceil(probe_room(request) / sides - 1e-9) * sides
    return float(np.max(sides)) / request.numerics.grid_points


def largest_detector_angle(specimen: SpecimenSnapshot, voltage_kv: float, grid_points: int) -> float | None:
    """Largest scattering angle [mrad] a calculation holds, estimated before it runs."""
    pixel = estimated_pixel_angstrom(specimen, grid_points)
    return largest_angle(voltage_kv, pixel) if pixel else None


def _scan_positions(request):
    """Rough number of probe positions, for a warning before a long run."""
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


def gpu_available() -> bool:
    """Whether abTEM could calculate on a graphics card here."""
    try:
        import cupy  # pyright: ignore[reportMissingImports]

        return cupy.cuda.runtime.getDeviceCount() > 0
    except Exception:  # noqa: BLE001  not installed, or CuPy's own errors for a missing driver or card
        return False
