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
from .models import MicroscopeSettings, SimulationResult, boundary_kind

MAX_GRID = 4096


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
        voltage_kv=values["voltage"], cs_angstrom=values["cs"],
        focal_spread_angstrom=values["focal_spread"],
        angular_spread_mrad=round(values["angular_spread"] * 1e3, 12), preset_id=preset_id)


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


def focus_at_specimen_centre(request):
    """Defocus [Å] referred to the middle of the specimen, or ``None`` if unknown.

    The engine measures defocus from the exit face of the calculation box. Finite
    specimens and sheets are centred in the box, so the middle of the specimen
    lies half a box height before that face. For crystals the simulated cell is
    only known after the run; see ``specimen_centre_to_exit_face_angstrom``.
    """
    if not len(request.specimen) or request.specimen.boundary_kind not in ("finite", "2d_periodic"):
        return None
    return request.microscope.defocus_angstrom - float(abs(request.specimen.cell[2, 2])) / 2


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
        error("no_cell", "The specimen has no usable calculation box.",
              "Use “Fit box for any tilt” for a particle, or set the cell for a crystal.")
    if boundary_kind(specimen.pbc) == "1d_periodic":
        error("1d_unsupported", "Specimens repeating along one direction only are not supported.",
              "Make the specimen finite, for example by cutting a finite specimen.")
    try:
        backend._validated_view_axes(request.view_axes)
    except ValueError as exc:
        error("bad_orientation", str(exc), "Reset the orientation.")
    for text in request.microscope.problems():
        error("bad_microscope", text, "Correct the microscope settings.")

    grid = request.numerics.grid_points
    if isinstance(grid, bool) or not isinstance(grid, (int, np.integer)) or not 16 <= grid <= MAX_GRID:
        error("bad_grid", f"The calculation grid must be a whole number from 16 to {MAX_GRID}.",
              "Choose another calculation quality.")
    if request.mode == "tem":
        dose = request.tem.dose_per_angstrom2
        if not (isinstance(dose, (int, float)) and math.isfinite(dose) and dose > 0):
            error("bad_dose", "Electron dose must be greater than zero.", "Enter a dose in e⁻/Å².")
    elif request.diffraction.max_angle_mrad is not None and not (
            math.isfinite(request.diffraction.max_angle_mrad) and request.diffraction.max_angle_mrad > 0):
        error("bad_angle", "The largest diffraction angle must be greater than zero.",
              "Enter an angle in mrad, or use the automatic range.")
    if specimen.boundary_kind == "2d_periodic" and tuple(specimen.pbc) == (True, True, False):
        c = specimen.cell[2]
        height = float(np.linalg.norm(c))
        if height > 0 and np.ptp(specimen.arrays["positions"] @ (c / height)) > height + 1e-9:
            error("slab_box_too_thin", "This sheet is thicker than its cell, so it would overlap itself.",
                  "Add vacuum along the c axis.")
    if report.errors:
        return report

    pixel = estimated_pixel_angstrom(specimen, grid)
    if pixel and pixel > 0.3:
        report.warnings.append(
            f"Pixels will be about {pixel:.2g} Å, so fine detail may be missing. "
            "Choose a higher calculation quality or a smaller box.")
    if grid > 2048:
        report.warnings.append("This is a very fine grid. It may be slow and need a lot of memory.")
    if request.mode == "diffraction" and specimen.boundary_kind == "finite":
        report.warnings.append("A finite specimen gives broadened spots, not the sharp ones of an extended crystal.")
    if specimen.boundary_kind == "2d_periodic" and box_extent(specimen)[2] < 5.0:
        report.warnings.append("This sheet has very little vacuum above and below it.")
    return report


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


def run_simulation(request, progress=None):
    """Run one request and return a :class:`SimulationResult`.

    ``progress(stage)`` is called with ``"preparing"``, ``"computing"`` and
    ``"finishing"``. The engine call itself is opaque, so no percentage is
    reported. Every failure is raised as :class:`WorkbenchError`, with the
    original exception chained for the diagnostic log.
    """
    progress = progress or (lambda stage: None)
    validate_request(request).raise_for_errors()
    started = datetime.datetime.now(datetime.timezone.utc)
    clock = time.perf_counter()
    try:
        progress("preparing")
        atoms = request.specimen.to_atoms()
        _load_engine()
        progress("computing")
        run = (backend.simulate_diffraction_from_atoms if request.mode == "diffraction"
               else backend.simulate_tem_from_atoms)
        image, metadata = run(atoms, extra_metadata=dict(request.provenance),
                              **request.to_backend_kwargs())
        progress("finishing")
    except Exception as exc:
        raise translate_exception(exc) from exc
    metadata["boundary_kind"] = request.specimen.boundary_kind
    metadata["specimen_checksum_sha256"] = request.specimen.checksum
    metadata["request_id"] = request.request_id
    return SimulationResult(request=request, image=image, metadata=metadata,
                            started=started.isoformat(timespec="seconds"),
                            elapsed_seconds=round(time.perf_counter() - clock, 3))
