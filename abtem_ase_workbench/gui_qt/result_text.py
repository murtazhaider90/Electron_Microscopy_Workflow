"""What a finished run is called and described as. Plain functions, no widgets."""

import datetime
from pathlib import Path

import numpy as np

from ..core.api import preset_choices
from ..core.models import BOUNDARY_LABELS, PROBE_MODES, SCRIPT_MODE
from .setting_dialogs import detector_text, format_amplitudes
from .setting_fields import setting_value

MODE_LABELS = {
    "tem": "TEM image",
    "diffraction": "Diffraction pattern",
    "stem": "STEM image",
    "cbed": "CBED pattern",
    "4dstem": "4D-STEM",
    "exit_wave": "Exit wave",
    "script": "From a script",
}
PLACEMENTS = {
    "infinite_exact": "whole atoms at their exact places",
    "infinite": "whole atoms shared between grid points",
    "finite": "atoms cut by slices",
}
STANDARD_PICTURE = ""  # the channel name of the picture that TEM and diffraction runs show by default
_MICROSCOPE_LABELS = {
    "defocus_angstrom": "defocus",
    "cs_angstrom": "spherical aberration",
    "c5_angstrom": "fifth-order aberration",
    "astigmatism_angstrom": "astigmatism",
    "astigmatism_angle_deg": "astigmatism direction",
    "coma_angstrom": "coma",
    "coma_angle_deg": "coma direction",
    "focal_spread_angstrom": "focus spread",
    "angular_spread_mrad": "beam angular spread",
}


def changed_inputs(result_request, request):
    """Names of inputs that would give a different result of the same type.

    Settings that the result's own type ignores never count: defocus cannot
    make a diffraction pattern out of date. Nor does a preset's name.
    """
    if result_request.mode == SCRIPT_MODE:
        return []  # only the script knows what it used
    changed = []
    if result_request.specimen.checksum != request.specimen.checksum:
        changed.append("specimen")
    if not np.array_equal(result_request.view_axes, request.view_axes):
        changed.append("orientation")
    old, new = result_request.microscope, request.microscope
    if old.voltage_kv != new.voltage_kv:
        changed.append("accelerating voltage")
    if result_request.numerics.grid_points != request.numerics.grid_points:
        changed.append("calculation quality")
    return changed + _changed_details(result_request, request)


def _changed_details(result_request, request):
    changed = []
    mode, probe_mode = result_request.mode, result_request.mode in PROBE_MODES
    old, new = result_request, request

    def compare(path, label, *modes):
        if (not modes or mode in modes) and setting_value(old, path) != setting_value(new, path):
            changed.append(label)

    if mode == "tem" or probe_mode:
        lens = [
            n
            for n in _MICROSCOPE_LABELS
            if not probe_mode
            or (
                n != "angular_spread_mrad"
                and (n != "focal_spread_angstrom" or old.numerics.focal_samples or new.numerics.focal_samples)
            )
        ]
        changed += [_MICROSCOPE_LABELS[n] for n in lens if getattr(old.microscope, n) != getattr(new.microscope, n)]
        compare("microscope.higher_aberrations", "higher aberrations")
        compare("numerics.focal_samples", "focus steps")
    compare("microscope.objective_aperture_mrad", "objective aperture", "tem")
    compare("microscope.beam_tilt_right_mrad", "beam tilt")
    compare("microscope.beam_tilt_up_mrad", "beam tilt")
    compare("numerics.slice_thickness_angstrom", "slice thickness")
    compare("numerics.parametrization", "atom model")
    compare("numerics.projection", "atom placement")
    compare("thickness_step_angstrom", "thickness series", "tem", "diffraction", "exit_wave")
    if (
        mode != "exit_wave"
        and old.thermal != new.thermal
        and (old.thermal.configurations or new.thermal.configurations)
    ):
        changed.append("vibration")
    if (
        mode != "exit_wave"
        and old.occupancy != new.occupancy
        and (old.occupancy.configurations or new.occupancy.configurations)
    ):
        changed.append("filling of shared sites")
    if probe_mode:
        compare("probe.semiangle_mrad", "probe semi-angle")
        compare("probe.minimum_box_angstrom", "probe box")
        compare("probe.position_angstrom", "probe position", "cbed")
        compare("probe.source_size_angstrom", "source size", "stem", "4dstem")
        compare("scan.step_angstrom", "scan step", "stem", "4dstem")
        compare("scan.region_angstrom", "scan area", "stem", "4dstem")
        compare("scan.prism_interpolation", "PRISM", "stem", "4dstem")
        compare("scan.detectors", "detectors", "stem")
        compare("scan.dose_per_angstrom2", "electron dose", "stem")
        compare("scan.max_angle_mrad", "pattern angle", "4dstem")
        if mode == "stem" and old.scan.dose_per_angstrom2:
            compare("scan.seed", "noise seed")
        compare("diffraction.max_angle_mrad", "largest angle", "cbed")
    if mode == "tem":
        if result_request.tem.dose_per_angstrom2 != request.tem.dose_per_angstrom2:
            changed.append("electron dose")
        if result_request.tem.seed != request.tem.seed:
            changed.append("noise seed")
    elif mode == "diffraction":
        for name, label in (
            ("max_angle_mrad", "largest angle"),
            ("block_direct_beam", "central beam"),
            ("log_scale", "logarithmic result"),
        ):
            if getattr(result_request.diffraction, name) != getattr(request.diffraction, name):
                changed.append(label)
    return changed


def preset_label(request):
    return dict(preset_choices()).get(request.microscope.preset_id, "Custom settings")


def _number(value, digits=4):
    return f"{value:.{digits}g}"


def defocus_text(request):
    value = request.microscope.defocus_angstrom / 10
    side = "underfocus" if value > 0 else "overfocus" if value < 0 else "in focus"
    return f"{value:+.4g} nm ({side})" if value else "0 nm (in focus)"


def orientation_text(request):
    for key, label, brackets in (("zone_axis_uvw", "Zone axis", "[]"), ("plane_hkl", "Plane normal", "()")):
        indices = request.provenance.get(key)
        if isinstance(indices, (list, tuple)) and indices:
            return f"{label} {brackets[0]}{' '.join(str(v) for v in indices)}{brackets[1]}"
    return "Orientation as viewed"


def header_text(result):
    request = result.request
    if request.mode == SCRIPT_MODE:
        return f"{result.metadata.get('script_name', 'script')}  ·  the script decides what this shows"
    parts = [f"{_number(request.microscope.voltage_kv)} kV"]
    if request.mode in PROBE_MODES:
        parts.append(f"probe {_number(request.probe.semiangle_mrad)} mrad")
    if request.mode == "tem" or request.mode in PROBE_MODES:
        parts.append(f"defocus {defocus_text(request)}")
    parts += [
        orientation_text(request),
        preset_label(request),
        BOUNDARY_LABELS[request.specimen.boundary_kind],
        f"took {result.elapsed_seconds:.1f} s",
    ]
    return "  ·  ".join(parts)


def varied_text(result):
    """The settings that tell one run from the next in the list."""
    request = result.request
    if request.mode == SCRIPT_MODE:
        return result.metadata.get("script_name", "script")
    parts = [f"{_number(request.microscope.voltage_kv)} kV"]
    if request.mode in PROBE_MODES:
        parts.append(f"{_number(request.probe.semiangle_mrad)} mrad")
    if request.mode == "tem" or request.mode in PROBE_MODES:
        parts.append(f"{request.microscope.defocus_angstrom / 10:+.4g} nm")
    return ", ".join(reversed(parts))


def is_log_scaled(result):
    return bool(result.metadata.get("log_scale"))


def detail_rows(result):
    """``[(name, value)]`` in units used at the microscope."""
    request, data = result.request, result.metadata
    microscope, specimen = request.microscope, request.specimen
    prepared = data.get("preparation") or {}
    rows = [("Type", MODE_LABELS[request.mode])]
    if request.mode == SCRIPT_MODE:
        return rows + _script_rows(result)
    probe_mode = request.mode in PROBE_MODES
    if request.label:
        rows.append(("Name", request.label))
    rows += [("Preset", preset_label(request)), ("Accelerating voltage", f"{_number(microscope.voltage_kv)} kV")]
    if request.mode == "tem" or probe_mode:
        rows += [
            ("Defocus", defocus_text(request)),
            ("Spherical aberration (Cs)", f"{_number(microscope.cs_angstrom * 1e-4)} µm"),
            ("Fifth-order aberration (C5)", f"{_number(microscope.c5_angstrom * 1e-4)} µm"),
            (
                "Astigmatism",
                f"{_number(microscope.astigmatism_angstrom / 10)} nm at {_number(microscope.astigmatism_angle_deg)}°",
            ),
            ("Coma", f"{_number(microscope.coma_angstrom / 10)} nm at {_number(microscope.coma_angle_deg)}°"),
        ]
        if microscope.higher_aberrations:
            rows.append(
                (
                    "Higher aberrations",
                    ", ".join(
                        f"{k} {_number(v)}{'°' if k.startswith('phi') else ' Å'}"
                        for k, v in microscope.higher_aberrations.items()
                    ),
                )
            )
    if request.mode == "tem":
        rows += [
            ("Focus spread", f"{_number(microscope.focal_spread_angstrom / 10)} nm"),
            ("Beam angular spread", f"{_number(microscope.angular_spread_mrad)} mrad"),
            ("Electron dose", f"{request.tem.dose_per_angstrom2:,.6g} e⁻/Å²"),
            ("Noise seed", str(request.tem.seed)),
        ]
        if microscope.objective_aperture_mrad is not None:
            rows.append(("Objective aperture", f"{_number(microscope.objective_aperture_mrad)} mrad"))
    elif probe_mode:
        rows += _probe_rows(result)
    elif request.mode == "diffraction":
        limit = request.diffraction.max_angle_mrad
        rows += [
            ("Largest angle", "Automatic" if limit is None else f"{_number(limit)} mrad"),
            ("Central beam", "Hidden" if data.get("block_direct") else "Included"),
            ("Stored values", "Logarithmic" if is_log_scaled(result) else "Linear, 0 to 1"),
        ]
    rows += [("Orientation", orientation_text(request)), ("Boundaries", BOUNDARY_LABELS[specimen.boundary_kind])]
    if specimen.source:
        rows.append(("Specimen", Path(specimen.source).name))
    rows.append(("Atoms simulated", f"{prepared.get('prepared_atom_count', len(specimen)):,}"))
    cell = prepared.get("prepared_cell_angstrom")
    if cell:
        rows.append(("Thickness along beam (box)", f"{_number(cell[2][2] / 10)} nm"))
    if request.thickness_step_angstrom:
        rows.append(("Thickness series", f"every {_number(request.thickness_step_angstrom)} Å"))
    if microscope.beam_tilt_right_mrad or microscope.beam_tilt_up_mrad:
        rows.append(
            (
                "Beam tilt",
                f"{_number(microscope.beam_tilt_right_mrad)} mrad right, "
                f"{_number(microscope.beam_tilt_up_mrad)} mrad up",
            )
        )
    rows += _calculation_rows(request)
    rows += _picture_rows(result)
    rows += _engine_rows(result)
    rows += [("Not applied", text) for text in result.warnings]
    return rows


def _calculation_rows(request):
    rows = []
    thermal, numerics = request.thermal, request.numerics
    if thermal.configurations:
        rows.append(
            (
                "Vibration",
                f"{thermal.configurations} copies, {format_amplitudes(thermal.rms_displacement_angstrom)} Å, "
                f"seed {thermal.seed}",
            )
        )
    if request.occupancy.configurations:
        rows.append(
            ("Shared sites", f"{request.occupancy.configurations} random fillings, seed {request.occupancy.seed}")
        )
    rows.append(("Calculation grid", f"{numerics.grid_points} × {numerics.grid_points} points"))
    rows.append(
        (
            "Slices and atom model",
            f"{_number(numerics.slice_thickness_angstrom)} Å, "
            f"{numerics.parametrization.capitalize()}, {PLACEMENTS[numerics.projection]}",
        )
    )
    if numerics.focal_samples:
        rows.append(("Focus steps", str(numerics.focal_samples)))
    return rows


def _picture_rows(result):
    rows = []
    if result.channel:
        rows += [("Picture shown", result.channel), ("Values", result.named(result.channel).quantity)]
    size = result.pixel_size
    if size is None:
        rows.append(("Pixel size", "Unknown"))
    else:
        width, height = size[0] * result.image.shape[1], size[1] * result.image.shape[0]
        if not result.is_reciprocal:
            rows += [
                ("Pixel size", f"{_number(size[0])} × {_number(size[1])} Å"),
                ("Field of view", f"{_number(width / 10)} × {_number(height / 10)} nm"),
            ]
        else:
            rows += [
                ("Pixel size", f"{_number(size[0])} × {_number(size[1])} Å⁻¹"),
                ("Field of view", f"{_number(width)} × {_number(height)} Å⁻¹"),
            ]
    rows.append(("Image size", f"{result.image.shape[1]} × {result.image.shape[0]} pixels"))
    return rows


def _engine_rows(result):
    rows, data = [], result.metadata
    if result.started:
        try:
            local = datetime.datetime.fromisoformat(result.started).astimezone()
            rows.append(("Started", local.strftime("%Y-%m-%d %H:%M")))
        except ValueError:
            pass
    rows.append(("Engines", f"abTEM {data.get('abtem_version', 'unknown')}, ASE {data.get('ase_version', 'unknown')}"))
    return rows


def _probe_rows(result):
    request, scan = result.request, result.request.scan
    rows = [("Probe semi-angle", f"{_number(request.probe.semiangle_mrad)} mrad")]
    if request.mode == "cbed":
        right, up = request.probe.position_angstrom
        return rows + [("Probe position", f"{_number(right)} Å right, {_number(up)} Å up from the middle")]
    if request.mode == "stem":
        rows.append(("Detectors", detector_text(scan.detectors)))
        dose = scan.dose_per_angstrom2
        rows.append(("Electron dose", "No noise" if dose is None else f"{dose:,.6g} e⁻/Å², seed {scan.seed}"))
    rows.append(("Source size", f"{_number(request.probe.source_size_angstrom)} Å"))
    rows.append(
        (
            "Scan method",
            f"PRISM, interpolation {scan.prism_interpolation}" if scan.prism_interpolation else "Exact multislice",
        )
    )
    return rows


def _script_rows(result):
    data = result.metadata
    rows = [
        ("Script", data.get("script_name", "unknown")),
        ("Script checksum (SHA-256)", data.get("script_sha256") or "unknown"),
    ]
    return rows + _picture_rows(result) + _engine_rows(result)


def standard_quantity(result):
    """What the values of a picture without its own unit are, for readouts and colour bars."""
    if result.channel:
        return result.named(result.channel).quantity or "as the script gives it"
    return "logarithmic value, 0 to 1" if is_log_scaled(result) else "relative intensity"


def picture_names(result):
    """``[(channel, label)]`` of everything one run can show."""
    standard = [(STANDARD_PICTURE, "Standard picture")] if result.request.mode in ("tem", "diffraction") else []
    return standard + [(item.name, item.name) for item in result.channels]
