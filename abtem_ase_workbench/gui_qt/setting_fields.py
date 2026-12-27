"""The settings that the interface offers, as tables: label, help, unit, range and use.

``core`` keeps lengths in Å. A field shows its value times the display factor.
"""

from dataclasses import replace

from ..core.api import preset_settings
from ..core.models import PROBE_MODES

QUALITIES = [(256, "Quick look (256)"), (512, "Standard (512)"), (1024, "Fine (1024)")]
MODES = [
    ("tem", "TEM image"),
    ("diffraction", "Diffraction"),
    ("both", "TEM image and diffraction"),
    ("stem", "STEM image"),
    ("cbed", "Convergent-beam diffraction (CBED)"),
    ("4dstem", "4D-STEM"),
    ("exit_wave", "Exit wave"),
]
# 5 nm underfocus gives visible phase contrast with the corrected presets.
# It is a starting value, not an optimum for any instrument.
START = replace(preset_settings("hr200"), defocus_angstrom=50.0)

# setting -> (label, help key, unit, display units per core unit, low, high, decimals, step)
MICROSCOPE_FIELDS = {
    "voltage_kv": ("Voltage", "voltage", "kV", 1.0, 20, 1500, 1, 10),
    "defocus_angstrom": ("Defocus", "defocus", "nm", 0.1, -1e5, 1e5, 2, 1),
    "cs_angstrom": ("Spherical aberration (Cs)", "cs", "µm", 1e-4, -1e5, 1e5, 4, 10),
    "c5_angstrom": ("Fifth-order (C5)", "c5", "µm", 1e-4, -1e6, 1e6, 3, 100),
    "astigmatism_angstrom": ("Astigmatism", "astigmatism", "nm", 0.1, 0, 1e4, 2, 0.5),
    "astigmatism_angle_deg": ("Astigmatism direction", "astigmatism_angle", "°", 1.0, -180, 180, 1, 5),
    "coma_angstrom": ("Coma", "coma", "nm", 0.1, 0, 1e6, 2, 10),
    "coma_angle_deg": ("Coma direction", "coma_angle", "°", 1.0, -180, 180, 1, 5),
    "focal_spread_angstrom": ("Focus spread", "focal_spread", "nm", 0.1, 0, 1e3, 2, 0.1),
    "angular_spread_mrad": ("Beam angular spread", "angular_spread", "mrad", 1.0, 0, 50, 3, 0.1),
}

LENS_FIELDS = list(MICROSCOPE_FIELDS)[1:8]  # used by images and by probes
ALL_MODES = frozenset({"tem", "diffraction", "stem", "cbed", "4dstem", "exit_wave"})
PROBES = frozenset(PROBE_MODES)
SCANS = frozenset({"stem", "4dstem"})

# Everything else, one line per number. "section.name" is where the request keeps it.
# -> (label, help key, unit, display units per core unit, low, high, decimals, step, text for "not set", modes).
# A field with a text for "not set" shows it at its lowest value and stores None there.
EXTRA_FIELDS = {
    "probe.semiangle_mrad": ("Probe semi-angle", "semiangle", "mrad", 1.0, 0.05, 200, 2, 1, None, PROBES),
    "probe.source_size_angstrom": ("Source size (FWHM)", "source_size", "Å", 1.0, 0, 100, 2, 0.1, None, SCANS),
    "probe.position_angstrom.0": (
        "Probe position, right",
        "probe_position",
        "Å",
        1.0,
        -1e4,
        1e4,
        3,
        0.1,
        None,
        frozenset({"cbed"}),
    ),
    "probe.position_angstrom.1": (
        "Probe position, up",
        "probe_position",
        "Å",
        1.0,
        -1e4,
        1e4,
        3,
        0.1,
        None,
        frozenset({"cbed"}),
    ),
    "scan.step_angstrom": ("Scan step", "scan_step", "Å", 1.0, 0, 100, 3, 0.05, "Automatic", SCANS),
    "scan.dose_per_angstrom2": (
        "Electron dose",
        "scan_dose",
        "e⁻/Å²",
        1.0,
        0,
        1e12,
        2,
        1e4,
        "No noise",
        frozenset({"stem"}),
    ),
    "scan.max_angle_mrad": (
        "Largest pattern angle",
        "pattern_angle",
        "mrad",
        1.0,
        0,
        1000,
        1,
        5,
        "Automatic",
        frozenset({"4dstem"}),
    ),
    "scan.prism_interpolation": ("PRISM interpolation", "prism", "", 1, 0, 8, 0, 1, "Off (exact)", SCANS),
    "probe.minimum_box_angstrom": ("Smallest box for the probe", "probe_box", "Å", 1.0, 0, 1000, 1, 5, None, PROBES),
    "thermal.configurations": ("Vibrating copies", "vibration", "", 1, 0, 1000, 0, 8, "Off", ALL_MODES - {"exit_wave"}),
    "thermal.seed": ("Vibration seed", "vibration_seed", "", 1, 0, 2**31 - 1, 0, 1, None, ALL_MODES - {"exit_wave"}),
    "occupancy.configurations": (
        "Fillings of shared sites",
        "occupancy",
        "",
        1,
        0,
        1000,
        0,
        8,
        "Off",
        ALL_MODES - {"exit_wave"},
    ),
    "occupancy.seed": (
        "Filling seed",
        "occupancy_seed",
        "",
        1,
        0,
        2**31 - 1,
        0,
        1,
        None,
        ALL_MODES - {"exit_wave"},
    ),
    "thickness_step_angstrom": (
        "Thickness series step",
        "thickness_series",
        "Å",
        1.0,
        0,
        1e5,
        2,
        5,
        "Off",
        frozenset({"tem", "diffraction", "exit_wave"}),
    ),
    "microscope.objective_aperture_mrad": (
        "Objective aperture",
        "aperture",
        "mrad",
        1.0,
        0,
        500,
        1,
        1,
        "None",
        frozenset({"tem"}),
    ),
    "microscope.beam_tilt_right_mrad": ("Beam tilt, right", "beam_tilt", "mrad", 1.0, -50, 50, 2, 1, None, ALL_MODES),
    "microscope.beam_tilt_up_mrad": ("Beam tilt, up", "beam_tilt", "mrad", 1.0, -50, 50, 2, 1, None, ALL_MODES),
    "numerics.slice_thickness_angstrom": ("Slice thickness", "slices", "Å", 1.0, 0.1, 10, 2, 0.1, None, ALL_MODES),
    "numerics.focal_samples": (
        "Focus steps",
        "focus_steps",
        "",
        1,
        0,
        101,
        0,
        2,
        "Automatic",
        frozenset({"tem"}) | PROBES,
    ),
}
WHOLE_NUMBERS = {
    "scan.prism_interpolation",
    "thermal.configurations",
    "thermal.seed",
    "occupancy.configurations",
    "occupancy.seed",
    "numerics.focal_samples",
}
CHOICES = {  # setting -> (label, help key, [(value, label)])
    "numerics.parametrization": (
        "Atom model",
        "atom_model",
        [("lobato", "Lobato and Van Dyck"), ("kirkland", "Kirkland"), ("peng", "Peng")],
    ),
    "numerics.projection": (
        "Atom placement",
        "projection",
        [
            ("infinite_exact", "Exact places"),
            ("infinite", "Shared on the grid"),
            ("finite", "Cut by slices"),
        ],
    ),
    "numerics.device": ("Calculate on", "device", [("cpu", "Processor"), ("gpu", "Graphics card (NVIDIA)")]),
}


def setting_value(source, path):
    """Read ``"section.name"``, ``"section.name.index"`` or ``"name"`` from a request."""
    for part in path.split("."):
        source = source[int(part)] if part.isdigit() else getattr(source, part)
    return source
