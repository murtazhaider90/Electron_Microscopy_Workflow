"""Microscope, simulation type and calculation settings."""

from dataclasses import asdict, fields, replace
import json

from PySide6.QtCore import QSignalBlocker, Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QInputDialog,
    QLineEdit,
    QPushButton,
    QSizePolicy,
    QSpinBox,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..core import (
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    ProbeSettings,
    ScanSettings,
    TemSettings,
    ThermalSettings,
)
from ..core.api import (
    MAX_GRID,
    estimated_pixel_angstrom,
    preset_choices,
    preset_defocus,
    preset_settings,
    probe_pixel_angstrom,
)
from ..core.models import PROBE_MODES
from .setting_dialogs import AberrationsDialog, DetectorsDialog, detector_text, format_amplitudes, parse_amplitudes
from .widgets import HelpButton, NumberField, attach_help, labelled_row, role_label, section_title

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
WHOLE_NUMBERS = {"scan.prism_interpolation", "thermal.configurations", "thermal.seed", "numerics.focal_samples"}
CHOICES = {  # setting -> (label, help key, [(value, label)])
    "numerics.parametrization": (
        "Atom model",
        "atom_model",
        [("lobato", "Lobato and Van Dyck"), ("kirkland", "Kirkland"), ("peng", "Peng")],
    ),
    "numerics.projection": (
        "Atom slicing",
        "projection",
        [("infinite", "Whole atoms (fast)"), ("finite", "Cut by slices (slow)")],
    ),
    "numerics.device": ("Calculate on", "device", [("cpu", "Processor"), ("gpu", "Graphics card (NVIDIA)")]),
}


def setting_value(source, path):
    """Read ``"section.name"``, ``"section.name.index"`` or ``"name"`` from a request."""
    for part in path.split("."):
        source = source[int(part)] if part.isdigit() else getattr(source, part)
    return source


class Expander(QWidget):
    """Progressive disclosure: a toggle button with collapsible contents."""

    toggled = Signal(bool)

    def __init__(self, title, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.button = QToolButton()
        self.button.setText(title)
        self.button.setCheckable(True)
        self.button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.content = QWidget()
        layout.addWidget(self.button)
        layout.addWidget(self.content)
        self.button.toggled.connect(self._toggle)
        self._toggle(False)

    def _toggle(self, expanded):
        self.button.setArrowType(Qt.ArrowType.DownArrow if expanded else Qt.ArrowType.RightArrow)
        self.content.setVisible(expanded)
        self.toggled.emit(expanded)


class MicroscopePanel(QFrame):
    """Edits settings without rounding them.

    ``_microscope`` holds full-precision values. A field rewrites its value only
    when the user edits that field, so loading a preset or project never loses
    digits to the number of decimals on screen.
    """

    changed = Signal()
    centre_requested = Signal()  # the window knows which atoms are selected

    def __init__(self, settings, parent=None):
        super().__init__(parent)
        self.setObjectName("panel")
        self.store = settings
        self._microscope = START
        self.numerics, self.probe, self.scan, self.thermal = (
            NumericalSettings(),
            ProbeSettings(),
            ScanSettings(),
            ThermalSettings(),
        )
        self.thickness_step_angstrom = None
        self.extra, self.choices, self.extra_rows = {}, {}, {}
        layout = QVBoxLayout(self)
        layout.addWidget(section_title("3  Microscope", "preset"))
        self.preset = QComboBox()
        self.preset.setAccessibleName("Microscope preset")
        self.preset.activated.connect(self._preset_chosen)
        row = QHBoxLayout()
        row.addWidget(self.preset, 1)
        self.save_preset = QPushButton("Save…")
        self.save_preset.setToolTip("Save these values as your own microscope")
        self.save_preset.clicked.connect(self._save_preset)
        row.addWidget(self.save_preset)
        layout.addLayout(row)

        self.fields, self.rows = {}, {}
        main = QGridLayout()
        main.setColumnStretch(1, 1)
        for name in ("voltage_kv", "defocus_angstrom"):
            self._add_field(main, name)
        layout.addLayout(main)

        self.modified = role_label(role="muted")
        layout.addWidget(self.modified)
        layout.addWidget(section_title("Simulation type", "mode"))
        self.mode = QComboBox()
        self.mode.setAccessibleName("Simulation type")
        for key, label in MODES:
            self.mode.addItem(label, key)
        self.mode.currentIndexChanged.connect(self._changed)
        attach_help(self.mode, "mode")
        layout.addWidget(self.mode)
        probe_grid = QGridLayout()
        probe_grid.setColumnStretch(1, 1)
        self._add_extra(probe_grid, "probe.semiangle_mrad")
        self.detectors_button = QPushButton("Edit…")
        self.detectors_button.clicked.connect(self.edit_detectors)
        self.detectors_label = role_label(role="muted")
        self.extra_rows["detectors"] = (
            probe_grid,
            labelled_row(probe_grid, "Detectors", self.detectors_button, "detectors"),
            frozenset({"stem"}),
        )
        probe_grid.addWidget(self.detectors_label, probe_grid.rowCount(), 0, 1, 3)
        layout.addLayout(probe_grid)

        grid = QGridLayout()
        grid.setColumnStretch(1, 1)
        self.quality = QComboBox()
        for points, label in QUALITIES:
            self.quality.addItem(label, points)
        self.quality.addItem("Custom", 0)
        self.quality.setCurrentIndex(1)
        labelled_row(grid, "Quality", self.quality, "quality")
        self.grid_points = QSpinBox()
        self.grid_points.setRange(16, MAX_GRID)
        self.grid_points.setSingleStep(64)
        self.grid_points.setValue(512)
        self.grid_points.setKeyboardTracking(False)
        self.grid_points.setSuffix(" points")
        self.grid_points.setAccessibleName("Grid points")
        grid.addWidget(self.grid_points, grid.rowCount(), 1)
        layout.addLayout(grid)
        self.quality.currentIndexChanged.connect(self._quality_changed)
        self.grid_points.valueChanged.connect(self._changed)
        self.pixel_label = role_label(role="muted")
        layout.addWidget(self.pixel_label)

        self.advanced = Expander("Advanced settings")
        advanced = QVBoxLayout(self.advanced.content)
        advanced.setContentsMargins(4, 4, 0, 0)
        self.lens_box, self.tem_box, self.diffraction_box, self.scan_box, self.specimen_box = (
            QWidget() for _ in range(5)
        )

        def grid_in(box):
            inner = QGridLayout(box)
            inner.setContentsMargins(0, 0, 0, 0)
            inner.setColumnStretch(1, 1)
            return inner

        lens, tem = grid_in(self.lens_box), grid_in(self.tem_box)
        for name in LENS_FIELDS[1:]:
            self._add_field(lens, name)
        self._add_field(lens, "focal_spread_angstrom")
        self.higher_button = QPushButton()
        self.higher_button.clicked.connect(self.edit_aberrations)
        labelled_row(lens, "Higher aberrations", self.higher_button, "higher_aberrations")
        self._add_field(tem, "angular_spread_mrad")
        self._add_extra(tem, "microscope.objective_aperture_mrad")
        self.dose = NumberField(5e4, 0.01, 1e12, 2, 1e4, "e⁻/Å²")
        labelled_row(tem, "Electron dose", self.dose, "dose")
        self.seed = QSpinBox()
        self.seed.setRange(0, 2**31 - 1)
        self.seed.setValue(12345)
        labelled_row(tem, "Noise seed", self.seed, "seed")
        diffraction = grid_in(self.diffraction_box)
        self.auto_angle = QCheckBox("Automatic angle range")
        diffraction.addWidget(self.auto_angle, 0, 0, 1, 2)
        self.max_angle = NumberField(50, 0.1, 1000, 1, 5, "mrad")
        labelled_row(diffraction, "Largest angle", self.max_angle, "max_angle")
        self.block_direct = QCheckBox("Hide central beam")
        self.block_direct.setChecked(True)
        number = diffraction.rowCount()
        diffraction.addWidget(self.block_direct, number, 0, 1, 2)
        self.block_help = HelpButton("block_direct")
        diffraction.addWidget(self.block_help, number, 2)
        attach_help(self.block_direct, "block_direct")
        self.lens_title = role_label("Lens and coherence", "sectionTitle")
        self.diffraction_title = role_label("Diffraction", "sectionTitle")
        self.scan_title = role_label("Probe and scan", "sectionTitle")
        self._build_scan(grid_in(self.scan_box))
        self._build_specimen(grid_in(self.specimen_box))
        for widget in (
            self.lens_title,
            self.lens_box,
            self.tem_box,
            self.diffraction_title,
            self.diffraction_box,
            self.scan_title,
            self.scan_box,
            role_label("Vibration and thickness", "sectionTitle"),
            self.specimen_box,
        ):
            advanced.addWidget(widget)
        layout.addWidget(self.advanced)

        self.expert = Expander("Calculation details")
        expert = QVBoxLayout(self.expert.content)
        expert.setContentsMargins(4, 4, 0, 0)
        expert.addWidget(
            role_label("The usual values suit most work. Change them to test how much a result depends on them.")
        )
        details = QGridLayout()
        details.setColumnStretch(1, 1)
        expert.addLayout(details)
        self._add_extra(details, "numerics.slice_thickness_angstrom")
        for path in ("numerics.parametrization", "numerics.projection"):
            self._add_choice(details, path)
        for path in (
            "numerics.focal_samples",
            "microscope.beam_tilt_right_mrad",
            "microscope.beam_tilt_up_mrad",
            "probe.minimum_box_angstrom",
        ):
            self._add_extra(details, path)
        self._add_choice(details, "numerics.device")
        layout.addWidget(self.expert)

        for combo in (
            self.preset,
            self.mode,
            self.quality,
            self.area,
            *self.choices.values(),
        ):  # let long names shrink the rail
            combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
            combo.setMinimumContentsLength(8)
            combo.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        for field in (self.dose, self.seed, self.max_angle):
            field.valueChanged.connect(self._changed)
        self.auto_angle.toggled.connect(lambda on: self.max_angle.setEnabled(not on))
        for box in (self.auto_angle, self.block_direct):
            box.toggled.connect(self._changed)
        self._fill_presets()
        self._show_microscope()
        self._show_extra()
        self._changed()

    def _build_scan(self, grid):
        for path in ("scan.step_angstrom",):
            self._add_extra(grid, path)
        self.area = QComboBox()
        for key, label in ((False, "Automatic"), (True, "Chosen area")):
            self.area.addItem(label, key)
        self.extra_rows["area"] = (grid, labelled_row(grid, "Scan area", self.area, "scan_area"), SCANS)
        self.area_fields = []
        for label, value in (("Area centre, right", 0), ("Area centre, up", 0), ("Area width", 5), ("Area height", 5)):
            low = -1e4 if "centre" in label else 0.01
            field = NumberField(value, low, 1e4, 3, 0.5, "Å")
            field.valueChanged.connect(self._area_changed)
            self.extra_rows[label] = (grid, labelled_row(grid, label, field, "scan_area"), SCANS)
            self.area_fields.append(field)
        self.area.currentIndexChanged.connect(self._area_changed)
        for path in (
            "scan.dose_per_angstrom2",
            "scan.max_angle_mrad",
            "probe.source_size_angstrom",
            "scan.prism_interpolation",
            "probe.position_angstrom.0",
            "probe.position_angstrom.1",
        ):
            self._add_extra(grid, path)
        self.centre_button = QPushButton("Centre on selected atoms")
        self.centre_button.clicked.connect(self.centre_requested)
        grid.addWidget(self.centre_button, grid.rowCount(), 0, 1, 3)

    def place_probe(self, right, up):
        """Put the still probe, or the scan area, at this distance from the specimen's middle."""
        if "cbed" in self.requested_modes():
            self.probe = replace(self.probe, position_angstrom=(right, up))
        else:
            region = self.scan.region_angstrom or tuple(field.value() for field in self.area_fields)
            self.scan = replace(self.scan, region_angstrom=(right, up, *region[2:]))
        self._show_extra()
        self._changed()

    def _build_specimen(self, grid):
        self._add_extra(grid, "thermal.configurations")
        self.amplitudes = QLineEdit()
        self.amplitudes.setPlaceholderText("0.08, or Si 0.076, O 0.1")
        self.amplitudes.editingFinished.connect(self._amplitudes_changed)
        self.extra_rows["amplitudes"] = (
            grid,
            labelled_row(grid, "Vibration amplitude (Å)", self.amplitudes, "amplitude"),
            ALL_MODES - {"exit_wave"},
        )
        for path in ("thermal.seed", "thickness_step_angstrom"):
            self._add_extra(grid, path)

    # -- reading and writing settings --------------------------------------
    def requested_modes(self):
        mode = self.mode.currentData()
        return ["tem", "diffraction"] if mode == "both" else [mode]

    def settings(self):
        """Keyword arguments for ``SimulationRequest`` (except specimen, axes and mode)."""
        return {
            "microscope": self._microscope,
            "numerics": replace(self.numerics, grid_points=self.grid_points.value()),
            "probe": self.probe,
            "scan": self.scan,
            "thermal": self.thermal,
            "thickness_step_angstrom": self.thickness_step_angstrom if self._used("thickness_step_angstrom") else None,
            "tem": TemSettings(self.dose.value(), self.seed.value()),
            "diffraction": DiffractionSettings(
                None if self.auto_angle.isChecked() else self.max_angle.value(), self.block_direct.isChecked()
            ),
        }

    def set_settings(self, request, mode=None):
        """Load all settings from a request, for projects and “Use these settings”."""
        widgets = (
            self.mode,
            self.quality,
            self.grid_points,
            self.dose,
            self.seed,
            self.auto_angle,
            self.max_angle,
            self.block_direct,
        )
        blockers = [QSignalBlocker(w) for w in widgets]
        self._microscope = request.microscope
        self.numerics, self.probe, self.scan, self.thermal = (
            request.numerics,
            request.probe,
            request.scan,
            request.thermal,
        )
        self.thickness_step_angstrom = request.thickness_step_angstrom
        self.mode.setCurrentIndex(max(0, self.mode.findData(mode or request.mode)))
        points = request.numerics.grid_points
        index = self.quality.findData(points)
        self.quality.setCurrentIndex(index if index >= 0 else self.quality.count() - 1)
        self.grid_points.setValue(points)
        self.dose.setValue(request.tem.dose_per_angstrom2)
        self.seed.setValue(request.tem.seed)
        angle = request.diffraction.max_angle_mrad
        self.auto_angle.setChecked(angle is None)
        self.max_angle.setEnabled(angle is not None)
        if angle is not None:
            self.max_angle.setValue(angle)
        self.block_direct.setChecked(request.diffraction.block_direct_beam)
        del blockers
        self._show_microscope()
        self._show_extra()
        self._changed()

    def show_pixel_size(self, request):
        """Show what the chosen grid means for the current specimen."""
        specimen = request.specimen
        pixel = estimated_pixel_angstrom(specimen, self.grid_points.value())
        if pixel and request.mode in PROBES:  # crystals are repeated for the probe
            pixel = probe_pixel_angstrom(request)
        self.pixel_label.setText(
            f"About {pixel:.3g} Å per pixel" + (" before tilting" if all(specimen.pbc) else "") if pixel else ""
        )
        self.pixel_label.setVisible(bool(pixel))

    # -- presets ------------------------------------------------------------
    def _user_presets(self):
        try:
            stored = json.loads(self.store.value("microscopes", "{}"))
            names = {f.name for f in fields(MicroscopeSettings)}
            return {
                name: MicroscopeSettings(**{k: v for k, v in values.items() if k in names})
                for name, values in stored.items()
            }
        except (TypeError, ValueError, AttributeError):
            return {}

    def _fill_presets(self):
        with QSignalBlocker(self.preset):
            self.preset.clear()
            for key, label in preset_choices():
                self.preset.addItem(label, key)
            for name in self._user_presets():
                self.preset.addItem(name, f"user:{name}")
            self.preset.addItem("Custom", "custom")

    def _preset_values(self, key):
        if key.startswith("user:"):
            return self._user_presets().get(key[5:])
        return None if key == "custom" else preset_settings(key)

    def _preset_chosen(self, index):
        key = self.preset.itemData(index)
        values = self._preset_values(key)
        if values is None:
            self._microscope = replace(self._microscope, preset_id="custom")
        elif key.startswith("user:"):
            self._microscope = replace(values, preset_id=key)
        else:  # bundled presets own four values; focus and alignment are kept
            self._microscope = replace(
                self._microscope,
                voltage_kv=values.voltage_kv,
                cs_angstrom=values.cs_angstrom,
                focal_spread_angstrom=values.focal_spread_angstrom,
                angular_spread_mrad=values.angular_spread_mrad,
                preset_id=key,
            )
            if preset_defocus(key) is not None:  # a large Cs needs its matching focus
                self._microscope = replace(self._microscope, defocus_angstrom=preset_defocus(key))
        self._show_microscope()
        self._changed()

    def _save_preset(self):
        name, accepted = QInputDialog.getText(
            self, "Save my microscope", "Name for this microscope:", QLineEdit.EchoMode.Normal
        )
        name = name.strip()
        if accepted and name:
            self.store_preset(name)

    def store_preset(self, name):
        stored = {key: asdict(value) for key, value in self._user_presets().items()}
        stored[name] = asdict(replace(self._microscope, preset_id="custom"))
        self.store.setValue("microscopes", json.dumps(stored))
        self._microscope = replace(self._microscope, preset_id=f"user:{name}")
        self._fill_presets()
        self._show_microscope()
        self._changed()

    def preset_label(self):
        return self.preset.currentText()

    # -- internals ----------------------------------------------------------
    def _add_field(self, layout, name):
        label, key, unit, factor, low, high, decimals, step = MICROSCOPE_FIELDS[name]
        field = NumberField(0, low, high, decimals, step, unit)
        field.valueChanged.connect(lambda value, n=name, f=factor: self._edited(n, value / f))
        self.fields[name] = field
        self.rows[name] = (layout, labelled_row(layout, label, field, key))

    def _edited(self, name, value):
        # Trim binary noise from the unit factor (5.1 / 0.1 = 50.99999999999999).
        self._microscope = replace(self._microscope, **{name: float(f"{value:.12g}")})
        self._changed()

    def _used(self, path):
        """Whether the chosen simulation types read this setting."""
        modes = EXTRA_FIELDS[path][-1] if path in EXTRA_FIELDS else self.extra_rows[path][2]
        return bool(modes & set(self.requested_modes()))

    def _add_extra(self, layout, path):
        label, key, unit, factor, low, high, decimals, step, unset, modes = EXTRA_FIELDS[path]
        field = NumberField(low, low, high, decimals, step, unit)
        if unset:
            field.setSpecialValueText(unset)
        field.valueChanged.connect(lambda value, p=path: self._extra_edited(p, value))
        self.extra[path] = field
        self.extra_rows[path] = (layout, labelled_row(layout, label, field, key), modes)

    def _add_choice(self, layout, path):
        label, key, options = CHOICES[path]
        combo = QComboBox()
        for value, text in options:
            combo.addItem(text, value)
        labelled_row(layout, label, combo, key)
        combo.currentIndexChanged.connect(lambda _index, p=path, c=combo: self._store(p, c.currentData()))
        self.choices[path] = combo

    def _extra_edited(self, path, value):
        factor, low, unset = EXTRA_FIELDS[path][3], EXTRA_FIELDS[path][4], EXTRA_FIELDS[path][8]
        if path in WHOLE_NUMBERS:
            value = int(value)
        elif unset and value == low:
            value = None
        else:
            value = float(f"{value / factor:.12g}")
        self._store(path, value)

    def _store(self, path, value):
        section, _, name = path.partition(".")
        if not name:
            setattr(self, section, value)
        else:
            attribute = "_microscope" if section == "microscope" else section
            name, _, index = name.partition(".")
            if index:
                values = list(getattr(getattr(self, attribute), name))
                values[int(index)] = value
                value = tuple(values)
            setattr(self, attribute, replace(getattr(self, attribute), **{name: value}))
        self._changed()

    def _show_extra(self):
        sources = {
            "microscope": self._microscope,
            "numerics": self.numerics,
            "probe": self.probe,
            "scan": self.scan,
            "thermal": self.thermal,
        }

        def read(path):
            section, _, name = path.partition(".")
            return setting_value(sources[section], name) if name else getattr(self, path)

        for path, field in self.extra.items():
            value = read(path)
            with QSignalBlocker(field):
                field.setValue(field.minimum() if value is None else value * EXTRA_FIELDS[path][3])
        for path, combo in self.choices.items():
            with QSignalBlocker(combo):
                combo.setCurrentIndex(max(0, combo.findData(read(path))))
        self.amplitudes.setText(format_amplitudes(self.thermal.rms_displacement_angstrom))
        region = self.scan.region_angstrom
        for widget, value in ((self.area, None), *zip(self.area_fields, region or ())):
            with QSignalBlocker(widget):
                self.area.setCurrentIndex(int(region is not None)) if value is None else widget.setValue(value)
        self._show_summaries()

    def _show_summaries(self):
        self.detectors_label.setText(detector_text(self.scan.detectors))
        used = sum(1 for name, value in self._microscope.higher_aberrations.items() if name.startswith("C") and value)
        self.higher_button.setText(f"{used} set…" if used else "None…")

    def _area_changed(self, *_):
        region = tuple(field.value() for field in self.area_fields) if self.area.currentData() else None
        self._store("scan.region_angstrom", region)

    def _amplitudes_changed(self):
        text = self.amplitudes.text()
        if text != format_amplitudes(self.thermal.rms_displacement_angstrom):
            self._store("thermal.rms_displacement_angstrom", parse_amplitudes(text))

    def edit_detectors(self):
        dialog = DetectorsDialog(self.scan.detectors, self)
        if dialog.exec():
            self._store("scan.detectors", dialog.detectors)

    def edit_aberrations(self):
        dialog = AberrationsDialog(self._microscope.higher_aberrations, self)
        if dialog.exec():
            self._store("microscope.higher_aberrations", dialog.aberrations)

    def _show_microscope(self):
        for name, field in self.fields.items():
            with QSignalBlocker(field):
                field.setValue(getattr(self._microscope, name) * MICROSCOPE_FIELDS[name][3])
        index = self.preset.findData(self._microscope.preset_id)
        with QSignalBlocker(self.preset):
            self.preset.setCurrentIndex(index if index >= 0 else self.preset.count() - 1)

    def _changed_from_preset(self):
        key = self.preset.currentData()
        reference = self._preset_values(key)
        if reference is None:
            return []
        names = (
            MICROSCOPE_FIELDS
            if key.startswith("user:")
            else ("voltage_kv", "cs_angstrom", "focal_spread_angstrom", "angular_spread_mrad")
        )
        return [MICROSCOPE_FIELDS[n][0] for n in names if getattr(reference, n) != getattr(self._microscope, n)]

    def _quality_changed(self):
        points = self.quality.currentData()
        if points:
            with QSignalBlocker(self.grid_points):
                self.grid_points.setValue(points)
        self._changed()

    def set_grid(self, points):
        with QSignalBlocker(self.quality):
            index = self.quality.findData(points)
            self.quality.setCurrentIndex(index if index >= 0 else self.quality.count() - 1)
        self.grid_points.setValue(points)

    def _changed(self, *_):
        modes = set(self.requested_modes())
        tem, probe, diffraction = "tem" in modes, bool(modes & PROBES), bool(modes & {"diffraction", "cbed"})
        lens = tem or probe
        self.grid_points.setVisible(self.quality.currentData() == 0)
        for widget, visible in (
            (self.lens_title, lens),
            (self.lens_box, lens),
            (self.tem_box, tem),
            (self.diffraction_title, diffraction),
            (self.diffraction_box, diffraction),
            (self.block_direct, "diffraction" in modes),
            (self.block_help, "diffraction" in modes),
            (self.scan_title, probe),
            (self.scan_box, probe),
            (self.detectors_label, "stem" in modes),
        ):
            widget.setVisible(visible)
        for layout, row, used in self.extra_rows.values():
            for column in range(3):
                layout.itemAtPosition(row, column).widget().setVisible(bool(used & modes))
        if not self.area.currentData():
            for label in ("Area centre, right", "Area centre, up", "Area width", "Area height"):
                layout, row, _ = self.extra_rows[label]
                for column in range(3):
                    layout.itemAtPosition(row, column).widget().setVisible(False)
        self._show_summaries()
        layout, row = self.rows["defocus_angstrom"]
        for column in range(3):
            layout.itemAtPosition(row, column).widget().setVisible(lens)
        changes = self._changed_from_preset()
        self.modified.setText(
            "Changed from preset: " + ", ".join(c[0].lower() + c[1:] for c in changes) if changes else ""
        )
        self.modified.setVisible(bool(changes))
        self.changed.emit()
