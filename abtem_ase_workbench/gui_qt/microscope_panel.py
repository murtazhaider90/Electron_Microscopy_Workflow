"""Microscope, simulation type and calculation settings."""
from dataclasses import asdict, fields, replace
import json

from PySide6.QtCore import QSignalBlocker, Qt, Signal
from PySide6.QtWidgets import (QCheckBox, QComboBox, QFrame, QGridLayout, QHBoxLayout, QInputDialog,
                               QLineEdit, QPushButton, QSizePolicy, QSpinBox, QToolButton, QVBoxLayout,
                               QWidget)

from ..core import DiffractionSettings, MicroscopeSettings, NumericalSettings, TemSettings
from ..core.api import MAX_GRID, estimated_pixel_angstrom, preset_choices, preset_settings
from .widgets import HelpButton, NumberField, attach_help, labelled_row, role_label, section_title

QUALITIES = [(256, "Quick look (256)"), (512, "Standard (512)"), (1024, "Fine (1024)")]
MODES = [("tem", "TEM image"), ("diffraction", "Diffraction"), ("both", "Both")]
# 5 nm underfocus gives visible phase contrast with the corrected presets.
# It is a starting value, not an optimum for any instrument.
START = replace(preset_settings("hr200"), defocus_angstrom=50.0)

# These uncorrected presets keep the Cs values of earlier versions, which are far
# below those of typical uncorrected instruments. Say so instead of changing them.
SMALL_CS_PRESETS = ("lv80", "conv300")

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

    def __init__(self, settings, parent=None):
        super().__init__(parent)
        self.setObjectName("panel")
        self.store = settings
        self._microscope = START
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

        self.focus_label = role_label(role="muted")
        self.focus_label.hide()
        layout.addWidget(self.focus_label)
        self.modified = role_label(role="muted")
        layout.addWidget(self.modified)
        self.cs_note = role_label(role="warning")
        layout.addWidget(self.cs_note)
        layout.addWidget(section_title("Simulation type", "mode"))
        self.mode = QComboBox()
        self.mode.setAccessibleName("Simulation type")
        for key, label in MODES:
            self.mode.addItem(label, key)
        self.mode.currentIndexChanged.connect(self._changed)
        attach_help(self.mode, "mode")
        layout.addWidget(self.mode)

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
        self.tem_box, self.diffraction_box = QWidget(), QWidget()
        tem = QGridLayout(self.tem_box)
        tem.setContentsMargins(0, 0, 0, 0)
        tem.setColumnStretch(1, 1)
        for name in list(MICROSCOPE_FIELDS)[2:]:
            self._add_field(tem, name)
        self.dose = NumberField(5e4, 1e-3, 1e12, 0, 1e4, "e⁻/Å²")
        labelled_row(tem, "Electron dose", self.dose, "dose")
        self.seed = QSpinBox()
        self.seed.setRange(0, 2**31 - 1)
        self.seed.setValue(12345)
        labelled_row(tem, "Noise seed", self.seed, "seed")
        diffraction = QGridLayout(self.diffraction_box)
        diffraction.setContentsMargins(0, 0, 0, 0)
        diffraction.setColumnStretch(1, 1)
        self.auto_angle = QCheckBox("Automatic angle range")
        diffraction.addWidget(self.auto_angle, 0, 0, 1, 2)
        self.max_angle = NumberField(50, 0.1, 1000, 1, 5, "mrad")
        labelled_row(diffraction, "Largest angle", self.max_angle, "max_angle")
        self.block_direct = QCheckBox("Hide central beam")
        self.block_direct.setChecked(True)
        number = diffraction.rowCount()
        diffraction.addWidget(self.block_direct, number, 0, 1, 2)
        diffraction.addWidget(HelpButton("block_direct"), number, 2)
        attach_help(self.block_direct, "block_direct")
        self.tem_title = role_label("Lens and coherence (TEM image)", "sectionTitle")
        self.diffraction_title = role_label("Diffraction", "sectionTitle")
        for widget in (self.tem_title, self.tem_box, self.diffraction_title, self.diffraction_box):
            advanced.addWidget(widget)
        layout.addWidget(self.advanced)

        for combo in (self.preset, self.mode, self.quality):  # let long names shrink the rail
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
        self._changed()

    # -- reading and writing settings --------------------------------------
    def requested_modes(self):
        mode = self.mode.currentData()
        return ["tem", "diffraction"] if mode == "both" else [mode]

    def settings(self):
        """Keyword arguments for ``SimulationRequest`` (except specimen, axes and mode)."""
        return {
            "microscope": self._microscope,
            "numerics": NumericalSettings(self.grid_points.value()),
            "tem": TemSettings(self.dose.value(), self.seed.value()),
            "diffraction": DiffractionSettings(
                None if self.auto_angle.isChecked() else self.max_angle.value(),
                self.block_direct.isChecked())}

    def set_settings(self, request, mode=None):
        """Load all settings from a request, for projects and “Use these settings”."""
        widgets = (self.mode, self.quality, self.grid_points, self.dose, self.seed, self.auto_angle,
                   self.max_angle, self.block_direct)
        blockers = [QSignalBlocker(w) for w in widgets]
        self._microscope = request.microscope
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
        self._changed()

    def show_focus(self, centre_angstrom):
        """Show defocus at the middle of the specimen (Å), or hide it if unknown."""
        visible = centre_angstrom is not None and "tem" in self.requested_modes()
        if visible:
            self.focus_label.setText(f"{centre_angstrom / 10:+.2f} nm at the middle of the specimen")
        self.focus_label.setVisible(visible)

    def show_pixel_size(self, specimen):
        """Show what the chosen grid means for the current specimen."""
        pixel = estimated_pixel_angstrom(specimen, self.grid_points.value())
        self.pixel_label.setText(f"About {pixel:.3g} Å per pixel" + (
            " before tilting" if all(specimen.pbc) else "") if pixel else "")
        self.pixel_label.setVisible(bool(pixel))

    # -- presets ------------------------------------------------------------
    def _user_presets(self):
        try:
            stored = json.loads(self.store.value("microscopes", "{}"))
            names = {f.name for f in fields(MicroscopeSettings)}
            return {name: MicroscopeSettings(**{k: v for k, v in values.items() if k in names})
                    for name, values in stored.items()}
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
                self._microscope, voltage_kv=values.voltage_kv, cs_angstrom=values.cs_angstrom,
                focal_spread_angstrom=values.focal_spread_angstrom,
                angular_spread_mrad=values.angular_spread_mrad, preset_id=key)
        self._show_microscope()
        self._changed()

    def _save_preset(self):
        name, accepted = QInputDialog.getText(
            self, "Save my microscope", "Name for this microscope:", QLineEdit.EchoMode.Normal)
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
        names = (MICROSCOPE_FIELDS if key.startswith("user:") else
                 ("voltage_kv", "cs_angstrom", "focal_spread_angstrom", "angular_spread_mrad"))
        return [MICROSCOPE_FIELDS[n][0] for n in names
                if getattr(reference, n) != getattr(self._microscope, n)]

    def _quality_changed(self):
        points = self.quality.currentData()
        if points:
            with QSignalBlocker(self.grid_points):
                self.grid_points.setValue(points)
        self._changed()

    def _changed(self, *_):
        tem = "tem" in self.requested_modes()
        diffraction = "diffraction" in self.requested_modes()
        self.grid_points.setVisible(self.quality.currentData() == 0)
        for widget, visible in ((self.tem_title, tem), (self.tem_box, tem),
                                (self.diffraction_title, diffraction), (self.diffraction_box, diffraction)):
            widget.setVisible(visible)
        layout, row = self.rows["defocus_angstrom"]
        for column in range(3):
            layout.itemAtPosition(row, column).widget().setVisible(tem)
        changes = self._changed_from_preset()
        self.modified.setText("Changed from preset: " + ", ".join(c[0].lower() + c[1:] for c in changes) if changes else "")
        self.modified.setVisible(bool(changes))
        key = self.preset.currentData()
        small_cs = tem and key in SMALL_CS_PRESETS and self._microscope.cs_angstrom == preset_settings(key).cs_angstrom
        if small_cs:
            self.cs_note.setText(f"This preset has Cs = {self._microscope.cs_angstrom * 1e-4:g} µm. Microscopes without "
                                 "a corrector are typically 500 to 3000 µm. Enter yours in Advanced settings.")
        self.cs_note.setVisible(small_cs)
        self.changed.emit()
