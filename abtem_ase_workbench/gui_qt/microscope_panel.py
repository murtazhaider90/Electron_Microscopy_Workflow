"""The simulation settings, as a compact form with sections that open and close."""

import json
from dataclasses import asdict, fields, replace

from PySide6.QtCore import QSignalBlocker, QSize, Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QInputDialog,
    QLineEdit,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSplitter,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..core import (
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    OccupancySettings,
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
from .help import FieldLabel, HelpPane, attach_help
from .icons import set_icon
from .setting_dialogs import AberrationsDialog, DetectorsDialog, detector_text, format_amplitudes, parse_amplitudes
from .setting_fields import (
    ALL_MODES,
    CHOICES,
    EXTRA_FIELDS,
    LENS_FIELDS,
    MICROSCOPE_FIELDS,
    MODES,
    PROBES,
    QUALITIES,
    SCANS,
    START,
    WHOLE_NUMBERS,
    setting_value,
)
from .widgets import (
    GAP,
    GROUP,
    IntField,
    NumberField,
    Section,
    form_grid,
    labelled_row,
    push_button,
    role_label,
    show_row,
)

TEM = frozenset({"tem"})
DIFFRACTION = frozenset({"diffraction"})
LENS = TEM | PROBES  # simulation types that form an image or a probe with the lens
AREA_ROWS = ("Area centre, right", "Area centre, up", "Area width", "Area height")
# key -> (title, open at first)
SECTIONS = {
    "simulation": ("Type and quality", True),
    "microscope": ("Microscope", True),
    "lens": ("Lens aberrations and focus spread", False),
    "imaging": ("Illumination, aperture and dose", False),
    "scan": ("Probe and scan", False),
    "diffraction": ("Diffraction pattern", False),
    "specimen": ("Vibration and thickness", False),
    "calculation": ("Calculation details", False),
}


class MicroscopePanel(QWidget):
    """Edits settings without rounding them.

    ``_microscope`` holds full-precision values. A field rewrites its value only
    when the person edits that field, so loading a preset or project never loses
    digits to the number of decimals on screen.
    """

    changed = Signal()
    centre_requested = Signal()  # the window knows which atoms are selected

    def __init__(self, settings, parent=None):
        super().__init__(parent)
        self.store = settings
        self._microscope = START
        # The library starts with abTEM's own placement, so that scripts repeat older results.
        self.numerics, self.probe, self.scan = (
            NumericalSettings(projection="infinite_exact"),
            ProbeSettings(),
            ScanSettings(),
        )
        self.thermal, self.occupancy = ThermalSettings(), OccupancySettings()
        self.shared_sites = False  # whether the specimen has sites that can be filled in several ways
        self.thickness_step_angstrom = None
        self.fields, self.extra, self.choices = {}, {}, {}
        self.rows = {}  # name -> (section, grid, row, simulation types that use it)
        self._build_frame()
        self._build_simulation()
        self._build_microscope()
        self._build_lens()
        self._build_imaging()
        self._build_scan()
        self._build_diffraction()
        self._build_specimen()
        self._build_calculation()
        for combo in self.findChildren(QComboBox):  # long names must not widen the panel
            combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
            combo.setMinimumContentsLength(8)
            combo.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        for combo, texts in (
            (self.mode, [text for _, text in MODES]),
            (self.preset, [text for _, text in preset_choices()]),
        ):
            combo.setMinimumWidth(max(combo.fontMetrics().horizontalAdvance(text) for text in texts) + 26)
        self._fill_presets()
        self._show_microscope()
        self._show_extra()
        self._changed()
        self.help_pane.watch(self)

    # -- construction --------------------------------------------------------
    def _build_frame(self):
        body = QWidget()
        column = QVBoxLayout(body)
        column.setContentsMargins(GAP, GAP, GAP, GAP)
        column.setSpacing(GAP)
        self.sections, self.grids = {}, {}
        for key, (title, expanded) in SECTIONS.items():
            section = Section(title, expanded)
            self.sections[key], self.grids[key] = section, form_grid()
            section.body.addLayout(self.grids[key])
            column.addWidget(section)
        column.addStretch(1)
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scroll.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.scroll.setWidget(body)
        self._body = body
        self.help_pane = HelpPane(self)
        self.splitter = QSplitter(Qt.Orientation.Vertical)
        self.splitter.setChildrenCollapsible(False)
        self.splitter.addWidget(self.scroll)
        self.splitter.addWidget(self.help_pane)
        self.splitter.setStretchFactor(0, 1)
        self.splitter.setStretchFactor(1, 0)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.splitter)

    def minimumSizeHint(self):
        # The form scrolls up and down but never sideways.
        bar = self.scroll.verticalScrollBar().sizeHint().width()
        return QSize(self._body.minimumSizeHint().width() + bar, 180)

    def _add(self, section, name, label, widget, help_key, modes):
        """One row of a section, shown only for the simulation types that read it."""
        grid = self.grids[section]
        self.rows[name] = (section, grid, labelled_row(grid, label, widget, help_key), modes)

    def _add_wide(self, section, name, widget, modes):
        grid = self.grids[section]
        row = grid.rowCount()
        grid.addWidget(widget, row, 0, 1, 2)
        self.rows[name] = (section, grid, row, modes)

    def _add_choice_row(self, section, name, label, combo, key, *extra):
        """A list with long names: it gets all the width beside its short label."""
        holder = QWidget()
        row = QHBoxLayout(holder)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(GROUP)
        row.addWidget(FieldLabel(label, combo, key))
        row.addWidget(combo, 1)
        for widget in extra:
            row.addWidget(widget)
        attach_help(combo, key)
        self._add_wide(section, name, holder, ALL_MODES)

    def _add_field(self, section, name, modes):
        label, key, unit, factor, low, high, decimals, step = MICROSCOPE_FIELDS[name]
        field = NumberField(0, low, high, decimals, step, unit)
        field.valueChanged.connect(lambda value, n=name, f=factor: self._edited(n, value / f))
        self.fields[name] = field
        self._add(section, name, label, field, key, modes)

    def _add_extra(self, section, path):
        label, key, unit, _factor, low, high, decimals, step, unset, modes = EXTRA_FIELDS[path]
        field = NumberField(low, low, high, decimals, step, unit)
        if unset:
            field.setSpecialValueText(unset)
        field.valueChanged.connect(lambda value, p=path: self._extra_edited(p, value))
        self.extra[path] = field
        self._add(section, path, label, field, key, modes)

    def _add_choice(self, section, path):
        label, key, options = CHOICES[path]
        combo = QComboBox()
        for value, text in options:
            combo.addItem(text, value)
        combo.currentIndexChanged.connect(lambda _index, p=path, c=combo: self._store(p, c.currentData()))
        self.choices[path] = combo
        self._add(section, path, label, combo, key, ALL_MODES)

    def _build_simulation(self):
        self.mode = QComboBox()
        for key, label in MODES:
            self.mode.addItem(label, key)
        self.mode.currentIndexChanged.connect(self._changed)
        self._add_choice_row("simulation", "mode", "Type", self.mode, "mode")
        self.mode.setAccessibleName("Simulation type")
        self._add_extra("simulation", "probe.semiangle_mrad")
        self.detectors_button = QPushButton("Edit…")
        self.detectors_button.clicked.connect(self.edit_detectors)
        self._add("simulation", "detectors", "Detectors", self.detectors_button, "detectors", frozenset({"stem"}))
        self.detectors_label = role_label()
        self._add_wide("simulation", "detector list", self.detectors_label, frozenset({"stem"}))
        self.quality = QComboBox()
        for points, label in QUALITIES:
            self.quality.addItem(label, points)
        self.quality.addItem("Custom", 0)
        self.quality.setCurrentIndex(1)
        self._add("simulation", "quality", "Quality", self.quality, "quality", ALL_MODES)
        self.grid_points = IntField(512, 16, MAX_GRID, "points")
        self.grid_points.setSingleStep(64)
        self._add("simulation", "grid points", "Grid", self.grid_points, "quality", ALL_MODES)
        self.quality.currentIndexChanged.connect(self._quality_changed)
        self.grid_points.valueChanged.connect(self._changed)
        self.pixel_label = role_label()
        self._add_wide("simulation", "pixel size", self.pixel_label, ALL_MODES)

    def _build_microscope(self):
        self.preset = QComboBox()
        self.preset.activated.connect(self._preset_chosen)
        self.save_preset = QToolButton()
        set_icon(self.save_preset, "save")
        self.save_preset.setAccessibleName("Save as my microscope")
        self.save_preset.setToolTip("Save these values as your own microscope")
        self.save_preset.clicked.connect(self._save_preset)
        self.save_preset.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self._add_choice_row("microscope", "preset", "Preset", self.preset, "preset", self.save_preset)
        self.preset.setAccessibleName("Microscope preset")
        self._add_field("microscope", "voltage_kv", ALL_MODES)
        self._add_field("microscope", "defocus_angstrom", LENS)
        self.modified = role_label()
        self._add_wide("microscope", "modified", self.modified, ALL_MODES)

    def _build_lens(self):
        for name in (*LENS_FIELDS[1:], "focal_spread_angstrom"):
            self._add_field("lens", name, LENS)
        self.higher_button = QPushButton()
        self.higher_button.clicked.connect(self.edit_aberrations)
        self._add("lens", "higher", "Higher aberrations", self.higher_button, "higher_aberrations", LENS)

    def _build_imaging(self):
        self._add_field("imaging", "angular_spread_mrad", TEM)
        self._add_extra("imaging", "microscope.objective_aperture_mrad")
        self.dose = NumberField(5e4, 0.01, 1e12, 2, 1e4, "e⁻/Å²")
        self._add("imaging", "dose", "Electron dose", self.dose, "dose", TEM)
        self.seed = IntField(12345, 0, 2**31 - 1)
        self._add("imaging", "seed", "Noise seed", self.seed, "seed", TEM)
        for field in (self.dose, self.seed):
            field.valueChanged.connect(self._changed)

    def _build_diffraction(self):
        pattern = frozenset({"diffraction", "cbed"})
        self.auto_angle = QCheckBox("Automatic angle range")
        attach_help(self.auto_angle, "max_angle")
        self._add_wide("diffraction", "automatic angle", self.auto_angle, pattern)
        self.max_angle = NumberField(50, 0.1, 1000, 1, 5, "mrad")
        self._add("diffraction", "largest angle", "Largest angle", self.max_angle, "max_angle", pattern)
        self.block_direct = QCheckBox("Hide central beam")
        self.block_direct.setChecked(True)
        attach_help(self.block_direct, "block_direct")
        self._add_wide("diffraction", "central beam", self.block_direct, DIFFRACTION)
        self.max_angle.valueChanged.connect(self._changed)
        self.auto_angle.toggled.connect(lambda on: self.max_angle.setEnabled(not on))
        for box in (self.auto_angle, self.block_direct):
            box.toggled.connect(self._changed)

    def _build_scan(self):
        self._add_extra("scan", "scan.step_angstrom")
        self.area = QComboBox()
        for key, label in ((False, "Automatic"), (True, "Chosen area")):
            self.area.addItem(label, key)
        self._add("scan", "area", "Scan area", self.area, "scan_area", SCANS)
        self.area_fields = []
        for label, value in zip(AREA_ROWS, (0, 0, 5, 5)):
            low = -1e4 if "centre" in label else 0.01
            field = NumberField(value, low, 1e4, 3, 0.5, "Å")
            field.valueChanged.connect(self._area_changed)
            self._add("scan", label, label, field, "scan_area", SCANS)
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
            self._add_extra("scan", path)
        self.centre_button = push_button(
            "Centre on selected atoms",
            self.centre_requested.emit,
            "Move the scan area or the still probe to the middle of the atoms selected in the specimen view.",
        )
        self._add_wide("scan", "centre", self.centre_button, PROBES)

    def _build_specimen(self):
        vibrating = ALL_MODES - {"exit_wave"}
        self._add_extra("specimen", "thermal.configurations")
        self.amplitudes = QLineEdit()
        self.amplitudes.setPlaceholderText("0.08, or Si 0.076, O 0.1")
        self.amplitudes.editingFinished.connect(self._amplitudes_changed)
        self._add("specimen", "amplitudes", "Vibration amplitude (Å)", self.amplitudes, "amplitude", vibrating)
        for path in ("thermal.seed", "occupancy.configurations", "occupancy.seed", "thickness_step_angstrom"):
            self._add_extra("specimen", path)

    def _build_calculation(self):
        self._add_extra("calculation", "numerics.slice_thickness_angstrom")
        for path in ("numerics.parametrization", "numerics.projection"):
            self._add_choice("calculation", path)
        for path in (
            "numerics.focal_samples",
            "microscope.beam_tilt_right_mrad",
            "microscope.beam_tilt_up_mrad",
            "probe.minimum_box_angstrom",
        ):
            self._add_extra("calculation", path)
        self._add_choice("calculation", "numerics.device")

    def place_probe(self, right, up):
        """Put the still probe, or the scan area, at this distance from the specimen's middle."""
        if "cbed" in self.requested_modes():
            self.probe = replace(self.probe, position_angstrom=(right, up))
        else:
            region = self.scan.region_angstrom or tuple(field.value() for field in self.area_fields)
            self.scan = replace(self.scan, region_angstrom=(right, up, *region[2:]))
        self._show_extra()
        self._changed()

    # -- layout that is remembered --------------------------------------------
    def expanded_sections(self):
        return [key for key, section in self.sections.items() if section.expanded]

    def set_expanded_sections(self, keys):
        for key, section in self.sections.items():
            section.set_expanded(key in keys)

    def reset_layout(self):
        self.set_expanded_sections([key for key, (_, expanded) in SECTIONS.items() if expanded])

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
            "occupancy": self.occupancy if self.shared_sites else OccupancySettings(),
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
        self.occupancy = request.occupancy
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

    def show_shared_sites(self, present):
        """Offer random fillings only for a specimen that has partly occupied sites."""
        if present != self.shared_sites:
            self.shared_sites = present
            for name in ("occupancy.configurations", "occupancy.seed"):
                _section, grid, row, _modes = self.rows[name]
                show_row(grid, row, present and self._used(name))
            self._settle()

    def show_pixel_size(self, request):
        """Show what the chosen grid means for the current specimen."""
        specimen = request.specimen
        pixel = estimated_pixel_angstrom(specimen, self.grid_points.value())
        if pixel and request.mode in PROBES:  # crystals are repeated for the probe
            pixel = probe_pixel_angstrom(request)
        self.pixel_label.setText(
            f"About {pixel:.3g} Å per pixel" + (" before tilting" if all(specimen.pbc) else "") if pixel else ""
        )
        _section, grid, row, _modes = self.rows["pixel size"]
        show_row(grid, row, bool(pixel))
        self._settle()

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
    def _edited(self, name, value):
        # Trim binary noise from the unit factor (5.1 / 0.1 = 50.99999999999999).
        self._microscope = replace(self._microscope, **{name: float(f"{value:.12g}")})
        self._changed()

    def _used(self, name):
        """Whether the chosen simulation types read this setting."""
        return bool(self.rows[name][3] & set(self.requested_modes()))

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
            "occupancy": self.occupancy,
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
        hidden = set() if self.area.currentData() else set(AREA_ROWS)
        if self.quality.currentData():
            hidden.add("grid points")
        changes = self._changed_from_preset()
        self.modified.setText(
            "Changed from preset: " + ", ".join(c[0].lower() + c[1:] for c in changes) if changes else ""
        )
        if not changes:
            hidden.add("modified")
        if not self.pixel_label.text():
            hidden.add("pixel size")
        if not self.shared_sites:
            hidden |= {"occupancy.configurations", "occupancy.seed"}
        used = set()
        for name, (section, grid, row, _modes) in self.rows.items():
            visible = self._used(name) and name not in hidden
            show_row(grid, row, visible)
            if visible:
                used.add(section)
        for key, section in self.sections.items():
            section.setVisible(key in used)
        self._show_summaries()
        self._settle()
        self.changed.emit()

    def _settle(self):
        """Qt keeps the old height of a section whose rows were hidden, and would spread the others."""
        for section in self.sections.values():
            section.content.layout().invalidate()
            section.content.updateGeometry()
            section.layout().invalidate()
            section.updateGeometry()
        self._body.layout().invalidate()
        self._body.layout().activate()
