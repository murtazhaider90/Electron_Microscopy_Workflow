"""The settings of a comparison, grouped like the simulation settings."""

from PySide6.QtCore import QSize, Qt
from PySide6.QtWidgets import QCheckBox, QHBoxLayout, QScrollArea, QSlider, QVBoxLayout, QWidget

from .display_controls import BrightnessControls, ContrastControls
from .help import HelpPane, attach_help
from .widgets import GAP, NumberField, Section, form_grid, labelled_row, role_label, settle


class CompareForm(QWidget):
    """Controls only; the window connects them. New groups go in through :meth:`add_section`."""

    def __init__(self, diffraction, brightness):
        super().__init__()
        self.sections = {}
        self._body = QWidget()
        self._column = QVBoxLayout(self._body)
        self._column.setContentsMargins(GAP, GAP, GAP, GAP)
        self._column.setSpacing(GAP)
        self._column.addStretch(1)
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scroll.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.scroll.setWidget(self._body)
        self.help_pane = HelpPane(self)
        self.help_pane.setFixedHeight(round(5 * self.fontMetrics().lineSpacing()) + GAP)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(self.scroll, 1)
        layout.addWidget(self.help_pane)
        self._experiment(diffraction)
        self._alignment(diffraction)
        self._overlay()
        self._contrast(diffraction, brightness)
        self.experiment_controls = (
            self.pixel_field,
            *self.centre_fields,
            self.shift_right,
            self.shift_up,
            self.rotation,
            self.mirror,
            self.experiment_contrast,
            self.experiment_brightness,
        )

    def minimumSizeHint(self):
        bar = self.scroll.verticalScrollBar().sizeHint().width()
        return QSize(self._body.minimumSizeHint().width() + bar, 160)

    def add_section(self, key, title, content, expanded=True, after=None):
        """``content`` is a widget or a layout. ``after`` is the key of the section above it; the last by default."""
        section = Section(title, expanded)
        section.body.addWidget(content) if isinstance(content, QWidget) else section.body.addLayout(content)
        above = self._column.indexOf(self.sections[after]) if after else self._column.count() - 2
        self._column.insertWidget(above + 1, section)
        self.sections[key] = section
        self.help_pane.watch(section)
        return section

    def settle(self):
        """Make room for texts that got longer."""
        settle(self.sections.values(), self._body)

    def _experiment(self, diffraction):
        unit = "nm⁻¹" if diffraction else "nm"
        column = QVBoxLayout()
        column.setSpacing(GAP)
        self.file_label = role_label("No image opened")
        column.addWidget(self.file_label)
        grid = form_grid()
        self.pixel_field = NumberField(0, 0, 1e4, 6, 0.001, unit)
        self.pixel_field.setSpecialValueText("Unknown")
        labelled_row(grid, "Pixel size", self.pixel_field, "calibration")
        self.pixel_field.setAccessibleName(f"Pixel size of the experiment, {unit} per pixel")
        self.centre_fields = []
        for label in ("Beam centre, across", "Beam centre, down") if diffraction else ():
            field = NumberField(0, -1e5, 1e5, 1, 1, "px")
            labelled_row(grid, label, field, "beam_centre")
            self.centre_fields.append(field)
        column.addLayout(grid)
        self.calibration_label = role_label("Uncalibrated", "warning")
        column.addWidget(self.calibration_label)
        self.add_section("experiment", "Experiment", column)

    def _alignment(self, diffraction):
        unit = "nm⁻¹" if diffraction else "nm"
        column = QVBoxLayout()
        column.setSpacing(GAP)
        grid = form_grid()
        self.shift_right, self.shift_up = (NumberField(0, -1e5, 1e5, 3, 0.01, unit) for _ in range(2))
        self.rotation = NumberField(0, -360, 360, 2, 0.5, "°")
        for label, field in (("Move right", self.shift_right), ("Move up", self.shift_up), ("Turn", self.rotation)):
            labelled_row(grid, label, field, "alignment")
        column.addLayout(grid)
        self.mirror = attach_help(QCheckBox("Mirror left-right"), "mirror")
        column.addWidget(self.mirror)
        self.mirror_note = role_label("Mirrored: the handedness of your image is reversed.", "warning")
        column.addWidget(self.mirror_note)
        self.add_section("alignment", "Alignment of the experiment", column)

    def _overlay(self):
        row = QHBoxLayout()
        self.opacity_slider = QSlider(Qt.Orientation.Horizontal)
        self.opacity_slider.setRange(0, 100)
        self.opacity_slider.setValue(50)
        self.opacity_slider.setAccessibleName("Experiment opacity, slider")
        self.opacity = NumberField(50, 0, 100, 0, 5, "%")
        self.opacity.setAccessibleName("Experiment opacity")
        self.opacity_slider.valueChanged.connect(self.opacity.setValue)
        for widget in (self.opacity_slider, self.opacity):
            attach_help(widget, "opacity")
            row.addWidget(widget, 1)
        self.add_section("overlay", "Experiment opacity", row)

    def _contrast(self, diffraction, brightness):
        self.simulation_contrast = ContrastControls("simulation")
        self.experiment_contrast = ContrastControls("experiment")
        self.simulation_brightness = BrightnessControls("simulation", brightness[0])
        self.simulation_brightness.set_state(*brightness)
        self.experiment_brightness = BrightnessControls("experiment", False)
        for key, title, controls, compress in (
            ("simulation contrast", "Contrast of the simulation", self.simulation_contrast, self.simulation_brightness),
            ("experiment contrast", "Contrast of the experiment", self.experiment_contrast, self.experiment_brightness),
        ):
            column = QVBoxLayout()
            column.setSpacing(GAP)
            column.addWidget(compress)
            compress.setVisible(diffraction)
            column.addWidget(controls)
            self.add_section(key, title, column)
