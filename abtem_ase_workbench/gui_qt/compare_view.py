"""Visual comparison of one experimental image with one simulated result.

The experiment is resampled on a copy; neither original changes. The program
offers no score or automatic fit, because the simulated values are normalised.
"""

from dataclasses import replace
import math
from pathlib import Path

import numpy as np
from PySide6.QtCore import QPointF, QRect, QRectF, QSize, Qt
from PySide6.QtGui import QColor, QFontMetricsF, QImage, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QApplication,
    QButtonGroup,
    QCheckBox,
    QDialog,
    QFileDialog,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QScrollArea,
    QSlider,
    QVBoxLayout,
    QWidget,
)

from ..application.experiment import (
    Alignment,
    DiffractionCalibration,
    apply_limits,
    blend,
    comparison_record,
    experiment_frame,
    fit_pixel,
    free_stem,
    image_centre,
    line_profile,
    load_experiment,
    nice_length,
    pixel_in_simulation_units,
    resample_to_frame,
    save_comparison_record,
)
from .image_canvas import BrightnessControls, ContrastControls, FlowLayout, ImageCanvas, button, guarded
from .theme import COLORS
from .widgets import HelpButton, NumberField, labelled_row, role_label, section_title

VIEWS = (("side", "Side by side"), ("overlay", "Overlay"), ("blink", "Blink"))


class ProfilePlot(QWidget):
    """Both brightness profiles along the measured line, on one shared 0-1 axis."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumHeight(150)
        self.setAccessibleName("Line profile")
        self.distance, self.curves, self.unit = np.zeros(0), [], ""

    def sizeHint(self):
        return QSize(400, 170)

    def set_profiles(self, distance, curves, unit):
        """``curves`` is ``[(name, values)]``; the first is solid, the second dashed."""
        self.distance, self.curves, self.unit = np.asarray(distance), list(curves), unit
        names = " and ".join(name for name, _ in self.curves)
        self.setAccessibleDescription(
            f"Normalised display intensity of {names} along {self.distance[-1]:.4g} {unit}."
            if len(self.distance)
            else ""
        )
        self.update()

    def paintEvent(self, event):
        painter = QPainter(self)
        colors = COLORS[QApplication.instance().property("emwTheme") or "light"]
        self.draw(painter, QRectF(self.rect()), colors)
        painter.end()

    def draw(self, painter, area, colors):
        """Paint into any rectangle, so that the saved figure matches the screen."""
        painter.fillRect(area, QColor(colors["panel"]))
        metrics = QFontMetricsF(painter.font())
        line = metrics.height()
        plot = area.adjusted(line * 2.4, line * 1.6, -line * 0.8, -line * 2.5)
        painter.setPen(QColor(colors["muted"]))
        if not len(self.distance) or self.distance[-1] <= 0:
            painter.drawText(
                area,
                Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap,
                "Draw a line on an image to see its profile.",
            )
            return
        total = float(self.distance[-1])
        for value in (0.0, 0.5, 1.0):
            y = plot.bottom() - value * plot.height()
            painter.setPen(QPen(QColor(colors["border"]), 1))
            painter.drawLine(QPointF(plot.left(), y), QPointF(plot.right(), y))
            painter.setPen(QColor(colors["muted"]))
            painter.drawText(
                QRectF(area.left(), y - line / 2, plot.left() - area.left() - 5, line),
                Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                f"{value:g}",
            )
        step = nice_length(total / 3)
        for number in range(int(total / step + 1e-9) + 1):
            x = plot.left() + number * step / total * plot.width()
            painter.drawText(
                QRectF(x - 40, plot.bottom() + 2, 80, line), Qt.AlignmentFlag.AlignCenter, f"{number * step:.4g}"
            )
        painter.drawText(
            QRectF(plot.left(), plot.bottom() + line + 3, plot.width(), line),
            Qt.AlignmentFlag.AlignCenter,
            f"Distance along line ({self.unit})",
        )
        painter.drawText(
            QRectF(area.left() + 6, area.top() + 2, area.width(), line),
            Qt.AlignmentFlag.AlignLeft,
            "Normalised display intensity",
        )
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        left = area.right() - 8
        for index, (name, values) in reversed(list(enumerate(self.curves))):
            pen = QPen(
                QColor(colors["accent" if index == 0 else "text"]),
                2,
                Qt.PenStyle.SolidLine if index == 0 else Qt.PenStyle.DashLine,
            )
            left -= metrics.horizontalAdvance(name)
            painter.setPen(QColor(colors["text"]))
            painter.drawText(QPointF(left, area.top() + 2 + metrics.ascent()), name)
            painter.setPen(pen)
            painter.drawLine(
                QPointF(left - 30, area.top() + 2 + line / 2), QPointF(left - 6, area.top() + 2 + line / 2)
            )
            left -= 44
            run = QPolygonF()
            for d, value in zip(self.distance, values):
                if math.isfinite(value):
                    run.append(QPointF(plot.left() + d / total * plot.width(), plot.bottom() - value * plot.height()))
                elif run.size():
                    painter.drawPolyline(run)
                    run = QPolygonF()
            painter.drawPolyline(run)


class _Pane(QWidget):
    """Canvas with a caption above and a readout below."""

    def __init__(self, name):
        super().__init__()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        self.caption = role_label(name)
        self.canvas = ImageCanvas()
        self.canvas.setMinimumSize(200, 200)
        self.canvas.setAccessibleName(name)
        self.readout = role_label(" ")
        self.readout.setMinimumHeight(self.readout.fontMetrics().height() * 2)
        self.readout.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
        layout.addWidget(self.caption)
        layout.addWidget(self.canvas, 1)
        layout.addWidget(self.readout)


class CompareView(QDialog):
    """Open an image, set its pixel size, align it by hand, look, and save what was done."""

    last_folder = ""

    def __init__(self, result, parent=None, *, brightness=(True, 4.0)):
        super().__init__(parent)
        self.setWindowTitle("Compare with experiment")
        self.setWindowFlag(Qt.WindowType.WindowMaximizeButtonHint, True)
        self.resize(1120, 780)
        self.result_data, self.diffraction = result, result.is_reciprocal
        self.mode = "diffraction" if self.diffraction else "tem"  # reciprocal or real space, for every mode
        self.experiment = None
        self.alignment = Alignment()
        self._history, self._view, self._showing_experiment = [], "side", False
        self._updating, self._aligned, self._whole = False, None, None
        calibration = DiffractionCalibration.from_result(result) if self.diffraction else None
        self._calibration = calibration
        self._pixel = result.pixel_size or (1.0, 1.0)
        self._anchor = calibration.centre if calibration else image_centre(result.image.shape)

        outer = QVBoxLayout(self)
        outer.addWidget(self._build_top())
        middle = QHBoxLayout()
        left = QVBoxLayout()
        panes = QHBoxLayout()
        self.experiment_pane, self.simulation_pane = _Pane("Experiment"), _Pane("Simulation")
        self.experiment_canvas, self.simulation_canvas = self.experiment_pane.canvas, self.simulation_pane.canvas
        self.experiment_canvas.placeholder = "Open your experimental image to start."
        panes.addWidget(self.experiment_pane, 1)
        panes.addWidget(self.simulation_pane, 1)
        left.addLayout(panes, 1)
        self.plot = ProfilePlot()
        self.plot.hide()
        left.addWidget(self.plot)
        middle.addLayout(left, 1)
        middle.addWidget(self._build_side(brightness))
        outer.addLayout(middle, 1)
        self.status = role_label("This is a visual aid. A good match does not prove that a structure is correct.")
        outer.addWidget(self.status)
        self._connect_canvases()
        self._refresh(fit=True)

    # -- construction ------------------------------------------------------
    def _build_top(self):
        top = QWidget()
        row = FlowLayout(top)
        self.open_button = button("Open image…", self._choose_file, "Open a TIFF, PNG or JPEG of your experiment.")
        row.addWidget(self.open_button)
        self.view_buttons = {}
        group = QButtonGroup(self)
        for key, label in VIEWS:
            widget = button(label, self._view_chosen, checkable=True)
            group.addButton(widget)
            self.view_buttons[key] = widget
            row.addWidget(widget)
        self.view_buttons["side"].blockSignals(True)
        self.view_buttons["side"].setChecked(True)
        self.view_buttons["side"].blockSignals(False)
        self.switch_button = button(
            "Switch image", self._switch, "Swap between experiment and simulation. Nothing flashes by itself."
        )
        self.link_box = QCheckBox("Link zoom and pan")
        self.link_box.toggled.connect(self._link_toggled)
        self.profile_button = button(
            "Line profile", self._profile_toggled, "Drag a line on an image to plot brightness along it.", True
        )
        self.save_button = button(
            "Save comparison…", self._choose_save, "Saves a figure and a record of every setting."
        )
        for widget in (
            self.switch_button,
            button("Fit", self._fit, "Show the whole image."),
            button("1:1", self._actual_size, "One image pixel per screen pixel.", name="Actual size"),
            self.link_box,
            self.profile_button,
            HelpButton("profile"),
            self.save_button,
            HelpButton("compare"),
        ):
            row.addWidget(widget)
        return top

    def _build_side(self, brightness):
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        scroll.setFixedWidth(336)
        body = QWidget()
        body.setObjectName("scrollBody")
        scroll.setWidget(body)
        column = QVBoxLayout(body)
        column.setContentsMargins(0, 0, 8, 0)

        def panel():
            frame = QFrame()
            frame.setObjectName("panel")
            layout = QVBoxLayout(frame)
            column.addWidget(frame)
            return layout

        unit = "nm⁻¹" if self.diffraction else "nm"
        box = panel()
        box.addWidget(section_title("Experiment"))
        self.file_label = role_label("No image opened")
        box.addWidget(self.file_label)
        grid = QGridLayout()
        grid.setColumnStretch(1, 1)
        self.pixel_field = NumberField(0, 0, 1e4, 6, 0.001, unit)
        self.pixel_field.setSpecialValueText("Unknown")
        labelled_row(grid, "Pixel size", self.pixel_field, "calibration")
        self.pixel_field.setAccessibleName(f"Pixel size of the experiment, {unit} per pixel")
        self.pixel_field.valueChanged.connect(self._pixel_changed)
        self.centre_fields = []
        if self.diffraction:
            for label in ("Beam centre, across", "Beam centre, down"):
                field = NumberField(0, -1e5, 1e5, 1, 1, "px")
                labelled_row(grid, label, field, "beam_centre")
                field.valueChanged.connect(self._alignment_edited)
                self.centre_fields.append(field)
        box.addLayout(grid)
        self.calibration_label = role_label("Uncalibrated", "warning")
        box.addWidget(self.calibration_label)

        box = panel()
        box.addWidget(section_title("Alignment", "alignment"))
        grid = QGridLayout()
        grid.setColumnStretch(1, 1)
        # Shifts are shown per nm; the model keeps Å or 1/Å.
        self._shift_factor = 10.0 if self.diffraction else 0.1
        self.shift_right, self.shift_up = (NumberField(0, -1e5, 1e5, 3, 0.01, unit) for _ in range(2))
        self.rotation = NumberField(0, -360, 360, 2, 0.5, "°")
        for label, field in (("Move right", self.shift_right), ("Move up", self.shift_up), ("Turn", self.rotation)):
            labelled_row(grid, label, field)
            field.valueChanged.connect(self._alignment_edited)
        box.addLayout(grid)
        mirror_row = QHBoxLayout()
        self.mirror = QCheckBox("Mirror left-right")
        self.mirror.toggled.connect(self._alignment_edited)
        mirror_row.addWidget(self.mirror)
        mirror_row.addStretch(1)
        mirror_row.addWidget(HelpButton("mirror"))
        box.addLayout(mirror_row)
        self.mirror_note = role_label("Mirrored: the handedness of your image is reversed.", "warning")
        box.addWidget(self.mirror_note)
        buttons = QHBoxLayout()
        self.undo_button = button("Undo", self._undo, "Take back the last alignment change.", name="Undo alignment")
        self.reset_button = button("Reset alignment", self._reset, "Remove every shift, turn and mirror.")
        buttons.addWidget(self.undo_button)
        buttons.addWidget(self.reset_button)
        buttons.addStretch(1)
        box.addLayout(buttons)

        self.overlay_panel = QFrame()
        self.overlay_panel.setObjectName("panel")
        layout = QVBoxLayout(self.overlay_panel)
        layout.addWidget(section_title("Overlay", "opacity"))
        row = QHBoxLayout()
        self.opacity_slider = QSlider(Qt.Orientation.Horizontal)
        self.opacity_slider.setRange(0, 100)
        self.opacity_slider.setAccessibleName("Experiment opacity, slider")
        self.opacity = NumberField(50, 0, 100, 0, 5, "%")
        self.opacity.setAccessibleName("Experiment opacity")
        self.opacity_slider.setValue(50)
        self.opacity_slider.valueChanged.connect(self.opacity.setValue)
        self.opacity.valueChanged.connect(self._opacity_changed)
        row.addWidget(self.opacity_slider, 1)
        row.addWidget(self.opacity)
        layout.addLayout(row)
        column.addWidget(self.overlay_panel)

        self.simulation_contrast = ContrastControls("simulation")
        self.experiment_contrast = ContrastControls("experiment")
        self.simulation_brightness = BrightnessControls("simulation", brightness[0])
        self.simulation_brightness.set_state(*brightness)
        self.experiment_brightness = BrightnessControls("experiment", False)
        for title, controls, compress in (
            ("Simulation contrast", self.simulation_contrast, self.simulation_brightness),
            ("Experiment contrast", self.experiment_contrast, self.experiment_brightness),
        ):
            box = panel()
            box.addWidget(section_title(title))
            box.addWidget(compress)
            compress.setVisible(self.diffraction)
            box.addWidget(controls)
        self.simulation_brightness.changed.connect(self._simulation_brightness_changed)
        self.experiment_brightness.changed.connect(self._experiment_brightness_changed)
        self.simulation_contrast.set_data(self._simulation_display(), self.mode, full_range=(0.0, 1.0))
        self.simulation_contrast.changed.connect(self._contrast_changed)
        self.experiment_contrast.changed.connect(self._contrast_changed)
        column.addStretch(1)
        return scroll

    def _connect_canvases(self):
        self.experiment_canvas.view_changed.connect(
            lambda: self._follow(self.experiment_canvas, self.simulation_canvas)
        )
        self.simulation_canvas.view_changed.connect(
            lambda: self._follow(self.simulation_canvas, self.experiment_canvas)
        )
        self.experiment_canvas.line_changed.connect(lambda: self._line_drawn(self.experiment_canvas))
        self.simulation_canvas.line_changed.connect(lambda: self._line_drawn(self.simulation_canvas))
        self.experiment_canvas.cursor_changed.connect(self._update_readouts)
        self.simulation_canvas.cursor_changed.connect(self._update_readouts)

    # -- state -------------------------------------------------------------
    @property
    def calibrated(self):
        """True only if both images have a pixel size."""
        return bool(self.experiment is not None and self.experiment.pixel_nm and self.result_data.pixel_size)

    @property
    def view(self):
        return self._view

    def _experiment_pixel(self):
        if self.calibrated:
            return pixel_in_simulation_units(self.experiment.pixel_nm, self.mode)
        return fit_pixel(self.experiment.array.shape, self.result_data.image.shape, self._pixel)

    def _simulation_display(self):
        image = self.result_data.image
        return self.simulation_brightness.apply(image) if self.diffraction else image

    def _experiment_values(self):
        """Display values of the untouched experiment, before contrast limits."""
        array = self.experiment.array
        return self.experiment_brightness.apply(array) if self.diffraction else array

    # -- opening -----------------------------------------------------------
    @guarded
    def _choose_file(self):
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open experimental image",
            CompareView.last_folder,
            "Images (*.tif *.tiff *.png *.jpg *.jpeg);;All files (*)",
        )
        if path:
            self.open_experiment(path)

    def open_experiment(self, path):
        """Load a file as the experiment. Raises ``WorkbenchError`` if it cannot be read."""
        self.set_experiment(load_experiment(path, reciprocal=self.diffraction))
        CompareView.last_folder = str(Path(path).parent)

    def set_experiment(self, experiment):
        self.experiment = experiment
        self.alignment, self._history = Alignment(centre=image_centre(experiment.array.shape)), []
        self._updating = True
        try:
            self.pixel_field.setValue(experiment.pixel_nm or 0.0)
            self._show_alignment()
            self.experiment_contrast.set_data(self._experiment_values(), self.mode)
        finally:
            self._updating = False
        self._refresh(fit=True)

    @guarded
    def _pixel_changed(self, value):
        if self._updating or self.experiment is None:
            return
        self.experiment = self.experiment.with_calibration(value or None)
        self._refresh(fit=True)

    # -- alignment ---------------------------------------------------------
    def set_alignment(self, alignment):
        """Apply a new alignment; the previous one can be restored with Undo."""
        if alignment != self.alignment:
            self._history.append(self.alignment)
            self.alignment = alignment
        self._show_alignment()
        self._refresh()

    def _show_alignment(self):
        previous, self._updating = self._updating, True
        try:
            self.shift_right.setValue(self.alignment.shift_right * self._shift_factor)
            self.shift_up.setValue(self.alignment.shift_up * self._shift_factor)
            self.rotation.setValue(self.alignment.rotation_deg)
            self.mirror.setChecked(self.alignment.mirror)
            for field, value in zip(self.centre_fields, self.alignment.centre or ()):
                field.setValue(value)
        finally:
            self._updating = previous

    @guarded
    def _alignment_edited(self):
        if self._updating:
            return
        centre = tuple(field.value() for field in self.centre_fields) if self.centre_fields else self.alignment.centre
        self.set_alignment(
            replace(
                self.alignment,
                shift_right=self.shift_right.value() / self._shift_factor,
                shift_up=self.shift_up.value() / self._shift_factor,
                rotation_deg=self.rotation.value(),
                mirror=self.mirror.isChecked(),
                centre=centre,
            )
        )

    @guarded
    def _undo(self):
        if self._history:
            self.alignment = self._history.pop()
            self._show_alignment()
            self._refresh()

    @guarded
    def _reset(self):
        if self.experiment is not None:
            self.set_alignment(Alignment(centre=image_centre(self.experiment.array.shape)))

    # -- view --------------------------------------------------------------
    def set_view(self, view):
        """``"side"``, ``"overlay"`` or ``"blink"``."""
        self.view_buttons[view].setChecked(True)

    @guarded
    def _view_chosen(self):
        chosen = next(key for key, widget in self.view_buttons.items() if widget.isChecked())
        if chosen != self._view:
            self._view, self._showing_experiment = chosen, False
            self._refresh()

    @guarded
    def _switch(self):
        self._showing_experiment = not self._showing_experiment
        self._refresh()

    @guarded
    def _opacity_changed(self, value):
        blocked = self.opacity_slider.blockSignals(True)
        self.opacity_slider.setValue(round(value))
        self.opacity_slider.blockSignals(blocked)
        self._draw_simulation()

    @guarded
    def _simulation_brightness_changed(self):
        self.simulation_contrast.set_data(self._simulation_display(), self.mode, full_range=(0.0, 1.0))
        self._refresh()

    @guarded
    def _experiment_brightness_changed(self):
        if self.experiment is not None:
            self.experiment_contrast.set_data(self._experiment_values(), self.mode)
            self._refresh()

    @guarded
    def _contrast_changed(self):
        if not self._updating:
            self._draw_simulation()
            self.experiment_canvas.set_limits(*self.experiment_contrast.limits)
            self._update_profile()

    def _refresh(self, fit=False):
        """Recompute aligned copies and redraw everything."""
        self._aligned = self._transform = None
        if self.experiment is not None:
            values, pixel = self._experiment_values(), self._experiment_pixel()
            self._aligned, self._transform = resample_to_frame(
                values, self.alignment, self.result_data.image.shape, self._pixel, pixel, self._anchor
            )
            shape, size, anchor = experiment_frame(values.shape, self.alignment, pixel)
            plain = self.alignment.rotation_deg == 0 and not self.alignment.mirror and shape == values.shape
            whole = values if plain else resample_to_frame(values, self.alignment, shape, size, pixel, anchor)[0]
            canvas = self.experiment_canvas
            old = None if fit or not canvas.has_image or canvas.fitted else canvas.view()
            self._updating = True
            try:
                canvas.set_image(
                    whole,
                    size,
                    self.result_data.unit,
                    calibrated=self.calibrated,
                    origin=anchor,
                    peaks=self.diffraction,
                )
                canvas.set_limits(*self.experiment_contrast.limits)
                if old is not None:
                    canvas.set_view(*old)
                if self._calibration is not None and self.calibrated:
                    canvas.calibration = DiffractionCalibration(
                        anchor, size, self._calibration.mrad_per_inverse_angstrom
                    )
            finally:
                self._updating = False
        self._draw_simulation(fit)
        self._update_controls()
        if self.link_box.isChecked():
            self._follow(self.simulation_canvas, self.experiment_canvas)
        self._share_line()
        self._update_profile()
        self._update_readouts()

    def _draw_simulation(self, fit=False):
        """The right-hand or only canvas: simulation, overlay, or either blink image."""
        simulation = apply_limits(self._simulation_display(), *self.simulation_contrast.limits)
        values = self.result_data.image
        caption = "Simulation"
        shown = simulation
        if self._aligned is not None and self._view != "side":
            experiment = apply_limits(self._aligned, *self.experiment_contrast.limits)
            if self._view == "overlay":
                shown = values = blend(simulation, experiment, self.opacity.value() / 100)
                caption = (
                    f"Overlay: {self.opacity.value():.0f} % experiment, {100 - self.opacity.value():.0f} % simulation"
                )
            elif self._showing_experiment:
                shown, values, caption = experiment, self._aligned, "Experiment, aligned to the simulation"
        scale_known = self.result_data.pixel_size is not None
        if self._view != "side" and self.experiment is not None and not self.calibrated:
            caption += " (uncalibrated)"
            scale_known = scale_known and self._view == "blink" and not self._showing_experiment
        self.simulation_canvas.set_image(
            values,
            self._pixel,
            self.result_data.unit,
            display=shown,
            calibration=self._calibration if scale_known else None,
            calibrated=scale_known,
            origin=self._anchor,
            peaks=self.diffraction,
            keep_view=True,
        )
        if fit:
            self.simulation_canvas.fit()
        self.simulation_pane.caption.setText(caption)

    def _update_controls(self):
        has, calibrated = self.experiment is not None, self.calibrated
        self.experiment_pane.setVisible(self._view == "side")
        self.overlay_panel.setVisible(self._view == "overlay")
        self.switch_button.setVisible(self._view == "blink")
        for key in ("overlay", "blink"):
            self.view_buttons[key].setEnabled(has)
            self.view_buttons[key].setToolTip("" if has else "Open an experimental image first.")
        for widget in (
            self.pixel_field,
            *self.centre_fields,
            self.shift_right,
            self.shift_up,
            self.rotation,
            self.mirror,
            self.reset_button,
            self.save_button,
            self.experiment_contrast,
            self.experiment_brightness,
        ):
            widget.setEnabled(has)
        self.undo_button.setEnabled(bool(self._history))
        self.mirror_note.setVisible(self.alignment.mirror)
        self.link_box.setVisible(self._view == "side")
        self.link_box.setEnabled(calibrated)
        self.link_box.setToolTip(
            "Move both images together." if calibrated else "Enter the pixel size of your image to link the two views."
        )
        if not calibrated and self.link_box.isChecked():
            self.link_box.setChecked(False)
        self.calibration_label.setVisible(has and not calibrated)
        self.calibration_label.setText(
            "Uncalibrated: the simulation has no pixel size."
            if has and self.result_data.pixel_size is None
            else "Uncalibrated. Your image is scaled to fit the simulation, so sizes cannot be compared."
        )
        if has:
            image = self.experiment
            rows, columns = image.array.shape
            unit = "nm⁻¹" if self.diffraction else "nm"
            source = {
                "entered": "entered by you, not verified",
                "from file": "from file, not verified",
                "unknown": "unknown",
            }[image.calibration_source]
            size = f"{image.pixel_nm:.4g} {unit}, {source}" if image.pixel_nm else "unknown"
            self.file_label.setText(
                "\n".join(
                    [
                        Path(image.path).name or "Image",
                        f"{columns} × {rows} pixels",
                        f"Pixel size: {size}",
                        *image.notes,
                    ]
                )
            )
            label = "" if calibrated else " (uncalibrated)"
            self.experiment_pane.caption.setText(f"Experiment: {Path(image.path).name}{label}")

    @guarded
    def _fit(self):
        self.simulation_canvas.fit()
        if not self.link_box.isChecked():
            self.experiment_canvas.fit()

    @guarded
    def _actual_size(self):
        self.simulation_canvas.actual_size()
        if not self.link_box.isChecked():
            self.experiment_canvas.actual_size()

    @guarded
    def _link_toggled(self, on):
        if on:
            self._follow(self.simulation_canvas, self.experiment_canvas)

    def _follow(self, source, target):
        if self.link_box.isChecked() and not self._updating and source.has_image and target.has_image:
            target.set_view(*source.view())

    def _update_readouts(self):
        for pane in (self.experiment_pane, self.simulation_pane):
            pane.readout.setText(pane.canvas.readout() or " ")

    # -- line profile ------------------------------------------------------
    @guarded
    def _profile_toggled(self, on):
        for canvas in (self.experiment_canvas, self.simulation_canvas):
            canvas.set_tool("measure" if on else "pan")
        self.plot.setVisible(on)
        if not on:
            for canvas in (self.experiment_canvas, self.simulation_canvas):
                canvas.set_line(None)
        elif self.simulation_canvas.line is None:
            rows, columns = self.result_data.image.shape
            self.simulation_canvas.set_line(((columns * 0.2, (rows - 1) / 2), (columns * 0.8, (rows - 1) / 2)))
        self._update_profile()

    @guarded
    def _line_drawn(self, source):
        if not self._updating:
            self._share_line(source)
            self._update_profile()

    def _share_line(self, source=None):
        """Put the same physical line on the other image."""
        source = source or self.simulation_canvas
        target = self.experiment_canvas if source is self.simulation_canvas else self.simulation_canvas
        if not target.has_image:
            return
        previous, self._updating = self._updating, True
        try:
            target.set_line(
                None if source.line is None else [target.from_physical(source.physical(point)) for point in source.line]
            )
        finally:
            self._updating = previous

    def profiles(self):
        """``(distance, unit, [(name, values)])`` along the line, after contrast."""
        line = self.simulation_canvas.line
        if line is None:
            return np.zeros(0), "", []
        known = self.result_data.pixel_size is not None and (self.experiment is None or self.calibrated)
        unit = "simulation pixels" if not known else "nm⁻¹" if self.diffraction else "nm"
        factor = self._shift_factor if known else 1.0
        pixel = self._pixel if known else None
        simulation = apply_limits(self._simulation_display(), *self.simulation_contrast.limits)
        distance, values = line_profile(simulation, *line, pixel)
        curves = [("Simulation", values)]
        if self._aligned is not None:
            aligned = apply_limits(self._aligned, *self.experiment_contrast.limits)
            curves.append(("Experiment", line_profile(aligned, *line, pixel)[1]))
        return distance * factor, unit, curves

    def _update_profile(self):
        if self.profile_button.isChecked():
            distance, unit, curves = self.profiles()
            self.plot.set_profiles(distance, curves, unit)

    # -- saving ------------------------------------------------------------
    def record(self):
        """JSON-safe description of everything that was done."""
        distance, unit, curves = self.profiles() if self.profile_button.isChecked() else (np.zeros(0), "", [])
        profile = None
        if curves:
            profile = {
                "ends_column_row_in_frame": [list(point) for point in self.simulation_canvas.line],
                "distance_unit": unit,
                "distance": [float(v) for v in distance],
                "quantity": "normalised display intensity",
                "interpolation": "bilinear",
                **{name.lower(): [float(v) if math.isfinite(v) else None for v in values] for name, values in curves},
            }

        def contrast(controls, brightness):
            on, decades = brightness.state
            return {
                "limits": list(controls.limits),
                "compressed_brightness_decades": decades if self.diffraction and on else None,
            }

        return comparison_record(
            self.result_data,
            self.experiment,
            self._transform,
            calibrated=self.calibrated,
            contrast={
                "simulation": contrast(self.simulation_contrast, self.simulation_brightness),
                "experiment": contrast(self.experiment_contrast, self.experiment_brightness),
            },
            view={"mode": self._view, "experiment_opacity": self.opacity.value() / 100},
            profile=profile,
        )

    def render_figure(self, side=900):
        """Figure in the simulation's field of view: one overlay, or both images beside each other."""
        colors, name = COLORS["light"], Path(self.experiment.path).name or "experiment"
        simulation = apply_limits(self._simulation_display(), *self.simulation_contrast.limits)
        experiment = apply_limits(self._aligned, *self.experiment_contrast.limits)
        pictures = [(f"Experiment, aligned: {name}", experiment), ("Simulation", simulation)]
        if self._view == "overlay":
            opacity = self.opacity.value()
            pictures = [(f"Overlay, {opacity:.0f} % experiment ({name})", blend(simulation, experiment, opacity / 100))]
        canvas = ImageCanvas()
        panels = []
        for title, array in pictures:
            known = self.calibrated or (title == "Simulation" and self.result_data.pixel_size is not None)
            canvas.set_image(array, self._pixel, self.result_data.unit, calibrated=known, peaks=self.diffraction)
            panels.append((title, canvas.render_figure(side)))
        canvas.deleteLater()
        margin, text = 24, 46
        width = sum(image.width() for _, image in panels) + margin * (len(panels) + 1)
        tallest = max(image.height() for _, image in panels)
        plot = 260 if self.profile_button.isChecked() and self.simulation_canvas.line is not None else 0
        out = QImage(width, tallest + text * 2 + margin + (plot + margin if plot else 0), QImage.Format.Format_RGB32)
        out.fill(QColor(colors["panel"]))
        painter = QPainter(out)
        try:
            font = painter.font()
            font.setPixelSize(20)
            painter.setFont(font)
            metrics = QFontMetricsF(font)
            x = margin
            for title, image in panels:
                painter.setPen(QColor(colors["text"]))
                painter.drawText(
                    QRect(x, 0, image.width(), text),
                    Qt.AlignmentFlag.AlignVCenter,
                    metrics.elidedText(title, Qt.TextElideMode.ElideMiddle, image.width()),
                )
                painter.drawImage(x, text, image)
                x += image.width() + margin
            y = text + tallest
            if plot:
                distance, unit, curves = self.profiles()
                figure = ProfilePlot()
                figure.set_profiles(distance, curves, unit)
                figure.draw(painter, QRectF(margin, y + margin, width - 2 * margin, plot), colors)
                figure.deleteLater()
                y += plot + margin
            painter.setPen(QColor(colors["muted"]))
            font.setPixelSize(16)
            painter.setFont(font)
            note = "" if self.calibrated else "Uncalibrated: sizes are not comparable. "
            note += "Mirrored experiment. " if self.alignment.mirror else ""
            painter.drawText(
                QRect(margin, y, width - 2 * margin, text + margin),
                Qt.AlignmentFlag.AlignVCenter | Qt.TextFlag.TextWordWrap,
                f"{note}Separate contrast. Visual comparison, not a fit.",
            )
        finally:
            painter.end()
        return out

    @guarded
    def _choose_save(self):
        start = str(Path(CompareView.last_folder or Path.home()) / "comparison.png")
        path, _ = QFileDialog.getSaveFileName(
            self, "Save comparison", start, "Figure and record (*.png)", options=QFileDialog.Option.DontConfirmOverwrite
        )
        if path:
            self.save_comparison(path)

    def save_comparison(self, path):
        """Write ``name.png`` and ``name.json``. A used name gets a number; returns the PNG path."""
        path = Path(path)
        wanted = path.stem if path.suffix.lower() in (".png", ".json") else path.name
        stem = free_stem(path.parent, wanted, (".png", ".json"))
        figure = path.parent / f"{stem}.png"
        record = self.record()
        if not self.render_figure().save(str(figure), "PNG"):
            raise OSError("figure could not be written")
        save_comparison_record(record, path.parent / f"{stem}.json")
        renamed = f" “{wanted}” already existed and was kept." if stem != wanted else ""
        self.status.setText(f"Saved {figure.name} and {stem}.json in {path.parent}.{renamed}")
        return figure
