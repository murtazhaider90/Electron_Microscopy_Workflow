"""Visual comparison of one experimental image with one simulated result.

The experiment is resampled on a copy; neither original changes.

Extension points, for file formats and calculations that live elsewhere:

- ``CompareView.openers`` lists the readers of the Open dialog, see :class:`Opener`;
- ``add_section`` puts a group of settings into the panel on the right;
- ``add_analysis`` puts a page beside the line profile, below the images;
- ``refreshed`` is emitted after every change; ``aligned_pair`` then gives both images
  on one grid in their own values, and ``set_alignment`` applies an undoable alignment.
"""

import math
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QAction, QActionGroup, QKeySequence
from PySide6.QtWidgets import (
    QDockWidget,
    QFileDialog,
    QHBoxLayout,
    QMainWindow,
    QSplitter,
    QTabWidget,
    QToolBar,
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
    pixel_in_simulation_units,
    resample_to_frame,
    save_comparison_record,
)
from ..application.measured import READABLE_FORMATS, load_measured
from .boundary import guarded
from .compare_figure import comparison_figure
from .compare_form import CompareForm
from .compare_measure import Measurements
from .help import HelpButton, add_help_shortcut
from .icons import set_icon
from .image_canvas import ImageCanvas
from .messages import MessageArea
from .profile_plot import ProfilePlot
from .widgets import GAP, ElidedLabel, name_buttons

VIEWS = (
    ("side", "Side by side", "Both images beside each other"),
    ("overlay", "Overlay", "Blend the two images"),
    ("blink", "Blink", "One image at a time, in the same place"),
)


PICTURES = (".tif", ".tiff", ".png", ".jpg", ".jpeg")
MICROSCOPE_FILES = tuple(suffix for suffix in READABLE_FORMATS if suffix not in PICTURES)


@dataclass(frozen=True)
class Opener:
    """One entry of the Open dialog. ``read(path, reciprocal=...)`` returns an ``ExperimentImage``.

    Without ``read``, the file goes through :func:`load_measured`, which keeps what the
    file says about the microscope and offers every image of a stack.
    """

    label: str
    suffixes: tuple
    read: object = None


class _Pane(QWidget):
    """Canvas with a caption above and a readout below."""

    def __init__(self, name):
        super().__init__()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        self.caption, self.readout = ElidedLabel(name, "heading"), ElidedLabel(role="muted")
        self.readout.setAccessibleName(f"{name}: position and value")
        self.canvas = ImageCanvas()
        self.canvas.setMinimumSize(200, 160)
        self.canvas.setAccessibleName(name)
        for label in (self.caption, self.readout):
            label.setContentsMargins(GAP, 0, GAP, 0)
        layout.addWidget(self.caption)
        layout.addWidget(self.canvas, 1)
        layout.addWidget(self.readout)


class CompareView(QMainWindow):
    """Open an image, set its pixel size, align it by hand, look, and save what was done."""

    openers = [
        Opener("Images", PICTURES, load_experiment),
        Opener("Microscope files", MICROSCOPE_FILES),
    ]
    experiment_changed = Signal()
    refreshed = Signal()
    last_folder = ""

    def __init__(self, result, parent=None, *, brightness=(True, 4.0)):
        super().__init__(parent)
        self.setWindowTitle("Compare with experiment")
        self.result_data, self.diffraction = result, result.is_reciprocal
        self.mode = "diffraction" if self.diffraction else "tem"  # reciprocal or real space, for every mode
        self.experiment, self.measured = None, None
        self.alignment = Alignment()
        self._history, self._view, self._showing_experiment = [], "side", False
        self._updating, self._aligned, self._transform = False, None, None
        calibration = DiffractionCalibration.from_result(result) if self.diffraction else None
        self._calibration = calibration
        self._pixel = result.pixel_size or (1.0, 1.0)
        self._anchor = calibration.centre if calibration else image_centre(result.image.shape)
        self._shift_factor = 10.0 if self.diffraction else 0.1  # shown per nm; the model keeps Å or 1/Å
        self._make_actions()
        self._build_centre()
        self._build_form(brightness)
        self.status = ElidedLabel("A good match does not prove that a structure is correct.")
        self.status.setContentsMargins(GAP, 0, GAP, 0)
        self.statusBar().addWidget(self.status, 1)
        self._build_toolbar()
        add_help_shortcut(self)
        area = self.screen().availableGeometry()
        self.resize(min(1240, area.width() - 40), min(800, area.height() - 60))
        self._connect_canvases()
        self._refresh(fit=True)
        self.measurements = Measurements(self)

    # -- construction ------------------------------------------------------
    def _make_actions(self):
        self.actions = {}

        def add(key, text, icon, slot, tip="", checkable=False, shortcut=None):
            action = QAction(text, self)
            set_icon(action, icon)
            action.setCheckable(checkable)
            action.setToolTip((tip or text.replace("…", "")) + (f" ({shortcut})" if shortcut else ""))
            if shortcut:
                action.setShortcut(QKeySequence(shortcut))
            (action.toggled if checkable else action.triggered).connect(slot)
            self.actions[key] = action
            return action

        add("open", "Open image…", "open", self._choose_file, "Open an image of your experiment", shortcut="Ctrl+O")
        add(
            "save",
            "Save comparison…",
            "save",
            self._choose_save,
            "Save a figure and a record of every setting",
            shortcut="Ctrl+S",
        )
        add("undo", "Undo alignment", "undo", self._undo, "Take back the last alignment change", shortcut="Ctrl+Z")
        add("reset", "Reset alignment", "reset_view", self._reset, "Remove every shift, turn and mirror")
        group = QActionGroup(self)
        for (key, text, tip), icon in zip(VIEWS, ("view_both", "overlay", "blink")):
            group.addAction(add(key, text, icon, lambda on, k=key: on and self._view_chosen(k), tip, True))
        blocked = self.actions["side"].blockSignals(True)
        self.actions["side"].setChecked(True)
        self.actions["side"].blockSignals(blocked)
        add(
            "switch",
            "Switch image",
            "switch",
            self._switch,
            "Swap between experiment and simulation. Nothing flashes by itself.",
            shortcut="Space",
        )
        add("fit", "Fit images", "fit", self._fit, "Show the whole image")
        add("actual_size", "Actual size", "actual_size", self._actual_size, "One image pixel for each screen pixel")
        add("link", "Link zoom and position", "link", self._link_toggled, checkable=True)
        add("profile", "Line profile", "profile", self._profile_toggled, "Drag a line to plot both images", True)

    def _build_centre(self):
        self.message_area = MessageArea()
        self.experiment_pane, self.simulation_pane = _Pane("Experiment"), _Pane("Simulation")
        self.experiment_canvas, self.simulation_canvas = self.experiment_pane.canvas, self.simulation_pane.canvas
        self.experiment_canvas.placeholder = "Open your experimental image to start."
        panes = QWidget()
        row = QHBoxLayout(panes)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(GAP)
        row.addWidget(self.experiment_pane, 1)
        row.addWidget(self.simulation_pane, 1)
        self.plot = ProfilePlot()
        self.analysis = QTabWidget()
        self.analysis.setDocumentMode(True)
        self.analysis.addTab(self.plot, "Line profile")
        self.analysis.hide()
        splitter = QSplitter(Qt.Orientation.Vertical)
        splitter.setChildrenCollapsible(False)
        splitter.addWidget(panes)
        splitter.addWidget(self.analysis)
        splitter.setStretchFactor(0, 1)
        centre = QWidget()
        column = QVBoxLayout(centre)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(0)
        column.addWidget(self.message_area)
        column.addWidget(splitter, 1)
        self.setCentralWidget(centre)

    def _build_form(self, brightness):
        self.form = form = CompareForm(self.diffraction, brightness)
        self.sections = form.sections
        # Short names for the controls that this class reads and writes.
        self.file_label, self.calibration_label, self.mirror_note = (
            form.file_label,
            form.calibration_label,
            form.mirror_note,
        )
        self.pixel_field, self.centre_fields = form.pixel_field, form.centre_fields
        self.shift_right, self.shift_up, self.rotation = form.shift_right, form.shift_up, form.rotation
        self.mirror, self.opacity, self.opacity_slider = form.mirror, form.opacity, form.opacity_slider
        self.simulation_contrast, self.experiment_contrast = form.simulation_contrast, form.experiment_contrast
        self.simulation_brightness, self.experiment_brightness = form.simulation_brightness, form.experiment_brightness
        self.pixel_field.valueChanged.connect(self._pixel_changed)
        for field in (*self.centre_fields, self.shift_right, self.shift_up, self.rotation):
            field.valueChanged.connect(self._alignment_edited)
        self.mirror.toggled.connect(self._alignment_edited)
        self.opacity.valueChanged.connect(self._opacity_changed)
        self.simulation_brightness.changed.connect(self._simulation_brightness_changed)
        self.experiment_brightness.changed.connect(self._experiment_brightness_changed)
        self.simulation_contrast.set_data(self._simulation_display(), self.mode, full_range=(0.0, 1.0))
        self.simulation_contrast.changed.connect(self._contrast_changed)
        self.experiment_contrast.changed.connect(self._contrast_changed)
        dock = QDockWidget("Comparison settings", self)
        dock.setObjectName("comparison")
        dock.setFeatures(
            QDockWidget.DockWidgetFeature.DockWidgetMovable | QDockWidget.DockWidgetFeature.DockWidgetFloatable
        )
        dock.setWidget(form)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
        self.resizeDocks([dock], [46 * self.fontMetrics().averageCharWidth()], Qt.Orientation.Horizontal)

    def _build_toolbar(self):
        bar = QToolBar("Comparison")
        bar.setObjectName("comparison_tools")
        bar.setIconSize(QSize(20, 20))
        bar.setMovable(False)
        self.addToolBar(bar)
        for key in ("open", "save", None, *(key for key, *_ in VIEWS), "switch", None) + (
            "fit",
            "actual_size",
            "link",
            None,
            "profile",
            None,
            "undo",
            "reset",
        ):
            bar.addSeparator() if key is None else bar.addAction(self.actions[key])
        bar.addWidget(HelpButton("compare"))
        name_buttons(bar)
        self.toolbar = bar

    def add_section(self, key, title, content, expanded=False, after=None):
        """Add a group of settings to the panel. Returns its :class:`~.widgets.Section`."""
        return self.form.add_section(key, title, content, expanded, after)

    def add_analysis(self, title, page):
        """Add a page beside the line profile and show it."""
        self.analysis.addTab(page, title)
        self.analysis.setCurrentWidget(page)
        self.analysis.show()

    def _connect_canvases(self):
        experiment, simulation = self.experiment_canvas, self.simulation_canvas
        for source, target in ((experiment, simulation), (simulation, experiment)):
            source.set_annotations(axes=True)
            source.view_changed.connect(lambda s=source, t=target: self._follow(s, t))
            source.line_changed.connect(lambda s=source: self._line_drawn(s))
            source.cursor_changed.connect(self._update_readouts)

    # -- state -------------------------------------------------------------
    @property
    def calibrated(self):
        """True only if both images have a pixel size."""
        return bool(self.experiment is not None and self.experiment.pixel_nm and self.result_data.pixel_size)

    @property
    def view(self):
        return self._view

    def aligned_pair(self):
        """``(simulation, experiment, pixel_size, unit)`` for calculations on the two images.

        Both arrays have the simulation's rows and columns, in their own values and free of
        contrast and brightness settings. The experiment is NaN where it does not reach.
        ``None`` without an experiment. ``pixel_size`` is ``None`` while uncalibrated.
        """
        if self.experiment is None:
            return None
        result = self.result_data
        simulation = np.asarray(result.named(result.channel).array if result.channel else result.image, float)
        experiment, _ = resample_to_frame(
            self.experiment.array,
            self.alignment,
            result.image.shape,
            self._pixel,
            self._experiment_pixel(),
            self._anchor,
        )
        return simulation, experiment, self._pixel if self.calibrated else None, result.unit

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
        def patterns(suffixes):
            return " ".join(f"*{suffix}" for suffix in suffixes)

        every = patterns(suffix for opener in self.openers for suffix in opener.suffixes)
        filters = [f"All supported files ({every})"] if len(self.openers) > 1 else []
        filters += [f"{opener.label} ({patterns(opener.suffixes)})" for opener in self.openers]
        path, _ = QFileDialog.getOpenFileName(
            self, "Open experimental image", CompareView.last_folder, ";;".join([*filters, "All files (*)"])
        )
        if path:
            self.open_experiment(path)

    def open_experiment(self, path, frame=None):
        """Load a file as the experiment. Raises ``WorkbenchError`` if it cannot be read."""
        suffix = Path(path).suffix.lower()
        read = next((opener.read for opener in self.openers if suffix in opener.suffixes), load_experiment)
        if read is not None:
            self.set_experiment(read(path, reciprocal=self.diffraction))
        else:
            measured = load_measured(path, frame=frame)
            self.set_experiment(self._from_microscope(measured), measured)
        CompareView.last_folder = str(Path(path).parent)

    def set_result(self, result):
        """Show another picture of the same kind and pixel size as the simulation."""
        if result.is_reciprocal != self.diffraction:
            raise ValueError("Images and diffraction patterns need different windows.")
        self.result_data, self._pixel = result, result.pixel_size or (1.0, 1.0)
        if not self.diffraction:
            self._anchor = image_centre(result.image.shape)
        self._updating = True
        try:
            self.simulation_contrast.set_data(self._simulation_display(), self.mode, full_range=(0.0, 1.0))
        finally:
            self._updating = False
        self._refresh(fit=True)

    def _from_microscope(self, measured):
        """The image for this window, with remarks on what does not fit the simulation."""
        image, notes = measured.to_experiment_image(), []
        wanted = "1/Å" if self.diffraction else "Å"
        if measured.calibration.known and measured.calibration.unit != wanted:
            kinds = ("an image", "a diffraction pattern")
            notes.append(
                f"The file is calibrated as {kinds[not self.diffraction]}, but this result is "
                f"{kinds[self.diffraction]}. Its pixel size was not used."
            )
            image = image.with_calibration(None)
        voltage, used = measured.microscope.voltage_kv, self.result_data.request.microscope.voltage_kv
        if voltage and abs(voltage - used) > 0.01 * used:
            notes.append(f"The file says {voltage:.4g} kV; the simulation used {used:.4g} kV.")
        return replace(image, notes=(*image.notes, *notes))

    def set_experiment(self, experiment, measured=None):
        """``measured`` is the file's own data, if the image came from a microscope file."""
        self.experiment, self.measured = experiment, measured
        self.alignment, self._history = Alignment(centre=image_centre(experiment.array.shape)), []
        self._updating = True
        try:
            self.pixel_field.setValue(experiment.pixel_nm or 0.0)
            self._show_alignment()
            self.experiment_contrast.set_data(self._experiment_values(), self.mode)
        finally:
            self._updating = False
        self._refresh(fit=True)
        self.experiment_changed.emit()

    @guarded
    def _pixel_changed(self, value):
        if self._updating or self.experiment is None:
            return
        self.experiment = self.experiment.with_calibration(value or None)
        self._refresh(fit=True)

    # -- alignment ---------------------------------------------------------
    def set_alignment(self, alignment, pixel_nm=None):
        """Apply a new alignment, and a pixel size if one was fitted. Undo restores the previous ones."""
        if alignment != self.alignment or pixel_nm:
            self._history.append((self.alignment, self.experiment))
            self.alignment = alignment
            if pixel_nm:
                self.experiment = self.experiment.with_calibration(pixel_nm, "fitted")
        self._show_alignment()
        self._refresh()

    def _show_alignment(self):
        previous, self._updating = self._updating, True
        try:
            self.shift_right.setValue(self.alignment.shift_right * self._shift_factor)
            self.shift_up.setValue(self.alignment.shift_up * self._shift_factor)
            self.rotation.setValue(self.alignment.rotation_deg)
            self.mirror.setChecked(self.alignment.mirror)
            if self.experiment is not None:
                self.pixel_field.setValue(self.experiment.pixel_nm or 0.0)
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
            self.alignment, self.experiment = self._history.pop()
            self._show_alignment()
            self._refresh()

    @guarded
    def _reset(self):
        if self.experiment is not None:
            self.set_alignment(Alignment(centre=image_centre(self.experiment.array.shape)))

    # -- view --------------------------------------------------------------
    def set_view(self, view):
        """``"side"``, ``"overlay"`` or ``"blink"``."""
        self.actions[view].setChecked(True)

    @guarded
    def _view_chosen(self, chosen):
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
        if self.actions["link"].isChecked():
            self._follow(self.simulation_canvas, self.experiment_canvas)
        self._share_line()
        self._update_profile()
        self._update_readouts()
        self.refreshed.emit()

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
        has, calibrated, actions = self.experiment is not None, self.calibrated, self.actions
        self.experiment_pane.setVisible(self._view == "side")
        self.sections["overlay"].setVisible(self._view == "overlay")
        actions["switch"].setEnabled(has and self._view == "blink")
        for key, _label, tip in VIEWS:
            if key != "side":
                actions[key].setEnabled(has)
                actions[key].setToolTip(tip if has else "Open an experimental image first")
        for item in (*self.form.experiment_controls, actions["reset"], actions["save"]):
            item.setEnabled(has)
        actions["undo"].setEnabled(bool(self._history))
        self.mirror_note.setVisible(self.alignment.mirror)
        actions["link"].setEnabled(calibrated and self._view == "side")
        actions["link"].setToolTip(
            "Move both images together" if calibrated else "Enter the pixel size of your image to link the two views"
        )
        if not calibrated and actions["link"].isChecked():
            actions["link"].setChecked(False)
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
                "fitted": "fitted to the simulated crystal",
                "unknown": "unknown",
            }.get(image.calibration_source, image.calibration_source)
            size = f"{image.pixel_nm:.4g} {unit}, {source}" if image.pixel_nm else "unknown"
            name = Path(image.path).name
            lines = [name or "Image", f"{columns} × {rows} pixels", f"Pixel size: {size}", *image.notes]
            self.file_label.setText("\n".join(lines))
            self.experiment_pane.caption.setText(f"Experiment: {name}{'' if calibrated else ' (uncalibrated)'}")

    @guarded
    def _fit(self):
        self.simulation_canvas.fit()
        if not self.actions["link"].isChecked():
            self.experiment_canvas.fit()

    @guarded
    def _actual_size(self):
        self.simulation_canvas.actual_size()
        if not self.actions["link"].isChecked():
            self.experiment_canvas.actual_size()

    @guarded
    def _link_toggled(self, on):
        if on:
            self._follow(self.simulation_canvas, self.experiment_canvas)

    def _follow(self, source, target):
        if self.actions["link"].isChecked() and not self._updating and source.has_image and target.has_image:
            target.set_view(*source.view())

    def _update_readouts(self):
        for pane in (self.experiment_pane, self.simulation_pane):
            pane.readout.setText(pane.canvas.readout())

    # -- line profile ------------------------------------------------------
    @guarded
    def _profile_toggled(self, on):
        for canvas in (self.experiment_canvas, self.simulation_canvas):
            canvas.set_tool("measure" if on else "pan")
        self.analysis.setVisible(on or self.analysis.count() > 1)
        if on:
            self.analysis.setCurrentWidget(self.plot)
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
        if self.actions["profile"].isChecked():
            distance, unit, curves = self.profiles()
            self.plot.set_profiles(distance, curves, unit)

    # -- saving ------------------------------------------------------------
    def record(self):
        """JSON-safe description of everything that was done."""
        distance, unit, curves = self.profiles() if self.actions["profile"].isChecked() else (np.zeros(0), "", [])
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

        out = comparison_record(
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
        measured = self.measurements.record()
        if measured is not None:
            out["measurement"] = measured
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
        if not comparison_figure(self).save(str(figure), "PNG"):
            raise OSError("figure could not be written")
        save_comparison_record(record, path.parent / f"{stem}.json")
        renamed = f" “{wanted}” already existed and was kept." if stem != wanted else ""
        self.status.setText(f"Saved {figure.name} and {stem}.json in {path.parent}.{renamed}")
        return figure
