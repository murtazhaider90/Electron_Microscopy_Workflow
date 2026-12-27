"""The image half of the main window: one picture of one finished run.

Each result carries its own snapshot of specimen, orientation and settings. Nothing in
this file changes a result; contrast, colours, zoom and compressed brightness belong to
the display only. The list of runs, the display settings and the details are separate
panels (``explorer``, ``display``, ``table``), which the main window docks beside it.
"""

import json
import math

import numpy as np
from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QAction, QActionGroup, QGuiApplication, QKeySequence
from PySide6.QtWidgets import QComboBox, QFileDialog, QHBoxLayout, QToolBar, QVBoxLayout, QWidget

from ..application.experiment import DiffractionCalibration, line_profile
from ..application.export import result_record
from ..core.models import SCRIPT_MODE
from .annotations import ValueScale
from .boundary import guarded
from .export_dialog import ExportDialog
from .flow_layout import FlowLayout
from .help import FieldLabel, HelpButton
from .icons import set_icon
from .image_canvas import ImageCanvas
from .profile_plot import ProfilePlot
from .result_text import (
    MODE_LABELS,
    STANDARD_PICTURE,
    changed_inputs,
    detail_rows,
    header_text,
    is_log_scaled,
    picture_names,
    standard_quantity,
)
from .results_panels import DetailsPanel, DisplayPanel, ResultsExplorer, RunTree
from .widgets import GAP, GROUP, ElidedLabel, name_buttons, role_label

EMPTY = "No results yet. Open a specimen, turn it to the view you want, then press Simulate."


class ResultsView(QWidget):
    """Displays one of several finished runs. See the module docstring."""

    use_settings_requested = Signal(object)
    results_changed = Signal()  # the person removed a result
    current_changed = Signal()
    message = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._results, self._current, self._setup = [], None, None
        self._contrast = {}  # (request_id, channel) as one text -> (low, high)
        self._channels = {}  # request_id -> channel name
        self._brightness = {False: (True, 4.0), True: (False, 4.0)}  # is_log_scaled -> (on, decades)
        self._loading, self._dialogs = False, []
        self.canvas = ImageCanvas()
        self.canvas.setMinimumSize(180, 140)
        self.canvas.setAccessibleName("Simulated image")
        self.canvas.placeholder = EMPTY
        self._make_actions()
        self.explorer = ResultsExplorer([self.actions[k] for k in ("use", "compare", "export", "copy", "remove")])
        self.history = self.explorer.tree
        self.display = DisplayPanel()
        self.colormap, self.brightness, self.contrast = (
            self.display.colormap,
            self.display.brightness,
            self.display.contrast,
        )
        self.table = DetailsPanel()
        self.readout = ElidedLabel()
        self.readout.setAccessibleName("Pixel position and value")
        self._build()
        self.history.run_selected.connect(self._run_chosen)
        self.history.picture_selected.connect(self._picture_chosen)
        self.colormap.currentIndexChanged.connect(self._colormap_changed)
        self.brightness.changed.connect(self._brightness_changed)
        self.contrast.changed.connect(self._contrast_changed)
        self.canvas.cursor_changed.connect(self._update_readout)
        self.canvas.line_changed.connect(self._line_changed)
        self.canvas.set_annotations(axes=True, scale_bar=True, color_bar=True)
        self._show_current()

    # -- construction ------------------------------------------------------
    def _make_actions(self):
        self.actions = {}

        def add(key, text, name, slot, tip="", checkable=False, checked=False, shortcut=None):
            action = QAction(text, self)
            set_icon(action, name)
            action.setToolTip(tip or text.replace("…", ""))
            action.setStatusTip(tip)
            action.setCheckable(checkable)
            action.setChecked(checked)
            if shortcut:
                action.setShortcut(QKeySequence(shortcut))
            (action.toggled if checkable else action.triggered).connect(slot)
            self.actions[key] = action
            return action

        add(
            "use",
            "Use these settings",
            "reuse",
            self._use_settings,
            "Copy this result's specimen, orientation and settings into the current setup.",
        )
        add(
            "compare",
            "Compare with experiment…",
            "compare",
            self.compare_current,
            "Open your own image next to this simulation.",
        )
        add(
            "export",
            "Export result…",
            "export",
            self.export_current,
            "Save the image, numbers, settings or specimen.",
            shortcut="Ctrl+E",
        )
        add(
            "copy",
            "Copy all metadata",
            "copy",
            self._copy_metadata,
            "Copy every recorded setting and engine detail as JSON text.",
        )
        add("remove", "Remove result", "remove", self.remove_current, "Remove this result from the list.")
        self.tools = QActionGroup(self)
        for key, text, tip in (
            ("pan", "Move image", "Drag to move the image. The wheel zooms."),
            ("measure", "Measure distance", "Drag a line to read its length."),
            ("profile", "Line profile", "Drag a line to plot the values along it."),
        ):
            self.tools.addAction(add(key, text, key, self._tool_changed, tip, checkable=True, checked=key == "pan"))
        add("fit", "Fit image", "fit", self._fit, "Show the whole image.")
        add("actual_size", "Actual size", "actual_size", self._actual_size, "One image pixel for each screen pixel.")
        add("zoom_out", "Zoom out", "zoom_out", self._zoom_out)
        add("zoom_in", "Zoom in", "zoom_in", self._zoom_in)
        for key, text, tip in (
            ("axes", "Axes", "Show axes with their unit."),
            ("scale_bar", "Scale bar", "Show the scale bar."),
            ("color_bar", "Colour bar", "Show which colour means which value."),
        ):
            name = "colour_bar" if key == "color_bar" else key
            add(key, text, name, lambda on, k=key: self.canvas.set_annotations(**{k: on}), tip, True, True)
        add("save_profile", "Save profile data…", "save", self._save_profile, "Write the plotted line as a CSV table.")

    def _build(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        top = QWidget()
        flow = FlowLayout(top, spacing=GAP)
        self.toolbar = QToolBar("Image")
        self.toolbar.setIconSize(QSize(18, 18))
        for key in ("pan", "measure", "profile", None, "fit", "actual_size", "zoom_out", "zoom_in", None) + (
            "axes",
            "scale_bar",
            "color_bar",
        ):
            self.toolbar.addSeparator() if key is None else self.toolbar.addAction(self.actions[key])
        name_buttons(self.toolbar)
        self.toolbar.addWidget(HelpButton("measure"))
        flow.addWidget(self.toolbar)
        self.channel_row = QWidget()
        choose = QHBoxLayout(self.channel_row)
        choose.setContentsMargins(GAP, 0, GAP, 0)
        choose.setSpacing(GAP)
        self.channel = QComboBox()
        self.channel.setAccessibleName("Picture shown")
        self.channel.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        self.channel.activated.connect(self._channel_chosen)
        label = FieldLabel("Picture", self.channel, "channel")
        label.setWordWrap(False)
        choose.addWidget(label)
        choose.addWidget(self.channel)
        flow.addWidget(self.channel_row)
        layout.addWidget(top)

        caption = QHBoxLayout()
        caption.setContentsMargins(GAP, 0, GAP, 0)
        caption.setSpacing(GROUP)
        self.title = ElidedLabel(role="heading")
        caption.addWidget(self.title, 1)
        self.stale_label = FieldLabel("Previous settings", key="stale")
        self.stale_label.setObjectName("caution")
        self.stale_label.setWordWrap(False)
        caption.addWidget(self.stale_label)
        layout.addLayout(caption)
        self.warning = role_label(role="warning")
        layout.addWidget(self.warning)
        layout.addWidget(self.canvas, 1)
        self.plot = ProfilePlot()
        self.plot.hide()
        layout.addWidget(self.plot)
        self.header, self.state_label = ElidedLabel(role="muted"), ElidedLabel(role="muted")
        self.header.setAccessibleName("Settings of the image")
        self.state_label.setAccessibleName("How the image is displayed")
        for line in (self.header, self.state_label):
            line.setContentsMargins(GAP, 0, GAP, 0)
            layout.addWidget(line)

    # -- public interface --------------------------------------------------
    @property
    def results(self):
        """All results, oldest first (a copy)."""
        return list(self._results)

    @property
    def current(self):
        return self._current

    def channel_of(self, result):
        """Name of the picture shown for a result; empty for the standard TEM or diffraction picture."""
        return self._channels.get(result.request.request_id, result.metadata.get("display_channel", STANDARD_PICTURE))

    def picture(self, result):
        """The result with the chosen channel as its image."""
        name = self.channel_of(result)
        return result.showing(name) if any(c.name == name for c in result.channels) else result

    @property
    def shown(self):
        """What is on screen: the current result with the chosen channel."""
        return None if self._current is None else self.picture(self._current)

    def show_channel(self, name):
        """Show another picture of the current result, by channel name."""
        self._channels[self._current.request.request_id] = name
        self._show_current()
        self.history.topLevelItem(self._row()).setIcon(0, self._icon(self._current))

    def add_result(self, result, select=True):
        self._results.append(result)
        self.history.add_run(result, self._icon(result))
        if select or self._current is None:
            self._select(len(self._results) - 1)

    def set_results(self, results):
        """Replace everything, for example after opening a project; shows the newest."""
        self._results, self._current = list(results), None
        self._contrast.clear()
        self._channels.clear()
        self._rebuild_history()
        self._select(len(self._results) - 1)

    def clear(self):
        self.set_results([])

    @guarded
    def remove_current(self):
        """Drop the displayed result and show its neighbour."""
        if self._current is None:
            return
        row = self._row()
        del self._results[row]
        self._current = None
        self._rebuild_history()
        self._select(min(row, len(self._results) - 1))
        self.results_changed.emit()
        self.message.emit("Result removed")

    def set_current_setup(self, request_or_none):
        """Tell the view what would be simulated now, to label out-of-date results."""
        self._setup = request_or_none
        self._update_stale()

    @property
    def is_stale(self):
        return bool(self.stale_inputs())

    def stale_inputs(self):
        """What changed since the displayed result, in plain words."""
        if self._current is None or self._setup is None:
            return []
        return changed_inputs(self._current.request, self._setup)

    @guarded
    def export_current(self):
        if self._current is None:
            return
        dialog = ExportDialog(self.shown, self.canvas, self.window())
        dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dialog.accepted.connect(
            lambda: self.message.emit(
                f"Saved {', '.join(path.name for path in dialog.saved)} in {dialog.saved[0].parent}"
                if dialog.saved
                else "Nothing was saved"
            )
        )
        self._keep(dialog)
        dialog.open()

    @guarded
    def compare_current(self):
        if self._current is None:
            return
        from .compare_view import CompareView

        window = CompareView(self.shown, self.window(), brightness=self.brightness.state)
        window.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self._keep(window)
        window.show()

    def _keep(self, window):
        self._dialogs.append(window)
        window.destroyed.connect(lambda: self._dialogs.remove(window) if window in self._dialogs else None)

    def set_theme(self, theme):
        self.canvas.set_theme(theme)

    # -- what a project remembers of the display ----------------------------
    def display_state(self):
        """Presentation choices only, JSON-safe, for project files."""
        known = {result.request.request_id for result in self._results}
        return {
            "selected": self._current.request.request_id if self._current else None,
            "colormap": self.colormap.currentData(),
            "annotations": {key: self.actions[key].isChecked() for key in ("axes", "scale_bar", "color_bar")},
            "compress_brightness": {
                "linear_results": list(self._brightness[False]),
                "log_scaled_results": list(self._brightness[True]),
            },
            "contrast": {key: list(value) for key, value in self._contrast.items() if key.split("|")[0] in known},
            "channels": {key: name for key, name in self._channels.items() if key in known},
        }

    def set_display_state(self, state):
        """Restore :meth:`display_state`. Unknown or damaged entries are ignored."""
        state = state if isinstance(state, dict) else {}

        def pair(value):
            if (
                isinstance(value, (list, tuple))
                and len(value) == 2
                and all(isinstance(v, (int, float)) and math.isfinite(v) for v in value)
            ):
                return value
            return None

        def table(name):
            return state[name] if isinstance(state.get(name), dict) else {}

        for key, name in ((False, "linear_results"), (True, "log_scaled_results")):
            value = pair(table("compress_brightness").get(name))
            if value:
                self._brightness[key] = (bool(value[0]), min(12.0, max(1.0, float(value[1]))))
        for key, value in table("contrast").items():
            if pair(value) and value[0] < value[1]:
                self._contrast[str(key)] = (float(value[0]), float(value[1]))
        for key, name in table("channels").items():
            self._channels[str(key)] = str(name)
        for key, on in table("annotations").items():
            if key in ("axes", "scale_bar", "color_bar"):
                self.actions[key].setChecked(bool(on))
        index = self.colormap.findData(state.get("colormap"))
        if index >= 0:
            self.colormap.setCurrentIndex(index)
        self._rebuild_history()
        ids = [result.request.request_id for result in self._results]
        selected = state.get("selected")
        self._select(ids.index(selected) if selected in ids else len(ids) - 1)

    # -- list of runs --------------------------------------------------------
    def _row(self):
        return next(i for i, item in enumerate(self._results) if item is self._current)

    def _icon(self, result):
        return RunTree.icon_for(self.picture(result), self._brightness[is_log_scaled(result)])

    def _rebuild_history(self):
        blocked = self.history.blockSignals(True)
        self.history.clear()
        for result in self._results:
            self.history.add_run(result, self._icon(result))
        self.history.blockSignals(blocked)

    def _select(self, row):
        self._current = self._results[row] if 0 <= row < len(self._results) else None
        self._show_current()

    @guarded
    def _run_chosen(self, row):
        if 0 <= row < len(self._results):
            self._select(row)

    @guarded
    def _picture_chosen(self, row, name):
        if 0 <= row < len(self._results):
            self._current = self._results[row]
            self.show_channel(name)

    @guarded
    def _channel_chosen(self, index):
        self.show_channel(self.channel.itemData(index))

    # -- display -----------------------------------------------------------
    def _contrast_key(self, result):
        name = self.channel_of(result)
        return result.request.request_id + (f"|{name}" if name else "")

    def _show_current(self):
        result = self._current
        for action in self.actions.values():
            action.setEnabled(result is not None)
        for key in ("axes", "scale_bar", "color_bar"):
            self.actions[key].setEnabled(True)
        self.display.setEnabled(result is not None)
        self.actions["save_profile"].setEnabled(False)
        self.channel_row.setVisible(False)
        if result is None:
            self.actions["pan"].setChecked(True)
            self.canvas.clear()
            for label in (self.title, self.header, self.state_label, self.readout):
                label.setText("")
            self.warning.hide()
            self.stale_label.hide()
            self.table.show_rows([])
            self.current_changed.emit()
            return
        picture = self.shown
        self.actions["use"].setEnabled(result.request.mode != SCRIPT_MODE)
        name = f": {result.request.label}" if result.request.label else ""
        shown = f", {picture.channel}" if picture.channel else ""
        self.title.setText(f"{self._row() + 1}  {MODE_LABELS[result.request.mode]}{name}{shown}")
        self.header.setText(header_text(result))
        self.warning.setText("\n".join(result.warnings))
        self.warning.setVisible(bool(result.warnings))
        names = picture_names(result)
        self.channel.clear()
        for channel, label in names:
            self.channel.addItem(label, channel)
        self.channel.setCurrentIndex(max(0, self.channel.findData(picture.channel)))
        self.channel_row.setVisible(len(names) > 1)
        self.history.show_current(self._row(), picture.channel)
        self.brightness.setVisible(picture.is_reciprocal)
        self.brightness.set_state(*self._brightness[is_log_scaled(result)])
        self._refresh_image()
        self._update_stale()
        self.table.show_rows(detail_rows(picture))
        self.current_changed.emit()

    def _refresh_image(self):
        """Redraw the current result through brightness compression and contrast."""
        result = self.shown
        diffraction = result.is_reciprocal
        display = self.brightness.apply(result.image) if diffraction else result.image
        values = np.asarray(result.named(result.channel).array, float) if result.channel else result.image
        compressed, decades = self.brightness.state
        finite = values[np.isfinite(values)]
        ends = (float(finite.min()), float(finite.max())) if result.channel and finite.size else (0.0, 1.0)
        self.canvas.set_image(
            values,
            result.pixel_size,
            result.unit,
            display=display,
            calibration=DiffractionCalibration.from_result(result) if diffraction else None,
            peaks=diffraction,
            keep_view=True,
            quantity=standard_quantity(result),
            scale=ValueScale(*ends, decades if diffraction and compressed else None),
        )
        self._loading = True  # limits set here are not a choice made by the person
        try:
            self.contrast.set_data(
                display,
                "diffraction" if diffraction else "tem",
                self._contrast.get(self._contrast_key(self._current)),
                (0.0, 1.0),
            )
        finally:
            self._loading = False
        self.state_label.setText("  ·  ".join(self.display_notes()))
        self._line_changed()

    def display_notes(self):
        """What the person should know about how the picture is stored and shown."""
        picture, notes = self.shown, []
        if picture.is_reciprocal and self.brightness.state[0]:
            notes.append("Brightness compressed (display only)")
        if is_log_scaled(self._current):
            notes.append("Stored on a logarithmic scale")
        if picture.is_reciprocal and not picture.channel and self._current.metadata.get("block_direct"):
            notes.append("Central beam hidden")
        rows, columns = picture.image.shape
        notes.append(f"{columns} × {rows} pixels")
        return notes

    def _update_stale(self):
        changed = self.stale_inputs()
        self.stale_label.setVisible(bool(changed))
        if changed:
            text = f"Changed since this result: {', '.join(changed)}. Simulate again to update it."
            self.stale_label.setToolTip(text)
            self.stale_label.setAccessibleDescription(text)

    @guarded
    def _contrast_changed(self, low, high):
        self.canvas.set_limits(low, high)
        if self._current is None or self._loading:
            return
        key = self._contrast_key(self._current)
        if (low, high) == self.contrast.full_range:
            self._contrast.pop(key, None)
        else:
            self._contrast[key] = (low, high)

    @guarded
    def _brightness_changed(self, on, decades):
        if self._current is None:
            return
        self._brightness[is_log_scaled(self._current)] = (on, decades)
        # Limits chosen on the other brightness scale would be meaningless.
        self._contrast = {k: v for k, v in self._contrast.items() if k != self._contrast_key(self._current)}
        self._refresh_image()
        for row, result in enumerate(self._results):
            if self.picture(result).is_reciprocal:
                self.history.topLevelItem(row).setIcon(0, self._icon(result))

    @guarded
    def _colormap_changed(self):
        self.canvas.set_colormap(self.colormap.currentData())

    @guarded
    def _tool_changed(self, on):
        if not on:
            return
        panning = self.actions["pan"].isChecked()
        self.canvas.set_tool("pan" if panning else "measure")
        self.plot.setVisible(self.actions["profile"].isChecked())
        if panning:
            self.canvas.set_line(None)
        else:
            self._line_changed()

    @guarded
    def _fit(self):
        self.canvas.fit()

    @guarded
    def _actual_size(self):
        self.canvas.actual_size()

    @guarded
    def _zoom_in(self):
        self.canvas.zoom_by(1.25)

    @guarded
    def _zoom_out(self):
        self.canvas.zoom_by(0.8)

    # -- readout and profile -------------------------------------------------
    @guarded
    def _update_readout(self):
        parts = [self.canvas.readout()]
        if parts[0]:
            parts[0] += f" ({standard_quantity(self.shown)})"
        if self.canvas.line is not None:
            parts.append(f"Distance {self.canvas.line_text()}")
        self.readout.setText("   ".join(part for part in parts if part))

    def profile(self):
        """``(distance, unit, values)`` along the line on the image, in real units."""
        canvas = self.canvas
        if canvas.line is None:
            return np.zeros(0), "", np.zeros(0)
        if not canvas.calibrated:
            distance, values = line_profile(canvas._data, *canvas.line)
            return distance, "px", values
        distance, values = line_profile(canvas._data, *canvas.line, canvas.pixel_size)
        return (distance / 10, "nm", values) if canvas.unit == "Å" else (distance, "Å⁻¹", values)

    @guarded
    def _line_changed(self):
        self._update_readout()
        profile = self.actions["profile"].isChecked() and self._current is not None
        self.actions["save_profile"].setEnabled(profile and self.canvas.line is not None)
        if profile:
            distance, unit, values = self.profile()
            self.plot.set_profiles(distance, [("Profile", values)], unit, standard_quantity(self.shown), None)

    @guarded
    def _save_profile(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save profile data", "profile.csv", "Table (*.csv)")
        if path:
            self.write_profile(path if path.lower().endswith(".csv") else path + ".csv")

    def write_profile(self, path):
        distance, unit, values = self.profile()
        header = f"distance ({unit}),{standard_quantity(self.shown)}"
        np.savetxt(
            path, np.column_stack([distance, values]), "%.12g", ",", header=header, comments="", encoding="utf-8"
        )
        self.message.emit(f"Profile saved to {path}")

    # -- actions -------------------------------------------------------------
    @guarded
    def _copy_metadata(self):
        QGuiApplication.clipboard().setText(json.dumps(result_record(self._current), indent=2))
        self.message.emit("All settings and engine details were copied")

    @guarded
    def _use_settings(self):
        if self._current is not None:
            self.use_settings_requested.emit(self._current.request)
