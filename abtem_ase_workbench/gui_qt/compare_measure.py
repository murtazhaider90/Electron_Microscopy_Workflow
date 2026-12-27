"""Alignment by calculation, agreement in numbers, and the pages that show them.

This part of the comparison window works on :meth:`CompareView.aligned_pair`: both images
on the simulation's grid, in their own values, before contrast and brightness settings.
"""

import json
from pathlib import Path

import numpy as np
from PySide6.QtCore import QObject
from PySide6.QtWidgets import QCheckBox, QComboBox, QFileDialog, QVBoxLayout

from ..application.alignment import MODELS, find_alignment, repeated, repeats_at_its_borders
from ..application.analysis import compare_images, radial_average
from ..application.experiment import free_stem
from ..core.errors import WorkbenchError
from .boundary import attempt, guarded
from .help import attach_help
from .image_canvas import ImageCanvas
from .profile_plot import ProfilePlot
from .widgets import GAP, IntField, form_grid, labelled_row, push_button, role_label

SCALINGS = {
    "Factor and offset": "scale and offset",
    "Factor only": "scale",
    "None, same units": "fixed",
}


class Measurements(QObject):
    """Adds the sections and pages to a :class:`~.compare_view.CompareView`, and keeps them up to date."""

    def __init__(self, view):
        super().__init__(view)
        self.view, self.comparison, self.last_fit = view, None, None
        self._alignment_section()
        self._agreement_section()
        self.difference = ImageCanvas()
        self.difference.setAccessibleName("Difference, experiment minus simulation")
        self.difference.placeholder = "Open your experimental image to see the difference."
        self.difference.set_annotations(axes=True)
        self.rings = ProfilePlot()
        self.rings.setAccessibleName("Mean over rings around the beam")
        view.refreshed.connect(self.update)
        self.update()

    def window(self):
        """Where :func:`~.boundary.guarded` shows its messages."""
        return self.view

    # -- construction ------------------------------------------------------
    def _alignment_section(self):
        column = QVBoxLayout()
        column.setSpacing(GAP)
        grid = form_grid()
        self.stack = IntField(1, 1, 1)
        self.stack_row = labelled_row(grid, "Image of the file", self.stack, "stack")
        self.stack.editingFinished.connect(self._stack_chosen)
        self.one_cell, self.copies = self.view.result_data, []
        if repeats_at_its_borders(self.one_cell):
            for label in ("Crystal cells across", "Crystal cells up"):
                field = IntField(1, 1, 20)
                labelled_row(grid, label, field, "repeat_picture")
                field.valueChanged.connect(self._repeat)
                self.copies.append(field)
        self.model = QComboBox()
        self.model.addItems(MODELS)
        labelled_row(grid, "Find", self.model, "auto_align")
        column.addLayout(grid)
        self.align_button = push_button(
            "Align automatically", self.align, "Find the best position near the present one"
        )
        column.addWidget(self.align_button)
        self.fit_label = role_label()
        self.fit_label.hide()
        column.addWidget(self.fit_label)
        self.view.add_section("automatic", "Automatic alignment", column, True, after="experiment")
        self.grid = grid

    def _agreement_section(self):
        column = QVBoxLayout()
        column.setSpacing(GAP)
        grid = form_grid()
        self.scaling = QComboBox()
        self.scaling.addItems(SCALINGS)
        self.scaling.currentIndexChanged.connect(self.update)
        labelled_row(grid, "Fit brightness by", self.scaling, "fit_brightness")
        column.addLayout(grid)
        self.numbers = attach_help(role_label("Open an image to measure the agreement."), "agreement")
        column.addWidget(self.numbers)
        self.show_difference = attach_help(QCheckBox("Show the difference"), "difference")
        self.show_difference.toggled.connect(lambda on: self._page(on, "Difference", self.difference))
        column.addWidget(self.show_difference)
        self.show_rings = attach_help(QCheckBox("Show the mean over rings"), "rings")
        self.show_rings.toggled.connect(lambda on: self._page(on, "Rings", self.rings))
        self.show_rings.setVisible(self.view.diffraction)
        column.addWidget(self.show_rings)
        self.export_button = push_button(
            "Export numbers…", self._choose_export, "Save both images on one grid, their difference, and every setting"
        )
        column.addWidget(self.export_button)
        self.view.add_section("agreement", "Agreement in numbers", column, True, after="alignment")

    # -- actions -----------------------------------------------------------
    @guarded
    def _stack_chosen(self):
        measured = self.view.measured
        if measured is not None and self.stack.value() != measured.frame + 1:
            self.view.open_experiment(measured.path, frame=self.stack.value() - 1)

    @guarded
    def _repeat(self):
        self.view.set_result(repeated(self.one_cell, *(field.value() for field in self.copies)))

    @guarded
    def align(self):
        view = self.view
        if not view.calibrated:
            raise WorkbenchError(
                "no_pixel_size", "Both images need a pixel size first.", "Enter the pixel size of your image."
            )
        simulation = view.aligned_pair()[0]
        before = view._experiment_pixel()
        found, pixel, self.last_fit = find_alignment(
            view.experiment.array,
            simulation,
            view.alignment,
            view._pixel,
            before,
            MODELS[self.model.currentText()],
            view._anchor,
        )
        self.last_fit |= {"alignment": found, "experiment_pixel_size": pixel, "pixel_size_change": pixel / before - 1}
        fitted = self.last_fit["model"] == "similarity"
        view.set_alignment(found, view.experiment.pixel_nm * pixel / before if fitted else None)

    def _page(self, on, title, page):
        tabs = self.view.analysis
        if on:
            self.view.add_analysis(title, page)
        elif tabs.indexOf(page) >= 0:
            tabs.removeTab(tabs.indexOf(page))
            page.hide()
            tabs.setVisible(tabs.count() > 1 or self.view.actions["profile"].isChecked())
        self.update()

    # -- results -----------------------------------------------------------
    @guarded
    def update(self):
        self._show_numbers()
        self.view.form.settle()

    def _show_numbers(self):
        view = self.view
        has, ready = view.experiment is not None, view.calibrated
        frames = view.measured.frames if view.measured is not None else 1
        for column in range(2):
            self.grid.itemAtPosition(self.stack_row, column).widget().setVisible(frames > 1)
        if frames > 1:
            self.stack.setRange(1, frames)
            self.stack.setValue(view.measured.frame + 1)
        for widget in (self.align_button, self.model, self.export_button, self.show_difference, self.show_rings):
            widget.setEnabled(has and ready)
        fitted = self.last_fit is not None and self.last_fit["alignment"] == view.alignment
        self.fit_label.setVisible(fitted)
        if fitted:
            self.fit_label.setText(self._fit_text())
        self.comparison = None
        if not has:
            return
        if not ready:
            self.numbers.setText("Enter the pixel size of your image to measure the agreement.")
            return
        simulation, experiment, pixel, unit = view.aligned_pair()
        result, error = attempt(compare_images, experiment, simulation, SCALINGS[self.scaling.currentText()])
        if error is not None:
            self.numbers.setText(error.summary)
            self.difference.set_image(np.zeros((2, 2)), pixel, unit)
            return
        self.comparison = result
        self.numbers.setText(self._text(result, simulation.size))
        if self.show_difference.isChecked():
            self._draw_difference(result, pixel, unit)
        if self.show_rings.isChecked():
            self._draw_rings(result, simulation, experiment, pixel, unit)

    def _fit_text(self):
        uncertainty = self.last_fit["uncertainty"]
        across = uncertainty.get("shift_right_px")
        said = f"Position found, ± {across:.2g} pixels from noise." if across is not None else "Position found."
        if self.last_fit["model"] == "similarity":
            said += (
                f" Pixel size changed by {100 * self.last_fit['pixel_size_change']:+.2f} %, with the crystal as ruler."
            )
        if not self.last_fit["converged"]:
            said = "The search did not settle. Move the image closer by hand and try again."
        return f"{said} A crystal repeats, so check that the right atoms lie on each other."

    def _text(self, result, total):
        lines = [
            f"Correlation: {result.ncc:.3f}",
            f"Left over: {100 * result.r_contrast:.0f} % of the contrast",
            f"R factor: {100 * result.r_factor:.1f} %",
            f"Overlap: {100 * result.pixels / total:.0f} % of the simulation",
        ]
        if result.scaling != "fixed":
            offset = f" {'+' if result.offset >= 0 else '−'} {abs(result.offset):.4g}" if result.offset else ""
            lines.append(f"Experiment ≈ {result.scale:.4g} × simulation{offset}")
        if result.ncc < 0:
            lines.append("Bright and dark are exchanged between the two images.")
        return "\n".join(lines)

    def _draw_difference(self, result, pixel, unit):
        residual = result.residual
        largest = float(np.nanpercentile(np.abs(residual), 99.5)) or 1.0
        middle = np.clip(0.5 + residual / (2 * largest), 0, 1)  # grey is no difference
        self.difference.set_image(residual, pixel, unit, display=np.nan_to_num(middle, nan=0.5), quantity="difference")

    def _draw_rings(self, result, simulation, experiment, pixel, unit):
        use = np.isfinite(experiment)
        curves = [
            (name, radial_average(array, self.view._anchor, pixel, unit, use))
            for name, array in (("Simulation", result.scale * simulation + result.offset), ("Experiment", experiment))
        ]
        radius = curves[0][1].radius
        shown = [(name, np.nan_to_num(rings.values)) for name, rings in curves]
        self.rings.set_profiles(10 * radius, shown, "nm⁻¹", "Mean over rings", None)

    def record(self):
        """What was measured, for the saved comparison; ``None`` without numbers."""
        if self.comparison is None:
            return None
        used = self.last_fit is not None and self.last_fit["alignment"] == self.view.alignment
        return {
            "agreement": self.comparison.record(),
            "channel": self.view.result_data.channel,
            "simulation_repeated_across_up": [field.value() for field in self.copies] or [1, 1],
            "residual": "experiment - (scale x simulation + offset), in values of the experiment",
            "automatic_alignment": {k: v for k, v in self.last_fit.items() if k != "alignment"} if used else None,
            "file": self.view.measured.record() if self.view.measured is not None else None,
        }

    @guarded
    def _choose_export(self):
        folder = self.view.last_folder or str(Path.home())
        path, _ = QFileDialog.getSaveFileName(
            self.view,
            "Export numbers",
            str(Path(folder) / "comparison.npz"),
            "NumPy arrays with record (*.npz)",
            options=QFileDialog.Option.DontConfirmOverwrite,
        )
        if path:
            self.export(path)

    def export(self, path):
        """Both images, unscaled, on the simulation's grid. A used name gets a number."""
        if self.comparison is None:
            raise WorkbenchError("no_numbers", "There is nothing to export yet.", "Open and calibrate an image first.")
        path = Path(path)
        path = path.parent / f"{free_stem(path.parent, path.stem, ('.npz',))}.npz"
        simulation, experiment, pixel, unit = self.view.aligned_pair()
        np.savez_compressed(
            path,
            simulation=simulation,
            experiment=experiment,
            residual=self.comparison.residual,
            pixel_right_up=np.array(pixel),
            unit=np.array(unit),
            record=np.array(json.dumps(self.view.record(), ensure_ascii=False)),
        )
        self.view.status.setText(f"Saved {path.name} in {path.parent}.")
        return path
