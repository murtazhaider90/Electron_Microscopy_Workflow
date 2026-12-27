"""Saving a result: which files, where, and what happens if one of them fails."""

import importlib.util
import re
from pathlib import Path

from PySide6.QtCore import QSize, QStandardPaths
from PySide6.QtWidgets import QCheckBox, QFileDialog, QGridLayout, QHBoxLayout, QLineEdit, QVBoxLayout

from ..application import figures
from ..application.experiment import free_stem
from ..application.export import export_replay_bundle, result_record, save_oriented_specimen, save_raw, save_result
from ..application.measured import Calibration, SimulatedData, display_picture
from ..core.errors import WorkbenchError
from ..core.models import SCRIPT_MODE
from .boundary import attempt, guarded
from .help import FieldLabel, attach_help
from .result_text import is_log_scaled
from .widgets import GAP, FormDialog, IntField, push_button, role_label

EXPORT_ITEMS = (
    ("figure", "Figure (PNG)", "_figure.png"),
    ("print", "Figure for print (PDF)", "_print.pdf"),
    ("result", "Result image and settings (PNG + JSON)", "_result.png"),
    ("specimen", "Oriented specimen (extended XYZ)", "_specimen.extxyz"),
    ("raw", "Numbers for analysis (NPZ + 32-bit TIFF)", "_raw.npz"),
    ("hyperspy", "Shown picture for HyperSpy (HSPY)", "_raw.hspy"),
    ("bundle", "Replay folder (repeats this run)", "_replay"),
)
_ENDINGS = {
    "figure": ("_figure.png",),
    "print": ("_print.pdf",),
    "result": ("_result.png", "_result.json"),
    "specimen": ("_specimen.extxyz",),
    "raw": ("_raw.npz",),
    "hyperspy": ("_raw.hspy",),
    "bundle": ("_replay",),
}


def suggested_stem(result):
    """File name stem such as ``tem_200kV_+6nm``."""
    request = result.request
    stem = f"{request.mode}_{request.microscope.voltage_kv:.4g}kV"
    if request.mode == "tem":
        stem += f"_{request.microscope.defocus_angstrom / 10:+.4g}nm"
    return stem


def save_figure(image, path, result):
    """Write a rendered figure, recording which run it shows."""
    image.setText("Description", "Display figure from Electron Microscopy Workbench; not detector counts.")
    image.setText("Request ID", result.request.request_id)
    if not image.save(str(path), "PNG"):
        raise OSError(f"could not write {path}")


def shown_data(result):
    """The picture on screen as unscaled data, or its 0 to 1 values if it is no single channel."""
    if result.channel:
        return SimulatedData.from_result(result, result.channel)
    size = result.pixel_size
    calibration = Calibration(size, result.unit, "from file") if size else Calibration()
    return SimulatedData(result.image, calibration, "picture, 0 to 1", "", result_record(result))


def print_figure(result, canvas, path, width_mm=85):
    """The picture with the contrast and colours on screen, for a publication."""
    low, high = (canvas.scale.value(level) for level in canvas.limits)
    logarithmic = canvas.scale.decades is not None and low > 0
    picture = display_picture(shown_data(result), low, high, "logarithmic" if logarithmic else "linear")
    return figures.save_figure(picture, path, figures.FigureStyle(width_mm=width_mm, colour_map=canvas.colormap))


def export_items(result, folder, stem, items, figure, printed=None):
    """Write the chosen items under an unused name. Returns ``(stem, saved, failed)``.

    ``figure()`` renders the figure, ``printed(path)`` writes the one for print. One failure does not stop the others;
    ``failed`` maps item keys to friendly errors.
    """
    folder = Path(folder)
    stem = free_stem(folder, stem, [ending for item in items for ending in _ENDINGS[item]])
    writers = {
        "figure": lambda path: save_figure(figure(), path, result),
        "result": lambda path: save_result(result, path),
        "specimen": lambda path: save_oriented_specimen(result.request, path),
        "print": printed,
        "raw": lambda path: save_raw(result, path),
        "hyperspy": lambda path: figures.save_numbers(shown_data(result), path),
        "bundle": lambda path: export_replay_bundle(result, path),
    }
    saved, failed = [], {}
    for key, _label, ending in EXPORT_ITEMS:
        if key in items:
            path = folder / f"{stem}{ending}"
            _, error = attempt(writers[key], path)
            if error is None:
                saved.append(path)
            else:
                failed[key] = error
    return stem, saved, failed


class ExportDialog(FormDialog):
    """Choose what to save and where. Existing files are never replaced."""

    last_folder = None

    def __init__(self, result, canvas, parent=None):
        super().__init__("Export result", parent, "Export")
        self.setMinimumWidth(84 * self.fontMetrics().averageCharWidth())
        self.result_data, self.canvas, self.saved = result, canvas, []
        notes = {
            "figure": "As displayed, with contrast, colours and scale bar.",
            "print": "Same contrast and colours, with sharp text and a scale of values. All settings are stored in it.",
            "result": "Linear values from 0 to 1, without display changes, plus all settings.",
            "specimen": "Atoms turned exactly as simulated. The beam runs along z.",
            "raw": "Unscaled values with units, for every picture of this run.",
            "hyperspy": "Unscaled values with calibrated axes, for HyperSpy and similar programs.",
            "bundle": "Image, inputs and a script for a colleague who uses Python.",
        }
        if is_log_scaled(result):
            notes["result"] = "The stored logarithmic values from 0 to 1, plus all settings."
        self.boxes = {}
        items = QGridLayout()  # two columns, so that it fits a small laptop with large letters
        items.setHorizontalSpacing(4 * GAP)
        for column in range(2):
            items.setColumnStretch(column, 1)
        for key, label, _ending in EXPORT_ITEMS:
            box = QCheckBox(label)
            box.setChecked(key in ("figure", "result"))
            box.setAccessibleDescription(notes[key])
            box.toggled.connect(self._preview)
            box.setEnabled(
                not (
                    (key == "raw" and not result.channels)
                    or (key == "bundle" and result.request.mode == SCRIPT_MODE)
                    or (key == "hyperspy" and importlib.util.find_spec("h5py") is None)
                )
            )
            attach_help(box, "figure_contents")
            group = QVBoxLayout()
            group.setSpacing(0)
            group.addWidget(box)
            note = role_label(notes[key])
            note.setContentsMargins(22, 0, 0, 0)
            group.addWidget(note)
            self.boxes[key] = box
            if key == "figure":
                self.decorated = QCheckBox("Axes and colour bar")
                self.decorated.setChecked(canvas.show_axes or canvas.show_color_bar)
                self.visible_only = QCheckBox("Only the part visible now")
                self.visible_only.setEnabled(canvas.visible_pixels().size() != QSize(*result.image.shape[::-1]))
                row = QHBoxLayout()
                row.setContentsMargins(22, GAP, 0, 0)
                row.setSpacing(2 * GAP)
                for extra in (self.decorated, self.visible_only):
                    row.addWidget(extra)
                    box.toggled.connect(extra.setVisible)
                row.addStretch(1)
                group.addLayout(row)
            elif key == "print":
                self.width_mm = IntField(85, 20, 1000, "mm")
                self.width_mm.setAccessibleName("Width of the figure for print")
                caption = FieldLabel("Width", self.width_mm, "print_width")
                row = QHBoxLayout()
                row.setContentsMargins(22, GAP, 0, 0)
                row.setSpacing(2 * GAP)
                for extra in (caption, self.width_mm):
                    row.addWidget(extra)
                    extra.setVisible(False)
                    box.toggled.connect(extra.setVisible)
                row.addStretch(1)
                group.addLayout(row)
            group.addStretch(1)
            items.addLayout(group, (len(self.boxes) - 1) // 2, (len(self.boxes) - 1) % 2)
        self.body.addLayout(items)
        self.body.addWidget(role_label("Values from 0 to 1 are scaled for display. They are not detector counts."))
        folder = (
            ExportDialog.last_folder
            or QStandardPaths.writableLocation(QStandardPaths.StandardLocation.DocumentsLocation)
            or str(Path.home())
        )
        self.folder, self.stem = QLineEdit(str(folder)), QLineEdit(suggested_stem(result))
        for label, field, extra in (
            ("Folder", self.folder, push_button("Browse…", self._browse)),
            ("Name", self.stem, None),
        ):
            row = QHBoxLayout()
            text = FieldLabel(label, field)
            text.setMinimumWidth(self.fontMetrics().horizontalAdvance("Folder") + GAP)
            field.setAccessibleName(label)
            field.textChanged.connect(self._preview)
            row.addWidget(text)
            row.addWidget(field, 1)
            if extra:
                row.addWidget(extra)
            self.body.addLayout(row)
        self.preview = role_label()
        self.body.addWidget(self.preview)
        self._preview()

    def chosen(self):
        return [key for key, box in self.boxes.items() if box.isChecked() and box.isEnabled()]

    @guarded
    def _browse(self):
        folder = QFileDialog.getExistingDirectory(self, "Choose a folder", self.folder.text())
        if folder:
            self.folder.setText(folder)

    @guarded
    def _preview(self):
        items, stem = self.chosen(), self.stem.text().strip()
        self.ok_button.setEnabled(bool(items and stem))
        free = free_stem(self.folder.text(), stem, [e for i in items for e in _ENDINGS[i]]) if stem else stem
        self.preview.setText(
            "" if free == stem else f"“{stem}” already exists here. “{free}” will be used instead; nothing is replaced."
        )

    def apply(self):
        folder, stem = Path(self.folder.text().strip()).expanduser(), self.stem.text().strip()
        if not self.folder.text().strip() or not folder.is_dir():
            raise WorkbenchError("no_folder", "That folder does not exist.", "Choose another folder.")
        if re.search(r'[<>:"/\\|?*\x00-\x1f]', stem) or stem.endswith("."):
            raise WorkbenchError(
                "bad_name",
                "The name contains characters that files cannot have.",
                'Avoid < > : " / \\ | ? * and a final full stop.',
            )
        options = {
            "visible_only": self.visible_only.isChecked() and self.visible_only.isEnabled(),
            "decorated": self.decorated.isChecked(),
        }
        stem, saved, failed = export_items(
            self.result_data,
            folder,
            stem,
            self.chosen(),
            lambda: self.canvas.render_figure(**options),
            lambda path: print_figure(self.result_data, self.canvas, path, self.width_mm.value()),
        )
        self.saved += saved
        ExportDialog.last_folder = str(folder)
        if failed:
            for key, box in self.boxes.items():
                box.setChecked(key in failed)  # trying again writes only what is missing
            labels = {key: label for key, label, _ in EXPORT_ITEMS}
            problems = "; ".join(f"{labels[key]}: {error.summary}" for key, error in failed.items())
            done = f"Saved {', '.join(path.name for path in saved)}. " if saved else ""
            raise WorkbenchError(
                "export_incomplete", f"{done}Not saved: {problems}", next(iter(failed.values())).action
            )
