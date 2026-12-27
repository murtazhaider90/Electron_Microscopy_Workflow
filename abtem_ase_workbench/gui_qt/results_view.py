"""Finished runs: inspect, adjust the display, reuse settings, export, compare.

Each result carries its own snapshot of specimen, orientation and settings.
Nothing in this file changes a result; contrast, colours, zoom and compressed
brightness belong to the display only.
"""

import datetime
import json
import math
from pathlib import Path
import re

import numpy as np
from PySide6.QtCore import QSize, QStandardPaths, Qt, Signal
from PySide6.QtGui import QGuiApplication, QIcon, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QListView,
    QListWidget,
    QListWidgetItem,
    QScrollArea,
    QSizePolicy,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..application.experiment import DiffractionCalibration, compress_brightness, free_stem
from ..application.export import export_replay_bundle, result_record, save_oriented_specimen, save_raw, save_result
from ..core.api import preset_choices
from ..core.errors import WorkbenchError
from ..core.models import BOUNDARY_LABELS, PROBE_MODES, SCRIPT_MODE
from .image_canvas import (
    COLORMAPS,
    BrightnessControls,
    ContrastControls,
    FlowLayout,
    ImageCanvas,
    button,
    friendly_error,
    guarded,
    thumbnail,
)
from .microscope_panel import setting_value
from .setting_dialogs import detector_text, format_amplitudes
from .widgets import FormDialog, HelpButton, role_label, section_title

MODE_LABELS = {
    "tem": "TEM image",
    "diffraction": "Diffraction pattern",
    "stem": "STEM image",
    "cbed": "CBED pattern",
    "4dstem": "4D-STEM",
    "exit_wave": "Exit wave",
    "script": "From a script",
}
SHORT_LABELS = {
    "tem": "TEM",
    "diffraction": "Diffr.",
    "stem": "STEM",
    "cbed": "CBED",
    "4dstem": "4D",
    "exit_wave": "Wave",
    "script": "Script",
}
STANDARD_PICTURE = ""  # the channel name of the picture that TEM and diffraction runs show by default
_MICROSCOPE_LABELS = {
    "defocus_angstrom": "defocus",
    "cs_angstrom": "spherical aberration",
    "c5_angstrom": "fifth-order aberration",
    "astigmatism_angstrom": "astigmatism",
    "astigmatism_angle_deg": "astigmatism direction",
    "coma_angstrom": "coma",
    "coma_angle_deg": "coma direction",
    "focal_spread_angstrom": "focus spread",
    "angular_spread_mrad": "beam angular spread",
}


# -------------------------------------------------------- pure descriptions
def changed_inputs(result_request, request):
    """Names of inputs that would give a different result of the same type.

    Settings that the result's own type ignores never count: defocus cannot
    make a diffraction pattern out of date. Nor does a preset's name.
    """
    if result_request.mode == SCRIPT_MODE:
        return []  # only the script knows what it used
    changed = []
    if result_request.specimen.checksum != request.specimen.checksum:
        changed.append("specimen")
    if not np.array_equal(result_request.view_axes, request.view_axes):
        changed.append("orientation")
    old, new = result_request.microscope, request.microscope
    if old.voltage_kv != new.voltage_kv:
        changed.append("accelerating voltage")
    if result_request.numerics.grid_points != request.numerics.grid_points:
        changed.append("calculation quality")
    return changed + _changed_details(result_request, request)


def _changed_details(result_request, request):
    changed = []
    mode, probe_mode = result_request.mode, result_request.mode in PROBE_MODES
    old, new = result_request, request

    def compare(path, label, *modes):
        if (not modes or mode in modes) and setting_value(old, path) != setting_value(new, path):
            changed.append(label)

    if mode == "tem" or probe_mode:
        lens = [
            n
            for n in _MICROSCOPE_LABELS
            if not probe_mode
            or n != "angular_spread_mrad"
            and (n != "focal_spread_angstrom" or old.numerics.focal_samples or new.numerics.focal_samples)
        ]
        changed += [_MICROSCOPE_LABELS[n] for n in lens if getattr(old.microscope, n) != getattr(new.microscope, n)]
        compare("microscope.higher_aberrations", "higher aberrations")
        compare("numerics.focal_samples", "focus steps")
    compare("microscope.objective_aperture_mrad", "objective aperture", "tem")
    compare("microscope.beam_tilt_right_mrad", "beam tilt")
    compare("microscope.beam_tilt_up_mrad", "beam tilt")
    compare("numerics.slice_thickness_angstrom", "slice thickness")
    compare("numerics.parametrization", "atom model")
    compare("numerics.projection", "atom slicing")
    compare("thickness_step_angstrom", "thickness series", "tem", "diffraction", "exit_wave")
    if (
        mode != "exit_wave"
        and old.thermal != new.thermal
        and (old.thermal.configurations or new.thermal.configurations)
    ):
        changed.append("vibration")
    if probe_mode:
        compare("probe.semiangle_mrad", "probe semi-angle")
        compare("probe.minimum_box_angstrom", "probe box")
        compare("probe.position_angstrom", "probe position", "cbed")
        compare("probe.source_size_angstrom", "source size", "stem", "4dstem")
        compare("scan.step_angstrom", "scan step", "stem", "4dstem")
        compare("scan.region_angstrom", "scan area", "stem", "4dstem")
        compare("scan.prism_interpolation", "PRISM", "stem", "4dstem")
        compare("scan.detectors", "detectors", "stem")
        compare("scan.dose_per_angstrom2", "electron dose", "stem")
        compare("scan.max_angle_mrad", "pattern angle", "4dstem")
        if mode == "stem" and old.scan.dose_per_angstrom2:
            compare("scan.seed", "noise seed")
        compare("diffraction.max_angle_mrad", "largest angle", "cbed")
    if mode == "tem":
        if result_request.tem.dose_per_angstrom2 != request.tem.dose_per_angstrom2:
            changed.append("electron dose")
        if result_request.tem.seed != request.tem.seed:
            changed.append("noise seed")
    elif mode == "diffraction":
        for name, label in (
            ("max_angle_mrad", "largest angle"),
            ("block_direct_beam", "central beam"),
            ("log_scale", "logarithmic result"),
        ):
            if getattr(result_request.diffraction, name) != getattr(request.diffraction, name):
                changed.append(label)
    return changed


def preset_label(request):
    return dict(preset_choices()).get(request.microscope.preset_id, "Custom settings")


def _number(value, digits=4):
    return f"{value:.{digits}g}"


def defocus_text(request):
    value = request.microscope.defocus_angstrom / 10
    side = "underfocus" if value > 0 else "overfocus" if value < 0 else "in focus"
    return f"{value:+.4g} nm ({side})" if value else "0 nm (in focus)"


def orientation_text(request):
    for key, label, brackets in (("zone_axis_uvw", "Zone axis", "[]"), ("plane_hkl", "Plane normal", "()")):
        indices = request.provenance.get(key)
        if isinstance(indices, (list, tuple)) and indices:
            return f"{label} {brackets[0]}{' '.join(str(v) for v in indices)}{brackets[1]}"
    return "Orientation as viewed"


def header_text(result):
    request = result.request
    if request.mode == SCRIPT_MODE:
        return f"{result.metadata.get('script_name', 'script')}  ·  the script decides what this shows"
    parts = [f"{_number(request.microscope.voltage_kv)} kV", preset_label(request)]
    if request.mode in PROBE_MODES:
        parts.append(f"probe {_number(request.probe.semiangle_mrad)} mrad")
    if request.mode == "tem" or request.mode in PROBE_MODES:
        parts.append(f"defocus {defocus_text(request)}")
    parts += [
        orientation_text(request),
        BOUNDARY_LABELS[request.specimen.boundary_kind],
        f"took {result.elapsed_seconds:.1f} s",
    ]
    return "  ·  ".join(parts)


def short_caption(result, number):
    request = result.request
    if request.mode == "tem":
        return f"{number}  TEM\n{request.microscope.defocus_angstrom / 10:+.4g} nm"
    second = request.label if request.mode == SCRIPT_MODE else f"{_number(request.microscope.voltage_kv)} kV"
    return f"{number}  {SHORT_LABELS[request.mode]}\n{second}"


def is_log_scaled(result):
    return bool(result.metadata.get("log_scale"))


def detail_rows(result):
    """``[(name, value)]`` in units used at the microscope."""
    request, data = result.request, result.metadata
    microscope, specimen = request.microscope, request.specimen
    prepared = data.get("preparation") or {}
    rows = [("Type", MODE_LABELS[request.mode])]
    if request.mode == SCRIPT_MODE:
        return rows + _script_rows(result)
    probe_mode = request.mode in PROBE_MODES
    if request.label:
        rows.append(("Name", request.label))
    rows += [("Preset", preset_label(request)), ("Accelerating voltage", f"{_number(microscope.voltage_kv)} kV")]
    if request.mode == "tem" or probe_mode:
        rows += [
            ("Defocus", defocus_text(request)),
            ("Spherical aberration (Cs)", f"{_number(microscope.cs_angstrom * 1e-4)} µm"),
            ("Fifth-order aberration (C5)", f"{_number(microscope.c5_angstrom * 1e-4)} µm"),
            (
                "Astigmatism",
                f"{_number(microscope.astigmatism_angstrom / 10)} nm at {_number(microscope.astigmatism_angle_deg)}°",
            ),
            ("Coma", f"{_number(microscope.coma_angstrom / 10)} nm at {_number(microscope.coma_angle_deg)}°"),
        ]
        if microscope.higher_aberrations:
            rows.append(
                (
                    "Higher aberrations",
                    ", ".join(
                        f"{k} {_number(v)}{'°' if k.startswith('phi') else ' Å'}"
                        for k, v in microscope.higher_aberrations.items()
                    ),
                )
            )
    if request.mode == "tem":
        rows += [
            ("Focus spread", f"{_number(microscope.focal_spread_angstrom / 10)} nm"),
            ("Beam angular spread", f"{_number(microscope.angular_spread_mrad)} mrad"),
            ("Electron dose", f"{request.tem.dose_per_angstrom2:,.6g} e⁻/Å²"),
            ("Noise seed", str(request.tem.seed)),
        ]
        if microscope.objective_aperture_mrad is not None:
            rows.append(("Objective aperture", f"{_number(microscope.objective_aperture_mrad)} mrad"))
    elif probe_mode:
        rows += _probe_rows(result)
    elif request.mode == "diffraction":
        limit = request.diffraction.max_angle_mrad
        rows += [
            ("Largest angle", "Automatic" if limit is None else f"{_number(limit)} mrad"),
            ("Central beam", "Hidden" if data.get("block_direct") else "Included"),
            ("Stored values", "Logarithmic" if is_log_scaled(result) else "Linear, 0 to 1"),
        ]
    rows += [("Orientation", orientation_text(request)), ("Boundaries", BOUNDARY_LABELS[specimen.boundary_kind])]
    if specimen.source:
        rows.append(("Specimen", Path(specimen.source).name))
    rows.append(("Atoms simulated", f"{prepared.get('prepared_atom_count', len(specimen)):,}"))
    cell = prepared.get("prepared_cell_angstrom")
    if cell:
        rows.append(("Thickness along beam (box)", f"{_number(cell[2][2] / 10)} nm"))
    if request.thickness_step_angstrom:
        rows.append(("Thickness series", f"every {_number(request.thickness_step_angstrom)} Å"))
    if microscope.beam_tilt_right_mrad or microscope.beam_tilt_up_mrad:
        rows.append(
            (
                "Beam tilt",
                f"{_number(microscope.beam_tilt_right_mrad)} mrad right, "
                f"{_number(microscope.beam_tilt_up_mrad)} mrad up",
            )
        )
    thermal, numerics = request.thermal, request.numerics
    if thermal.configurations:
        rows.append(
            (
                "Vibration",
                f"{thermal.configurations} copies, {format_amplitudes(thermal.rms_displacement_angstrom)} Å, "
                f"seed {thermal.seed}",
            )
        )
    rows.append(("Calculation grid", f"{numerics.grid_points} × {numerics.grid_points} points"))
    rows.append(
        (
            "Slices and atom model",
            f"{_number(numerics.slice_thickness_angstrom)} Å, "
            f"{numerics.parametrization.capitalize()}, {numerics.projection} projection",
        )
    )
    if numerics.focal_samples:
        rows.append(("Focus steps", str(numerics.focal_samples)))
    rows += _picture_rows(result)
    rows += _engine_rows(result)
    rows += [("Not applied", text) for text in result.warnings]
    return rows


def _picture_rows(result):
    rows = []
    if result.channel:
        rows += [("Picture shown", result.channel), ("Values", result.named(result.channel).quantity)]
    size = result.pixel_size
    if size is None:
        rows.append(("Pixel size", "Unknown"))
    else:
        width, height = size[0] * result.image.shape[1], size[1] * result.image.shape[0]
        if not result.is_reciprocal:
            rows += [
                ("Pixel size", f"{_number(size[0])} × {_number(size[1])} Å"),
                ("Field of view", f"{_number(width / 10)} × {_number(height / 10)} nm"),
            ]
        else:
            rows += [
                ("Pixel size", f"{_number(size[0])} × {_number(size[1])} Å⁻¹"),
                ("Field of view", f"{_number(width)} × {_number(height)} Å⁻¹"),
            ]
    rows.append(("Image size", f"{result.image.shape[1]} × {result.image.shape[0]} pixels"))
    return rows


def _engine_rows(result):
    rows, data = [], result.metadata
    if result.started:
        try:
            local = datetime.datetime.fromisoformat(result.started).astimezone()
            rows.append(("Started", local.strftime("%Y-%m-%d %H:%M")))
        except ValueError:
            pass
    rows.append(("Engines", f"abTEM {data.get('abtem_version', 'unknown')}, ASE {data.get('ase_version', 'unknown')}"))
    return rows


def _probe_rows(result):
    request, scan = result.request, result.request.scan
    rows = [("Probe semi-angle", f"{_number(request.probe.semiangle_mrad)} mrad")]
    if request.mode == "cbed":
        right, up = request.probe.position_angstrom
        return rows + [("Probe position", f"{_number(right)} Å right, {_number(up)} Å up from the middle")]
    if request.mode == "stem":
        rows.append(("Detectors", detector_text(scan.detectors)))
        dose = scan.dose_per_angstrom2
        rows.append(("Electron dose", "No noise" if dose is None else f"{dose:,.6g} e⁻/Å², seed {scan.seed}"))
    rows.append(("Source size", f"{_number(request.probe.source_size_angstrom)} Å"))
    rows.append(
        (
            "Scan method",
            f"PRISM, interpolation {scan.prism_interpolation}" if scan.prism_interpolation else "Exact multislice",
        )
    )
    return rows


def _script_rows(result):
    data = result.metadata
    rows = [
        ("Script", data.get("script_name", "unknown")),
        ("Script checksum (SHA-256)", data.get("script_sha256") or "unknown"),
    ]
    return rows + _picture_rows(result) + _engine_rows(result)


# ------------------------------------------------------------------- export
EXPORT_ITEMS = (
    ("figure", "Figure (PNG)", "_figure.png"),
    ("result", "Result image and settings (PNG + JSON)", "_result.png"),
    ("specimen", "Oriented specimen (extended XYZ)", "_specimen.extxyz"),
    ("raw", "Numbers for analysis (NPZ + 32-bit TIFF)", "_raw.npz"),
    ("bundle", "Replay folder (repeats this run)", "_replay"),
)
_ENDINGS = {
    "figure": ("_figure.png",),
    "result": ("_result.png", "_result.json"),
    "specimen": ("_specimen.extxyz",),
    "raw": ("_raw.npz",),
    "bundle": ("_replay",),
}


def suggested_stem(result):
    """File name stem such as ``tem_200kV_+6nm``."""
    request = result.request
    stem = f"{request.mode}_{_number(request.microscope.voltage_kv)}kV"
    if request.mode == "tem":
        stem += f"_{request.microscope.defocus_angstrom / 10:+.4g}nm"
    return stem


def save_figure(image, path, result):
    """Write a rendered figure, recording which run it shows."""
    image.setText("Description", "Display figure from Electron Microscopy Workbench; not detector counts.")
    image.setText("Request ID", result.request.request_id)
    if not image.save(str(path), "PNG"):
        raise OSError(f"could not write {path}")


def export_items(result, folder, stem, items, figure):
    """Write the chosen items under an unused name. Returns ``(stem, saved, failed)``.

    ``figure()`` renders the figure. One failure does not stop the others;
    ``failed`` maps item keys to friendly errors.
    """
    folder = Path(folder)
    stem = free_stem(folder, stem, [ending for item in items for ending in _ENDINGS[item]])
    writers = {
        "figure": lambda path: save_figure(figure(), path, result),
        "result": lambda path: save_result(result, path),
        "specimen": lambda path: save_oriented_specimen(result.request, path),
        "raw": lambda path: save_raw(result, path),
        "bundle": lambda path: export_replay_bundle(result, path),
    }
    saved, failed = [], {}
    for key, _label, ending in EXPORT_ITEMS:
        if key in items:
            path = folder / f"{stem}{ending}"
            try:
                writers[key](path)
                saved.append(path)
            except Exception as exc:
                failed[key] = friendly_error(exc)
    return stem, saved, failed


class ExportDialog(FormDialog):
    """Choose what to save and where. Existing files are never replaced."""

    last_folder = None

    def __init__(self, result, canvas, parent=None):
        super().__init__("Export result", parent, "Export")
        self.result_data, self.canvas, self.saved = result, canvas, []
        self.setMinimumWidth(430)
        self.body.addWidget(section_title("What to save", "figure_contents"))
        self.boxes = {}
        notes = {
            "figure": "As displayed, with contrast, colours and scale bar.",
            "result": "Linear values from 0 to 1, without display changes, plus all settings.",
            "specimen": "Atoms turned exactly as simulated. The beam runs along z.",
            "raw": "Unscaled values with units, for every picture of this run.",
            "bundle": "Image, inputs and a script for a colleague who uses Python.",
        }
        if is_log_scaled(result):
            notes["result"] = "The stored logarithmic values from 0 to 1, plus all settings."
        for key, label, _ending in EXPORT_ITEMS:
            box = QCheckBox(label)
            box.setChecked(key in ("figure", "result"))
            box.setAccessibleDescription(notes[key])
            box.toggled.connect(self._preview)
            box.setEnabled(
                not (key == "raw" and not result.channels or key == "bundle" and result.request.mode == SCRIPT_MODE)
            )
            self.body.addWidget(box)
            note = role_label(notes[key])
            note.setContentsMargins(24, 0, 0, 4)
            self.body.addWidget(note)
            self.boxes[key] = box
            if key == "figure":
                self.visible_only = QCheckBox("Only the part visible now")
                self.visible_only.setEnabled(canvas.visible_pixels().size() != QSize(*result.image.shape[::-1]))
                row = QHBoxLayout()
                row.setContentsMargins(24, 0, 0, 4)
                row.addWidget(self.visible_only)
                self.body.addLayout(row)
                box.toggled.connect(lambda on: self.visible_only.setVisible(on))
        self.body.addWidget(role_label("Values are normalised for display. They are not detector counts."))
        self.body.addWidget(section_title("Where"))
        folder = (
            ExportDialog.last_folder
            or QStandardPaths.writableLocation(QStandardPaths.StandardLocation.DocumentsLocation)
            or str(Path.home())
        )
        self.folder, self.stem = QLineEdit(str(folder)), QLineEdit(suggested_stem(result))
        for label, field, extra in (
            ("Folder", self.folder, button("Browse…", self._browse)),
            ("Name", self.stem, None),
        ):
            row = QHBoxLayout()
            text = QLabel(label)
            text.setBuddy(field)
            text.setMinimumWidth(52)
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
        visible = self.visible_only.isChecked() and self.visible_only.isEnabled()
        stem, saved, failed = export_items(
            self.result_data, folder, stem, self.chosen(), lambda: self.canvas.render_figure(visible_only=visible)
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


# --------------------------------------------------------------------- view
class ResultsView(QWidget):
    """Displays one of several finished runs. See the module docstring."""

    use_settings_requested = Signal(object)
    results_changed = Signal()  # the user removed a result
    message = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._results, self._current, self._setup = [], None, None
        self._contrast = {}  # (request_id, channel) as one text -> (low, high)
        self._channels = {}  # request_id -> channel name
        self._brightness = {False: (True, 4.0), True: (False, 4.0)}  # is_log_scaled -> (on, decades)
        self._display, self._loading, self._dialogs = None, False, []
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        outer.addWidget(scroll)
        body = QWidget()
        body.setObjectName("scrollBody")
        scroll.setWidget(body)
        layout = QVBoxLayout(body)
        layout.setContentsMargins(10, 8, 10, 8)
        layout.setSpacing(8)

        self.empty = role_label("No results yet. Open a specimen, turn it to the view you want, then press Simulate.")
        self.empty.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.empty.setMinimumHeight(160)
        layout.addWidget(self.empty, 1)

        self.content = QWidget()
        layout.addWidget(self.content, 1)
        column = QVBoxLayout(self.content)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(8)
        self._build_header(column)
        self._build_image(column)
        self._build_display(column)
        self._build_history(column)
        self._build_actions(column)
        self._build_details(column)
        self._show_current()

    # -- construction ------------------------------------------------------
    def _build_header(self, column):
        title = QHBoxLayout()
        self.title = role_label(role="sectionTitle")
        title.addWidget(self.title, 1)
        title.addWidget(HelpButton("result"))
        column.addLayout(title)
        self.header = role_label()
        column.addWidget(self.header)
        self.channel_row = QWidget()
        choose = QHBoxLayout(self.channel_row)
        choose.setContentsMargins(0, 0, 0, 0)
        text = QLabel("Show")
        choose.addWidget(text)
        self.channel = QComboBox()
        self.channel.setAccessibleName("Picture shown")
        self.channel.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.channel.setMinimumContentsLength(12)
        self.channel.activated.connect(self._channel_chosen)
        text.setBuddy(self.channel)
        choose.addWidget(self.channel, 1)
        choose.addWidget(HelpButton("channel"))
        column.addWidget(self.channel_row)
        self.badges = QWidget()
        row = FlowLayout(self.badges)
        self.stale_badge = self._badge(row, "Previous settings", "stale", "warning")
        self.compressed_badge = self._badge(row, "Brightness compressed (display)", "compress")
        self.log_badge = self._badge(row, "Log-scaled", "log_scaled")
        self.beam_badge = self._badge(row, "Central beam hidden", "central_beam_hidden")
        column.addWidget(self.badges)
        self.warning = role_label(role="warning")
        column.addWidget(self.warning)

    @staticmethod
    def _badge(row, text, help_key, role="badge"):
        holder = QWidget()
        layout = QHBoxLayout(holder)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        holder.label = role_label(text, role)
        holder.label.setWordWrap(False)
        layout.addWidget(holder.label)
        layout.addWidget(HelpButton(help_key))
        row.addWidget(holder)
        return holder

    def _build_image(self, column):
        tools = QWidget()
        row = FlowLayout(tools)
        self.canvas = ImageCanvas()
        self.canvas.setMinimumHeight(240)
        self.canvas.setAccessibleName("Simulated image")
        self.measure_button = button(
            "Measure", self._measure_toggled, "Drag a line to read its length.", True, "Measure distance"
        )
        self.colormap = QComboBox()
        self.colormap.setAccessibleName("Colours")
        self.colormap.setToolTip("Colours used to display the image. The result does not change.")
        for key, label in COLORMAPS:
            self.colormap.addItem(label, key)
        self.colormap.currentIndexChanged.connect(self._colormap_changed)
        for widget in (
            button("Fit", self._fit, "Show the whole image."),
            button("1:1", self._actual_size, "One image pixel per screen pixel.", name="Actual size"),
            button("−", self._zoom_out, "Zoom out. The mouse wheel also zooms.", name="Zoom out"),
            button("+", self._zoom_in, "Zoom in. The mouse wheel also zooms.", name="Zoom in"),
            self.measure_button,
            self.colormap,
            HelpButton("measure"),
        ):
            row.addWidget(widget)
        column.addWidget(tools)
        column.addWidget(self.canvas, 1)
        self.readout = role_label()
        self.readout.setMinimumHeight(self.readout.fontMetrics().height() * 2)
        self.readout.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
        self.readout.setAccessibleName("Pixel position and value")
        self.readout.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        column.addWidget(self.readout)
        self.canvas.cursor_changed.connect(self._update_readout)
        self.canvas.line_changed.connect(self._update_readout)

    def _build_display(self, column):
        self.brightness = BrightnessControls()
        self.brightness.changed.connect(self._brightness_changed)
        column.addWidget(self.brightness)
        self.contrast = ContrastControls()
        self.contrast.changed.connect(self._contrast_changed)
        column.addWidget(self.contrast)

    def _build_history(self, column):
        self.history = QListWidget()
        self.history.setAccessibleName("Earlier results")
        self.history.setFlow(QListView.Flow.LeftToRight)
        self.history.setWrapping(False)
        self.history.setViewMode(QListView.ViewMode.IconMode)
        self.history.setMovement(QListView.Movement.Static)
        self.history.setIconSize(QSize(56, 56))
        self.history.setSpacing(2)
        self.history.setUniformItemSizes(True)
        self.history.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.history.setHorizontalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)
        self.history.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.history.setFixedHeight(56 + 2 * self.history.fontMetrics().height() + 28)
        self.history.currentRowChanged.connect(self._history_selected)
        column.addWidget(self.history)

    def _build_actions(self, column):
        actions = QWidget()
        row = FlowLayout(actions)
        self.use_button = button(
            "Use these settings",
            self._use_settings,
            "Copies this result's specimen, orientation and settings into the current setup.",
        )
        self.compare_button = button(
            "Compare with experiment…", self.compare_current, "Open your own image next to this simulation."
        )
        self.export_button = button("Export…", self.export_current, "Save the image, settings or specimen.")
        self.remove_button = button("Remove", self.remove_current, "Removes this result from the history.")
        for widget in (self.use_button, self.compare_button, self.export_button, self.remove_button):
            row.addWidget(widget)
        column.addWidget(actions)

    def _build_details(self, column):
        self.details_button = QToolButton()
        self.details_button.setText("Details")
        self.details_button.setCheckable(True)
        self.details_button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.details_button.setArrowType(Qt.ArrowType.RightArrow)
        self.details_button.toggled.connect(self._details_toggled)
        column.addWidget(self.details_button)
        self.details = QWidget()
        box = QVBoxLayout(self.details)
        box.setContentsMargins(0, 0, 0, 0)
        self.table = QTableWidget(0, 2)
        self.table.setAccessibleName("Settings of this result")
        self.table.setHorizontalHeaderLabels(["Setting", "Value"])
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setShowGrid(False)
        self.table.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.table.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.table.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        self.table.horizontalHeader().sectionResized.connect(self._fit_table)
        box.addWidget(self.table)
        row = FlowLayout()
        row.addWidget(
            button(
                "Copy all metadata",
                self._copy_metadata,
                "Copies every recorded setting and engine detail as JSON text.",
            )
        )
        thickness = QWidget()
        pair = QHBoxLayout(thickness)
        pair.setContentsMargins(0, 0, 0, 0)
        pair.addWidget(role_label("About thickness", "muted"))
        pair.addWidget(HelpButton("thickness"))
        row.addWidget(thickness)
        box.addLayout(row)
        self.details.hide()
        column.addWidget(self.details)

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
        self.history.currentItem().setIcon(self._icon(self._current))

    @guarded
    def _channel_chosen(self, index):
        self.show_channel(self.channel.itemData(index))

    def _contrast_key(self, result):
        name = self.channel_of(result)
        return result.request.request_id + (f"|{name}" if name else "")

    def add_result(self, result, select=True):
        self._results.append(result)
        self._add_history_item(result)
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
        row = next(i for i, r in enumerate(self._results) if r is self._current)
        del self._results[row]
        self._current = None
        self._rebuild_history()
        self._select(min(row, len(self._results) - 1))
        self.results_changed.emit()
        self.message.emit("Result removed.")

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
        dialog = ExportDialog(self.shown, self.canvas, self)
        dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dialog.accepted.connect(
            lambda: self.message.emit(
                f"Saved {', '.join(path.name for path in dialog.saved)} in {dialog.saved[0].parent}"
                if dialog.saved
                else "Nothing was saved."
            )
        )
        self._keep(dialog)
        dialog.open()

    @guarded
    def compare_current(self):
        if self._current is None:
            return
        from .compare_view import CompareView

        dialog = CompareView(self.shown, self, brightness=self.brightness.state)
        dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self._keep(dialog)
        dialog.show()

    def _keep(self, dialog):
        self._dialogs.append(dialog)
        dialog.destroyed.connect(lambda: self._dialogs.remove(dialog) if dialog in self._dialogs else None)

    def set_theme(self, theme):
        self.canvas.set_theme(theme)

    def display_state(self):
        """Presentation choices only, JSON-safe, for project files."""
        known = {result.request.request_id for result in self._results}
        return {
            "selected": self._current.request.request_id if self._current else None,
            "colormap": self.colormap.currentData(),
            "details_open": self.details_button.isChecked(),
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

        saved = state.get("compress_brightness")
        saved = saved if isinstance(saved, dict) else {}
        for key, name in ((False, "linear_results"), (True, "log_scaled_results")):
            value = pair(saved.get(name))
            if value:
                self._brightness[key] = (bool(value[0]), min(12.0, max(1.0, float(value[1]))))
        contrast = state.get("contrast")
        for key, value in (contrast if isinstance(contrast, dict) else {}).items():
            if pair(value) and value[0] < value[1]:
                self._contrast[str(key)] = (float(value[0]), float(value[1]))
        channels = state.get("channels")
        for key, name in (channels if isinstance(channels, dict) else {}).items():
            self._channels[str(key)] = str(name)
        index = self.colormap.findData(state.get("colormap"))
        if index >= 0:
            self.colormap.setCurrentIndex(index)
        self.details_button.setChecked(bool(state.get("details_open", self.details_button.isChecked())))
        self._rebuild_history()
        ids = [result.request.request_id for result in self._results]
        selected = state.get("selected")
        self._select(ids.index(selected) if selected in ids else len(ids) - 1)

    # -- history -----------------------------------------------------------
    def _icon(self, result):
        on, decades = self._brightness[is_log_scaled(result)]
        result = self.picture(result)
        diffraction = result.is_reciprocal
        image = compress_brightness(result.image, decades) if diffraction and on else result.image
        pixmap = QPixmap.fromImage(thumbnail(image, result.pixel_size, 56, diffraction))
        icon = QIcon(pixmap)
        icon.addPixmap(pixmap, QIcon.Mode.Selected)  # otherwise Qt tints the selected image
        return icon

    def _add_history_item(self, result):
        number = self.history.count() + 1
        item = QListWidgetItem(self._icon(result), short_caption(result, number))
        item.setSizeHint(QSize(76, 56 + 2 * self.history.fontMetrics().height() + 12))
        item.setTextAlignment(Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignTop)
        tip = result.request.label or header_text(result)
        item.setToolTip(tip)
        item.setData(Qt.ItemDataRole.AccessibleTextRole, f"Result {number}, {MODE_LABELS[result.request.mode]}, {tip}")
        self.history.addItem(item)

    def _rebuild_history(self):
        blocked = self.history.blockSignals(True)
        self.history.clear()
        for result in self._results:
            self._add_history_item(result)
        self.history.blockSignals(blocked)

    def _select(self, row):
        self._current = self._results[row] if 0 <= row < len(self._results) else None
        blocked = self.history.blockSignals(True)
        self.history.setCurrentRow(row if self._current is not None else -1)
        self.history.blockSignals(blocked)
        if self._current is not None:
            self.history.scrollToItem(self.history.item(row))
        self._show_current()

    @guarded
    def _history_selected(self, row):
        if 0 <= row < len(self._results):
            self._select(row)

    # -- display -----------------------------------------------------------
    def _show_current(self):
        result = self._current
        self.empty.setVisible(result is None)
        self.content.setVisible(result is not None)
        if result is None:
            self.canvas.clear()
            return
        picture = self.shown
        diffraction = picture.is_reciprocal
        number = next(i for i, item in enumerate(self._results, 1) if item is result)
        name = f": {result.request.label}" if result.request.label else ""
        self.title.setText(f"Result {number}  ·  {MODE_LABELS[result.request.mode]}{name}")
        self.header.setText(header_text(result))
        self.warning.setText("\n".join(result.warnings))
        self.warning.setVisible(bool(result.warnings))
        self.log_badge.setVisible(is_log_scaled(result))
        self.beam_badge.setVisible(diffraction and not picture.channel and bool(result.metadata.get("block_direct")))
        self.channel.clear()
        if result.request.mode in ("tem", "diffraction"):
            self.channel.addItem("Standard picture", STANDARD_PICTURE)
        for item in result.channels:
            self.channel.addItem(item.name, item.name)
        self.channel.setCurrentIndex(max(0, self.channel.findData(picture.channel)))
        self.channel_row.setVisible(self.channel.count() > 1)
        self.brightness.setVisible(diffraction)
        self.brightness.set_state(*self._brightness[is_log_scaled(result)])
        self._refresh_image(new_result=True)
        self._update_stale()
        self._fill_details()

    def _refresh_image(self, new_result=False):
        """Redraw the current result through brightness compression and contrast."""
        result = self.shown
        diffraction = result.is_reciprocal
        display = self.brightness.apply(result.image) if diffraction else result.image
        self.canvas.set_image(
            result.named(result.channel).array if result.channel else result.image,
            result.pixel_size,
            result.unit,
            display=display,
            calibration=DiffractionCalibration.from_result(result) if diffraction else None,
            peaks=diffraction,
            keep_view=True,
        )
        self._loading = True  # limits set here are not a choice made by the user
        try:
            self.contrast.set_data(
                display,
                "diffraction" if diffraction else "tem",
                self._contrast.get(self._contrast_key(self._current)),
                (0.0, 1.0),
            )
        finally:
            self._loading = False
        self.compressed_badge.setVisible(diffraction and self.brightness.state[0])
        self._update_badge_row()
        self._update_readout()

    def _update_badge_row(self):
        self.badges.setVisible(
            any(
                not badge.isHidden()
                for badge in (self.stale_badge, self.compressed_badge, self.log_badge, self.beam_badge)
            )
        )
        self.badges.updateGeometry()

    def _update_stale(self):
        changed = self.stale_inputs()
        self.stale_badge.setVisible(bool(changed))
        if changed:
            text = f"Changed since this result: {', '.join(changed)}. Simulate again to update it."
            self.stale_badge.label.setToolTip(text)
            self.stale_badge.label.setAccessibleDescription(text)
        self._update_badge_row()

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
                self.history.item(row).setIcon(self._icon(result))

    @guarded
    def _colormap_changed(self):
        self.canvas.set_colormap(self.colormap.currentData())

    @guarded
    def _measure_toggled(self, on):
        self.canvas.set_tool("measure" if on else "pan")
        if not on:
            self.canvas.set_line(None)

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

    @guarded
    def _update_readout(self):
        parts = [self.canvas.readout()]
        if self.canvas.line is not None:
            parts.append(f"Distance {self.canvas.line_text()}")
        text = "\n".join(part for part in parts if part)
        channel = self.shown.channel if self._current is not None else ""
        quantity = self.shown.named(channel).quantity if channel else ""
        meaning = f"({quantity})" if quantity else "(as the script gives it)" if channel else "(0 darkest, 1 brightest)"
        self.readout.setText(
            f"{text} {meaning}"
            if parts[0] and channel
            else text or (f"Point at the image, or use the arrow keys on it, to read position and value {meaning}.")
        )

    # -- details and actions -----------------------------------------------
    @guarded
    def _details_toggled(self, on):
        self.details_button.setArrowType(Qt.ArrowType.DownArrow if on else Qt.ArrowType.RightArrow)
        self.details.setVisible(on)
        self._fit_table()

    def _fill_details(self):
        rows = detail_rows(self.shown)
        self.use_button.setEnabled(self._current.request.mode != SCRIPT_MODE)
        self.table.setRowCount(len(rows))
        for index, pair in enumerate(rows):
            for column, text in enumerate(pair):
                self.table.setItem(index, column, QTableWidgetItem(text))
        self._fit_table()

    @guarded
    def _fit_table(self):
        self.table.resizeRowsToContents()
        self.table.setFixedHeight(
            self.table.horizontalHeader().sizeHint().height()
            + self.table.verticalHeader().length()
            + 2 * self.table.frameWidth()
            + 2
        )

    @guarded
    def _copy_metadata(self):
        QGuiApplication.clipboard().setText(json.dumps(result_record(self._current), indent=2))
        self.message.emit("All settings and engine details were copied.")

    @guarded
    def _use_settings(self):
        if self._current is not None:
            self.use_settings_requested.emit(self._current.request)
