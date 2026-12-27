"""Specimen half of the main window: 3D view, toolbar, readouts and actions.

The view matrix of ``model.view`` is the only orientation there is. Everything
on screen is ``positions @ axes`` and the same matrix is handed to the
simulation. Zoom, pan and pivot change the display only.
"""

from copy import deepcopy
import functools
import os

import numpy as np
from ase import Atoms
from ase import io as ase_io
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io.formats import UnknownFileTypeError, filetype
from PySide6.QtCore import QEvent, QSignalBlocker, QSize, Qt, QTimer, Signal
from PySide6.QtGui import QAction, QFontMetrics, QKeySequence
from PySide6.QtWidgets import (
    QButtonGroup,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QSizePolicy,
    QSlider,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..core.errors import WorkbenchError
from ..core.models import BOUNDARY_LABELS, SpecimenSnapshot, boundary_kind, stored_results
from ..particle import isolated_copy
from ..core.specimen_tools import fit_tilt_safe_box, fixed_mask, occupancy_problem
from ..orientation import nearest_zone_axis
from ..specimen import model as recipes
from ..specimen.model import Specimen
from ..specimen.widget import MAX_BOND_ATOMS, SpecimenCanvas
from . import specimen_dialogs as dialogs
from .specimen_dialogs import miller, plural
from .theme import COLORS
from .widgets import HelpButton, NumberField, attach_help, role_label, show_error

VIEW_KEY = "specimen_view_axes"  # info entry used by Specimen.save
OPEN_FILTER = (
    "Structure files (*.cif *.xyz *.extxyz *.vasp *.poscar *.pdb *.cfg *.gen *.xsf *.cube *.traj *.json "
    "*.res *.lmp *.data *.in POSCAR* CONTCAR*);;All files (*)"
)
SAVE_FILTERS = {
    "Extended XYZ, keeps cell, boundaries and view (*.extxyz)": ".extxyz",
    "CIF (*.cif)": ".cif",
    "XYZ, atoms only (*.xyz)": ".xyz",
    "VASP POSCAR (*.vasp)": ".vasp",
    "PDB (*.pdb)": ".pdb",
}
PLAY_INTERVAL_MS = 200
MAX_READBACK_ATOMS = 20_000  # a saved file is read back up to this size, to see what the format kept
IMAGE_SUFFIXES = {".png", ".jpg", ".jpeg", ".tif", ".tiff", ".bmp", ".gif", ".dm3", ".dm4"}


def lost_on_saving(atoms, saved):
    """Plain names of what ``saved``, read back from a file, no longer has."""
    lost = []
    if atoms.pbc.tolist() != saved.pbc.tolist():
        lost.append("which directions repeat")
    if atoms.cell.rank and not np.allclose(atoms.cell.cellpar(), saved.cell.cellpar(), atol=1e-2):
        lost.append("the cell")
    if fixed_mask(atoms).any() and (len(saved) != len(atoms) or fixed_mask(saved).sum() != fixed_mask(atoms).sum()):
        lost.append("fixed atoms")
    names = {
        "tags": "tags",
        "initial_magmoms": "magnetic moments",
        "initial_charges": "charges",
        "momenta": "velocities",
        "masses": "masses set by hand",
    }
    for key, values in atoms.arrays.items():
        if key not in ("numbers", "positions", "spacegroup_kinds") and np.any(values) and key not in saved.arrays:
            lost.append(names.get(key, f"“{key}”"))
    if stored_results(atoms) and not stored_results(saved):
        lost.append("stored energies and forces")
    return lost


def safe(method):
    """Show any failure as a friendly message: nothing may escape a Qt slot."""

    @functools.wraps(method)
    def wrapper(self, *args, **kwargs):
        try:
            return method(self, *args, **kwargs)
        except Exception as exc:
            self.error_box = show_error(self, exc, "Specimen")
            return None

    return wrapper


class ElidedLabel(QLabel):
    """Single line that shortens with … and keeps the full text as tooltip."""

    def __init__(self):
        super().__init__()
        self.setObjectName("muted")
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self._full = ""

    def set_full(self, text):
        self._full = text
        self.setToolTip(text)
        self.setAccessibleName(text)
        self._elide()

    def full_text(self):
        return self._full

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._elide()

    def _elide(self):
        self.setText(QFontMetrics(self.font()).elidedText(self._full, Qt.TextElideMode.ElideRight, self.width() - 2))


class SpecimenView(QWidget):
    """See the module docstring. The main window uses the public methods only."""

    physics_changed = Signal()  # atoms, cell, boundaries or the view matrix changed
    document_replaced = Signal()  # Build or Import started a new specimen
    message = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.source = ""
        self.document_id = 0  # counts specimens, not edits
        self.confirm_replace = None  # callable; False keeps the current specimen
        self.error_box = None
        self.frames, self.frame_index = [], 0  # structures of a file that holds several
        self._frames_ready = set()
        self.model = Specimen()
        self.canvas = SpecimenCanvas(self.model)
        self.canvas.auto_fit = True
        self.canvas.empty_text = "Open or build a specimen"
        self.canvas.setToolTip("")
        self.canvas.setAccessibleName("Specimen, seen along the beam")
        self._make_actions()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(5)
        layout.addWidget(self._make_notice())
        layout.addLayout(self._make_mode_row())
        layout.addLayout(self._make_tilt_row())
        layout.addWidget(self.canvas, 1)
        layout.addWidget(self._make_frame_bar())
        layout.addLayout(self._make_status_row())
        self._readout_timer = QTimer(self, singleShot=True, interval=60)
        self._readout_timer.timeout.connect(self._update_readout)
        self.canvas.orientation_moved.connect(self._orientation_moving)
        self.canvas.canvas.native.installEventFilter(self)
        self._physics_key = self._key()
        self.model.observers.append(self._model_changed)
        self.set_mode("orient")
        self.set_theme("light")
        self._refresh_state()

    # -- construction ------------------------------------------------------
    def _make_actions(self):
        self.actions = {}

        def add(key, text, slot, shortcut=None, canvas_only=False, tip="", checkable=False):
            action = QAction(text, self)
            action.setToolTip(tip or text.replace("…", ""))
            action.setStatusTip(tip)
            if checkable:
                action.setCheckable(True)
                action.setChecked(True)
                action.toggled.connect(slot)
            else:
                action.triggered.connect(lambda *_: slot())
            if shortcut:
                action.setShortcut(QKeySequence(shortcut))
            if canvas_only:  # plain keys must not interfere with typing elsewhere
                action.setShortcutContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
                self.canvas.addAction(action)
            else:
                self.addAction(action)
            self.actions[key] = action

        add("open", "Open specimen…", self.choose_file, "Ctrl+O")
        add("save_as", "Save specimen as…", self.save_as)
        add("build", "Build specimen…", self.build)
        add("import_2d", "Import 2D material…", self.import_database)
        add("undo", "Undo", self.undo, "Ctrl+Z")
        add("redo", "Redo", self.redo, "Ctrl+Shift+Z")
        add("select_all", "Select all atoms", self.select_all, "Ctrl+A", canvas_only=True)
        add("select_element", "Select by element…", self.select_element)
        add("select_invert", "Invert selection", self.select_invert, tip="Select every atom that is not selected.")
        add("select_fixed", "Select fixed atoms", self.select_fixed)
        add("add_atom", "Add atom…", self.add_atom)
        add("edit_atoms", "Edit atoms…", self.edit_atoms)
        add("delete", "Delete selected atoms", self.delete_selected, "Delete", canvas_only=True)
        add("rotate_atoms", "Rotate selected atoms…", self.rotate_atoms)
        add(
            "fix_atoms",
            "Fix selected atoms",
            lambda: self.set_fixed(True),
            tip="Hold these atoms in place when a script relaxes the structure. Marked with a cross. "
            "Images are not affected.",
        )
        add("release_atoms", "Release selected atoms", lambda: self.set_fixed(False))
        add("cell", "Cell and boundaries…", self.edit_cell)
        add("repeat", "Repeat cell…", self.repeat)
        add("supercell", "Supercell…", self.supercell)
        add("vacuum", "Centre and vacuum…", self.center_vacuum)
        add("wrap", "Wrap into cell", self.wrap)
        add("fit_box", "Fit box for any tilt…", self.fit_box)
        add("cut", "Cut finite specimen…", self.cut_finite)
        add("zone_axis", "Zone axis…", self.zone_axis_dialog)
        add("plane_normal", "Plane normal…", self.plane_normal_dialog)
        add("matrix", "Exact view matrix…", self.matrix_dialog)
        add(
            "fit",
            "Fit to view",
            self.fit,
            "F",
            canvas_only=True,
            tip="Show the whole specimen. The orientation does not change.",
        )
        add(
            "reset_orientation", "Reset orientation", self.reset_orientation, tip="Return to the view along the z axis."
        )
        add(
            "show_bonds",
            "Show bonds",
            lambda on: self._display_option("show_bonds", on),
            checkable=True,
            tip="Lines between neighbouring atoms, judged by distance. Off at first for metals, where they hide the atoms.",
        )
        add("show_cell", "Show cell", lambda on: self._display_option("show_cell", on), checkable=True)

    def _make_notice(self):
        self.notice = QFrame()
        row = QHBoxLayout(self.notice)
        row.setContentsMargins(0, 0, 0, 0)
        self.notice_label = role_label("", "warning")
        close = QToolButton(text="Dismiss")
        close.clicked.connect(self.notice.hide)
        row.addWidget(self.notice_label, 1)
        row.addWidget(close)
        self.notice.hide()
        return self.notice

    def _tool(self, text, slot=None, tip="", name="", checkable=False):
        button = QToolButton(text=text)
        button.setToolTip(tip)
        button.setAccessibleName(name or text)
        button.setAccessibleDescription(tip)
        button.setCheckable(checkable)
        button.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        if slot:
            button.clicked.connect(lambda *_: slot())
        return button

    def _action_tool(self, key, text):
        """Button mirroring an action, so its enabled state follows along."""
        action = self.actions[key]
        button = self._tool(text, action.trigger, action.toolTip(), action.text())
        action.enabledChanged.connect(button.setEnabled)
        return button

    def _make_mode_row(self):
        row = QHBoxLayout()
        row.setSpacing(3)
        self.mode_group = QButtonGroup(self)
        self.mode_buttons = {}
        for mode, text, tip in (
            ("orient", "Orient", "Drag to turn the specimen. The view you see is simulated."),
            ("select", "Select", "Click an atom, or drag a rectangle. Hold Ctrl to add to the selection."),
            ("pan", "Pan", "Drag to move the picture. The orientation does not change."),
        ):
            button = self._tool(text, functools.partial(self.set_mode, mode), tip, checkable=True)
            button.setStyleSheet("padding: 4px 5px;")
            self.mode_group.addButton(button)
            self.mode_buttons[mode] = button
            row.addWidget(button)
        row.addSpacing(4)
        # Compact padding keeps the row within 420 px with wider fonts (DejaVu).
        for key, text in (("fit", "Fit"), ("reset_orientation", "Reset"), (None, None), ("zone_axis", "Zone axis…")):
            if key is None:
                row.addStretch(1)
                continue
            button = self._action_tool(key, text)
            button.setStyleSheet("padding: 4px 5px;")
            row.addWidget(button)
        row.addWidget(HelpButton("orientation"))
        return row

    def _make_tilt_row(self):
        row = QHBoxLayout()
        row.setSpacing(1)
        self.tilt_buttons = {}
        for key, text, name in (
            ("left", "←", "Tilt left"),
            ("right", "→", "Tilt right"),
            ("up", "↑", "Tilt up"),
            ("down", "↓", "Tilt down"),
            ("anticlockwise", "↺", "Roll anticlockwise"),
            ("clockwise", "↻", "Roll clockwise"),
        ):
            tip = (
                f"{name} by the step."
                if "Roll" in name
                else f"{name} by the step: the side facing you moves {key}. Arrow keys do the same in the picture."
            )
            button = self._tool(text, functools.partial(self.tilt, key), tip, name)
            button.setFixedWidth(28)
            button.setStyleSheet("padding: 4px 0;")
            self.tilt_buttons[key] = button
            row.addWidget(button)
        self.step = NumberField(5, 0.01, 180, 2, 1, "°")
        self.step.setAccessibleName("Tilt step")
        self.step.setButtonSymbols(NumberField.ButtonSymbols.NoButtons)
        self.step.setFixedWidth(57)
        attach_help(self.step, "tilt_step")
        row.addWidget(self.step)
        row.addStretch(1)
        self.zone_buttons = {}
        for uvw in ((0, 0, 1), (1, 1, 0), (1, 1, 1)):
            button = self._tool(
                miller(uvw).replace(" ", ""),
                functools.partial(self.align, uvw),
                f"View along the {miller(uvw)} zone axis.",
                f"Zone axis {miller(uvw)}",
            )
            button.setStyleSheet("padding: 4px 4px;")
            self.actions["zone_axis"].enabledChanged.connect(button.setEnabled)
            self.zone_buttons[uvw] = button
            row.addWidget(button)
        return row

    def _make_frame_bar(self):
        """First-to-last control for files with several structures. Hidden otherwise."""
        self.frame_bar = QWidget()
        row = QHBoxLayout(self.frame_bar)
        row.setContentsMargins(0, 0, 6, 0)
        row.setSpacing(3)
        self.previous_frame = self._tool(
            "◀", lambda: self.show_frame(self.frame_index - 1), "Previous frame.", "Previous frame"
        )
        self.next_frame = self._tool("▶", lambda: self.show_frame(self.frame_index + 1), "Next frame.", "Next frame")
        self.play_button = self._tool("Play", self.toggle_play, "Show the frames one after another.")
        self.frame_slider = QSlider(Qt.Orientation.Horizontal)
        self.frame_slider.setAccessibleName("Frame")
        self.frame_slider.setToolTip(
            "Edits stay with their frame until another file is opened. Undo covers the "
            "frame shown. A project stores the frame shown."
        )
        self.frame_slider.valueChanged.connect(self._slider_moved)
        self.frame_label = QLabel()
        for widget in (self.previous_frame, self.next_frame, self.play_button):
            row.addWidget(widget)
        row.addWidget(self.frame_slider, 1)
        row.addWidget(self.frame_label)
        self.play_timer = QTimer(self, interval=PLAY_INTERVAL_MS)
        self.play_timer.timeout.connect(self._play_step)
        self.frame_bar.hide()
        return self.frame_bar

    def _make_status_row(self):
        row = QHBoxLayout()
        row.setSpacing(8)
        self.badge = role_label("", "badge")
        self.zone_label = QLabel()
        self.beam_label = ElidedLabel()
        row.addWidget(self.badge)
        row.addWidget(self.zone_label)
        row.addWidget(self.beam_label, 1)
        return row

    # -- state -------------------------------------------------------------
    @property
    def orientation_source(self):
        """How the current view matrix was chosen. Part of undo history."""
        return dict(self.model.orientation_source)

    @orientation_source.setter
    def orientation_source(self, value):
        self.model.orientation_source = dict(value)

    def _key(self):
        return self.model.revision, self.model.view.axes.tobytes()

    def _model_changed(self):
        self._refresh_state()
        key = self._key()
        if key != self._physics_key:
            self._physics_key = key
            self.physics_changed.emit()

    def _refresh_state(self):
        model, a = self.model, self.model.structure
        some, periodic = len(a) > 0, bool(a.pbc.any())
        lattice = model.crystal_cell() is not None
        cell = a.cell.rank == 3
        enabled = dict(
            save_as=some,
            undo=model.undo_label is not None,
            redo=model.redo_label is not None,
            select_all=some,
            select_element=some,
            select_invert=some,
            select_fixed=bool(a.constraints) and bool(fixed_mask(a).any()),
            rotate_atoms=len(model.selection) > 1,
            fix_atoms=bool(model.selection),
            release_atoms=bool(model.selection) and bool(a.constraints),
            edit_atoms=some,
            delete=bool(model.selection),
            cell=some,
            repeat=periodic and cell,
            supercell=periodic and cell,
            vacuum=some,
            wrap=periodic and cell,
            fit_box=some and not periodic,
            cut=some and periodic and cell,
            zone_axis=some and lattice,
            plane_normal=some and lattice,
            matrix=some,
            fit=some,
            reset_orientation=some,
        )
        for key, value in enabled.items():
            self.actions[key].setEnabled(bool(value))
        for key, name in (("undo", model.undo_label), ("redo", model.redo_label)):
            self.actions[key].setText(f"{key.capitalize()} {name.lower()}" if name else key.capitalize())
        reason = "" if lattice or not some else ("Zone axes need a crystal lattice, and this specimen has none.")
        for uvw, button in self.zone_buttons.items():
            button.setEnabled(bool(enabled["zone_axis"]))
            button.setToolTip(reason or f"View along the {miller(uvw)} zone axis.")
        self.actions["zone_axis"].setToolTip(reason or "Choose a zone axis")
        for button in (*self.tilt_buttons.values(), self.step):
            button.setEnabled(some)
        self.badge.setVisible(some)
        self.badge.setText(BOUNDARY_LABELS[boundary_kind(a.pbc)])
        self._update_readout()

    def _orientation_moving(self):
        if not self._readout_timer.isActive():
            self._readout_timer.start()

    def zone_text(self):
        """Nearest zone axis of a repeating specimen, with the angle to it."""
        a = self.model.structure
        if not len(a) or not a.pbc.any() or a.cell.rank != 3:
            return ""
        beam = self.model.view.axes[:, 2]
        uvw, angle = nearest_zone_axis(beam, a.cell.array)
        if np.dot(np.asarray(uvw) @ a.cell.array, beam) < 0:  # the search ignores sign
            uvw = tuple(-i for i in uvw)
        if angle < 0.005:
            return f"Zone axis {miller(uvw)}"
        return f"Near {miller(uvw)}, {angle:.2f}° off"

    def _update_readout(self):
        some = len(self.model) > 0
        zone = self.zone_text()
        self.zone_label.setVisible(bool(zone))
        self.zone_label.setText(zone)
        beam = self.model.view.axes[:, 2] + 0.0
        parts = []
        count = len(self.model.selection)
        if 1 <= count <= 4:
            parts.append(recipes.measure(self.model.structure, self.model.selection_order))
        elif count:
            parts.append(f"{count:,} selected")
        if self.canvas.bonds_hidden():
            parts.append(f"Bonds hidden above {MAX_BOND_ATOMS:,} atoms")
        parts.append("Beam ({:.3f}, {:.3f}, {:.3f})".format(*np.where(np.abs(beam) < 5e-4, 0, beam)))
        self.beam_label.set_full(" · ".join(parts) if some else "")
        self.canvas.setAccessibleDescription(
            self.summary().replace("\n", ". ") + (f". {self.beam_label.full_text()}. {zone}" if some else "")
        )

    def summary(self):
        a = self.model.structure
        if not len(a):
            return "No specimen"
        lines = [f"{a.get_chemical_formula()}, {plural(len(a))}", BOUNDARY_LABELS[boundary_kind(a.pbc)]]
        if a.cell.any():
            lines.append(("Cell " if a.pbc.any() else "Box ") + dialogs.cell_text(a.cell))
        else:
            lines.append("No calculation box")
        energy = stored_results(a).get("energy")
        if energy is not None:
            lines.append(f"Energy stored in the file: {energy:.4f} eV")
        return "\n".join(lines)

    def snapshot(self):
        source = self.source
        if self.model.edits:
            source += f" (edited: {', '.join(self.model.edits).lower()})"
        return SpecimenSnapshot.from_atoms(self.model.structure, source, self.model.revision)

    def view_axes(self):
        return self.model.view.axes

    def show_notice(self, text):
        self.notice_label.setText(text)
        self.notice.setVisible(bool(text))

    # -- documents ---------------------------------------------------------
    def set_specimen(self, atoms, source, axes=None):
        """Start a new document from a copy of ``atoms``. Clears undo history."""
        self._clear_frames()
        self._load(atoms, source, axes)

    def _load(self, atoms, source, axes=None, same_document=False):
        """``same_document`` is another frame: zoom and display options stay."""
        work = Atoms(
            atoms.numbers,
            cell=atoms.cell.array,
            pbc=atoms.pbc,
            info=deepcopy(atoms.info),
            celldisp=atoms.get_celldisp(),
            constraint=deepcopy(atoms.constraints),
        )
        for name, values in atoms.arrays.items():
            if name != "numbers":
                work.set_array(name, np.array(values))
        results = stored_results(atoms)
        if results:
            work.calc = SinglePointCalculator(
                work, **{k: np.array(v) if isinstance(v, list) else v for k, v in results.items()}
            )
        work.info.pop(VIEW_KEY, None)
        if not (np.isfinite(work.positions).all() and np.isfinite(work.cell.array).all()):
            raise WorkbenchError(
                "bad_structure",
                "This specimen contains positions that are not valid numbers.",
                "Check the file, or choose another one.",
            )
        if axes is not None:
            axes = recipes.validated_axes(axes)
        notes = []
        if len(work) and not work.pbc.any() and abs(np.linalg.det(work.cell.array)) < 1e-6:
            work = fit_tilt_safe_box(work)
            notes.append(
                f"This finite specimen had no calculation box. A cube of {work.cell.lengths()[0]:.1f} Å was "
                "added, with 5 Å of vacuum on each side. It does not make the specimen repeat."
            )
        elif len(work) and work.cell.rank < 3:
            missing = " and ".join(n for n, v in zip("abc", work.cell.array) if not v.any()) or "one direction"
            notes.append(
                f"The cell has no size along {missing}. Use “Centre and vacuum” or “Cell and boundaries” "
                "before simulating."
            )
        self.canvas.cancel_gesture()
        self.source = str(source)
        if not same_document:
            self.document_id += 1
            self.canvas.auto_fit = True
        self.show_notice(" ".join(notes))
        self.model.reset(work, axes, {"orientation_source": "default" if axes is None else "supplied"})
        if same_document:
            return
        # Neighbour lines only clutter a metal. The user can still switch them on.
        self.actions["show_bonds"].setChecked(not recipes.only_metals(work))
        self.canvas.fit()
        if len(work):
            self.message.emit(f"{work.get_chemical_formula()}, {plural(len(work))}.")

    def open_path(self, path):
        path = os.fspath(path)
        name = os.path.basename(path)
        if os.path.splitext(name)[1].lower() in IMAGE_SUFFIXES:
            raise WorkbenchError(
                "is_image",
                f"“{name}” is an image, not an atomic structure.",
                "Import it as an experimental image instead.",
            )
        advice = "Choose a structure file such as CIF, XYZ or POSCAR."
        if not os.path.isfile(path):
            raise WorkbenchError("not_found", f"“{name}” could not be found.", "Check that the file still exists.")
        try:
            frames = ase_io.read(path, index=":")
        except (UnknownFileTypeError, UnicodeDecodeError):
            raise WorkbenchError("unknown_format", f"The format of “{name}” was not recognised.", advice) from None
        except PermissionError:
            raise WorkbenchError(
                "no_permission", f"“{name}” cannot be read.", "Check that you have permission to open it."
            ) from None
        except Exception as exc:
            raise WorkbenchError(
                "open_failed",
                f"“{name}” could not be read as an atomic structure.",
                f"The file may be incomplete or damaged. {advice}",
            ) from exc
        frames = [f for f in (frames if isinstance(frames, list) else [frames]) if len(f)]
        if not frames:
            raise WorkbenchError("no_atoms", f"“{name}” contains no atoms.", advice)
        source, index = path, 0
        if len(frames) > 1:
            dialog = dialogs.FrameDialog(self, frames, name)
            if not self._run(dialog):
                return
            index = dialog.index
            source = f"{path} (frame {index + 1} of {len(frames)})"
        atoms = frames[index]
        axes, notes = atoms.info.get(VIEW_KEY), []
        if axes is not None:
            try:
                axes = recipes.validated_axes(axes)
            except (ValueError, TypeError):
                axes = None
                notes.append("The saved orientation in this file is damaged and was not used.")
        if atoms.has("type") and np.array_equal(atoms.arrays["type"], atoms.numbers):
            notes.append(
                "This format numbers its atom types and names no elements, so type 1 was read as hydrogen, "
                "type 2 as helium and so on. Set the real elements with “Edit atoms” before simulating."
            )
        atoms, prepared = self._prepared(atoms)
        notes += prepared
        self.set_specimen(atoms, source, axes)
        if len(frames) > 1:
            self._set_frames(path, frames, index)
        if axes is not None:
            self.orientation_source = {"orientation_source": "file"}
        if notes:
            shown = self.notice_label.text() if not self.notice.isHidden() else ""
            self.show_notice(" ".join([shown, *notes]).strip())

    @staticmethod
    def _prepared(atoms):
        """``(atoms, notes)``: what a file means, as far as the atoms themselves tell."""
        notes = []
        problem = occupancy_problem(atoms)
        if problem:
            notes.append(problem)
        particle = isolated_copy(atoms)
        if particle is not None:
            atoms = fit_tilt_safe_box(particle)
            notes.append(
                "This is a single particle in an empty box. The file format marks it as repeating, so that "
                "was switched off and it can be tilted to any angle. If it really repeats, change it in "
                "“Cell and boundaries”."
            )
        return atoms, notes

    # -- files with several structures --------------------------------------
    def _set_frames(self, path, frames, index):
        self.frames, self.frame_index = list(frames), index
        self._frames_path, self._frames_ready = path, {index}
        with QSignalBlocker(self.frame_slider):
            self.frame_slider.setRange(0, len(frames) - 1)
        self._update_frame_bar()
        self.frame_bar.show()

    def _clear_frames(self):
        self.play_timer.stop()
        self.frames, self.frame_index, self._frames_ready = [], 0, set()
        self.frame_bar.hide()

    def _update_frame_bar(self):
        last = len(self.frames) - 1
        with QSignalBlocker(self.frame_slider):
            self.frame_slider.setValue(self.frame_index)
        self.previous_frame.setEnabled(self.frame_index > 0)
        self.next_frame.setEnabled(self.frame_index < last)
        self.play_button.setText("Pause" if self.play_timer.isActive() else "Play")
        self.frame_label.setText(f"Frame {self.frame_index + 1} of {last + 1}")

    @safe
    def show_frame(self, index):
        """Show another structure of the open file, in the same orientation."""
        index = int(np.clip(index, 0, len(self.frames) - 1)) if self.frames else 0
        if not self.frames or index == self.frame_index:
            return
        self.canvas.cancel_gesture()
        self.frames[self.frame_index] = self.model.atoms  # edits stay with their frame
        atoms, notes = self.frames[index], []
        if index not in self._frames_ready:
            atoms, notes = self._prepared(atoms)
        view, orientation = self.model.view.axes, self.orientation_source
        selection = self.model.selection if len(atoms) == len(self.model) else set()
        self._load(atoms, f"{self._frames_path} (frame {index + 1} of {len(self.frames)})", view, same_document=True)
        self.orientation_source = orientation
        self.model.select(selection)
        self._frames_ready.add(index)
        self.frame_index = index
        self._update_frame_bar()
        if notes:
            self.show_notice(" ".join(notes))

    @safe
    def _slider_moved(self, value):
        self.show_frame(value)

    @safe
    def toggle_play(self):
        if self.play_timer.isActive():
            self.play_timer.stop()
        elif self.frames:
            if self.frame_index == len(self.frames) - 1:
                self.show_frame(0)
            self.play_timer.start()
        self._update_frame_bar()

    @safe
    def _play_step(self):
        self.show_frame(self.frame_index + 1)
        if self.frame_index >= len(self.frames) - 1:
            self.play_timer.stop()
            self._update_frame_bar()

    @safe
    def choose_file(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open specimen", "", OPEN_FILTER)
        if path:
            self.open_path(path)

    @safe
    def save_as(self):
        path, chosen = QFileDialog.getSaveFileName(self, "Save specimen as", "specimen.extxyz", ";;".join(SAVE_FILTERS))
        if path:
            self.save_path(path, SAVE_FILTERS.get(chosen, ".extxyz"))

    def save_path(self, path, default_suffix=".extxyz"):
        """Save through a temporary file, so a failure never damages an old one."""
        path = os.fspath(path)
        folder, name = os.path.split(os.path.abspath(path))
        if not os.path.splitext(name)[1] and not name.upper().startswith(("POSCAR", "CONTCAR")):
            name += default_suffix
        target = os.path.join(folder, name)
        temporary = os.path.join(folder, f".{os.getpid()}-saving-{name}")
        try:
            kind = filetype(name, read=False)
            atoms = self.model.atoms
            # Only plain data survives in files; other readers' objects do not.
            atoms.info = SpecimenSnapshot.from_atoms(atoms).info
            if kind == "extxyz" and name.lower().endswith(".extxyz"):
                atoms.info[VIEW_KEY] = self.model.view.axes.tolist()
            elif kind == "extxyz":
                kind = "xyz"
            ase_io.write(temporary, atoms, format=kind)
            lost = []
            if len(atoms) <= MAX_READBACK_ATOMS:
                try:
                    lost = lost_on_saving(atoms, ase_io.read(temporary, format=kind))
                except Exception:
                    lost = ["everything: the file could not be read back"]
            os.replace(temporary, target)
        except Exception as exc:
            if os.path.exists(temporary):
                os.remove(temporary)
            if isinstance(exc, UnknownFileTypeError):
                raise WorkbenchError(
                    "unknown_format",
                    "This file type is not supported for saving.",
                    "Use a name ending in .extxyz, .cif, .xyz, .vasp or .pdb.",
                ) from exc
            if isinstance(exc, OSError):
                raise WorkbenchError(
                    "save_failed",
                    f"“{name}” could not be saved there.",
                    "Choose another folder. Your specimen is still open.",
                ) from exc
            raise WorkbenchError(
                "save_failed",
                "This specimen could not be saved in that format.",
                "Extended XYZ (.extxyz) works for every specimen.",
            ) from exc
        self.message.emit(f"Saved {name}.")
        if lost:
            self.show_notice(
                f"“{name}” was saved, but this format cannot store {', '.join(lost)}. "
                "Extended XYZ (.extxyz) and projects (.emw) can."
            )

    # -- editing -----------------------------------------------------------
    def commit(self, label, operation, selection=None, refit=False, message=""):
        """Apply one undoable structure edit. Raises if it is not possible."""
        self.canvas.cancel_gesture()
        changed = self.model.edit(label, operation, selection)
        if changed and refit:
            self.notice.hide()
            self.canvas.auto_fit = True
            self.canvas.fit()
        self.message.emit(message if changed else "Nothing to change.")
        return changed

    def select(self, indices):
        self.model.select(indices)
        self.message.emit(f"{plural(len(self.model.selection))} selected.")

    def _run(self, dialog):
        try:
            return bool(dialog.exec())
        finally:
            dialog.deleteLater()

    def _open_dialog(self, kind, *args, needs=None):
        """Run an editing dialog, unless its action is unavailable."""
        if needs and not self.actions[needs].isEnabled():
            raise WorkbenchError(
                "unavailable",
                "This is not possible for the current specimen.",
                "Finite particles have no repeating cell, and repeating specimens need to be cut first."
                if len(self.model)
                else "Open or build a specimen first.",
            )
        self.canvas.cancel_gesture()
        self._run(kind(self, *args))

    def _replace_document(self, dialog):
        """Dialogs that start a new specimen: ask first, then announce it."""
        if self.confirm_replace is not None and not self.confirm_replace():
            return
        before = self.document_id
        self._open_dialog(dialog)
        if self.document_id != before:
            self.document_replaced.emit()

    @safe
    def build(self):
        self._replace_document(dialogs.BuildDialog)

    @safe
    def import_database(self):
        self._replace_document(dialogs.DatabaseDialog)

    @safe
    def edit_atoms(self):
        self._open_dialog(dialogs.AtomsDialog, needs="edit_atoms")

    @safe
    def add_atom(self):
        self._open_dialog(dialogs.AddAtomDialog)

    @safe
    def delete_selected(self):
        count = len(self.model.selection)
        if count:
            indices = sorted(self.model.selection)

            def remove(atoms):
                del atoms[indices]

            self.commit("Delete atoms", remove, selection=(), message=f"Deleted {plural(count)}.")

    @safe
    def edit_cell(self):
        self._open_dialog(dialogs.CellDialog, needs="cell")

    @safe
    def repeat(self):
        self._open_dialog(dialogs.RepeatDialog, needs="repeat")

    @safe
    def supercell(self):
        self._open_dialog(dialogs.SupercellDialog, needs="supercell")

    @safe
    def center_vacuum(self):
        self._open_dialog(dialogs.VacuumDialog, needs="vacuum")

    @safe
    def wrap(self):
        def operation(atoms):
            before = atoms.positions.copy()
            atoms.wrap()
            if np.allclose(atoms.positions, before, atol=1e-9, rtol=0):
                atoms.positions[:] = before  # only rounding noise: not an edit

        if self.actions["wrap"].isEnabled():
            self.commit("Wrap", operation, message="Atoms wrapped into the cell.")

    @safe
    def fit_box(self):
        self._open_dialog(dialogs.FitBoxDialog, needs="fit_box")

    @safe
    def cut_finite(self):
        self._open_dialog(dialogs.CutDialog, needs="cut")

    @safe
    def select_all(self):
        self.select(range(len(self.model)))

    @safe
    def select_element(self):
        self._open_dialog(dialogs.SelectElementDialog, needs="select_element")

    @safe
    def select_invert(self):
        self.select(set(range(len(self.model))) - self.model.selection)

    @safe
    def select_fixed(self):
        self.select(np.flatnonzero(fixed_mask(self.model.structure)))

    @safe
    def rotate_atoms(self):
        self._open_dialog(dialogs.RotateAtomsDialog, needs="rotate_atoms")

    @safe
    def set_fixed(self, fixed):
        self.canvas.cancel_gesture()
        if self.model.selection:
            self.model.set_fixed(fixed)
            self.message.emit(f"{'Fixed' if fixed else 'Released'} {plural(len(self.model.selection))}.")

    @safe
    def undo(self):
        self._step(self.model.undo, self.model.undo_label, "Undid")

    @safe
    def redo(self):
        self._step(self.model.redo, self.model.redo_label, "Redid")

    def _step(self, operation, label, verb):
        self.canvas.cancel_gesture()
        cell = self.model.structure.cell.array
        if operation():
            if self.canvas.auto_fit and not np.array_equal(cell, self.model.structure.cell.array):
                self.canvas.fit()
            self.message.emit(f"{verb} {label.lower()}.")

    # -- orientation -------------------------------------------------------
    def set_orientation(self, axes, source, message="", merge=False):
        """Make ``axes`` the view matrix as one undo step."""
        self.canvas.cancel_gesture()
        if np.array_equal(axes, self.model.view.axes):
            self.model.orientation_source = dict(source)
        else:
            self.model.orient(axes, source, merge)
        self.message.emit(message)

    @safe
    def align(self, indices, plane=False):
        """Point a zone axis, or a plane normal, along the beam."""
        lattice = self.model.crystal_cell()
        if lattice is None:
            raise WorkbenchError(
                "no_lattice",
                "Zone axes and planes need a repeating crystal.",
                "This specimen can still be tilted freely.",
            )
        indices = [int(i) for i in indices]
        if not any(indices):
            raise WorkbenchError("bad_direction", "At least one index must be different from zero.")
        if plane:
            self.set_orientation(
                recipes.plane_normal_view(indices, lattice),
                {"orientation_source": "plane_normal", "plane_hkl": indices},
                f"View along the normal of {miller(indices, '()')}.",
            )
        else:
            self.set_orientation(
                recipes.zone_axis_view(indices, lattice),
                {"orientation_source": "zone_axis", "zone_axis_uvw": indices},
                f"View along {miller(indices)}.",
            )

    @safe
    def tilt(self, direction, merge=False):
        """Turn by the step. The side facing the observer moves in ``direction``."""
        if not len(self.model):
            return
        step = np.radians(self.step.value())
        self.canvas.cancel_gesture()
        view = recipes.View()
        view.set_axes(self.model.view.axes)
        if direction in ("clockwise", "anticlockwise"):
            view.roll(step if direction == "clockwise" else -step)
        else:
            view.rotate(*{"left": (-step, 0), "right": (step, 0), "up": (0, -step), "down": (0, step)}[direction])
        self.set_orientation(view.axes, {"orientation_source": "tilt_step"}, merge=merge)

    @safe
    def zone_axis_dialog(self):
        self._open_dialog(dialogs.DirectionDialog, needs="zone_axis")

    @safe
    def plane_normal_dialog(self):
        self._open_dialog(dialogs.DirectionDialog, True, needs="plane_normal")

    @safe
    def matrix_dialog(self):
        self._open_dialog(dialogs.MatrixDialog, needs="matrix")

    @safe
    def reset_orientation(self):
        self.set_orientation(np.eye(3), {"orientation_source": "default"}, "View along the z axis.")

    # -- display only ------------------------------------------------------
    def set_mode(self, mode):
        self.canvas.set_mode(mode)
        self.mode_buttons[mode].setChecked(True)

    @safe
    def fit(self):
        self.canvas.auto_fit = True
        self.canvas.fit()

    @safe
    def _display_option(self, name, value):
        setattr(self.canvas, name, bool(value))
        self.canvas.refresh()
        self._update_readout()

    def set_theme(self, theme):
        colors = COLORS.get(theme, COLORS["light"])
        self.canvas.set_colors(colors["viewer"], colors["viewer_text"])

    # -- Qt events ---------------------------------------------------------
    def sizeHint(self):
        return QSize(640, 620)

    def eventFilter(self, watched, event):
        if event.type() == QEvent.Type.KeyPress and self._key_pressed(event):
            return True
        return super().eventFilter(watched, event)

    def _key_pressed(self, event):
        blocked = (
            Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.AltModifier | Qt.KeyboardModifier.MetaModifier
        )
        if event.modifiers() & blocked:
            return False
        key = event.key()
        directions = {Qt.Key.Key_Left: "left", Qt.Key.Key_Right: "right", Qt.Key.Key_Up: "up", Qt.Key.Key_Down: "down"}
        if key in directions:
            # Holding a key down is one gesture, hence one undo step.
            self.tilt(directions[key], merge=event.isAutoRepeat())
        elif key in (Qt.Key.Key_Plus, Qt.Key.Key_Equal, Qt.Key.Key_Minus):
            self.canvas.zoom(1 / 1.15 if key == Qt.Key.Key_Minus else 1.15)
        elif key == Qt.Key.Key_Escape and self.canvas._action:
            self.canvas.cancel_gesture()
        else:
            return False
        return True

    def closeEvent(self, event):
        self._readout_timer.stop()
        self.play_timer.stop()
        if self._model_changed in self.model.observers:
            self.model.observers.remove(self._model_changed)
        self.canvas.canvas.native.removeEventFilter(self)
        self.canvas.close()
        self.canvas.shutdown()
        super().closeEvent(event)
