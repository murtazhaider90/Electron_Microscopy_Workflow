"""Specimen half of the main window: 3D view, toolbars, readouts and actions.

The view matrix of ``model.view`` is the only orientation there is. Everything
on screen is ``positions @ axes`` and the same matrix is handed to the
simulation. Zoom, pan and pivot change the display only.
"""

import os
from copy import deepcopy

import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from PySide6.QtCore import QEvent, QSize, Qt, QTimer, Signal
from PySide6.QtWidgets import QFileDialog, QToolBar, QVBoxLayout, QWidget

from ..core.errors import WorkbenchError
from ..core.models import BOUNDARY_LABELS, SpecimenSnapshot, boundary_kind, stored_results
from ..core.specimen_tools import fit_tilt_safe_box, fixed_mask, types_name_no_elements
from ..orientation import nearest_zone_axis
from ..specimen import model as recipes
from ..specimen.model import Specimen
from ..specimen.widget import MAX_BOND_ATOMS, SpecimenCanvas
from . import specimen_dialogs as dialogs
from .boundary import guarded
from .flow_layout import FlowLayout
from .frame_bar import FrameBar
from .help import FieldLabel, HelpButton, attach_help
from .specimen_actions import MODE_HINTS, QUICK_ZONES, enabled_actions, make_actions, zone_key
from .specimen_dialogs import miller, plural
from .specimen_files import OPEN_FILTER, SAVE_FILTERS, VIEW_KEY, prepared, read_structures, save_atoms
from .theme import COLORS
from .widgets import GAP, ElidedLabel, NumberField, name_buttons


class SpecimenView(QWidget):
    """See the module docstring. The main window uses the public methods only."""

    physics_changed = Signal()  # atoms, cell, boundaries or the view matrix changed
    document_replaced = Signal()  # Build or Import started a new specimen
    message = Signal(str)
    notice_changed = Signal(str)  # lasting remark about the specimen, or empty

    def __init__(self, parent=None):
        super().__init__(parent)
        self.source = ""
        self.document_id = 0  # counts specimens, not edits
        self.confirm_replace = None  # callable; False keeps the current specimen
        self.error_box, self.notice_text = None, ""
        self.frames, self.frame_index = [], 0  # structures of a file that holds several
        self._frames_ready = set()
        self.model = Specimen()
        self.canvas = SpecimenCanvas(self.model)
        self.canvas.auto_fit = True
        self.canvas.empty_text = "Open or build a specimen"
        self.canvas.beam_note = ""  # the line above the picture says it
        self.canvas.setToolTip("")
        self.canvas.setAccessibleName("Specimen, seen along the beam")
        self.canvas.setMinimumSize(180, 140)
        self.actions = make_actions(self)
        self._build()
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
    def _build(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        top = QWidget()
        flow = FlowLayout(top, spacing=GAP)
        self.toolbar, self.orientation_bar = QToolBar("Specimen view"), QToolBar("Orientation")
        for bar in (self.toolbar, self.orientation_bar):
            bar.setIconSize(QSize(18, 18))
            flow.addWidget(bar)
        for key in (
            "orient",
            "select",
            "pan",
            None,
            "fit",
            "show_bonds",
            "show_cell",
            None,
            "zone_axis",
            "reset_orientation",
        ):
            self.toolbar.addSeparator() if key is None else self.toolbar.addAction(self.actions[key])
        for key in ("left", "right", "up", "down", "anticlockwise", "clockwise"):
            self.orientation_bar.addAction(self.actions[f"tilt_{key}"])
        self.step = NumberField(5, 0.01, 180, 2, 1, "°")
        self.step.setAccessibleName("Tilt step")
        self.step.setButtonSymbols(NumberField.ButtonSymbols.NoButtons)
        self.step.setFixedWidth(self.fontMetrics().horizontalAdvance("180.00 °") + 14)
        attach_help(self.step, "tilt_step")
        self.orientation_bar.addWidget(self.step)
        for uvw in QUICK_ZONES:
            self.orientation_bar.addAction(self.actions[zone_key(uvw)])
        self.toolbar.addWidget(HelpButton("orientation"))
        for bar in (self.toolbar, self.orientation_bar):
            name_buttons(bar)
        # The picture beside it gives way first; no command may hide behind a >> button.
        self.orientation_bar.setMinimumWidth(self.orientation_bar.sizeHint().width())
        layout.addWidget(top)
        self.zone_label = FieldLabel("", key="nearest_zone")
        self.zone_label.setObjectName("heading")
        self.zone_label.setWordWrap(False)
        self.zone_label.setContentsMargins(GAP, 0, GAP, 0)
        self.zone_label.setMinimumWidth(1)
        layout.addWidget(self.zone_label)
        layout.addWidget(self.canvas, 1)
        self.frame_bar = FrameBar()
        self.frame_bar.requested.connect(self.show_frame)
        layout.addWidget(self.frame_bar)
        self.beam_label, self.hint_label = ElidedLabel(role="muted"), ElidedLabel(role="muted")
        self.beam_label.setAccessibleName("Selection and beam direction")
        self.hint_label.setAccessibleName("What the mouse does")
        for line in (self.beam_label, self.hint_label):
            line.setContentsMargins(GAP, 0, GAP, 0)
            layout.addWidget(line)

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
        some, lattice = len(a) > 0, model.crystal_cell() is not None
        for key, value in enabled_actions(model).items():
            self.actions[key].setEnabled(bool(value))
        for key, name in (("undo", model.undo_label), ("redo", model.redo_label)):
            self.actions[key].setText(f"{key.capitalize()} {name.lower()}" if name else key.capitalize())
        reason = "" if lattice or not some else ("Zone axes need a crystal lattice, and this specimen has none.")
        for uvw in QUICK_ZONES:
            self.actions[zone_key(uvw)].setToolTip(reason or f"View along the {miller(uvw)} zone axis")
        self.actions["zone_axis"].setToolTip(reason or "Choose a zone axis")
        self.step.setEnabled(some)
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
        self.zone_label.setText(zone or ("Viewed along the beam" if some else ""))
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
        self.beam_label.setText("  ·  ".join(parts) if some else "")
        self.canvas.setAccessibleDescription(
            self.summary().replace("\n", ". ") + (f". {self.beam_label.text()}. {zone}" if some else "")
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

    def facts(self):
        """``(formula and atom count, boundaries, cell)`` for the status bar; empty texts without atoms."""
        a = self.model.structure
        if not len(a):
            return "", "", ""
        formula = a.symbols.formula
        if a.pbc.any():  # a repeating cell has no size of its own, a molecule does
            formula = formula.reduce()[0]
        size = " × ".join(f"{v:.4g}" for v in a.cell.lengths()) + " Å" if a.cell.any() else "No box"
        return f"{formula.format('metal')}, {plural(len(a))}", BOUNDARY_LABELS[boundary_kind(a.pbc)], size

    def snapshot(self):
        source = self.source
        if self.model.edits:
            source += f" (edited: {', '.join(self.model.edits).lower()})"
        return SpecimenSnapshot.from_atoms(self.model.structure, source, self.model.revision)

    def view_axes(self):
        return self.model.view.axes

    def show_notice(self, text):
        """Say something lasting about this specimen, such as what a file did not contain."""
        self.notice_text = text
        self.notice_changed.emit(text)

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
            self.message.emit(f"{work.get_chemical_formula()}, {plural(len(work))}")

    def open_path(self, path):
        path = os.fspath(path)
        name = os.path.basename(path)
        frames = read_structures(path)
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
        if types_name_no_elements(atoms):
            notes.append(
                "This format numbers its atom types and names no elements, so type 1 was read as hydrogen, type 2 "
                "as helium and so on. Set the real elements with Edit → “Elements of atom types” before simulating."
            )
        atoms, more = prepared(atoms)
        notes += more
        self.set_specimen(atoms, source, axes)
        if len(frames) > 1:
            self._set_frames(path, frames, index)
        if axes is not None:
            self.orientation_source = {"orientation_source": "file"}
        if notes:
            self.show_notice(" ".join([self.notice_text, *notes]).strip())

    # -- files with several structures --------------------------------------
    def _set_frames(self, path, frames, index):
        self.frames, self.frame_index = list(frames), index
        self._frames_path, self._frames_ready = path, {index}
        self.frame_bar.set_count(len(frames))
        self.frame_bar.show_position(index)

    def _clear_frames(self):
        self.frames, self.frame_index, self._frames_ready = [], 0, set()
        self.frame_bar.set_count(0)

    @guarded
    def show_frame(self, index):
        """Show another structure of the open file, in the same orientation."""
        index = int(np.clip(index, 0, len(self.frames) - 1)) if self.frames else 0
        if not self.frames or index == self.frame_index:
            return
        self.canvas.cancel_gesture()
        self.frames[self.frame_index] = self.model.atoms  # edits stay with their frame
        atoms, notes = self.frames[index], []
        if index not in self._frames_ready:
            atoms, notes = prepared(atoms)
        view, orientation = self.model.view.axes, self.orientation_source
        selection = self.model.selection if len(atoms) == len(self.model) else set()
        self._load(atoms, f"{self._frames_path} (frame {index + 1} of {len(self.frames)})", view, same_document=True)
        self.orientation_source = orientation
        self.model.select(selection)
        self._frames_ready.add(index)
        self.frame_index = index
        self.frame_bar.show_position(index)
        if notes:
            self.show_notice(" ".join(notes))

    @guarded
    def choose_file(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open specimen", "", OPEN_FILTER)
        if path:
            self.open_path(path)

    @guarded
    def save_as(self):
        path, chosen = QFileDialog.getSaveFileName(self, "Save specimen as", "specimen.extxyz", ";;".join(SAVE_FILTERS))
        if path:
            self.save_path(path, SAVE_FILTERS.get(chosen, ".extxyz"))

    def save_path(self, path, default_suffix=".extxyz"):
        """Write a structure file. Raises :class:`WorkbenchError`; an old file stays as it was."""
        name, lost = save_atoms(self.model.atoms, self.model.view.axes, path, default_suffix)
        self.message.emit(f"Saved {name}")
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
            self.show_notice("")
            self.canvas.auto_fit = True
            self.canvas.fit()
        self.message.emit(message if changed else "Nothing to change")
        return changed

    def select(self, indices):
        self.model.select(indices)
        self.message.emit(f"{plural(len(self.model.selection))} selected")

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

    @guarded
    def build(self):
        self._replace_document(dialogs.BuildDialog)

    @guarded
    def import_database(self):
        self._replace_document(dialogs.DatabaseDialog)

    @guarded
    def edit_atoms(self):
        self._open_dialog(dialogs.AtomsDialog, needs="edit_atoms")

    @guarded
    def assign_types(self):
        self._open_dialog(dialogs.TypesDialog, needs="types")

    @guarded
    def add_atom(self):
        self._open_dialog(dialogs.AddAtomDialog)

    @guarded
    def delete_selected(self):
        count = len(self.model.selection)
        if count:
            indices = sorted(self.model.selection)

            def remove(atoms):
                del atoms[indices]

            self.commit("Delete atoms", remove, selection=(), message=f"Deleted {plural(count)}")

    @guarded
    def edit_cell(self):
        self._open_dialog(dialogs.CellDialog, needs="cell")

    @guarded
    def repeat(self):
        self._open_dialog(dialogs.RepeatDialog, needs="repeat")

    @guarded
    def supercell(self):
        self._open_dialog(dialogs.SupercellDialog, needs="supercell")

    @guarded
    def center_vacuum(self):
        self._open_dialog(dialogs.VacuumDialog, needs="vacuum")

    @guarded
    def wrap(self):
        def operation(atoms):
            before = atoms.positions.copy()
            atoms.wrap()
            if np.allclose(atoms.positions, before, atol=1e-9, rtol=0):
                atoms.positions[:] = before  # only rounding noise: not an edit

        if self.actions["wrap"].isEnabled():
            self.commit("Wrap", operation, message="Atoms wrapped into the cell")

    @guarded
    def fit_box(self):
        self._open_dialog(dialogs.FitBoxDialog, needs="fit_box")

    @guarded
    def cut_finite(self):
        self._open_dialog(dialogs.CutDialog, needs="cut")

    @guarded
    def select_all(self):
        self.select(range(len(self.model)))

    @guarded
    def select_element(self):
        self._open_dialog(dialogs.SelectElementDialog, needs="select_element")

    @guarded
    def select_invert(self):
        self.select(set(range(len(self.model))) - self.model.selection)

    @guarded
    def select_fixed(self):
        self.select(np.flatnonzero(fixed_mask(self.model.structure)))

    @guarded
    def rotate_atoms(self):
        self._open_dialog(dialogs.RotateAtomsDialog, needs="rotate_atoms")

    @guarded
    def set_fixed(self, fixed):
        self.canvas.cancel_gesture()
        if self.model.selection:
            self.model.set_fixed(fixed)
            self.message.emit(f"{'Fixed' if fixed else 'Released'} {plural(len(self.model.selection))}")

    @guarded
    def undo(self):
        self._step(self.model.undo, self.model.undo_label, "Undid")

    @guarded
    def redo(self):
        self._step(self.model.redo, self.model.redo_label, "Redid")

    def _step(self, operation, label, verb):
        self.canvas.cancel_gesture()
        cell = self.model.structure.cell.array
        if operation():
            if self.canvas.auto_fit and not np.array_equal(cell, self.model.structure.cell.array):
                self.canvas.fit()
            self.message.emit(f"{verb} {label.lower()}")

    # -- orientation -------------------------------------------------------
    def set_orientation(self, axes, source, message="", merge=False):
        """Make ``axes`` the view matrix as one undo step."""
        self.canvas.cancel_gesture()
        if np.array_equal(axes, self.model.view.axes):
            self.model.orientation_source = dict(source)
        else:
            self.model.orient(axes, source, merge)
        self.message.emit(message)

    @guarded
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
                f"View along the normal of {miller(indices, '()')}",
            )
        else:
            self.set_orientation(
                recipes.zone_axis_view(indices, lattice),
                {"orientation_source": "zone_axis", "zone_axis_uvw": indices},
                f"View along {miller(indices)}",
            )

    @guarded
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

    @guarded
    def zone_axis_dialog(self):
        self._open_dialog(dialogs.DirectionDialog, needs="zone_axis")

    @guarded
    def plane_normal_dialog(self):
        self._open_dialog(dialogs.DirectionDialog, True, needs="plane_normal")

    @guarded
    def matrix_dialog(self):
        self._open_dialog(dialogs.MatrixDialog, needs="matrix")

    @guarded
    def reset_orientation(self):
        self.set_orientation(np.eye(3), {"orientation_source": "default"}, "View along the z axis")

    # -- display only ------------------------------------------------------
    def set_mode(self, mode):
        """``"orient"``, ``"select"`` or ``"pan"``: what the left mouse button does."""
        self.canvas.set_mode(mode)
        self.actions[mode].setChecked(True)
        self.hint_label.setText(MODE_HINTS[mode])

    @guarded
    def fit(self):
        self.canvas.auto_fit = True
        self.canvas.fit()

    @guarded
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
        self.frame_bar.timer.stop()
        if self._model_changed in self.model.observers:
            self.model.observers.remove(self._model_changed)
        self.canvas.canvas.native.removeEventFilter(self)
        self.canvas.close()
        self.canvas.shutdown()
        super().closeEvent(event)
