"""Optional PySide6/VisPy editor; no imports from the legacy Tk GUI."""

import logging
import sys
import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets as Qt
from vispy import app, scene
from ase.data import chemical_symbols
from ase.data.colors import jmol_colors
from ..core.specimen_tools import fixed_mask, occupancy_problem
from .model import Specimen, build_specimen, change_elements, display_radii, element_number

app.use_app("pyside6")
log = logging.getLogger(__name__)

MODES = ("combined", "orient", "select", "pan")
MAX_BOND_ATOMS = 20_000  # bonds are skipped above this
MAX_POINT_PIXELS = 240  # OpenGL only guarantees point sprites up to about 255 px
DRAG_THRESHOLD = 4  # logical pixels before a click becomes a drag
AXIS_COLORS = ("#ff8a80", "#7ee2a0", "#8ab8ff")


def nice_length(target):
    """Largest of 1, 2, 5 x 10^n that is not above ``target``."""
    power = 10.0 ** np.floor(np.log10(target))
    return float(max(f * power for f in (1, 2, 5) if f * power <= target * (1 + 1e-9)))


def length_text(angstrom):
    return f"{angstrom / 10:g} nm" if angstrom >= 10 else f"{angstrom:g} Å"


class CanvasOverlay(Qt.QWidget):
    """Labels drawn over the atoms: legend, axes, scale bar, rubber band."""

    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner
        self.setAttribute(QtCore.Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.setAttribute(QtCore.Qt.WidgetAttribute.WA_NoSystemBackground)
        # Application style sheets may give every QWidget a background.
        self.setStyleSheet("background: transparent;")

    def axis_vectors(self):
        """Labels and unit vectors of the triad, in specimen coordinates."""
        a = self.owner.model.structure
        if not np.any(a.pbc):
            return "xyz", np.eye(3)
        lengths = np.linalg.norm(a.cell.array, axis=1, keepdims=True)
        return "abc", np.divide(a.cell.array, lengths, out=np.zeros((3, 3)), where=lengths > 1e-9)

    def scale_bar(self):
        """(length in Å, length in pixels) of the scale bar."""
        scale = self.owner.model.view.scale
        length = nice_length(min(130, self.width() * 0.3) / scale)
        return length, length * scale

    def paintEvent(self, event):
        painter = QtGui.QPainter(self)
        painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
        font = painter.font()
        font.setPixelSize(12)
        painter.setFont(font)
        try:
            if len(self.owner.model):
                self._legend(painter)
                self._scale(painter)
                self._triad(painter)
                self._note(painter, self.owner.beam_note)
            else:
                painter.setPen(QtGui.QColor(self.owner.text_color))
                painter.drawText(self.rect(), QtCore.Qt.AlignmentFlag.AlignCenter, self.owner.empty_text)
            band = self.owner.rubber_band()
            if band is not None:
                color = QtGui.QColor("#ffffff")
                painter.setPen(QtGui.QPen(color, 1, QtCore.Qt.PenStyle.DashLine))
                color.setAlpha(35)
                painter.setBrush(color)
                painter.drawRect(band)
        finally:
            painter.end()

    def _label(self, painter, rect, flags, text):
        """Text on a translucent plate, readable over any atom."""
        metrics = painter.fontMetrics()
        box = QtCore.QRectF(metrics.boundingRect(rect.toRect(), flags, text)).adjusted(-5, -2, 5, 2)
        plate = QtGui.QColor(self.owner.background)
        plate.setAlpha(205)
        painter.setPen(QtCore.Qt.PenStyle.NoPen)
        painter.setBrush(plate)
        painter.drawRoundedRect(box, 4, 4)
        painter.setPen(QtGui.QColor(self.owner.text_color))
        painter.drawText(rect, flags, text)

    def _note(self, painter, text):
        flags = QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignTop
        self._label(painter, QtCore.QRectF(0, 12, self.width() - 15, 20), flags, text)

    def _legend(self, painter):
        elements = self.owner.element_list()
        shown = elements[:8]
        rows = [(chemical_symbols[z], z) for z in shown]
        if len(elements) > len(shown):
            rows.append((f"+{len(elements) - len(shown)} more", None))
        width = max(painter.fontMetrics().horizontalAdvance(text) for text, _ in rows) + 34
        plate = QtGui.QColor(self.owner.background)
        plate.setAlpha(205)
        painter.setPen(QtCore.Qt.PenStyle.NoPen)
        painter.setBrush(plate)
        painter.drawRoundedRect(QtCore.QRectF(10, 10, width, 8 + 18 * len(rows)), 4, 4)
        for row, (text, number) in enumerate(rows):
            middle = 23 + 18 * row
            if number is not None:
                painter.setPen(QtGui.QPen(QtGui.QColor(self.owner.text_color), 0.8))
                painter.setBrush(QtGui.QColor.fromRgbF(*(float(v) for v in jmol_colors[number])))
                painter.drawEllipse(QtCore.QPointF(22, middle), 6, 6)
            painter.setPen(QtGui.QColor(self.owner.text_color))
            painter.drawText(QtCore.QRectF(34, middle - 9, width, 18), QtCore.Qt.AlignmentFlag.AlignVCenter, text)

    def _scale(self, painter):
        length, pixels = self.scale_bar()
        right, y = self.width() - 18, self.height() - 16
        flags = QtCore.Qt.AlignmentFlag.AlignHCenter | QtCore.Qt.AlignmentFlag.AlignBottom
        self._label(painter, QtCore.QRectF(right - pixels / 2 - 60, y - 26, 120, 20), flags, length_text(length))
        for color, width in ((self.owner.background, 6), (self.owner.text_color, 3)):
            painter.setPen(
                QtGui.QPen(QtGui.QColor(color), width, QtCore.Qt.PenStyle.SolidLine, QtCore.Qt.PenCapStyle.FlatCap)
            )
            painter.drawLine(QtCore.QPointF(right - pixels, y), QtCore.QPointF(right, y))

    def _triad(self, painter):
        names, vectors = self.axis_vectors()
        origin = np.array([50.0, self.height() - 50.0])
        plate = QtGui.QColor(self.owner.background)
        plate.setAlpha(170)
        painter.setPen(QtCore.Qt.PenStyle.NoPen)
        painter.setBrush(plate)
        painter.drawEllipse(QtCore.QPointF(*origin), 44, 44)
        screen = vectors @ self.owner.model.view.axes
        font = painter.font()
        font.setBold(True)
        painter.setFont(font)
        taken = []
        for index in np.argsort(screen[:, 2], kind="stable"):  # far axes first
            if not vectors[index].any():
                continue
            color = QtGui.QColor(AXIS_COLORS[index])
            direction = screen[index, :2] * [1, -1]
            reach = float(np.linalg.norm(direction))
            tip = origin + 27 * direction
            painter.setPen(QtGui.QPen(color, 2.4))
            if reach > 0.12:
                painter.drawLine(QtCore.QPointF(*origin), QtCore.QPointF(*tip))
                label = origin + direction / reach * (27 * reach + 9)
            else:  # along the beam: a dot towards the observer, a cross away from it
                painter.setBrush(QtCore.Qt.BrushStyle.NoBrush)
                painter.drawEllipse(QtCore.QPointF(*origin), 5, 5)
                if screen[index, 2] > 0:
                    painter.setBrush(color)
                    painter.drawEllipse(QtCore.QPointF(*origin), 1.2, 1.2)
                else:
                    for sign in (-1, 1):
                        painter.drawLine(
                            QtCore.QPointF(origin[0] - 3, origin[1] - 3 * sign),
                            QtCore.QPointF(origin[0] + 3, origin[1] + 3 * sign),
                        )
                label = origin + [-13, 11]
            while any(np.linalg.norm(label - other) < 12 for other in taken):
                label = label + [0, 12] if label[1] >= origin[1] else label - [0, 12]
            taken.append(label)
            painter.drawText(
                QtCore.QRectF(label[0] - 10, label[1] - 10, 20, 20), QtCore.Qt.AlignmentFlag.AlignCenter, names[index]
            )
        font.setBold(False)
        painter.setFont(font)


class SpecimenCanvas(Qt.QWidget):
    """Orthographic scientific display with a single model-owned orientation.

    VisPy receives projected logical-pixel coordinates. Its fixed PanZoomCamera
    maps these to the framebuffer; it never rotates the specimen independently.

    ``mode`` decides what the left button does. ``combined`` is for the compact
    editor: drag rotates and click selects. Right-, middle- or Shift-drag pans
    in every mode.
    """

    orientation_moved = QtCore.Signal()  # while a drag is in progress

    def __init__(self, model, parent=None):
        super().__init__(parent)
        self.model = model
        self.show_bonds = self.show_cell = True
        self.mode = "combined"
        self.auto_fit = False  # refit on resize until the user zooms or pans
        self.background, self.text_color = "#111827", "#d4dde6"
        self.empty_text = "No specimen"
        self.beam_note = "Viewed along the beam"
        self._closed = False
        self.canvas = scene.SceneCanvas(keys=None, bgcolor=self.background, parent=self, config=dict(depth_size=24))
        self.viewport = self.canvas.central_widget.add_view()
        self.viewport.camera = scene.PanZoomCamera(aspect=None)
        self.viewport.camera.interactive = False
        line = dict(parent=self.viewport.scene, connect="segments", method="gl", antialias=True)
        self.cell = scene.visuals.Line(color="#38bdf8", width=1.5, **line)
        self.bonds = scene.visuals.Line(color="#8b98a8", width=3, **line)
        self.markers = scene.visuals.Markers(parent=self.viewport.scene, spherical=True, light_ambient=0.35)
        self.rings = scene.visuals.Markers(parent=self.viewport.scene)
        self.fixed_marks = scene.visuals.Markers(parent=self.viewport.scene)
        for order, visual in enumerate((self.cell, self.bonds, self.markers, self.fixed_marks, self.rings)):
            visual.order = order
            visual.visible = False
            visual.set_gl_state("translucent", depth_test=visual is not self.rings)
        layout = Qt.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.canvas.native)
        self.overlay = CanvasOverlay(self)
        self.overlay.raise_()
        self._press = self._last = None
        self._start_axes = None
        self._action = None
        self._geometry_key = None
        self._geometry = None
        self._atom_key = self._fixed_key = None
        self.canvas.events.mouse_press.connect(self._mouse_press)
        self.canvas.events.mouse_move.connect(self._mouse_move)
        self.canvas.events.mouse_release.connect(self._mouse_release)
        self.canvas.events.mouse_wheel.connect(self._wheel)
        self.canvas.events.resize.connect(self._resized)
        model.observers.append(self.refresh)
        self.setToolTip(
            "Drag: rotate • Right drag or Shift-drag: pan • Wheel: zoom • Click: select • Ctrl-click: toggle selection"
        )
        self.setAccessibleName("Specimen 3D view")
        self.setFocusProxy(self.canvas.native)
        self.refresh()

    def closeEvent(self, event):
        self.shutdown()
        super().closeEvent(event)

    def shutdown(self):
        """Release the OpenGL canvas. Safe to call more than once."""
        if self._closed:
            return
        self._closed = True
        if self.refresh in self.model.observers:
            self.model.observers.remove(self.refresh)
        self.canvas.close()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.overlay.setGeometry(self.rect())

    def _resized(self, event=None):
        if self.auto_fit:
            self.fit()
        else:
            self.refresh()

    def set_colors(self, background, text):
        self.background, self.text_color = background, text
        self.canvas.bgcolor = background
        self.refresh()

    def set_mode(self, mode):
        if mode not in MODES:
            raise ValueError("Unknown view mode.")
        self.cancel_gesture()
        self.mode = mode
        cursors = {"select": QtCore.Qt.CursorShape.CrossCursor, "pan": QtCore.Qt.CursorShape.OpenHandCursor}
        self.canvas.native.setCursor(cursors.get(mode, QtCore.Qt.CursorShape.ArrowCursor))

    # -- cached per structure ----------------------------------------------
    def _atom_data(self):
        """(colours, radii in Å, elements), rebuilt only when needed."""
        key = (self.model.revision, self.show_bonds)
        if self._atom_key != key:
            atoms = self.model.structure
            colors = np.ones((len(atoms), 4), dtype=np.float32)
            colors[:, :3] = jmol_colors[atoms.numbers]
            self._atom_cache = (colors, display_radii(atoms, self.show_bonds), np.unique(atoms.numbers).tolist())
            self._atom_key = key
        return self._atom_cache

    def _fixed(self):
        """Mask of the atoms held by FixAtoms, rebuilt only when needed."""
        if self._fixed_key != self.model.revision:
            self._fixed_cache = fixed_mask(self.model.structure)
            self._fixed_key = self.model.revision
        return self._fixed_cache

    def element_list(self):
        return self._atom_data()[2]

    def bonds_hidden(self):
        """True when bonds are requested but skipped because of the atom count."""
        return self.show_bonds and len(self.model) > MAX_BOND_ATOMS

    def pixel_radii(self):
        return self._atom_data()[1] * self.model.view.scale

    def atom_at(self, pixel):
        """Index of the atom visible at a pixel, or None."""
        radii = np.maximum(self.pixel_radii(), 5)  # keep tiny atoms clickable
        return self.model.view.pick(self.model.structure.positions, self.canvas.size, pixel, radii)

    def set_scale(self, scale, about=None):
        """Zoom to ``scale`` px/Å, keeping the point under ``about`` in place."""
        view = self.model.view
        radii = self._atom_data()[1]
        largest = 2 * float(radii.max()) if len(radii) else 1.0
        limit = MAX_POINT_PIXELS / (largest * self.canvas.pixel_scale)
        scale = float(np.clip(scale, 0.01, limit))
        if about is not None:
            offset = np.asarray(about, dtype=float) - np.asarray(self.canvas.size) / 2 - view.pan
            view.pan = view.pan + offset * (1 - scale / view.scale)
        else:
            view.pan = view.pan * (scale / view.scale)
        view.scale = scale

    def fit(self):
        view = self.model.view
        extra = None
        if self.show_cell:
            extra = self.model.geometry(bonds=False)[1]
        view.fit(self.model.structure, self.canvas.size, extra)
        self.set_scale(view.scale)
        self.refresh()

    def zoom(self, factor, about=None):
        self.auto_fit = False
        self.set_scale(self.model.view.scale * factor, about)
        self.refresh()

    def displayed_coordinates(self):
        """Coordinates sent to the renderer before framebuffer scaling."""
        return self.model.view.project(self.model.structure.positions, self.canvas.size)

    def refresh(self):
        w, h = self.canvas.size
        if self._closed or w <= 0 or h <= 0:
            return
        self.viewport.camera.rect = (0, 0, w, h)
        scale = self.model.view.scale
        colors, radii, _ = self._atom_data()
        xy, z = self.displayed_coordinates()

        def screen(points, depth):
            # The renderer's +z points away from the observer. Depth in pixels
            # lets overlapping spheres and bonds intersect correctly.
            return np.column_stack([points[:, 0], h - points[:, 1], -depth * scale]).astype(np.float32)

        pos = screen(xy, z)
        self.markers.visible = len(pos) > 0
        if len(pos):
            # Draw farther atoms first, so antialiased edges blend correctly.
            order = np.argsort(z, kind="stable")
            span = float(np.ptp(z))
            shade = colors.copy()
            if span > 1e-6:  # mild depth cue: the far side is darker
                shade[:, :3] *= (0.62 + 0.38 * (z - z.min()) / span)[:, None]
            self.markers.set_data(
                pos=pos[order],
                face_color=shade[order],
                edge_color="#10161d",
                size=np.maximum(2 * radii * scale, 2)[order],
                edge_width=0.6,
            )
        chosen = sorted(self.model.selection)
        self.rings.visible = bool(chosen)
        if chosen:
            self.rings.set_data(
                pos=pos[chosen],
                face_color=(0, 0, 0, 0),
                edge_color="#ffffff",
                size=np.maximum(2 * radii[chosen] * scale, 4) + 3,
                edge_width=2,
            )
        fixed = np.flatnonzero(self._fixed())
        self.fixed_marks.visible = len(fixed) > 0
        if len(fixed):  # a cross, as in ASE's own window
            # Just in front of its own atom, so that a nearer atom hides it. VisPy gives
            # a sphere a depth of one diameter, not one radius.
            front = pos[fixed] - np.column_stack([np.zeros((len(fixed), 2)), 2 * radii[fixed] * scale + 2])
            self.fixed_marks.set_data(
                pos=front.astype(np.float32),
                symbol="x",
                face_color="#10161d",
                edge_color="#ffffff",
                size=np.clip(1.1 * radii[fixed] * scale, 5, 40),
                edge_width=1,
            )
        bonds = self.show_bonds and not self.bonds_hidden()
        key = (self.model.revision, bonds, self.show_cell)
        if key != self._geometry_key:
            try:
                self._geometry = self.model.geometry(bonds, self.show_cell, tidy=True)
            except Exception:  # decoration must never block an edit or undo
                log.exception("Bonds could not be drawn")
                self._geometry = self.model.geometry(False, self.show_cell, tidy=True)
            self._geometry_key = key
        for visual, points in zip((self.bonds, self.cell), self._geometry):
            visual.visible = len(points) > 0
            if len(points):
                visual.set_data(pos=screen(*self.model.view.project(points, (w, h))), connect="segments")
        self.canvas.update()
        self.overlay.update()

    # -- mouse -------------------------------------------------------------
    def rubber_band(self):
        """Selection rectangle in progress, or None."""
        if self._action != "band":
            return None
        (x0, y0), (x1, y1) = self._press, self._last
        return QtCore.QRectF(min(x0, x1), min(y0, y1), abs(x1 - x0), abs(y1 - y0))

    def cancel_gesture(self):
        """Abandon a drag and return to the orientation it started from."""
        if self._action == "rotate":
            self.model.view.set_axes(self._start_axes)
        self._press = self._last = self._start_axes = self._action = None
        self.refresh()

    def _mouse_press(self, event):
        if self._press is not None:
            return  # a second button during a drag
        self._press = self._last = np.asarray(event.pos, dtype=float)
        self._start_axes = self.model.view.axes
        self._action = None

    def _mouse_move(self, event):
        if self._last is None or not event.is_dragging:
            return
        pos = np.asarray(event.pos, dtype=float)
        if self._action is None:
            if np.linalg.norm(pos - self._press) < DRAG_THRESHOLD:
                return
            # Decide once per drag, so releasing Shift early changes nothing.
            if self.mode == "pan" or 2 in event.buttons or 3 in event.buttons or "Shift" in event.modifiers:
                self._action = "pan"
            elif 1 in event.buttons:
                self._action = "band" if self.mode == "select" else "rotate"
            else:
                return
        delta = pos - self._last
        self._last = pos
        if self._action == "pan":
            self.auto_fit = False
            self.model.view.pan = self.model.view.pan + delta
        elif self._action == "rotate":
            self.model.view.rotate(delta[0] * 0.008, delta[1] * 0.008)
            self.orientation_moved.emit()
        else:
            self.overlay.update()
            return
        self.refresh()

    def _mouse_release(self, event):
        if self._press is None:
            return
        action, start, band = self._action, self._start_axes, self.rubber_band()
        toggle = "Control" in event.modifiers
        self._press = self._last = self._start_axes = self._action = None
        if action == "band":
            xy, _ = self.displayed_coordinates()
            inside = (
                (xy[:, 0] >= band.left())
                & (xy[:, 0] <= band.right())
                & (xy[:, 1] >= band.top())
                & (xy[:, 1] <= band.bottom())
            )
            chosen = set(np.flatnonzero(inside).tolist())
            self.model.select(self.model.selection | chosen if toggle else chosen)
        elif action == "rotate":
            final = self.model.view.axes
            self.model.view.set_axes(start)
            if not np.allclose(start, final, atol=1e-14, rtol=0):
                # one undo entry per gesture
                self.model.orient(final, {"orientation_source": "mouse"})
            else:
                self.refresh()
        elif action is None and self.mode in ("select", "combined") and getattr(event, "button", 1) == 1:
            i = self.atom_at(event.pos)
            selection = set(self.model.selection) if toggle else set()
            if i is not None:
                selection.symmetric_difference_update({i})  # the model remembers the order
            self.model.select(selection)

    def _wheel(self, event):
        self.zoom(1.15 ** event.delta[1], getattr(event, "pos", None))


def numbers(text, count=None, integer=False):
    result = [int(v) if integer else float(v) for v in text.replace(",", " ").split()]
    if count is not None and len(result) != count:
        raise ValueError("Enter {} numbers separated by spaces.".format(count))
    if not np.isfinite(result).all():
        raise ValueError("Numbers must be finite.")
    return result


class SpecimenEditor(Qt.QWidget):
    """Embeddable editor. Access model.backend_inputs() for the simulation handoff."""

    def __init__(self, atoms=None, parent=None):
        super().__init__(parent)
        self.model = Specimen(atoms)
        self.viewer = SpecimenCanvas(self.model)
        self.setWindowTitle("Electron Microscopy Workbench — Specimen")
        self.resize(1100, 760)
        self.setStyleSheet("""
            QWidget { font-size: 13px; background: #111827; color: #e2e8f0; }
            QPushButton { padding: 8px 12px; background: #243247; border: 1px solid #3b4b62; border-radius: 5px; }
            QPushButton:hover { background: #334967; border-color: #38bdf8; }
            QPushButton:focus { border: 1px solid #38bdf8; }
            QGroupBox { margin-top: 12px; padding-top: 15px; border: 1px solid #3b4b62; border-radius: 5px; }
            QLineEdit { padding: 5px; background: #243247; border: 1px solid #3b4b62; }
        """)
        self._help = {}
        root = Qt.QVBoxLayout(self)
        toolbar = Qt.QHBoxLayout()
        root.addLayout(toolbar)
        for title, callback, help_text in [
            ("Open", self.open_file, "Open an ASE-supported structure file. The last frame is loaded."),
            ("Save", self.save_file, "Save with ASE. Extended XYZ retains cell, PBC and orientation metadata."),
            ("Build", self.builder, "Create a crystal, slab, particle or nanotube with ASE."),
            ("Undo", self.model.undo, "Undo a structure edit or orientation gesture."),
            ("Redo", self.model.redo, "Restore an undone edit."),
            ("Fit", self.viewer.fit, "Fit the atoms in the view without changing orientation."),
        ]:
            self.button(toolbar, title, callback, help_text)
        body = Qt.QHBoxLayout()
        root.addLayout(body, 1)
        body.addWidget(self.viewer, 1)
        panel = Qt.QWidget()
        form = Qt.QVBoxLayout(panel)
        panel.setMaximumWidth(300)
        body.addWidget(panel)
        self.status = Qt.QLabel()
        self.status.setWordWrap(True)
        form.addWidget(self.status)
        self.button(
            form,
            "Edit selected atoms",
            self.edit_atoms,
            "Move selected atoms by a displacement in Å or change their element.",
        )
        self.button(form, "Add atom", self.add_atom, "Add an element at Cartesian x y z coordinates in Å.")
        self.button(
            form, "Delete selected atoms", self.model.delete, "Delete the highlighted atoms. Undo restores them."
        )
        self.button(
            form,
            "Zone axis [u v w]",
            lambda: self.direction(False),
            "Align a direct-lattice direction with the beam. Indices refer to the current cell.",
        )
        self.button(
            form,
            "Plane normal (h k l)",
            lambda: self.direction(True),
            "Align a reciprocal-lattice plane normal with the beam. Requires a full-rank cell.",
        )
        for title, attr in [("Bonds", "show_bonds"), ("Cell", "show_cell")]:
            check = Qt.QCheckBox(title)
            check.setChecked(True)
            check.setToolTip("Toggle display only; the ASE structure is unchanged.")
            check.toggled.connect(lambda checked, name=attr: self.display_option(name, checked))
            form.addWidget(check)
        advanced = Qt.QGroupBox("Advanced")
        advanced.setToolTip("Cell, periodicity, supercell, vacuum and exact matrix controls.")
        advanced.setCheckable(True)
        advanced.setChecked(False)
        form.addWidget(advanced)
        advanced_layout = Qt.QVBoxLayout(advanced)
        contents = Qt.QWidget()
        advanced_layout.addWidget(contents)
        controls = Qt.QVBoxLayout(contents)
        contents.hide()
        advanced.toggled.connect(contents.setVisible)
        for title, callback, tip in [
            (
                "Cell / PBC",
                self.cell_dialog,
                "Cell vectors in Å and periodic boundary flags. Changing PBC changes physical topology.",
            ),
            ("Repeat", self.repeat_dialog, "Positive integer counts along cell vectors. PBC flags are preserved."),
            ("Supercell", self.supercell_dialog, "Integer 3×3 transformation of the cell, delegated to ASE."),
            (
                "Wrap",
                self.model.wrap,
                "Wrap atoms into periodic cell directions; nonperiodic directions remain unchanged.",
            ),
            (
                "Center / vacuum",
                self.center_dialog,
                "Center atoms and optionally add vacuum in Å on specified axes. PBC flags are preserved.",
            ),
            (
                "Exact view matrix",
                self.matrix_dialog,
                "Columns are screen right, up and beam. Positions project as positions × matrix.",
            ),
        ]:
            self.button(controls, title, callback, tip)
        form.addStretch()
        self.model.observers.append(self.update_status)
        self.update_status()
        QtCore.QTimer.singleShot(0, self.viewer.fit)

    def button(self, layout, text, callback, tip):
        button = Qt.QPushButton(text)
        button.setToolTip(tip)
        button.setWhatsThis(tip)
        button.setAccessibleDescription(tip)
        self._help[button] = (text, tip)
        button.installEventFilter(self)
        button.clicked.connect(lambda: self.safe(callback))
        menu = Qt.QMenu(button)
        menu.addAction("Help", lambda: Qt.QMessageBox.information(self, text, tip))
        button.setContextMenuPolicy(QtCore.Qt.ContextMenuPolicy.CustomContextMenu)
        button.customContextMenuRequested.connect(lambda p: menu.exec(button.mapToGlobal(p)))
        layout.addWidget(button)
        return button

    def eventFilter(self, watched, event):
        if watched in self._help and event.type() == QtCore.QEvent.Type.FocusIn:
            text, tip = self._help[watched]
            Qt.QToolTip.showText(watched.mapToGlobal(watched.rect().bottomLeft()), tip, watched)
        if (
            watched in self._help
            and event.type() == QtCore.QEvent.Type.KeyPress
            and event.key() == QtCore.Qt.Key.Key_F1
        ):
            text, tip = self._help[watched]
            Qt.QMessageBox.information(self, text, tip)
            return True
        return super().eventFilter(watched, event)

    def safe(self, callback):
        try:
            callback()
        except Exception as error:
            Qt.QMessageBox.warning(self, "Specimen operation", str(error))

    def update_status(self):
        a = self.model.atoms
        self.status.setText(
            "{} atoms • {} selected\nPBC: {}\nÅngström coordinates".format(
                len(a), len(self.model.selection), " ".join("yes" if p else "no" for p in a.pbc)
            )
        )

    def display_option(self, name, value):
        setattr(self.viewer, name, value)
        self.viewer.refresh()

    def fields(self, title, defaults, help_text):
        dialog = Qt.QDialog(self)
        dialog.setWindowTitle(title)
        layout = Qt.QFormLayout(dialog)
        info = Qt.QLabel(help_text)
        info.setWordWrap(True)
        layout.addRow(info)
        inputs = {}
        for name, value in defaults.items():
            field = Qt.QLineEdit(str(value))
            field.setToolTip(help_text)
            field.setWhatsThis(help_text)
            inputs[name] = field
            layout.addRow(name, field)
        buttons = Qt.QDialogButtonBox(Qt.QDialogButtonBox.StandardButton.Ok | Qt.QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)
        layout.addRow(buttons)
        if dialog.exec():
            return {name: field.text().strip() for name, field in inputs.items()}
        return None

    def open_file(self):
        path, _ = Qt.QFileDialog.getOpenFileName(self, "Open structure", "", "Structures (*)")
        if path:
            self.model.open(path)
            self.viewer.fit()
            problem = occupancy_problem(self.model.structure)
            if problem:
                Qt.QMessageBox.warning(self, "Specimen", problem)

    def save_file(self):
        path, _ = Qt.QFileDialog.getSaveFileName(
            self, "Save structure", "specimen.extxyz", "Extended XYZ (*.extxyz);;All files (*)"
        )
        if path:
            self.model.save(path)

    def add_atom(self):
        v = self.fields(
            "Add atom",
            {"Element": "C", "Position (Å)": "0 0 0"},
            "Cartesian coordinates in Å. The cell and periodicity stay as configured.",
        )
        if v:
            self.model.add(v["Element"], numbers(v["Position (Å)"], 3))

    def edit_atoms(self):
        if not self.model.selection:
            raise ValueError("Select atoms by clicking them first. Ctrl-click selects several.")
        v = self.fields(
            "Edit selected atoms",
            {"Displacement (Å)": "0 0 0", "Element (optional)": ""},
            "Displacement moves every selected atom. An element symbol changes every selected atom.",
        )
        if v:
            displacement = numbers(v["Displacement (Å)"], 3)
            symbol = v["Element (optional)"]
            number = element_number(symbol) if symbol else None
            selected = sorted(self.model.selection)

            def edit(a):
                a.positions[selected] += displacement
                if number is not None:
                    change_elements(a, selected, number)

            self.model.edit("Edit selected atoms", edit)

    def direction(self, plane):
        v = self.fields(
            "Plane normal" if plane else "Zone axis",
            {"Indices": "0 0 1"},
            "Enter three integer indices. Plane normals use the reciprocal cell; zone axes use the direct cell.",
        )
        if v:
            (self.model.plane_normal if plane else self.model.zone_axis)(numbers(v["Indices"], 3, True))

    def repeat_dialog(self):
        v = self.fields(
            "Repeat",
            {"Counts": "2 2 1"},
            "Positive integer counts along a, b, c. ASE repeats atoms and cell; PBC is preserved.",
        )
        if v:
            self.model.repeat(numbers(v["Counts"], 3, True))
            self.viewer.fit()

    def supercell_dialog(self):
        v = self.fields(
            "Supercell",
            {"Matrix": "2 0 0 0 2 0 0 0 1"},
            "Nine integer entries, row by row. Matrix must be nonsingular.",
        )
        if v:
            self.model.supercell(np.array(numbers(v["Matrix"], 9, True)).reshape(3, 3))
            self.viewer.fit()

    def center_dialog(self):
        v = self.fields(
            "Center / vacuum",
            {"Vacuum (Å, optional)": "", "Axes": "0 1 2"},
            "Vacuum is the gap on each side. Use axis 2 for a slab. This does not enable periodicity.",
        )
        if v:
            axes = numbers(v["Axes"], integer=True)
            if not axes or any(i not in (0, 1, 2) for i in axes):
                raise ValueError("Axes must be 0, 1 or 2.")
            self.model.center(float(v["Vacuum (Å, optional)"]) if v["Vacuum (Å, optional)"] else None, tuple(axes))
            self.viewer.fit()

    def cell_dialog(self):
        a = self.model.atoms
        v = self.fields(
            "Cell / PBC",
            {
                "Cell (Å)": " ".join(str(x) for x in a.cell.array.ravel()),
                "PBC": " ".join(str(int(p)) for p in a.pbc),
                "Scale atoms (0 or 1)": "0",
            },
            "Nine cell entries row by row in Å. PBC flags are 0 or 1 for a, b, c. Scale atoms preserves fractional coordinates.",
        )
        if v:
            cell = np.array(numbers(v["Cell (Å)"], 9)).reshape(3, 3)
            pbc = numbers(v["PBC"], 3, True)
            scale = numbers(v["Scale atoms (0 or 1)"], 1, True)[0]
            if any(p not in (0, 1) for p in pbc + [scale]):
                raise ValueError("Flags must be 0 or 1.")

            def edit(a):
                a.set_cell(cell, scale_atoms=bool(scale))
                a.set_pbc(pbc)

            self.model.edit("Cell / PBC", edit)

    def matrix_dialog(self):
        v = self.fields(
            "Exact view matrix",
            {"Matrix": " ".join(format(x, ".17g") for x in self.model.view.axes.ravel())},
            "Nine values row by row; must be a right-handed orthonormal rotation. This exact matrix is passed to the backend, without Euler reconstruction.",
        )
        if v:
            self.model.orient(np.array(numbers(v["Matrix"], 9)).reshape(3, 3))

    def builder(self):
        kinds = [
            "bulk",
            "fcc111",
            "bcc110",
            "hcp0001",
            "surface",
            "graphene",
            "mx2",
            "icosahedron",
            "decahedron",
            "octahedron",
            "nanotube",
        ]
        kind, ok = Qt.QInputDialog.getItem(self, "ASE builder", "Structure type", kinds, editable=False)
        if not ok:
            return
        recipes = {
            "bulk": (
                {"name": "Si", "crystalstructure": "diamond", "a": "5.43"},
                "Crystal lattice parameter a in Å. ASE uses its standard primitive cell.",
            ),
            "fcc111": (
                {"symbol": "Au", "size": "3 3 4", "vacuum": "8"},
                "FCC (111) slab. Size is x, y repetitions and layers; vacuum in Å.",
            ),
            "bcc110": (
                {"symbol": "Fe", "size": "3 3 4", "vacuum": "8"},
                "BCC (110) slab. Size is repetitions and layers; vacuum in Å.",
            ),
            "hcp0001": (
                {"symbol": "Ti", "size": "3 3 4", "vacuum": "8"},
                "HCP basal slab. Size is repetitions and layers; vacuum in Å.",
            ),
            "surface": (
                {"lattice": "Au", "indices": "1 1 1", "layers": "4", "vacuum": "8"},
                "General ASE surface with Miller indices and layer count. ASE selects the conventional bulk lattice.",
            ),
            "graphene": (
                {"a": "2.46", "size": "3 3 1", "vacuum": "8"},
                "Graphene lattice parameter and vacuum in Å; in-plane periodicity.",
            ),
            "mx2": (
                {"formula": "MoS2", "kind": "2H", "a": "3.18", "thickness": "3.19", "size": "3 3 1", "vacuum": "8"},
                "Transition-metal dichalcogenide. a, thickness and vacuum in Å.",
            ),
            "icosahedron": (
                {"symbol": "Pt", "noshells": "3"},
                "Finite icosahedral particle; shell count includes the center atom.",
            ),
            "decahedron": (
                {"symbol": "Pt", "p": "3", "q": "2", "r": "0"},
                "ASE decahedron: p atoms on perpendicular edges, q on parallel edges, r Marks re-entrance depth.",
            ),
            "octahedron": (
                {"symbol": "Pt", "length": "4", "cutoff": "1"},
                "Finite FCC octahedron: edge length in atoms and truncation cutoff.",
            ),
            "nanotube": (
                {"n": "6", "m": "0", "length": "2", "bond": "1.42", "symbol": "C"},
                "Chiral indices n,m; axial unit repetitions; bond length in Å. ASE makes the tube periodic along its axis.",
            ),
        }
        defaults, tip = recipes[kind]
        v = self.fields("Build " + kind, defaults, tip)
        if v:
            integer = {"layers", "noshells", "p", "q", "r", "cutoff", "n", "m"}
            strings = {"name", "symbol", "crystalstructure", "lattice", "formula", "kind"}
            parameters = {}
            for key, value in v.items():
                if key in strings:
                    parameters[key] = value
                elif key in {"size", "indices"}:
                    parameters[key] = tuple(numbers(value, 3, True))
                elif key in integer or key == "length":
                    parameters[key] = int(value)
                else:
                    parameters[key] = float(value)
            self.model.replace(build_specimen(kind, **parameters))
            self.viewer.fit()


def main():
    application = Qt.QApplication.instance() or Qt.QApplication(sys.argv)
    application.setStyle("Fusion")
    editor = SpecimenEditor()
    editor.show()
    return application.exec()


if __name__ == "__main__":
    sys.exit(main())
