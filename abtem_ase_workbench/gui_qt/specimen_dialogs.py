"""Dialogs of the specimen view: building, importing, editing and orienting.

Each dialog receives the :class:`SpecimenView` and applies its change through
``view.commit`` (one undo step) or ``view.set_specimen`` (a new document), so
failures are explained inside the open dialog and nothing is half applied.
"""

import os

import numpy as np
from ase import Atom, Atoms
from ase.cell import Cell
from ase.data import atomic_names, atomic_numbers, chemical_symbols
from PySide6.QtCore import QAbstractTableModel, QModelIndex, Qt, QThread, QTimer, Signal
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QCheckBox,
    QComboBox,
    QFileDialog,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QSpinBox,
    QStackedWidget,
    QTableView,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from .. import database_2d
from ..core.errors import WorkbenchError, translate_exception
from ..core.models import BOUNDARY_LABELS, boundary_kind
from ..core.specimen_tools import fit_tilt_safe_box, make_supercell, other_constraints, zone_axis_view
from ..specimen import model as recipes
from .help_texts import HELP
from .widgets import FormDialog, NumberField, labelled_row, role_label

SPECIMEN_HELP = {
    "material": ("Material", "A common compound with its lattice constant filled in, or any element you choose below."),
    "structure": (
        "Crystal structure",
        "How the atoms are stacked. The usual structure of each element is chosen for you.",
    ),
    "lattice": (
        "Lattice constant",
        "Edge length of the conventional unit cell, in Å. The starting value is a "
        "room-temperature reference value. Change it to match your own sample.",
    ),
    "cell_shape": (
        "Rectangular cell",
        "Builds the crystal from its conventional cell, so zone axis numbers have their "
        "usual meaning. Switch off to use the smallest possible cell.",
    ),
    "surface": (
        "Surface (h k l)",
        "The crystal plane that faces the beam. The slab repeats in its plane only, with vacuum above and below.",
    ),
    "layers": (
        "Layers",
        "Thickness of the slab, counted in repeats of the cell along the surface normal. One repeat "
        "can contain more than one plane of atoms.",
    ),
    "particle": (
        "Particle shape",
        "Closed-shell shapes commonly seen for metal nanoparticles, or a sphere cut from "
        "a crystal. Particles never repeat.",
    ),
    "shells": (
        "Shells",
        "Number of atomic shells around the centre, counting the central atom. More shells make a larger particle.",
    ),
    "decahedron": (
        "Decahedron size",
        "Number of atoms along the edges of the end faces and side faces, and the depth "
        "of the notches (Marks re-entrance). Zero means no notches.",
    ),
    "octahedron": (
        "Octahedron size",
        "Number of atoms along each edge of the full octahedron, and the number of layers removed from each corner.",
    ),
    "cuboctahedron": ("Cuboctahedron size", "Number of atoms along each edge."),
    "phase": ("Stacking", "2H has the upper and lower atoms aligned above each other. 1T has them rotated."),
    "sheet_thickness": ("Layer thickness", "Distance between the top and bottom atoms of the layer, in Å."),
    "chiral": (
        "Chiral indices (n, m)",
        "Two numbers that fix the diameter and twist of the tube. Equal numbers give "
        "an armchair tube; m = 0 gives a zigzag tube.",
    ),
    "bond": ("Bond length", "Distance between neighbouring atoms, in Å. About 1.42 Å for carbon."),
    "tube_periodic": (
        "Endless tube",
        "Makes the tube repeat along its axis. The simulation engine does not accept "
        "specimens that repeat along one axis only, so leave this off to simulate the tube.",
    ),
    "fractional": (
        "Keep fractional positions",
        "Stretches the atoms together with the cell. Off, the atoms stay where they are and only the cell changes.",
    ),
    "supercell": (
        "Supercell",
        "Builds new cell edges as whole-number combinations of the present edges a, b and c. "
        "Use it to change the shape of the repeating cell.",
    ),
    "matrix": (
        "Exact view matrix",
        "The three directions that define the view, in specimen coordinates. The simulation "
        "uses this matrix directly. Rounded numbers are adjusted to the nearest true rotation.",
    ),
    "isolate": (
        "Repeat in the plane only",
        "Databases store 2D materials as cells that repeat in all directions. "
        "This makes the layer repeat in its plane only and centres it with vacuum on both sides.",
    ),
    "database": (
        "2D database",
        "A 2DMatPedia file (JSON or JSON lines), or a folder of structure files such as a C2DB "
        "download. Nothing is sent over the network.",
    ),
    "rotate_atoms": (
        "Rotate selected atoms",
        "Positive angles turn anticlockwise when the axis points towards you. "
        "To turn the whole specimen, drag it in the picture instead.",
    ),
    "frame": ("Frame", "This file contains several structures, for example the steps of a relaxation. Choose one."),
}
for _key, _value in SPECIMEN_HELP.items():
    HELP.setdefault(_key, _value)

FINITE_EXPLANATION = "Finite particle: it does not repeat, and its box allows any tilt."


# -- small building blocks ---------------------------------------------------
def constraint_notice(names):
    """What to tell the user when an operation cannot keep some ASE constraints."""
    return (
        ""
        if not names
        else (
            f"Constraints of type {', '.join(names)} could not be kept. Fixed atoms were kept. "
            "Constraints never affect a simulated image."
        )
    )


class IntField(QSpinBox):
    """Whole-number field that ignores the wheel unless focused."""

    def __init__(self, value=1, low=1, high=999):
        super().__init__()
        self.setRange(low, high)
        self.setValue(value)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    def wheelEvent(self, event):
        if self.hasFocus():
            super().wheelEvent(event)
        else:
            event.ignore()


class ExactField(NumberField):
    """Shows a rounded number but returns the original one until it is edited."""

    def set_exact(self, value):
        self._exact = float(value)
        self.setValue(self._exact)
        self._shown = self.value()

    def exact(self):
        return self._exact if self.value() == self._shown else self.value()

    @classmethod
    def create(cls, value, **options):
        field = cls(**options)
        field.set_exact(value)
        return field


def field_group(fields, names, label=""):
    """Put small captioned fields side by side in one widget."""
    holder = QWidget()
    layout = QHBoxLayout(holder)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(5)
    for name, field in zip(names, fields):
        if name:
            caption = QLabel(name)
            caption.setBuddy(field)
            layout.addWidget(caption)
        layout.addWidget(field, 1)
        field.setAccessibleName(f"{label} {name}".strip())
    holder.setFocusProxy(fields[0])
    return holder


def add_group(grid, label, fields, names, help_key=None):
    return labelled_row(grid, label, field_group(fields, names, label), help_key)


def show_row(grid, row, visible):
    for column in range(grid.columnCount()):
        item = grid.itemAtPosition(row, column)
        if item is not None and item.widget() is not None:
            item.widget().setVisible(visible)


def element_combo(symbols, current=None):
    combo = QComboBox()
    combo.setMaxVisibleItems(16)
    for symbol in symbols:
        combo.addItem(f"{symbol}  {atomic_names[atomic_numbers[symbol]]}", symbol)
    if current is not None:
        combo.setCurrentIndex(max(0, combo.findData(current)))
    return combo


def miller(indices, brackets="[]"):
    return brackets[0] + " ".join(str(int(i)) for i in indices) + brackets[1]


def plural(count, noun="atom"):
    return f"{count:,} {noun}" + ("" if count == 1 else "s")


def cell_text(cell):
    lengths, angles = cell.lengths(), cell.angles()
    text = " × ".join(f"{v:.2f}" for v in lengths) + " Å"
    if cell.rank == 3 and not np.allclose(angles, 90, atol=0.005):
        text += ", angles " + ", ".join(f"{v:.1f}" for v in angles) + "°"
    return text


class SpecimenDialog(FormDialog):
    def __init__(self, title, view, ok_text="OK", intro=""):
        super().__init__(title, view, ok_text)
        self.view = view
        self.setMinimumWidth(400)
        if intro:
            self.body.addWidget(role_label(intro))
        self.grid = QGridLayout()
        self.grid.setColumnStretch(1, 1)
        self.body.addLayout(self.grid)

    def accept(self):
        # Take a number that was typed but not yet confirmed with Enter or Tab.
        for field in self.findChildren(QAbstractSpinBox):
            field.interpretText()
        super().accept()

    def preview_label(self):
        label = role_label("", "muted")
        label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.body.addWidget(label)
        return label

    def report(self, label, function):
        """Show ``function()`` in ``label``, or why it is not possible; enable OK to match."""
        try:
            text, ok = function(), True
        except Exception as exc:
            error = translate_exception(exc)
            text, ok = f"{error.summary} {error.action}".strip(), False
        label.setObjectName("muted" if ok else "error")
        label.style().unpolish(label)
        label.style().polish(label)
        label.setText(text)
        self.ok_button.setEnabled(ok)


# -- build -------------------------------------------------------------------
class MaterialRows:
    """Material, structure and lattice fields shared by several build pages."""

    OWN = "Single element"

    def __init__(self, grid, changed, element="Au"):
        self.grid, self.changed, self._updating = grid, changed, False
        symbols = [s for s in chemical_symbols[1:] if recipes.reference_lattice(s)]
        self.material = QComboBox()
        self.material.addItems([self.OWN, *recipes.COMPOUNDS])
        self.element = element_combo(symbols, element)
        self.structure = QComboBox()
        for key, name in (
            ("fcc", "Face-centred cubic"),
            ("bcc", "Body-centred cubic"),
            ("hcp", "Hexagonal close-packed"),
            ("diamond", "Diamond"),
            ("sc", "Simple cubic"),
        ):
            self.structure.addItem(name, key)
        self.a = NumberField(4, 0.5, 100, 4, 0.01, "Å")
        self.c = NumberField(4, 0.5, 100, 4, 0.01, "Å")
        self.source = role_label()
        labelled_row(grid, "Material", self.material, "material")
        self.element_row = labelled_row(grid, "Element", self.element)
        self.structure_row = labelled_row(grid, "Structure", self.structure, "structure")
        labelled_row(grid, "Lattice constant a", self.a, "lattice")
        self.c_row = labelled_row(grid, "Lattice constant c", self.c, "lattice")
        grid.addWidget(self.source, grid.rowCount(), 1, 1, 2)
        self.material.currentIndexChanged.connect(self._prefill)
        self.element.currentIndexChanged.connect(self._prefill)
        self.structure.currentIndexChanged.connect(self._edited)
        self.a.valueChanged.connect(self._edited)
        self.c.valueChanged.connect(self._edited)
        self._prefill()

    @property
    def compound(self):
        return recipes.COMPOUNDS.get(self.material.currentText())

    def _reference(self):
        if self.compound:
            _, structure, a = self.compound
            return structure, a, a
        return recipes.reference_lattice(self.element.currentData())

    def _prefill(self):
        structure, a, c = self._reference()
        self._updating = True
        self.structure.setCurrentIndex(max(0, self.structure.findData(structure)))
        self.a.setValue(a)
        self.c.setValue(c)
        self._updating = False
        self._edited()

    def _edited(self):
        if self._updating:
            return
        structure, a, c = self._reference()
        own = self.compound is None
        show_row(self.grid, self.element_row, own)
        show_row(self.grid, self.structure_row, own)
        show_row(self.grid, self.c_row, self.kind == "hcp")
        if own and self.kind != structure:
            text = "No reference value for this structure. Enter the lattice constant yourself."
        elif abs(self.a.value() - a) > 1e-4 or (self.kind == "hcp" and abs(self.c.value() - c) > 1e-4):
            text = "Lattice constant entered by you."
        else:
            text = "Reference value" + (" from the literature." if self.compound else " from ASE.")
        self.source.setText(text)
        self.changed()

    @property
    def kind(self):
        return self.compound[1] if self.compound else self.structure.currentData()

    @property
    def formula(self):
        return self.compound[0] if self.compound else self.element.currentData()

    def unit(self, conventional=True):
        return recipes.crystal_unit(self.formula, self.kind, self.a.value(), self.c.value(), conventional)

    def describe(self):
        text = f"{self.formula} {self.kind}, a = {self.a.value():g} Å"
        return text + (f", c = {self.c.value():g} Å" if self.kind == "hcp" else "")


class BuildPage(QWidget):
    """One category. ``count`` is arithmetic only, so it is safe for any size."""

    changed = Signal()
    boundary = "3d_periodic"

    def __init__(self):
        super().__init__()
        outer = QVBoxLayout(self)
        self.grid = QGridLayout()
        self.grid.setColumnStretch(1, 1)
        outer.addLayout(self.grid)
        outer.addStretch(1)
        self.create()
        for field in self.findChildren(QAbstractSpinBox):
            field.valueChanged.connect(self._emit)
        for field in self.findChildren(QComboBox):
            field.currentIndexChanged.connect(self._emit)

    def _emit(self, *_):
        self.changed.emit()

    def count_text(self):
        return plural(recipes.check_atom_count(self.count()))


class CrystalPage(BuildPage):
    def create(self):
        self.material = MaterialRows(self.grid, self._emit)
        self.conventional = QCheckBox("Use the rectangular (conventional) cell")
        self.conventional.setChecked(True)
        self.conventional.toggled.connect(self._emit)
        labelled_row(self.grid, "Cell", self.conventional, "cell_shape")
        self.repeats = [IntField(3) for _ in range(3)]
        add_group(self.grid, "Repeats", self.repeats, "abc", "repeat")

    def unit(self):
        return self.material.unit(self.conventional.isChecked())

    def count(self):
        return len(self.unit()) * int(np.prod([f.value() for f in self.repeats]))

    def build(self):
        repeats = [f.value() for f in self.repeats]
        return (
            recipes.make_crystal(self.unit(), repeats),
            f"Built: {self.material.describe()}, {' × '.join(map(str, repeats))} cells",
        )


class SurfacePage(BuildPage):
    boundary = "2d_periodic"

    def create(self):
        self.material = MaterialRows(self.grid, self._emit)
        self.indices = [IntField(1, -9, 9) for _ in range(3)]
        add_group(self.grid, "Surface", self.indices, "hkl", "surface")
        self.layers = IntField(4)
        labelled_row(self.grid, "Layers", self.layers, "layers")
        self.repeats = [IntField(3) for _ in range(2)]
        add_group(self.grid, "Repeats in the plane", self.repeats, "ab", "repeat")
        self.vacuum = NumberField(8, 0.5, 200, 1, 1, "Å")
        labelled_row(self.grid, "Vacuum on each side", self.vacuum, "vacuum")

    def count(self):
        if not any(f.value() for f in self.indices):
            raise WorkbenchError("bad_direction", "A surface needs at least one non-zero index.")
        return (
            len(self.material.unit(self.material.kind != "hcp"))
            * self.layers.value()
            * int(np.prod([f.value() for f in self.repeats]))
        )

    def build(self):
        indices = [f.value() for f in self.indices]
        # Hexagonal indices refer to the hexagonal cell, not the rectangular one.
        unit = self.material.unit(self.material.kind != "hcp")
        atoms = recipes.make_surface(
            unit, indices, self.layers.value(), [f.value() for f in self.repeats], self.vacuum.value()
        )
        return (
            atoms,
            f"Built: {self.material.describe()}, {miller(indices, '()')} surface, {self.layers.value()} layers",
        )


class ParticlePage(BuildPage):
    boundary = "finite"
    SHAPES = (
        ("Icosahedron", "icosahedron"),
        ("Decahedron", "decahedron"),
        ("Octahedron", "octahedron"),
        ("Cuboctahedron", "cuboctahedron"),
        ("Sphere cut from a crystal", "sphere"),
    )

    def create(self):
        self.shape = QComboBox()
        for name, key in self.SHAPES:
            self.shape.addItem(name, key)
        labelled_row(self.grid, "Shape", self.shape, "particle")
        fcc = [s for s in chemical_symbols[1:] if (recipes.reference_lattice(s) or "x")[0] == "fcc"]
        self.element = element_combo(fcc, "Au")
        self.a = NumberField(4.08, 0.5, 100, 4, 0.01, "Å")
        fcc_rows = [
            labelled_row(self.grid, "Element", self.element),
            labelled_row(self.grid, "Lattice constant", self.a, "lattice"),
        ]
        start = self.grid.rowCount()
        self.material = MaterialRows(self.grid, self._emit)
        self._material_rows = range(start, self.grid.rowCount())
        self.shells = IntField(5, 1, 60)
        self.deca = [IntField(5, 1, 60), IntField(3, 1, 60), IntField(0, 0, 30)]
        self.octa = [IntField(7, 2, 100), IntField(2, 0, 49)]
        self.edge = IntField(4, 2, 50)
        self.diameter = NumberField(30, 2, 500, 1, 5, "Å")
        self._rows = {
            "icosahedron": [*fcc_rows, labelled_row(self.grid, "Shells", self.shells, "shells")],
            "decahedron": [
                *fcc_rows,
                add_group(self.grid, "Atoms along edges", self.deca, ("end", "side", "notch"), "decahedron"),
            ],
            "octahedron": [
                *fcc_rows,
                add_group(self.grid, "Atoms along edge", self.octa, ("", "corner cut"), "octahedron"),
            ],
            "cuboctahedron": [*fcc_rows, labelled_row(self.grid, "Atoms along edge", self.edge, "cuboctahedron")],
            "sphere": [*self._material_rows, labelled_row(self.grid, "Diameter", self.diameter)],
        }
        self.octa[0].setAccessibleName("Atoms along edge")
        self.vacuum = NumberField(5, 0, 200, 1, 1, "Å")
        labelled_row(self.grid, "Vacuum on each side", self.vacuum, "vacuum")
        self.element.currentIndexChanged.connect(self._prefill)
        self.shape.currentIndexChanged.connect(self._show_shape)
        self._prefill()
        self._show_shape()

    def _prefill(self):
        self.a.setValue(recipes.reference_lattice(self.element.currentData())[1])

    def _show_shape(self):
        wanted = self._rows[self.shape.currentData()]
        for row in {r for rows in self._rows.values() for r in rows}:
            show_row(self.grid, row, row in wanted)
        if self.shape.currentData() == "sphere":
            self.material._edited()  # restores which lattice rows apply

    def size(self):
        shape = self.shape.currentData()
        if shape == "cuboctahedron":
            cut = self.edge.value() - 1
            return "octahedron", (2 * cut + 1, cut)
        if shape == "octahedron":
            if self.octa[0].value() < 2 * self.octa[1].value() + 1:
                raise WorkbenchError(
                    "bad_size", "The corner cut is too deep for this edge length.", "Reduce it or use a longer edge."
                )
            return shape, tuple(f.value() for f in self.octa)
        return shape, tuple(f.value() for f in self.deca) if shape == "decahedron" else (self.shells.value(),)

    def count(self):
        if self.shape.currentData() == "sphere":
            return recipes.sphere_count_estimate(self.material.unit(), self.diameter.value())
        shape, size = self.size()
        return recipes.particle_count(shape, *size)

    def count_text(self):
        prefix = "About " if self.shape.currentData() == "sphere" else ""
        return prefix + super().count_text()

    def build(self):
        name = self.shape.currentText().split()[0].lower()
        if self.shape.currentData() == "sphere":
            recipes.check_atom_count(self.count())
            d, unit = self.diameter.value(), self.material.unit()
            atoms = recipes.cut_piece(unit, np.eye(3), d, d, d, self.vacuum.value(), "sphere", unit.cell.array)
            return atoms, f"Built: {self.material.describe()}, sphere {d:g} Å across"
        shape, size = self.size()
        symbol = self.element.currentData()
        atoms = recipes.make_particle(shape, symbol, self.a.value(), size, self.vacuum.value())
        return atoms, f"Built: {symbol} {name}, a = {self.a.value():g} Å, size {', '.join(map(str, size))}"


class SheetPage(BuildPage):
    boundary = "2d_periodic"

    def create(self):
        self.material = QComboBox()
        self.material.addItems(recipes.SHEETS)
        labelled_row(self.grid, "Material", self.material, "material")
        self.a = NumberField(2.46, 0.5, 20, 3, 0.01, "Å")
        labelled_row(self.grid, "Lattice constant", self.a, "lattice")
        self.thickness = NumberField(0, 0, 20, 2, 0.1, "Å")
        self.phase = QComboBox()
        self.phase.addItems(["2H", "1T"])
        self._layered = [
            labelled_row(self.grid, "Layer thickness", self.thickness, "sheet_thickness"),
            labelled_row(self.grid, "Stacking", self.phase, "phase"),
        ]
        self.repeats = [IntField(5) for _ in range(2)]
        add_group(self.grid, "Repeats in the plane", self.repeats, "ab", "repeat")
        self.vacuum = NumberField(8, 0.5, 200, 1, 1, "Å")
        labelled_row(self.grid, "Vacuum on each side", self.vacuum, "vacuum")
        self.material.currentIndexChanged.connect(self._prefill)
        self._prefill()

    def _prefill(self):
        _, a, thickness = recipes.SHEETS[self.material.currentText()]
        self.a.setValue(a)
        self.thickness.setValue(thickness)
        self.thickness.setMinimum(0.5 if thickness else 0)
        for row in self._layered:
            show_row(self.grid, row, thickness > 0)

    def count(self):
        _, _, thickness = recipes.SHEETS[self.material.currentText()]
        return (3 if thickness else 2) * int(np.prod([f.value() for f in self.repeats]))

    def build(self):
        name = self.material.currentText()
        formula, _, layered = recipes.SHEETS[name]
        repeats = [f.value() for f in self.repeats]
        atoms = recipes.make_sheet(
            formula,
            self.a.value(),
            self.thickness.value() if layered else 0.0,
            repeats,
            self.vacuum.value(),
            self.phase.currentText(),
        )
        phase = f" {self.phase.currentText()}" if layered else ""
        return atoms, f"Built: {name}{phase}, a = {self.a.value():g} Å, {' × '.join(map(str, repeats))} cells"


class TubePage(BuildPage):
    def create(self):
        self.chiral = [IntField(6, 1, 60), IntField(6, 0, 60)]
        add_group(self.grid, "Chiral indices", self.chiral, "nm", "chiral")
        self.bond = NumberField(1.42, 0.5, 5, 3, 0.01, "Å")
        labelled_row(self.grid, "Bond length", self.bond, "bond")
        self.length = IntField(8)
        labelled_row(self.grid, "Repeats along the tube", self.length)
        self.vacuum = NumberField(5, 0.5, 200, 1, 1, "Å")
        labelled_row(self.grid, "Vacuum on each side", self.vacuum, "vacuum")
        self.periodic = QCheckBox("Endless tube, repeating along its axis")
        self.periodic.toggled.connect(self._emit)
        labelled_row(self.grid, "Boundaries", self.periodic, "tube_periodic")

    @property
    def boundary(self):
        return "1d_periodic" if self.periodic.isChecked() else "finite"

    def count(self):
        n, m = (f.value() for f in self.chiral)
        if m > n:
            raise WorkbenchError("bad_size", "The second index m cannot be larger than n.")
        return recipes.nanotube_count(n, m, self.length.value())

    def build(self):
        n, m = (f.value() for f in self.chiral)
        atoms = recipes.make_nanotube(
            n, m, self.length.value(), self.bond.value(), self.vacuum.value(), self.periodic.isChecked()
        )
        return atoms, f"Built: carbon nanotube ({n}, {m}), bond {self.bond.value():g} Å, {self.length.value()} repeats"


class BuildDialog(SpecimenDialog):
    """Build a specimen from common recipes. It replaces the current one."""

    PAGES = (
        ("Crystal", CrystalPage),
        ("Surface", SurfacePage),
        ("Nanoparticle", ParticlePage),
        ("2D material", SheetPage),
        ("Nanotube", TubePage),
    )

    def __init__(self, view, category=None):
        super().__init__("Build specimen", view, "Build")
        self.setMinimumWidth(500)
        self.tabs = QTabWidget()
        self.tabs.setDocumentMode(True)
        self.pages = {}
        for name, page_type in self.PAGES:
            page = self.pages[name] = page_type()
            page.changed.connect(self.refresh)
            self.tabs.addTab(page, name)
        self.body.addWidget(self.tabs)
        self.preview = self.preview_label()
        if category:
            self.tabs.setCurrentWidget(self.pages[category])
        self.tabs.currentChanged.connect(self.refresh)
        self.refresh()

    def refresh(self, *_):
        page = self.tabs.currentWidget()
        self.message.hide()

        def text():
            note = FINITE_EXPLANATION if page.boundary == "finite" else BOUNDARY_LABELS[page.boundary] + "."
            return f"{page.count_text()}. {note}"

        self.report(self.preview, text)

    def apply(self):
        atoms, source = self.tabs.currentWidget().build()
        self.view.set_specimen(atoms, source)


# -- import ------------------------------------------------------------------
class FrameDialog(SpecimenDialog):
    """Choose one structure of a file that holds several."""

    def __init__(self, view, frames, name):
        super().__init__("Choose a frame", view, "Open", f"“{name}” contains {len(frames)} structures.")
        self.frames = frames
        self.field = IntField(len(frames), 1, len(frames))
        labelled_row(self.grid, f"Frame (1 to {len(frames)})", self.field, "frame")
        self.preview = self.preview_label()
        self.field.valueChanged.connect(self.refresh)
        self.refresh()

    @property
    def index(self):
        return self.field.value() - 1

    def refresh(self, *_):
        atoms = self.frames[self.index]
        self.preview.setText(
            f"{atoms.get_chemical_formula()}, {plural(len(atoms))}\n"
            f"{BOUNDARY_LABELS[boundary_kind(atoms.pbc)]}\n"
            + (f"Cell {cell_text(atoms.cell)}" if atoms.cell.any() else "No cell")
        )


class DatabaseLoader(QThread):
    """Reads a database off the GUI thread; large files take a while."""

    loaded = Signal(list)
    failed = Signal(object)

    def __init__(self, path, parent):
        super().__init__(parent)
        self.path = path

    def run(self):
        try:
            folder = os.path.isdir(self.path)
            reader = database_2d.load_c2db_folder if folder else database_2d.load_2dmatpedia
            entries = reader(self.path)
            if not folder:
                entries = [e for e in entries if e._raw_structure]
            if not entries:
                raise WorkbenchError(
                    "no_entries",
                    "No structures were found there.",
                    "Choose a 2DMatPedia JSON file, or a folder of structure files.",
                )
            self.loaded.emit(entries)
        except (UnicodeDecodeError, OSError):
            self.failed.emit(
                WorkbenchError(
                    "unreadable",
                    "This file could not be read as a database.",
                    "Choose a 2DMatPedia JSON file, or a folder of structure files.",
                )
            )
        except Exception as exc:
            self.failed.emit(translate_exception(exc))


class DatabaseDialog(SpecimenDialog):
    """Search a local 2D-material database and load one entry."""

    MAX_LISTED = 1000
    NAMES = {"2dmatpedia_json": "2DMatPedia", "c2db": "C2DB folder"}
    LABELS = {
        "bandgap": "Band gap (eV)",
        "band_gap": "Band gap (eV)",
        "gap": "Band gap (eV)",
        "decomposition_energy": "Decomposition energy (eV/atom)",
        "exfoliation_energy_per_atom": "Exfoliation energy (eV/atom)",
        "energy_per_atom": "Energy (eV/atom)",
        "e_above_hull": "Energy above hull (eV/atom)",
        "total_magnetization": "Magnetisation (µB)",
    }

    def __init__(self, view):
        super().__init__(
            "Import 2D material", view, "Import", "Open a database that you have downloaded to this computer."
        )
        self.resize(560, 600)
        self.entries, self.loader, self.path = [], None, ""
        self.file_button = QPushButton("Open 2DMatPedia file…")
        self.folder_button = QPushButton("Open C2DB folder…")
        self.file_button.clicked.connect(self.choose_file)
        self.folder_button.clicked.connect(self.choose_folder)
        add_group(self.grid, "Database", [self.file_button, self.folder_button], ("", ""), "database")
        self.file_button.setAccessibleName(self.file_button.text())
        self.folder_button.setAccessibleName(self.folder_button.text())
        self.search = QLineEdit()
        self.search.setPlaceholderText("Formula, name or ID")
        self.search.textChanged.connect(self.refresh_list)
        labelled_row(self.grid, "Search", self.search)
        self.list = QListWidget()
        self.list.setAccessibleName("Matching entries")
        self.list.currentItemChanged.connect(self.show_entry)
        self.list.itemDoubleClicked.connect(lambda item: self.accept())
        self.body.addWidget(self.list, 1)
        self.status = role_label("No database open.")
        self.body.addWidget(self.status)
        self.isolate = QCheckBox("Repeat in the plane only, and centre the layer")
        self.isolate.setChecked(True)
        self.vacuum = NumberField(8, 0.5, 200, 1, 1, "Å")
        options = QGridLayout()
        options.setColumnStretch(1, 1)
        labelled_row(options, "Boundaries", self.isolate, "isolate")
        labelled_row(options, "Vacuum on each side", self.vacuum, "vacuum")
        self.isolate.toggled.connect(self.vacuum.setEnabled)
        self.body.addLayout(options)
        self.ok_button.setEnabled(False)

    def choose_file(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open 2DMatPedia file", "", "2DMatPedia (*.json *.jsonl);;All files (*)"
        )
        if path:
            self.load(path)

    def choose_folder(self):
        path = QFileDialog.getExistingDirectory(self, "Open C2DB folder")
        if path:
            self.load(path)

    def load(self, path):
        self.path = str(path)
        self.entries = []
        self.refresh_list()
        self.message.hide()
        self.status.setText("Reading…")
        for button in (self.file_button, self.folder_button):
            button.setEnabled(False)
        self.loader = DatabaseLoader(self.path, self)
        self.loader.loaded.connect(self._loaded)
        self.loader.failed.connect(self._failed)
        self.loader.start()

    def _finish(self):
        for button in (self.file_button, self.folder_button):
            button.setEnabled(True)

    def _loaded(self, entries):
        self._finish()
        self.entries = entries
        self.refresh_list()

    def _failed(self, error):
        self._finish()
        self.status.setText("No database open.")
        self.message.setText(f"{error.summary} {error.action}".strip())
        self.message.show()

    def refresh_list(self, *_):
        matches = database_2d.filter_entries(self.entries, self.search.text())
        self.list.clear()
        for entry in matches[: self.MAX_LISTED]:
            title = str(entry.formula or entry.name or "Unnamed")
            item = QListWidgetItem(f"{title}   {entry.id}" if entry.id else title)
            item.setData(Qt.ItemDataRole.UserRole, entry)
            self.list.addItem(item)
        self.ok_button.setEnabled(False)
        if self.list.count():
            self.list.setCurrentRow(0)
        elif self.entries:
            self.status.setText("Nothing matches this search.")

    def entry(self):
        item = self.list.currentItem()
        return item.data(Qt.ItemDataRole.UserRole) if item else None

    def atoms_of(self, entry):
        try:
            atoms = entry.to_atoms()
        except Exception as exc:
            raise WorkbenchError(
                "bad_entry", "The structure of this entry could not be read.", "Choose another entry."
            ) from exc
        if not len(atoms):
            raise WorkbenchError("bad_entry", "This entry contains no atoms.", "Choose another entry.")
        return atoms.copy()

    def show_entry(self, *_):
        entry = self.entry()
        if entry is None:
            return

        def text():
            atoms = self.atoms_of(entry)
            shown = min(self.list.count(), self.MAX_LISTED)
            lines = [
                f"{shown:,} of {plural(len(self.entries), 'entry').replace('entrys', 'entries')} listed.",
                f"{atoms.get_chemical_formula()}, {plural(len(atoms))}. Cell {cell_text(atoms.cell)}. "
                f"Stored as: {BOUNDARY_LABELS[boundary_kind(atoms.pbc)].lower().replace('2d', '2D').replace('3d', '3D')}.",
            ]
            facts = [
                f"{self.LABELS[k]}: {v:.3g}"
                for k, v in entry.metadata.items()
                if k in self.LABELS and isinstance(v, (int, float)) and not isinstance(v, bool)
            ]
            if facts:
                lines.append(" · ".join(facts))
            if atoms.cell.rank == 3 and max(recipes.largest_gap(atoms, i)[0] for i in range(3)) < 5:
                lines.append(
                    "No wide gap was found between layers, so this may be a bulk crystal. "
                    "Check the boundaries setting below."
                )
            return "\n".join(lines)

        self.report(self.status, text)

    def apply(self):
        entry = self.entry()
        if entry is None:
            raise WorkbenchError("no_entry", "Choose an entry from the list first.")
        atoms = self.atoms_of(entry)
        if self.isolate.isChecked():
            atoms = recipes.isolate_layer(atoms, self.vacuum.value())
        name = self.NAMES.get(entry.source, "2D database")
        atoms.info["database"] = {
            "name": name,
            "id": str(entry.id),
            "formula": str(entry.formula),
            "file": os.path.basename(self.path.rstrip("/\\")),
            "boundaries_set_to_in_plane": self.isolate.isChecked(),
        }
        self.view.set_specimen(atoms, f"{name}: {entry.id} ({entry.formula})")

    def done(self, result):
        if self.loader is not None:
            self.loader.blockSignals(True)
            self.loader.wait()
        super().done(result)


# -- atoms -------------------------------------------------------------------
class AtomTable(QAbstractTableModel):
    """Editable copy of the chosen atoms. Works for tens of thousands of rows."""

    HEADERS = ("Atom", "Element", "x (Å)", "y (Å)", "z (Å)")

    def __init__(self, atoms, indices, parent=None):
        super().__init__(parent)
        self.indices = np.asarray(indices, dtype=int)
        self.numbers = atoms.numbers[self.indices].copy()
        self.positions = atoms.positions[self.indices].copy()

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.indices)

    def columnCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.HEADERS)

    def headerData(self, section, orientation, role=Qt.ItemDataRole.DisplayRole):
        if role == Qt.ItemDataRole.DisplayRole and orientation == Qt.Orientation.Horizontal:
            return self.HEADERS[section]
        return None

    def flags(self, index):
        base = Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
        return base | Qt.ItemFlag.ItemIsEditable if index.column() else base

    def data(self, index, role=Qt.ItemDataRole.DisplayRole):
        row, column = index.row(), index.column()
        if role in (Qt.ItemDataRole.DisplayRole, Qt.ItemDataRole.EditRole):
            if column == 0:
                return int(self.indices[row]) + 1
            if column == 1:
                return chemical_symbols[self.numbers[row]]
            return f"{self.positions[row, column - 2]:.4f}"
        if role == Qt.ItemDataRole.TextAlignmentRole and column != 1:
            return int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        return None

    def setData(self, index, value, role=Qt.ItemDataRole.EditRole):
        if role != Qt.ItemDataRole.EditRole or not index.column():
            return False
        text = str(value).strip()
        if text == self.data(index):
            return False  # opening and closing a cell must not round the value
        if index.column() == 1:
            number = atomic_numbers.get(text.capitalize())
            if not number:
                return False
            self.numbers[index.row()] = number
        else:
            try:
                number = float(text.replace(",", "."))
            except ValueError:
                return False
            if not np.isfinite(number):
                return False
            self.positions[index.row(), index.column() - 2] = number
        self.dataChanged.emit(index, index)
        return True


class AtomsDialog(SpecimenDialog):
    """Table of the selected atoms, or of all atoms if none are selected."""

    def __init__(self, view):
        chosen = sorted(view.model.selection)
        total = len(view.model)
        listed = f"{plural(len(chosen), 'selected atom')}" if chosen else f"All {plural(total)}"
        super().__init__(
            "Edit atoms", view, "Apply", f"{listed}. Double-click an element or a coordinate to change it."
        )
        self.resize(480, 560)
        self.table = AtomTable(view.model.structure, chosen or range(total), self)
        table_view = QTableView()
        table_view.setAccessibleName("Atoms")
        table_view.setModel(self.table)
        table_view.verticalHeader().hide()
        table_view.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.body.insertWidget(1, table_view, 1)
        self.element = element_combo(chemical_symbols[1:])
        self.element.insertItem(0, "No change", None)
        self.element.setCurrentIndex(0)
        labelled_row(self.grid, "Change all listed to", self.element)
        self.shift = [NumberField(0, -1e4, 1e4, 4, 0.1, "Å") for _ in range(3)]
        add_group(self.grid, "Move all listed by", self.shift, "xyz")

    def apply(self):
        numbers = self.table.numbers.copy()
        if self.element.currentData() is not None:
            numbers[:] = atomic_numbers[self.element.currentData()]
        positions = self.table.positions + [f.value() for f in self.shift]
        indices = self.table.indices

        def edit(atoms):
            recipes.change_elements(atoms, indices, numbers)
            atoms.positions[indices] = positions

        self.view.commit("Edit atoms", edit, message=f"Changed {plural(len(indices))}.")


class AddAtomDialog(SpecimenDialog):
    def __init__(self, view):
        super().__init__("Add atom", view, "Add", "Position in specimen coordinates.")
        self.element = element_combo(chemical_symbols[1:], "C")
        labelled_row(self.grid, "Element", self.element)
        self.position = [NumberField(0, -1e4, 1e4, 4, 0.1, "Å") for _ in range(3)]
        add_group(self.grid, "Position", self.position, "xyz")

    def apply(self):
        position = np.array([f.value() for f in self.position])
        existing = self.view.model.structure.positions
        if len(existing) and np.linalg.norm(existing - position, axis=1).min() < 0.5:
            raise WorkbenchError(
                "atom_overlap", "There is already an atom within 0.5 Å of this position.", "Choose another position."
            )
        symbol = self.element.currentData()
        if len(existing):
            self.view.commit("Add atom", lambda a: a.append(Atom(symbol, position)), message=f"Added {symbol}.")
        else:
            self.view.set_specimen(Atoms([symbol], [position]), "Built atom by atom")


class RotateAtomsDialog(SpecimenDialog):
    """Turn only the selected atoms, unlike tilting the whole specimen."""

    def __init__(self, view):
        super().__init__(
            "Rotate selected atoms",
            view,
            "Rotate",
            f"Turns {plural(len(view.model.selection), 'selected atom')} about their centre. The other atoms "
            "stay, so distances to them change.",
        )
        self.axis = QComboBox()
        for name, vector in (
            ("Beam (out of the screen)", view.model.view.axes[:, 2]),
            ("Screen right", view.model.view.axes[:, 0]),
            ("Screen up", view.model.view.axes[:, 1]),
            ("x", (1, 0, 0)),
            ("y", (0, 1, 0)),
            ("z", (0, 0, 1)),
        ):
            self.axis.addItem(name, tuple(float(v) for v in vector))
        labelled_row(self.grid, "About the axis", self.axis, "rotate_atoms")
        self.angle = NumberField(10, -360, 360, 3, 5, "°")
        labelled_row(self.grid, "Angle", self.angle)

    def apply(self):
        model = self.view.model
        if not model.selection:
            raise WorkbenchError("no_selection", "No atoms are selected.")
        self.view.canvas.cancel_gesture()
        model.rotate_selected(self.angle.value(), self.axis.currentData())
        self.view.message.emit(f"Rotated {plural(len(model.selection))}.")


class SelectElementDialog(SpecimenDialog):
    def __init__(self, view):
        super().__init__("Select by element", view, "Select")
        symbols = [chemical_symbols[z] for z in np.unique(view.model.structure.numbers)]
        self.element = element_combo(symbols)
        labelled_row(self.grid, "Element", self.element)
        self.extend = QCheckBox("Add to the current selection")
        self.grid.addWidget(self.extend, self.grid.rowCount(), 1)

    def apply(self):
        number = atomic_numbers[self.element.currentData()]
        chosen = set(np.flatnonzero(self.view.model.structure.numbers == number).tolist())
        self.view.select(chosen | self.view.model.selection if self.extend.isChecked() else chosen)


# -- cell, boundaries and size -----------------------------------------------
def cell_from_parameters(parameters, current):
    """Cell with new lengths and angles that keeps the orientation of ``current``.

    ASE's standard setting puts a along x. Applying that to a cell in another
    setting would turn the lattice relative to the atoms.
    """
    new = Cell.fromcellpar(parameters).array
    if current.rank == 3:
        standard = Cell.fromcellpar(current.cellpar()).array
        new = new @ np.linalg.solve(standard, current.array)
    return new


class CellDialog(SpecimenDialog):
    def __init__(self, view):
        super().__init__("Cell and boundaries", view, "Apply")
        atoms = view.model.structure
        self.original = atoms.cell.copy()
        self.was_finite = not atoms.pbc.any()
        self.mode = QComboBox()
        self.mode.addItems(["Lengths and angles", "Edge vectors"])
        labelled_row(self.grid, "Describe the cell by", self.mode, "box")
        self.stack = QStackedWidget()
        self.body.addWidget(self.stack)
        self.parameters = [ExactField.create(0, low=0, high=1e5, decimals=4, step=0.1, unit="Å") for _ in range(3)]
        self.parameters += [ExactField.create(90, low=1, high=179, decimals=3, step=1, unit="°") for _ in range(3)]
        page, grid = QWidget(), QGridLayout()
        page.setLayout(grid)
        grid.setColumnStretch(1, 1)
        for field, name in zip(
            self.parameters,
            (
                "Length a",
                "Length b",
                "Length c",
                "Angle α (between b and c)",
                "Angle β (between a and c)",
                "Angle γ (between a and b)",
            ),
        ):
            labelled_row(grid, name, field)
        self.stack.addWidget(page)
        self.vectors = [ExactField.create(0, low=-1e5, high=1e5, decimals=4, step=0.1, unit="Å") for _ in range(9)]
        page, grid = QWidget(), QGridLayout()
        page.setLayout(grid)
        for i, name in enumerate("abc"):
            add_group(grid, f"Edge {name}", self.vectors[3 * i : 3 * i + 3], "xyz")
        self.stack.addWidget(page)
        self.pbc = [QCheckBox(name) for name in "abc"]
        for box, value in zip(self.pbc, atoms.pbc):
            box.setChecked(bool(value))
            box.toggled.connect(self.refresh)
        options = QGridLayout()
        options.setColumnStretch(1, 1)
        add_group(options, "Repeats along", self.pbc, ("", "", ""), "boundaries")
        for box, name in zip(self.pbc, "abc"):
            box.setAccessibleName(f"Repeats along {name}")
        self.fractional = QCheckBox("Keep fractional positions")
        labelled_row(options, "Atoms", self.fractional, "fractional")
        self.body.addLayout(options)
        self.warning = role_label("", "warning")
        self.body.addWidget(self.warning)
        self._fill(self.original)
        self.mode.currentIndexChanged.connect(self._switch)
        self.refresh()

    def _fill(self, cell):
        self._base = Cell(np.array(cell))
        for field, value in zip(self.parameters, self._base.cellpar()):
            field.set_exact(value)
        for field, value in zip(self.vectors, self._base.array.ravel()):
            field.set_exact(value)

    def cell(self, mode=None):
        """Cell described by the fields; untouched fields keep their exact value."""
        if (self.mode.currentIndex() if mode is None else mode) == 1:
            return np.array([f.exact() for f in self.vectors]).reshape(3, 3)
        values = [f.exact() for f in self.parameters]
        if all(f.value() == f._shown for f in self.parameters):
            return self._base.array.copy()
        if min(values[:3]) <= 0:
            raise WorkbenchError("no_cell", "Every cell length must be greater than zero.")
        return cell_from_parameters(values, self._base)

    def _switch(self, index):
        try:
            self._fill(self.cell(1 - index))
        except Exception:
            self._fill(self._base.array)  # incomplete numbers: start from the last valid cell
        self.stack.setCurrentIndex(index)

    def refresh(self, *_):
        repeats = any(box.isChecked() for box in self.pbc)
        self.warning.setVisible(self.was_finite and repeats)
        self.warning.setText(
            "This turns a finite specimen into a repeating one. Copies of it will touch or overlap "
            "if the cell does not match a real crystal."
        )

    def apply(self):
        cell = self.cell()
        pbc = [box.isChecked() for box in self.pbc]
        if not np.isfinite(cell).all() or abs(np.linalg.det(cell)) < 1e-6:
            raise WorkbenchError(
                "no_cell",
                "The cell has no volume.",
                "Use three edges that are longer than zero and do not lie in one plane.",
            )
        scale = self.fractional.isChecked()
        if scale and self.original.rank != 3:
            raise WorkbenchError(
                "no_cell", "Fractional positions need an existing cell.", "Switch off “Keep fractional positions”."
            )

        def edit(atoms):
            changed = not np.array_equal(cell, atoms.cell.array)
            if changed:
                atoms.set_cell(cell, scale_atoms=scale)
                if scale:  # the stretched piece no longer has its recorded lattice
                    atoms.info.pop(recipes.CRYSTAL_CELL_KEY, None)
            atoms.set_pbc(pbc)

        self.view.commit("Change cell", edit, refit=True, message="Cell and boundaries updated.")


class RepeatDialog(SpecimenDialog):
    def __init__(self, view):
        super().__init__("Repeat cell", view, "Repeat")
        self.counts = [IntField(2 if p else 1) for p in view.model.structure.pbc]
        add_group(self.grid, "Copies along", self.counts, "abc", "repeat")
        self.preview = self.preview_label()
        for field in self.counts:
            field.valueChanged.connect(self.refresh)
        self.refresh()

    def values(self):
        return [f.value() for f in self.counts]

    def refresh(self, *_):
        atoms = self.view.model.structure

        def text():
            count = recipes.check_atom_count(len(atoms) * int(np.prod(self.values())))
            size = " × ".join(f"{v:.1f}" for v in atoms.cell.lengths() * self.values())
            return f"Result: {plural(count)}, cell {size} Å."

        self.report(self.preview, text)

    def apply(self):
        values = self.values()
        recipes.check_atom_count(len(self.view.model) * int(np.prod(values)))
        self.view.commit(
            "Repeat", lambda a: a.repeat(values), refit=True, message=f"Repeated {' × '.join(map(str, values))}."
        )


class SupercellDialog(SpecimenDialog):
    def __init__(self, view):
        super().__init__("Supercell", view, "Create")
        self.entries = [IntField(value, -50, 50) for value in (2, 0, 0, 0, 2, 0, 0, 0, 1)]
        for i in range(3):
            add_group(
                self.grid,
                f"New edge {'abc'[i]} =",
                self.entries[3 * i : 3 * i + 3],
                ("a", "b", "c"),
                "supercell" if i == 0 else None,
            )
        self.preview = self.preview_label()
        for field in self.entries:
            field.valueChanged.connect(self.refresh)
        self.refresh()

    def matrix(self):
        return np.array([f.value() for f in self.entries]).reshape(3, 3)

    def count(self):
        volume = abs(round(np.linalg.det(self.matrix())))
        if not volume:
            raise WorkbenchError("bad_supercell", "These edges lie in one plane, so the cell has no volume.")
        return recipes.check_atom_count(len(self.view.model) * volume)

    def refresh(self, *_):
        self.report(self.preview, lambda: f"Result: {plural(self.count())}.")

    def apply(self):
        self.count()
        matrix, lost = self.matrix(), other_constraints(self.view.model.structure)
        self.view.commit(
            "Supercell", lambda a: make_supercell(a, matrix), selection=(), refit=True, message="Supercell created."
        )
        self.view.show_notice(constraint_notice(lost))


class VacuumDialog(SpecimenDialog):
    def __init__(self, view):
        super().__init__("Centre and vacuum", view, "Apply")
        self.set_vacuum = QCheckBox("Set the vacuum, not only centre")
        self.set_vacuum.setChecked(True)
        self.grid.addWidget(self.set_vacuum, self.grid.rowCount(), 1)
        self.vacuum = NumberField(8, 0, 1000, 2, 1, "Å")
        labelled_row(self.grid, "Vacuum on each side", self.vacuum, "vacuum")
        self.set_vacuum.toggled.connect(self.vacuum.setEnabled)
        self.periodic = view.model.structure.pbc.copy()
        self.axes = [QCheckBox(name) for name in "abc"]
        for box, repeats in zip(self.axes, self.periodic):
            box.setChecked(not repeats)
            box.toggled.connect(self.refresh)
        add_group(self.grid, "Along", self.axes, ("", "", ""))
        for box, name in zip(self.axes, "abc"):
            box.setAccessibleName(f"Along {name}")
        self.set_vacuum.toggled.connect(self.refresh)
        self.warning = role_label("", "warning")
        self.body.addWidget(self.warning)
        self.refresh()

    def chosen(self):
        return [i for i, box in enumerate(self.axes) if box.isChecked()]

    def refresh(self, *_):
        gaps = [name for name, box, p in zip("abc", self.axes, self.periodic) if box.isChecked() and p]
        self.warning.setVisible(not self.chosen() or (bool(gaps) and self.set_vacuum.isChecked()))
        self.warning.setText(
            f"The specimen repeats along {' and '.join(gaps)}. Vacuum there separates the copies by empty gaps. "
            "The repeating boundaries stay on."
            if gaps
            else "Choose at least one direction."
        )
        self.ok_button.setEnabled(bool(self.chosen()))

    def apply(self):
        axes, vacuum = self.chosen(), self.vacuum.value() if self.set_vacuum.isChecked() else None
        if not axes:
            raise WorkbenchError("no_axis", "Choose at least one direction.")
        if vacuum is None and self.view.model.structure.cell.rank < 3:
            raise WorkbenchError("no_cell", "There is no cell to centre in.", "Set the vacuum as well.")

        def edit(atoms):
            atoms.center(vacuum=vacuum, axis=axes)
            if abs(np.linalg.det(atoms.cell.array)) < 1e-6:
                raise WorkbenchError(
                    "no_cell",
                    "The cell would have no volume.",
                    "Use a vacuum greater than zero, along every direction without a cell.",
                )

        self.view.commit("Centre and vacuum", edit, refit=True, message="Specimen centred.")


class FitBoxDialog(SpecimenDialog):
    def __init__(self, view):
        super().__init__("Fit box for any tilt", view, "Fit box")
        self.vacuum = NumberField(5, 0, 1000, 2, 1, "Å")
        labelled_row(self.grid, "Vacuum on each side", self.vacuum, "fit_box")
        self.preview = self.preview_label()
        self.vacuum.valueChanged.connect(self.refresh)
        self.refresh()

    def refresh(self, *_):
        self.report(
            self.preview,
            lambda: "Box side: {:.1f} Å.".format(
                fit_tilt_safe_box(self.view.model.structure, self.vacuum.value()).cell.lengths()[0]
            ),
        )

    def apply(self):
        vacuum = self.vacuum.value()
        self.view.commit(
            "Fit box",
            lambda a: fit_tilt_safe_box(a, vacuum),
            refit=True,
            message="Calculation box fitted. Any tilt is possible.",
        )


class CutDialog(SpecimenDialog):
    EXACT_BELOW = 30_000

    def __init__(self, view):
        super().__init__(
            "Cut finite specimen",
            view,
            "Cut",
            "The piece is cut as you see it now: width and height on the screen, thickness along the beam.",
        )
        self.shape = QComboBox()
        for name, key in (("Block", "block"), ("Disc", "disc"), ("Sphere", "sphere")):
            self.shape.addItem(name, key)
        labelled_row(self.grid, "Shape", self.shape, "cut")
        self.width_field = NumberField(30, 1, 2000, 1, 5, "Å")
        self.height_field = NumberField(30, 1, 2000, 1, 5, "Å")
        self.thickness = NumberField(20, 1, 2000, 1, 5, "Å")
        self.diameter = NumberField(30, 1, 2000, 1, 5, "Å")
        self.vacuum = NumberField(5, 0, 200, 1, 1, "Å")
        self._rows = {
            "width": labelled_row(self.grid, "Width", self.width_field),
            "height": labelled_row(self.grid, "Height", self.height_field),
            "diameter": labelled_row(self.grid, "Diameter", self.diameter),
            "thickness": labelled_row(self.grid, "Thickness", self.thickness),
        }
        labelled_row(self.grid, "Vacuum on each side", self.vacuum, "vacuum")
        self.preview = self.preview_label()
        self.timer = QTimer(self, singleShot=True, interval=200)
        self.timer.timeout.connect(self.refresh)
        for field in (self.width_field, self.height_field, self.thickness, self.diameter):
            field.valueChanged.connect(lambda *_: self.timer.start())
        self.shape.currentIndexChanged.connect(self._show_shape)
        self._show_shape()

    def _show_shape(self, *_):
        shape = self.shape.currentData()
        visible = {
            "block": ("width", "height", "thickness"),
            "disc": ("diameter", "thickness"),
            "sphere": ("diameter",),
        }[shape]
        for name, row in self._rows.items():
            show_row(self.grid, row, name in visible)
        self.refresh()

    def dimensions(self):
        shape, d = self.shape.currentData(), self.diameter.value()
        if shape == "block":
            return self.width_field.value(), self.height_field.value(), self.thickness.value()
        return d, d, self.thickness.value() if shape == "disc" else d

    def estimate(self):
        atoms = self.view.model.structure
        fill = {"block": 1, "disc": np.pi / 4, "sphere": np.pi / 6}[self.shape.currentData()]
        return int(round(np.prod(self.dimensions()) * fill * len(atoms) / atoms.get_volume()))

    def cut(self):
        estimate = self.estimate()
        if self.view.model.structure.pbc.all():
            recipes.check_atom_count(estimate)
        model = self.view.model
        return recipes.cut_piece(
            model.structure,
            model.view.axes,
            *self.dimensions(),
            self.vacuum.value(),
            self.shape.currentData(),
            model.crystal_cell(),
        )

    def refresh(self, *_):
        def text():
            estimate = self.estimate()
            if estimate > self.EXACT_BELOW:
                return f"About {plural(recipes.check_atom_count(estimate))}. {FINITE_EXPLANATION}"
            return f"{plural(len(self.cut()))}. {FINITE_EXPLANATION}"

        self.report(self.preview, text)

    def apply(self):
        piece, lost = self.cut(), other_constraints(self.view.model.structure)
        self.view.commit(
            "Cut finite specimen",
            lambda a: piece,
            selection=(),
            refit=True,
            message=f"Cut a finite specimen of {plural(len(piece))}.",
        )
        self.view.show_notice(constraint_notice(lost))


# -- orientation ---------------------------------------------------------------
class DirectionDialog(SpecimenDialog):
    """Zone axis [u v w], or plane normal (h k l) when ``plane`` is true."""

    def __init__(self, view, plane=False):
        super().__init__("Plane normal" if plane else "Zone axis", view, "Set view")
        self.plane = plane
        self.lattice = view.model.crystal_cell()
        self.indices = [IntField(value, -20, 20) for value in (1, 1, 0)]
        add_group(
            self.grid,
            "Plane (h k l)" if plane else "Direction [u v w]",
            self.indices,
            "hkl" if plane else "uvw",
            "plane_normal" if plane else "zone_axis",
        )
        notes = []
        if not view.model.structure.pbc.any():
            notes.append("The indices refer to the crystal that this piece was cut from.")
        if self.lattice is not None and not np.allclose(self.lattice.angles(), 90, atol=0.01):
            notes.append(
                "The cell is not rectangular (angles "
                + ", ".join(f"{v:.0f}" for v in self.lattice.angles())
                + "°). The indices refer to this cell, not to a conventional cubic one."
            )
        if notes:
            self.body.addWidget(role_label(" ".join(notes)))
        self.preview = self.preview_label()
        for field in self.indices:
            field.valueChanged.connect(self.refresh)
        self.refresh()

    def values(self):
        return [f.value() for f in self.indices]

    def axes(self):
        if self.lattice is None:
            raise WorkbenchError("no_lattice", "Zone axes and planes need a repeating crystal.")
        if not any(self.values()):
            raise WorkbenchError("bad_direction", "At least one index must be different from zero.")
        if self.plane:
            return recipes.plane_normal_view(self.values(), self.lattice)
        return zone_axis_view(self.values(), self.lattice)

    def refresh(self, *_):
        def text():
            beam = self.axes()[:, 2]
            now = self.view.model.view.axes[:, 2]
            angle = np.degrees(np.arctan2(np.linalg.norm(np.cross(beam, now)), beam @ now))
            return f"Beam direction turns by {angle:.1f}° from the present view."

        self.report(self.preview, text)

    def apply(self):
        self.view.align(self.values(), self.plane)


class MatrixDialog(SpecimenDialog):
    """Nine direction cosines. Untouched values keep their full precision."""

    def __init__(self, view):
        super().__init__(
            "Exact view matrix", view, "Set view", "Directions of the screen and the beam in specimen coordinates."
        )
        axes = view.model.view.axes
        self.fields = []
        for column, name in enumerate(("Screen right", "Screen up", "Beam")):
            row = [ExactField.create(axes[i, column], low=-1, high=1, decimals=10, step=0.01) for i in range(3)]
            for field in row:
                field.setMinimumWidth(128)
            self.fields.append(row)
            add_group(self.grid, name, row, "xyz", "matrix" if column == 0 else None)

    def matrix(self):
        entered = np.array([[f.exact() for f in row] for row in self.fields]).T
        if np.linalg.det(entered) > 0:
            try:
                return recipes.validated_axes(entered)
            except ValueError:
                u, _, vt = np.linalg.svd(entered)
                nearest = u @ vt
                if np.abs(nearest - entered).max() < 0.005:
                    return nearest
        raise WorkbenchError(
            "bad_matrix",
            "These directions are not a rotation.",
            "They must be at right angles to each other, have length 1, and beam must equal right × up.",
        )

    def apply(self):
        self.view.set_orientation(self.matrix(), {"orientation_source": "matrix"}, "View matrix set.")
