"""Build a specimen from common recipes."""

import numpy as np
from ase.data import chemical_symbols
from PySide6.QtCore import Signal
from PySide6.QtWidgets import QAbstractSpinBox, QCheckBox, QComboBox, QTabWidget, QVBoxLayout, QWidget

from ..core.errors import WorkbenchError
from ..core.models import BOUNDARY_LABELS
from ..specimen import model as recipes
from .dialog_parts import FINITE_EXPLANATION, SpecimenDialog, add_group, element_combo, miller, plural
from .widgets import IntField, NumberField, form_grid, labelled_row, role_label, show_row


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
        outer.setContentsMargins(0, 8, 0, 0)
        self.grid = form_grid()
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
