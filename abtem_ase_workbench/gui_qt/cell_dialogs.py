"""Dialogs for cell, boundaries, repetition, vacuum and cutting."""

import numpy as np
from ase.cell import Cell
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QCheckBox, QComboBox, QStackedWidget, QWidget

from ..core.errors import WorkbenchError
from ..core.specimen_tools import fit_tilt_safe_box, make_supercell, other_constraints
from ..specimen import model as recipes
from .dialog_parts import FINITE_EXPLANATION, ExactField, SpecimenDialog, add_group, constraint_notice, plural
from .widgets import IntField, NumberField, form_grid, labelled_row, role_label, show_row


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
        page = QWidget()
        grid = form_grid(page)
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
        page = QWidget()
        grid = form_grid(page)
        for i, name in enumerate("abc"):
            add_group(grid, f"Edge {name}", self.vectors[3 * i : 3 * i + 3], "xyz")
        self.stack.addWidget(page)
        self.pbc = [QCheckBox(name) for name in "abc"]
        for box, value in zip(self.pbc, atoms.pbc):
            box.setChecked(bool(value))
            box.toggled.connect(self.refresh)
        options = form_grid()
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
        except (WorkbenchError, ValueError, np.linalg.LinAlgError):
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

        self.view.commit("Change cell", edit, refit=True, message="Cell and boundaries updated")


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
            "Repeat", lambda a: a.repeat(values), refit=True, message=f"Repeated {' × '.join(map(str, values))}"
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
            "Supercell", lambda a: make_supercell(a, matrix), selection=(), refit=True, message="Supercell created"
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

        self.view.commit("Centre and vacuum", edit, refit=True, message="Specimen centred")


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
            lambda: (
                f"Box side: {fit_tilt_safe_box(self.view.model.structure, self.vacuum.value()).cell.lengths()[0]:.1f} Å."  # noqa: E501
            ),
        )

    def apply(self):
        vacuum = self.vacuum.value()
        self.view.commit(
            "Fit box",
            lambda a: fit_tilt_safe_box(a, vacuum),
            refit=True,
            message="Calculation box fitted. Any tilt is possible",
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
            message=f"Cut a finite specimen of {plural(len(piece))}",
        )
        self.view.show_notice(constraint_notice(lost))
