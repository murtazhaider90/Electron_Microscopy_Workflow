"""Dialogs that change, add, rotate or select single atoms."""

import numpy as np
from ase import Atom, Atoms
from ase.data import atomic_numbers, chemical_symbols
from PySide6.QtCore import QAbstractTableModel, QModelIndex, Qt
from PySide6.QtWidgets import QCheckBox, QComboBox, QHeaderView, QTableView

from ..core.errors import WorkbenchError
from ..core.specimen_tools import assign_elements_by_type, lammps_types, types_name_no_elements
from ..specimen import model as recipes
from .dialog_parts import SpecimenDialog, add_group, element_combo, plural
from .widgets import NumberField, labelled_row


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

        self.view.commit("Edit atoms", edit, message=f"Changed {plural(len(indices))}")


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
            self.view.commit("Add atom", lambda a: a.append(Atom(symbol, position)), message=f"Added {symbol}")
        else:
            self.view.set_specimen(Atoms([symbol], [position]), "Built atom by atom")


class TypesDialog(SpecimenDialog):
    """Say which element each atom type of a LAMMPS file is."""

    def __init__(self, view):
        atoms = view.model.structure
        known = not types_name_no_elements(atoms)
        super().__init__(
            "Elements of the atom types",
            view,
            "Assign",
            "The file numbers its atom types. Choose the element of each type; it decides how strongly atoms scatter.",
        )
        types, masses = atoms.arrays["type"], atoms.get_masses() if atoms.has("masses") else None
        self.elements = {}
        for kind in lammps_types(atoms):
            chosen = types == kind
            current = chemical_symbols[atoms.numbers[chosen][0]] if known else None
            field = element_combo(chemical_symbols[1:], current)
            if current is None:
                field.insertItem(0, "Choose…", None)
                field.setCurrentIndex(0)
            mass = f", {masses[chosen][0]:.4g} u" if masses is not None else ""
            labelled_row(self.grid, f"Type {kind} ({plural(int(chosen.sum()))}{mass})", field)
            self.elements[kind] = field

    def apply(self):
        chosen = {kind: field.currentData() for kind, field in self.elements.items()}
        missing = [str(kind) for kind, symbol in chosen.items() if symbol is None]
        if missing:
            raise WorkbenchError("missing_element", f"Choose an element for type {', '.join(missing)}.")

        def change(atoms):
            assigned = assign_elements_by_type(atoms, chosen)
            atoms.numbers[:] = assigned.numbers
            if assigned.has("masses"):
                atoms.arrays["masses"] = assigned.arrays["masses"]

        names = ", ".join(f"type {kind} is {symbol}" for kind, symbol in chosen.items())
        self.view.commit("Assign elements", change, message=names.capitalize())
        self.view.show_notice("")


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
        self.view.message.emit(f"Rotated {plural(len(model.selection))}")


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
