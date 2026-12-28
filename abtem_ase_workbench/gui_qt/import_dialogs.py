"""Choose a structure out of a file with several, or out of a downloaded 2D database."""

import os

from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtWidgets import QCheckBox, QFileDialog, QLineEdit, QListWidget, QListWidgetItem, QPushButton

from .. import database_2d
from ..core.errors import WorkbenchError
from ..core.models import BOUNDARY_LABELS, boundary_kind
from ..specimen import model as recipes
from .boundary import attempt, explained_as
from .dialog_parts import SpecimenDialog, add_group, cell_text, plural
from .widgets import IntField, NumberField, form_grid, labelled_row, role_label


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
        entries, error = attempt(self._read)
        if error is None:
            self.loaded.emit(entries)
        else:
            self.failed.emit(error)

    def _read(self):
        folder = os.path.isdir(self.path)
        reader = database_2d.load_c2db_folder if folder else database_2d.load_2dmatpedia
        try:
            entries = reader(self.path)
        except (UnicodeDecodeError, OSError) as exc:
            raise WorkbenchError(
                "unreadable",
                "This file could not be read as a database.",
                "Choose a 2DMatPedia JSON file, or a folder of structure files.",
            ) from exc
        if not folder:
            entries = [e for e in entries if e._raw_structure]
        if not entries:
            raise WorkbenchError(
                "no_entries",
                "No structures were found there.",
                "Choose a 2DMatPedia JSON file, or a folder of structure files.",
            )
        return entries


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
        options = form_grid()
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
        with explained_as("bad_entry", "The structure of this entry could not be read.", "Choose another entry."):
            atoms = entry.to_atoms()
        if not len(atoms):
            raise WorkbenchError("bad_entry", "This entry contains no atoms.", "Choose another entry.")
        return atoms.copy()

    def show_entry(self, *_):
        entry = self.entry()
        if entry is None:
            return

        def text():
            atoms = self.atoms_of(entry)
            kind = BOUNDARY_LABELS[boundary_kind(atoms.pbc)].lower()
            shown = min(self.list.count(), self.MAX_LISTED)
            lines = [
                f"{shown:,} of {plural(len(self.entries), 'entry').replace('entrys', 'entries')} listed.",
                f"{atoms.get_chemical_formula()}, {plural(len(atoms))}. Cell {cell_text(atoms.cell)}. "
                f"Stored as: {kind.replace('2d', '2D').replace('3d', '3D')}.",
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
