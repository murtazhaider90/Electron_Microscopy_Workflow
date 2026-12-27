"""The tab of the ASE window's plugin that imports 2D materials from downloaded files."""

import logging
import os
import tkinter as tk
from collections.abc import Callable
from tkinter import filedialog
from typing import Any

import ase.gui.ui as ui
from ase.gui.i18n import _

from . import database_2d

log = logging.getLogger(__name__)


class DatabaseTab:
    """Load a database file or folder, search it, and hand one structure to ``load(atoms, entry)``."""

    def __init__(self, panel: Any, window: Any, status: Any, load: Callable) -> None:
        self._window, self._status, self._load = window, status, load
        self._entries = []  # everything in the file
        self._shown = []  # what the search leaves
        self._build(panel)

    def _build(self, p):
        p.add(ui.Label(_("2D Materials Database"), color="#0055aa"))
        p.add(
            _(
                "2DMatPedia and C2DB provide real computed 2D material "
                "structures. Download the database/structure files, then "
                "import them here. This avoids fake template structures."
            )
        )
        p.add(
            _('2D materials usually use PBC in x/y and vacuum in z. Use "Center slab + set 2D PBC" before simulation.')
        )
        self._source = ui.ComboBox(
            [
                _("Local structure file (CIF/POSCAR/XYZ/…)"),
                _("2DMatPedia JSON / JSONL"),
                _("C2DB folder of structures"),
                _("Materials Project API (later)"),
            ],
            values=["local", "2dmatpedia", "c2db", "mp"],
        )
        p.add([_("Database source:"), self._source])

        self._path = ui.Entry("", width=34)
        p.add([_("Path:"), self._path, ui.Button(_("Browse…"), self._browse)])
        p.add(ui.Button(_("Load database file/folder"), self._read))

        self._search = ui.Entry("", width=34)
        p.add([_("Search:"), self._search])
        self._search.entry.bind("<KeyRelease>", lambda e: self._refresh_results())

        # Results list (raw Tk listbox + scrollbar) inside the scrollable tab.
        frame = p.frame
        lb_row = tk.Frame(frame)
        lb_row.pack(anchor="w", fill="x", pady=2)
        self._listbox = tk.Listbox(lb_row, height=8, width=46, exportselection=False)
        lb_sb = tk.Scrollbar(lb_row, orient="vertical", command=self._listbox.yview)
        self._listbox.configure(yscrollcommand=lb_sb.set)
        self._listbox.pack(side="left")
        lb_sb.pack(side="left", fill="y")
        self._listbox.bind("<<ListboxSelect>>", lambda e: self._show_details())

        self._details = ui.Label(_("Material details:  (none selected)"), justify="left")
        p.add(self._details)

        p.add(ui.Button(_("Load Selected Structure into ASE"), self._load_selected))
        p.add(
            ui.Label(
                _("After loading, use the Sample Preparation tab to center the slab and set 2D boundary conditions."),
                color="gray",
            )
        )

        # Materials Project (future / disabled)
        p.add(ui.Label(_("Materials Project (planned — not yet enabled)"), color="gray"))
        api_key = ui.Entry("", width=28)
        p.add([_("API key:"), api_key])
        formula = ui.Entry("", width=16)
        p.add([_("Formula:"), formula])
        p.add(ui.Button(_("Fetch from Materials Project (disabled)"), self._explain_disabled))

    def _browse(self):
        if self._source.value == "c2db":
            path = filedialog.askdirectory(parent=self._window.win, title=_("Choose structure folder"))
        else:
            path = filedialog.askopenfilename(parent=self._window.win, title=_("Choose database / structure file"))
        if path:
            self._path.value = path

    @staticmethod
    def _entries_of(source, path):
        if source == "2dmatpedia":
            return database_2d.load_2dmatpedia(path)
        if source == "c2db":
            return database_2d.load_c2db_folder(path)
        atoms, name = database_2d.load_local_file(path), os.path.basename(path)
        formula = atoms.get_chemical_formula()
        return [database_2d.Entry(id=name, formula=formula, name=name, atoms=atoms, source="local_file", path=path)]

    def _read(self):
        source, path = self._source.value, self._path.value.strip()
        if source == "mp":
            ui.error(
                _("Not enabled"), _("Materials Project import is not enabled yet. It needs `mp-api` and an API key.")
            )
            return
        if not path or not os.path.exists(path):
            ui.error(_("No path"), _("Choose an existing file or folder."))
            return
        try:
            self._entries = self._entries_of(source, path)
        except Exception as err:  # event boundary: ASE has a parser for each format, with errors of any kind
            log.exception("A database file could not be read")
            ui.error(_("Load failed"), str(err))
            return
        self._refresh_results()
        self._status.text = _("Loaded {} entr{} from {}.").format(
            len(self._entries), "y" if len(self._entries) == 1 else "ies", os.path.basename(path)
        )

    def _refresh_results(self):
        self._shown = database_2d.filter_entries(self._entries, self._search.value)
        self._listbox.delete(0, "end")
        for entry in self._shown:
            label = "  ".join(str(x) for x in (entry.id, entry.formula, entry.name) if x)
            self._listbox.insert("end", label or "(unnamed)")

    def _selected_entry(self):
        selection = self._listbox.curselection()
        return self._shown[selection[0]] if selection else None

    def _show_details(self):
        entry = self._selected_entry()
        if entry is None:
            return
        lines = [_("Material details:"), f"id: {entry.id}", f"formula: {entry.formula}"]
        if entry.name:
            lines.append(f"name: {entry.name}")
        if entry.source:
            lines.append(f"source: {entry.source}")
        self._details.text = "\n".join(lines + [f"{key}: {value}" for key, value in entry.metadata.items()])

    def _load_selected(self):
        entry = self._selected_entry()
        if entry is None:
            ui.error(_("No selection"), _("Select a material in the list."))
            return
        try:
            atoms = entry.to_atoms()
        except database_2d.PymatgenRequired as err:
            ui.error(_("pymatgen required"), str(err))
            return
        except Exception as err:  # event boundary, as in _read()
            log.exception("A database structure could not be built")
            ui.error(_("Could not build structure"), str(err))
            return
        self._load(atoms, entry)

    def _explain_disabled(self):
        ui.error(
            _("Not enabled"), _("Materials Project import is a planned feature. It requires `mp-api` and an API key.")
        )
