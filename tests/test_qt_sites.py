"""Partly occupied sites and unnamed atom types in the window."""

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pytestqt")
import ase.io
from ase import Atoms
from ase.spacegroup import crystal
from test_qt_main import make_window, settings, window  # noqa: F401

from abtem_ase_workbench.gui_qt.specimen_dialogs import TypesDialog

pytestmark = pytest.mark.gui


def alloy():
    atoms = crystal(
        ["Cu"], [(0, 0, 0)], spacegroup=225, cellpar=[3.75] * 3 + [90] * 3, occupancies=[0.75], onduplicates="keep"
    )
    atoms.info["occupancy"] = {"0": {"Cu": 0.75, "Au": 0.25}}
    return atoms


def test_fillings_are_offered_only_for_shared_sites(window):  # noqa: F811
    panel = window.panel
    panel.set_expanded_sections(list(panel.sections))
    window.view.set_specimen(alloy(), "alloy")
    field = panel.extra["occupancy.configurations"]
    assert not field.isHidden()
    field.setValue(16)
    assert window.current_request().occupancy.configurations == 16
    window.view.set_specimen(crystal(["Cu"], [(0, 0, 0)], spacegroup=225, cellpar=[3.6] * 3 + [90] * 3), "copper")
    assert window.current_request().occupancy.configurations == 0 and field.isHidden()


def test_new_windows_place_atoms_exactly(window):  # noqa: F811
    assert window.current_request().numerics.projection == "infinite_exact"


def test_elements_of_lammps_types(window, tmp_path):  # noqa: F811
    path = tmp_path / "quartz.data"
    three = Atoms("SiO2", [(0.5, 0.5, 0.5), (2, 1, 1), (1, 3, 2)], cell=[5, 5, 6], pbc=True)
    ase.io.write(path, three, format="lammps-data", specorder=["Si", "O"])
    view = window.view
    view.open_path(path)
    assert "Elements of atom types" in view.notice_text and view.actions["types"].isEnabled()
    dialog = TypesDialog(view)
    dialog.accept()
    assert view.model.structure.get_chemical_symbols() == ["H", "He", "He"]  # nothing chosen, nothing changed
    for kind, symbol in {1: "Si", 2: "O"}.items():
        dialog.elements[kind].setCurrentIndex(dialog.elements[kind].findData(symbol))
    dialog.accept()
    assert view.model.structure.get_chemical_symbols() == ["Si", "O", "O"] and view.notice_text == ""
    np.testing.assert_allclose(view.model.structure.positions[1], [2, 1, 1])
    view.undo()
    assert view.model.structure.get_chemical_symbols() == ["H", "He", "He"]
