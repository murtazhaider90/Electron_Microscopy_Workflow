"""Phase-2 GUI cleanup checks (marked gui)."""

import numpy as np
import pytest

EXPECTED_TABS = [
    "Structure & Orientation",
    "Sample Preparation",
    "Microscope Setup",
    "TEM / HRTEM Image",
    "Diffraction",
    "Preview & Sweep",
    "2D Materials",
    "Results & Export",
    "Help / About",
]


@pytest.fixture
def tool(si_bulk):
    try:
        from ase.gui.gui import GUI

        gui = GUI(images=[si_bulk])
    except Exception as e:
        pytest.skip(f"no display: {e}")
    import ase.gui.ui as ui

    ui.error = lambda *a, **k: None
    ui.ask_question = lambda *a, **k: True
    return gui.abtem_tem_window()


@pytest.mark.gui
def test_nine_tabs_and_title(tool):
    names = [tool._notebook.tab(t, "text") for t in tool._notebook.tabs()]
    assert names == EXPECTED_TABS
    assert "Workbench" in tool.win.win.title()


@pytest.mark.gui
def test_new_widgets_exist(tool):
    for a in ("preset_box", "rep_x", "rep_y", "rep_z", "vacuum", "results_listbox", "lbl_structure", "lbl_sweep_count"):
        assert hasattr(tool, a), a


@pytest.mark.gui
def test_preset_applies(tool):
    tool.preset_box.widget.current(3)  # HRTEM 300 kV
    tool.on_apply_preset()
    assert float(tool.voltage.value) == 300.0


@pytest.mark.gui
def test_repeat_builds_supercell(tool):
    tool.rep_x.value = 2
    tool.rep_y.value = 1
    tool.rep_z.value = 1
    tool.on_apply_repeat()
    assert len(tool.gui.atoms) == 16  # Si8 * 2


@pytest.mark.gui
def test_sweep_count_estimate(tool):
    tool.bench_defocus.value = "-1,-2,-3"
    tool.bench_focal.value = "2,4"
    tool.bench_angular.value = "0.2e-3"
    tool._update_sweep_count()
    assert "6 images" in tool.lbl_sweep_count.text


@pytest.mark.gui
def test_validation(tool):
    # periodic Si with a huge grid -> soft warning, no hard error
    tool.image_size.value = 4096
    tool.wave_res.value = 4096
    hard, soft = tool._validate_before("image")
    assert not hard
    assert any("Large grid" in s for s in soft)


@pytest.mark.gui
def test_repro_script(tool):
    s = tool._build_repro_script()
    assert "simulate_tem_from_atoms" in s and "view_axes" in s


@pytest.mark.gui
def test_current_view_matrix_is_exact_source(tool):
    axes = np.asarray(tool.gui.axes, float).copy()
    assert np.array_equal(tool._current_view_axes(), axes)


@pytest.mark.gui
def test_structure_summary(tool):
    tool._update_structure_summary()
    assert "Si8" in tool.lbl_structure.text


def type_into(field, text):
    entry = field.entry
    entry.winfo_toplevel().deiconify()
    entry.focus_force()
    entry.update()
    entry.delete(0, "end")
    for character in text:
        entry.event_generate("<KeyPress>", keysym={",": "comma", ".": "period"}.get(character, character))
        entry.event_generate("<KeyRelease>", keysym={",": "comma", ".": "period"}.get(character, character))
    entry.update()


@pytest.mark.gui
def test_the_sweep_count_follows_typing(tool):
    """Up to 2.1 the binding failed inside "except Exception: pass", so the count never changed."""
    tool._notebook.select(tool._preview_tab)
    type_into(tool.bench_defocus, "1,2,3")
    assert tool.bench_defocus.value == "1,2,3"
    assert "3 × 4 × 4 = 48 images" in tool.lbl_sweep_count.text


@pytest.mark.gui
def test_database_tab_loads_searches_and_records(tool, tmp_path):
    """The same silent failure had disabled the search while typing."""
    from pathlib import Path

    tab, sample = tool._database, Path(__file__).parents[1] / "examples" / "sample_2dmatpedia.jsonl"
    tab._source.widget.current(1)
    tab._path.value = str(sample)
    tab._read()
    everything = tab._listbox.size()
    assert everything > 1
    formula = tab._entries[1].formula
    tool._notebook.select(6)
    type_into(tab._search, formula)
    assert 0 < tab._listbox.size() < everything
    tab._listbox.selection_set(0)
    tab._show_details()
    assert formula in tab._details.text
    tab._load_selected()
    record = tool._extra_metadata()
    assert record["structure_formula"] == formula and record["structure_source"] == "2dmatpedia_json"
    tool.gui.new_atoms(tool.gui.atoms.copy())  # another structure: its source is unknown
    tool._refresh_view_readout()
    assert tool._extra_metadata()["structure_source"] is None


@pytest.mark.gui
def test_errors_are_shown_and_logged(tool, tmp_path, caplog, monkeypatch):
    import ase.gui.ui as ui

    shown = []
    monkeypatch.setattr(ui, "error", lambda *text: shown.append(text))
    broken = tmp_path / "broken.cif"
    broken.write_text("nothing")
    tool._database._path.value = str(broken)
    tool._database._read()
    assert shown[-1][0] == "Load failed" and "Traceback" in caplog.text


@pytest.mark.gui
def test_a_field_without_a_number_stops_a_run_with_a_message(tool, monkeypatch):
    import ase.gui.ui as ui

    shown = []
    monkeypatch.setattr(ui, "error", lambda *text: shown.append(text))
    tool.voltage.widget.delete(0, "end")
    tool.voltage.widget.insert(0, "high")
    tool.run()
    assert shown[-1][0] == "TEM simulation failed" and tool.status.text == "Failed."


@pytest.mark.gui
def test_the_view_readout_survives_an_error(tool, caplog, monkeypatch):
    monkeypatch.setattr(tool, "_refresh_view_readout", lambda: 1 / 0)
    tool._update_view_readout()
    tool._update_view_readout()
    assert caplog.text.count("The view readout failed") == 1  # logged once, not every 150 ms
    monkeypatch.undo()
    tool.gui.axes = np.eye(3)[[1, 2, 0]]
    tool._update_view_readout()
    assert "View direction" in tool.lbl_dir.text and tool.orientation_source == "mouse_view"
