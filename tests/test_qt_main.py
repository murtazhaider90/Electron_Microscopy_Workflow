"""The assembled application: setup, jobs, results, projects and recovery."""

from dataclasses import replace
import json

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pytestqt")
from ase import Atoms
from ase.build import bulk
from ase.io import write
from PySide6.QtCore import QSettings, Qt
from PySide6.QtWidgets import QMessageBox

from abtem_ase_workbench.application.jobs import JobService
from abtem_ase_workbench.application.sweeps import SweepPlan
from abtem_ase_workbench.core import WorkbenchError
from abtem_ase_workbench.core.api import preset_settings
from abtem_ase_workbench.gui_qt.main_window import MainWindow
from abtem_ase_workbench.gui_qt.microscope_panel import MicroscopePanel
from abtem_ase_workbench.gui_qt.sweep_dialog import SweepDialog

from test_application import fake_runner
from test_core import TILT, particle, request

pytestmark = pytest.mark.gui


@pytest.fixture
def settings(tmp_path):
    return QSettings(str(tmp_path / "settings.ini"), QSettings.Format.IniFormat)


@pytest.fixture
def make_window(qtbot, settings):
    windows = []

    def make(runner=fake_runner):
        window = MainWindow(settings, service=JobService(runner))
        windows.append(window)
        window.show()
        qtbot.waitExposed(window)
        return window

    yield make
    for window in windows:
        window._confirm_discard = lambda: True  # never wait for an answer in a test
        window.close()
        window.deleteLater()


@pytest.fixture
def window(make_window):
    out = make_window()
    out.view.set_specimen(particle(), "unit test", TILT)
    return out


def finish(window, qtbot):
    qtbot.waitUntil(lambda: not window.jobs_adapter.busy, timeout=30000)


def errors(window):
    """What the message area says went wrong."""
    return [m for m in window.message_area.messages() if m.level == "error" and m.isVisible()]


def test_starts_with_guidance_and_nothing_to_run(make_window):
    window = make_window()
    assert window.centre.currentWidget() is window.welcome
    assert not window.simulate_button.isEnabled()
    assert not window.isWindowModified()


@pytest.mark.parametrize("index", range(3))
def test_examples_are_ready_to_simulate(make_window, index):
    window = make_window()
    window.welcome.example_buttons[index].click()
    assert window.centre.currentWidget() is window.view
    assert window.simulate_button.isEnabled(), [m.text() for m in window.message_area.messages()]
    assert not window._report.warnings


def test_request_holds_the_exact_view_and_never_the_live_atoms(window):
    captured = window.current_request()
    np.testing.assert_array_equal(captured.view_axes, TILT)
    before = captured.specimen.checksum
    window.view.select_all()
    window.view.delete_selected()
    assert captured.specimen.checksum == before and len(captured.specimen) == 4
    assert captured.provenance["structure_source"] == "unit test"


def test_simulate_both_shares_one_snapshot(window, qtbot):
    window.panel.mode.setCurrentIndex(window.panel.mode.findData("both"))
    qtbot.mouseClick(window.simulate_button, Qt.MouseButton.LeftButton)
    assert not window.simulate_button.isEnabled() and window.cancel_button.isVisible()
    finish(window, qtbot)
    first, second = window.results.results
    assert [first.request.mode, second.request.mode] == ["tem", "diffraction"]
    assert first.request.specimen.checksum == second.request.specimen.checksum
    np.testing.assert_array_equal(first.request.view_axes, second.request.view_axes)
    assert window.simulate_button.isEnabled() and not window.cancel_button.isVisible()


def test_window_stays_responsive_and_cancel_works(window, qtbot):
    from PySide6.QtCore import QTimer

    ticks = []
    timer = QTimer(window)
    timer.timeout.connect(lambda: ticks.append(1))
    timer.start(10)
    window.jobs_adapter.submit(request(label="hang"))
    qtbot.waitUntil(lambda: window.jobs_adapter.service.current is not None, timeout=30000)
    count = len(ticks)
    # The job sleeps for a minute, so these ticks can only happen while it runs.
    qtbot.waitUntil(lambda: len(ticks) - count > 8, timeout=10000)
    assert window.jobs_adapter.busy
    window.cancel_button.click()
    assert not window.jobs_adapter.busy
    assert "Cancelled" in window.status.text() and not window.results.results


def test_failure_offers_the_fix_and_hides_details(window, qtbot):
    window.jobs_adapter.submit(request(label="fail"))
    finish(window, qtbot)
    (box,) = errors(window)
    assert "private detail" not in box.text() + box.informativeText()
    box.close()
    window.runs.explain(WorkbenchError("orientation_not_periodic", "s", "a"))
    labels = [b.text().replace("&", "") for b in errors(window)[-1].buttons()]
    assert any("finite" in text.lower() for text in labels), labels


def test_field_edits_keep_full_precision_elsewhere(qtbot, settings):
    panel = MicroscopePanel(settings)
    qtbot.addWidget(panel)
    exact = replace(preset_settings("hr200"), defocus_angstrom=12.3456789, cs_angstrom=1e-3 / 3)
    panel.set_settings(request(microscope=exact))
    assert panel.settings()["microscope"] == exact  # showing a value must not round it
    panel.fields["voltage_kv"].setValue(120)
    assert panel.settings()["microscope"] == replace(exact, voltage_kv=120)
    panel.fields["defocus_angstrom"].setValue(5.1)
    assert panel.settings()["microscope"].defocus_angstrom == 51.0


def test_bundled_preset_changes_only_its_own_values(qtbot, settings):
    panel = MicroscopePanel(settings)
    qtbot.addWidget(panel)
    panel.fields["defocus_angstrom"].setValue(42)
    panel.fields["coma_angstrom"].setValue(3)
    index = panel.preset.findData("lv80")
    panel.preset.setCurrentIndex(index)
    panel.preset.activated.emit(index)
    values = panel.settings()["microscope"]
    source = preset_settings("lv80")
    assert (values.voltage_kv, values.cs_angstrom, values.angular_spread_mrad) == (80, source.cs_angstrom, 1.2)
    assert (values.defocus_angstrom, values.coma_angstrom) == (420, 30)
    assert not panel.modified.isVisibleTo(panel)
    panel.fields["voltage_kv"].setValue(100)
    assert "voltage" in panel.modified.text()


def test_uncorrected_preset_brings_its_matching_focus(qtbot, settings):
    panel = MicroscopePanel(settings)
    qtbot.addWidget(panel)
    index = panel.preset.findData("conv300")
    panel.preset.setCurrentIndex(index)
    panel.preset.activated.emit(index)
    values = panel.settings()["microscope"]
    assert (values.cs_angstrom, values.defocus_angstrom) == (1.2e7, 583)


def test_own_microscope_is_remembered(qtbot, settings):
    panel = MicroscopePanel(settings)
    qtbot.addWidget(panel)
    panel.fields["cs_angstrom"].setValue(1200)
    panel.store_preset("Lab TEM")
    again = MicroscopePanel(settings)
    qtbot.addWidget(again)
    index = again.preset.findText("Lab TEM")
    assert index >= 0
    again.preset.setCurrentIndex(index)
    again.preset.activated.emit(index)
    assert again.settings()["microscope"].cs_angstrom == pytest.approx(1.2e7)


def test_results_are_stale_after_a_physical_change_only(window, qtbot):
    window.simulate()
    finish(window, qtbot)
    current = window.current_request()
    assert window.results.current.request.specimen.checksum == current.specimen.checksum
    window.view.fit()
    np.testing.assert_array_equal(window.current_request().view_axes, window.results.current.request.view_axes)
    window.panel.fields["defocus_angstrom"].setValue(-7)
    assert window.current_request().microscope != window.results.current.request.microscope


def test_project_round_trip_restores_everything(window, make_window, qtbot, tmp_path, monkeypatch):
    window.panel.fields["defocus_angstrom"].setValue(33.3)
    window.panel.mode.setCurrentIndex(window.panel.mode.findData("both"))
    window.simulate()
    finish(window, qtbot)
    path = tmp_path / "Probe ä 1.emw"
    assert window._save_to(path)
    assert not window.isWindowModified() and window.windowTitle().startswith("Probe ä 1.emw")
    saved = window.current_request()
    other = make_window()
    assert other.open_document(path)
    restored = other.current_request()
    np.testing.assert_array_equal(restored.view_axes, TILT)
    assert restored.specimen.checksum == saved.specimen.checksum
    assert restored.settings_dict() == saved.settings_dict()
    assert other.panel.mode.currentData() == "both"
    assert [r.request.request_id for r in other.results.results] == [
        r.request.request_id for r in window.results.results
    ]
    assert not other.isWindowModified()


def test_unsaved_changes_are_protected(window, tmp_path, monkeypatch):
    write(tmp_path / "next.extxyz", Atoms("Au", positions=[[0, 0, 0]], cell=[9, 9, 9]))
    assert window.isWindowModified()
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Cancel)
    assert not window.open_document(tmp_path / "next.extxyz")
    assert len(window.view.model) == 4
    assert not window.close()
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Discard)
    assert window.open_document(tmp_path / "next.extxyz")
    assert len(window.view.model) == 1


def test_unreadable_file_keeps_the_current_specimen(window, tmp_path):
    window._dirty = False
    bad = tmp_path / "bad.cif"
    bad.write_text("this is not a structure")
    assert not window.open_document(bad)
    assert len(window.view.model) == 4
    (box,) = errors(window)
    assert "Traceback" not in box.text() + box.informativeText()


def test_use_settings_returns_to_the_recorded_orientation(window, qtbot):
    window.simulate()
    finish(window, qtbot)
    window.view.reset_orientation()
    window.panel.fields["voltage_kv"].setValue(111)
    window.use_settings(window.results.current.request)
    np.testing.assert_array_equal(window.view.view_axes(), TILT)
    assert window.panel.settings()["microscope"] == window.results.current.request.microscope


def test_sweep_runs_saves_and_reports(window, qtbot, tmp_path):
    plan = SweepPlan(window.current_request("tem"), {"defocus_angstrom": [0.0, 25.0, 50.0]})
    folder = tmp_path / "sweep"
    window.start_sweep(plan, folder)
    finish(window, qtbot)
    assert [r.request.microscope.defocus_angstrom for r in window.results.results] == [0, 25, 50]
    assert len((folder / "sweep_index.csv").read_text().splitlines()) == 4
    assert "3 of 3" in window.status.text()


def test_sweep_dialog_builds_exact_values(qtbot, tmp_path):
    dialog = SweepDialog(request())
    qtbot.addWidget(dialog)
    use, start, stop, count, _ = dialog.rows["defocus_angstrom"]
    start.setValue(-5)
    stop.setValue(5)
    count.setValue(3)
    assert dialog.values() == {"defocus_angstrom": [-50.0, 0.0, 50.0]}
    (tmp_path / "keep.txt").write_text("x")
    dialog.path.setText(str(tmp_path))
    dialog.accept()
    assert dialog.plan is None or not dialog.result()
    assert "already contains files" in dialog.message.text()
    dialog.path.clear()
    dialog.accept()
    assert len(dialog.plan) == 3
    use.setChecked(False)
    assert not dialog.ok_button.isEnabled()


def test_layout_and_theme_are_remembered(make_window):
    first = make_window()
    first.set_theme("dark")
    first.panel.sections["lens"].set_expanded(True)
    first._dirty = False
    first.close()
    second = make_window()
    assert second.settings.value("theme") == "dark"
    assert second.panel.sections["lens"].expanded


def test_every_input_has_a_name(window):
    from PySide6.QtWidgets import QAbstractSpinBox, QComboBox

    window.panel.set_expanded_sections(list(window.panel.sections))
    unnamed = [w for kind in (QAbstractSpinBox, QComboBox) for w in window.findChildren(kind) if not w.accessibleName()]
    assert not unnamed, [w.objectName() or type(w).__name__ for w in unnamed]


@pytest.mark.slow
def test_real_engine_end_to_end(make_window, qtbot, tmp_path):
    """Open a file, tilt, simulate with abTEM, then see a blocked crystal tilt explained."""
    window = make_window(None)
    source = particle()
    write(tmp_path / "p.extxyz", source)
    assert window.open_document(tmp_path / "p.extxyz")
    window.view.model.orient(TILT)
    window.panel.quality.setCurrentIndex(window.panel.quality.count() - 1)
    window.panel.grid_points.setValue(64)
    window.simulate()
    qtbot.waitUntil(lambda: not window.jobs_adapter.busy, timeout=120000)
    result = window.results.current
    np.testing.assert_array_equal(np.array(result.metadata["ase_view_axes"]), TILT)
    assert result.image.shape == (64, 64)
    json.dumps(result.metadata)
    window._dirty = False
    window.view.set_specimen(bulk("Si", cubic=True), "Si", TILT)
    window.simulate()
    qtbot.waitUntil(lambda: not window.jobs_adapter.busy, timeout=120000)
    (box,) = errors(window)
    assert "cannot be simulated exactly" in box.text()


def test_zone_readout_keeps_its_sign(window):
    window.view.set_specimen(bulk("GaAs", "zincblende", a=5.653, cubic=True), "GaAs", np.diag([1.0, -1.0, -1.0]))
    assert window.view.zone_text() == "Zone axis [0 0 -1]"


def _type(qtbot, field, text):
    field.setFocus()
    field.selectAll()
    qtbot.keyClicks(field, text)


def test_keyboard_run_and_save_use_the_typed_value(window, qtbot, tmp_path):
    window.activateWindow()  # shortcuts only fire in the active window
    qtbot.waitUntil(window.isActiveWindow)
    field = window.panel.fields["defocus_angstrom"]
    for key, value in ((Qt.Key.Key_Return, 77), (Qt.Key.Key_Enter, 66)):
        _type(qtbot, field, str(value))
        qtbot.keyClick(field, key, Qt.KeyboardModifier.ControlModifier)
        finish(window, qtbot)
        assert window.results.current.request.microscope.defocus_angstrom == value * 10
    _type(qtbot, field, "88")
    assert window._save_to(tmp_path / "typed.emw")
    from abtem_ase_workbench.application.project_store import load_project

    assert load_project(tmp_path / "typed.emw").setup.microscope.defocus_angstrom == 880


def test_comma_is_a_decimal_point_never_a_thousands_separator(window, qtbot):
    field = window.panel.fields["defocus_angstrom"]
    _type(qtbot, field, "5,5")
    field.interpretText()
    assert field.value() == 5.5
    from PySide6.QtGui import QValidator

    assert field.validate("50,000", 6)[0] == QValidator.State.Invalid


def test_file_dropped_on_the_viewer_is_a_document_change(window, qtbot, tmp_path, monkeypatch):
    from PySide6.QtCore import QMimeData, QPointF, QUrl
    from PySide6.QtGui import QDropEvent

    assert not window.view.acceptDrops()  # so Qt offers the drop to the window
    write(tmp_path / "mol.extxyz", Atoms("Au", positions=[[0, 0, 0]], cell=[9, 9, 9]))
    asked = []
    monkeypatch.setattr(window, "_confirm_discard", lambda: asked.append(1) or False)
    data = QMimeData()
    data.setUrls([QUrl.fromLocalFile(str(tmp_path / "mol.extxyz"))])
    window.dropEvent(
        QDropEvent(
            QPointF(5, 5), Qt.DropAction.CopyAction, data, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier
        )
    )
    qtbot.waitUntil(lambda: bool(asked))
    assert len(window.view.model) == 4


def test_building_asks_first_and_detaches_the_old_project(window, qtbot, tmp_path, monkeypatch):
    window.simulate()
    finish(window, qtbot)
    assert window._save_to(tmp_path / "old.emw")
    opened = []

    def dialog(kind, *args, **kwargs):
        opened.append(kind)
        window.view.set_specimen(bulk("Si", cubic=True), "built")

    monkeypatch.setattr(window.view, "_open_dialog", dialog)
    window._set_dirty(True)
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Cancel)
    window.view.build()
    assert not opened and window.project_path
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Discard)
    window.view.build()
    assert opened and window.project_path is None and not window.results.results


def test_deleting_all_atoms_still_protects_results(window, qtbot):
    window.simulate()
    finish(window, qtbot)
    window.view.select_all()
    window.view.delete_selected()
    assert len(window.view.model) == 0 and window.isWindowModified()


def test_results_can_be_removed(window, qtbot):
    for _ in range(3):
        window.simulate()
        finish(window, qtbot)
    kept = [window.results.results[0], window.results.results[2]]
    window.results.history.setCurrentRow(1)
    window.results.actions["remove"].trigger()
    assert window.results.results == kept and window.results.current is kept[1]
    window.results.actions["remove"].trigger()
    window.results.actions["remove"].trigger()
    assert window.results.current is None and not window.results.actions["export"].isEnabled()


@pytest.mark.parametrize("size", [(900, 600), (1024, 700)])
def test_small_windows_show_one_complete_picture(window, qtbot, size):
    window.resize(*size)
    workspace = window.workspace
    qtbot.waitUntil(lambda: workspace.narrow)
    assert window.view.isVisible() and not window.results.isVisible()
    window.simulate()
    finish(window, qtbot)
    qtbot.waitUntil(lambda: window.results.isVisible() and not window.view.isVisible())
    needed = max(window.results.minimumSizeHint().width(), 330)
    qtbot.waitUntil(lambda: window.results.width() >= needed)
    assert not workspace.actions["both"].isEnabled() and workspace.actions["image"].isChecked()
    workspace.actions["specimen"].trigger()
    qtbot.waitUntil(lambda: window.view.isVisible() and not window.results.isVisible() and window.view.width() > 330)
    workspace.actions["both"].setEnabled(True)
    workspace.arrange("both")
    window.resize(1500, 900)
    qtbot.waitUntil(lambda: window.view.isVisible() and window.results.isVisible() and window.results.width() > 400)


def test_diffraction_sweep_offers_no_lens_settings(qtbot):
    dialog = SweepDialog(request(mode="diffraction"))
    qtbot.addWidget(dialog)
    assert list(dialog.rows) == ["voltage_kv", "numerics.grid_points", "numerics.slice_thickness_angstrom"]
    dialog.accept()
    assert {r.mode for r in dialog.plan.requests()} == {"diffraction"}


def test_particle_from_a_periodic_file_can_be_tilted_freely(make_window, tmp_path):
    """CIF and POSCAR mark every particle as repeating."""
    atoms = particle()
    atoms.pbc = True
    write(tmp_path / "particle.cif", atoms)
    window = make_window()
    assert window.open_document(tmp_path / "particle.cif")
    assert not window.view.snapshot().to_atoms().pbc.any()
    assert "single particle" in window.view.notice_text
    window.view.model.orient(TILT)
    assert window.simulate_button.isEnabled()
