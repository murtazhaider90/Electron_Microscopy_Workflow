"""The window's controls for the modes added in 2.1, scripts, and the ASE window."""

from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pytestqt")
from ase.build import bulk  # noqa: E402
from ase.io import read  # noqa: E402
from PySide6.QtCore import QProcess  # noqa: E402
from PySide6.QtWidgets import QAbstractSpinBox, QComboBox, QMessageBox  # noqa: E402

from abtem_ase_workbench.application.project_store import load_project  # noqa: E402
from abtem_ase_workbench.application.sweeps import SweepPlan  # noqa: E402
from abtem_ase_workbench.core import (
    Channel,
    MicroscopeSettings,
    NumericalSettings,
    ProbeSettings,  # noqa: E402
    ScanSettings,
    SimulationRequest,
    SimulationResult,
    SpecimenSnapshot,
    ThermalSettings,
)
from abtem_ase_workbench.core.api import run_simulation  # noqa: E402
from abtem_ase_workbench.core.models import DEFAULT_DETECTORS, Detector  # noqa: E402
from abtem_ase_workbench.gui_qt.compare_view import CompareView  # noqa: E402
from abtem_ase_workbench.gui_qt.microscope_panel import MicroscopePanel  # noqa: E402
from abtem_ase_workbench.gui_qt.export_dialog import export_items  # noqa: E402
from abtem_ase_workbench.gui_qt.result_text import changed_inputs, detail_rows  # noqa: E402
from abtem_ase_workbench.gui_qt.results_view import ResultsView  # noqa: E402
from abtem_ase_workbench.gui_qt.script_window import ScriptWindow  # noqa: E402
from abtem_ase_workbench.gui_qt.setting_dialogs import AberrationsDialog, DetectorsDialog, parse_amplitudes  # noqa: E402
from abtem_ase_workbench.gui_qt.setting_fields import EXTRA_FIELDS, setting_value  # noqa: E402
from abtem_ase_workbench.gui_qt.sweep_dialog import SweepDialog  # noqa: E402
from test_qt_main import finish, make_window, settings, window  # noqa: E402,F401

pytestmark = pytest.mark.gui
SILICON = SpecimenSnapshot.from_atoms(bulk("Si", cubic=True))
EVERYTHING = dict(
    microscope=MicroscopeSettings(
        voltage_kv=123.456789,
        defocus_angstrom=1.23456789,
        objective_aperture_mrad=11.123456,
        beam_tilt_right_mrad=1.234567,
        beam_tilt_up_mrad=-2.345678,
        higher_aberrations={"C23": 123.456789, "phi23": 12.3456789},
    ),
    numerics=NumericalSettings(320, 0.7654321, "kirkland", "finite", 7),
    thermal=ThermalSettings(9, {"Si": 0.0761234567}, 77),
    probe=ProbeSettings(21.2345678, 0.8765432, (0.1234567, -1.2345678), 17.654321),
    scan=ScanSettings(
        0.2345678,
        (0.1234567, 0.2, 3.4567891, 4.5),
        (Detector("a", 1.23456, 9.87654), Detector("q", 0, None, "quadrant")),
        1234.56789,
        12345,
        2,
        33.456789,
    ),
    thickness_step_angstrom=5.4321987,
)


def setup_message(window):  # noqa: F811
    (message,) = window.message_area.messages("setup")
    return message.text()


def full(mode, **changes):
    return SimulationRequest(SILICON, np.eye(3), mode=mode, **{**EVERYTHING, **changes})


def visible(panel):
    return {path for path, field in panel.extra.items() if not field.isHidden()}


@pytest.mark.parametrize("mode", ["tem", "diffraction", "stem", "cbed", "4dstem", "exit_wave"])
def test_every_setting_survives_the_panel_without_rounding(qtbot, settings, mode):  # noqa: F811
    panel = MicroscopePanel(settings)
    qtbot.addWidget(panel)
    request = full(mode)
    panel.set_settings(request)
    back = SimulationRequest(SILICON, np.eye(3), mode=panel.requested_modes()[0], **panel.settings())
    expected, got = request.settings_dict(), back.settings_dict()
    if mode in ("stem", "cbed", "4dstem"):  # these have no thickness series
        assert got.pop("thickness_step_angstrom") is None and expected.pop("thickness_step_angstrom")
    assert got == expected
    assert changed_inputs(request, back) == ([] if mode not in ("stem",) else [])


def test_only_settings_that_matter_are_shown(qtbot, settings):  # noqa: F811
    panel = MicroscopePanel(settings)
    qtbot.addWidget(panel)
    for index in range(panel.mode.count()):
        panel.mode.setCurrentIndex(index)
        modes = set(panel.requested_modes())
        assert visible(panel) == {path for path, item in EXTRA_FIELDS.items() if item[-1] & modes}
        assert panel.detectors_button.isHidden() == ("stem" not in modes)
        assert panel.fields["defocus_angstrom"].isHidden() == (not modes & {"tem", "stem", "cbed", "4dstem"})
        assert panel.block_direct.isHidden() == ("diffraction" not in modes)
        assert all(field.isHidden() for field in panel.area_fields)
    unnamed = [w for kind in (QAbstractSpinBox, QComboBox) for w in panel.findChildren(kind) if not w.accessibleName()]
    assert not unnamed


def test_editing_a_field_changes_only_that_setting(qtbot, settings):  # noqa: F811
    panel = MicroscopePanel(settings)
    qtbot.addWidget(panel)
    panel.set_settings(full("stem"))
    before = SimulationRequest(SILICON, np.eye(3), mode="stem", **panel.settings()).settings_dict()
    panel.extra["probe.semiangle_mrad"].setValue(30)
    after = SimulationRequest(SILICON, np.eye(3), mode="stem", **panel.settings()).settings_dict()
    assert after["probe"].pop("semiangle_mrad") == 30
    assert before["probe"].pop("semiangle_mrad") == 21.2345678
    assert before == after
    panel.extra["scan.step_angstrom"].setValue(0)
    panel.extra["scan.dose_per_angstrom2"].setValue(0)
    assert panel.scan.step_angstrom is None and panel.scan.dose_per_angstrom2 is None
    assert panel.extra["scan.step_angstrom"].text() == "Automatic"
    panel.area.setCurrentIndex(0)
    assert panel.scan.region_angstrom is None
    panel.area.setCurrentIndex(1)
    assert len(panel.scan.region_angstrom) == 4


@pytest.mark.parametrize(
    "text,value",
    [
        ("0.08", 0.08),
        ("Si 0.076, O 0.1", {"Si": 0.076, "O": 0.1}),
        ("Si=0.076;O:0.1", {"Si": 0.076, "O": 0.1}),
        ("Q 1", None),
        ("Si", None),
        ("Si 1, Si 2", None),
        ("", None),
    ],
)
def test_vibration_amplitudes(text, value):
    out = parse_amplitudes(text)
    assert out == value if value is not None else np.isnan(out)


def test_an_unreadable_amplitude_blocks_the_run(window):  # noqa: F811
    window.panel.extra["thermal.configurations"].setValue(8)
    assert window.simulate_button.isEnabled()
    window.panel.amplitudes.setText("silicon much")
    window.panel._amplitudes_changed()
    assert not window.simulate_button.isEnabled() and "amplitudes" in setup_message(window)
    window.panel.amplitudes.setText("Au 0.08")  # the other elements have no value
    window.panel._amplitudes_changed()
    assert not window.simulate_button.isEnabled() and "every element" in setup_message(window)


def test_detector_dialog(qtbot):
    dialog = DetectorsDialog(DEFAULT_DETECTORS)
    qtbot.addWidget(dialog)
    dialog.add()
    dialog.table.item(3, 0).setText("HAADF")
    dialog.accept()
    assert "own name" in dialog.message.text() and not dialog.result()
    dialog.table.item(3, 0).setText("mine")
    dialog.table.cellWidget(3, 3).setValue(5)
    dialog.accept()
    assert "outer angle" in dialog.message.text() and not dialog.result()
    dialog.table.cellWidget(3, 3).setValue(0)
    dialog.table.cellWidget(3, 1).setCurrentIndex(1)
    dialog.accept()
    assert dialog.detectors == (*DEFAULT_DETECTORS, Detector("mine", 10.0, None, "quadrant"))


def test_aberration_dialog_converts_units_and_keeps_digits(qtbot):
    dialog = AberrationsDialog({"C23": 1234.56789, "phi23": 12.0})
    qtbot.addWidget(dialog)
    dialog.fields["C34"][0].setValue(2.5)
    dialog.fields["C34"][1].setValue(-30)
    dialog.accept()
    assert dialog.aberrations == {"C23": 1234.56789, "phi23": 12.0, "C34": 25000.0, "phi34": -30.0}


def test_centring_on_a_selected_atom(window):  # noqa: F811
    panel, atoms = window.panel, window.view.snapshot()
    seen = (atoms.arrays["positions"] @ window.view.view_axes())[:, :2]
    expected = seen[1] - (seen.min(axis=0) + seen.max(axis=0)) / 2
    panel.mode.setCurrentIndex(panel.mode.findData("cbed"))
    panel.centre_button.click()
    assert panel.probe.position_angstrom == (0.0, 0.0) and "Select" in window.status.text()
    window.view.model.selection = [1]
    panel.centre_button.click()
    assert panel.probe.position_angstrom == pytest.approx(tuple(expected), abs=1e-12)
    panel.mode.setCurrentIndex(panel.mode.findData("stem"))
    panel.centre_button.click()
    assert panel.scan.region_angstrom[:2] == pytest.approx(tuple(expected), abs=1e-12)
    assert panel.area.currentData() and not panel.area_fields[0].isHidden()


# ------------------------------------------------------------------ results
def several(mode="stem", unit="Å"):
    rows, columns = 12, 18
    ramp = np.arange(rows * columns, dtype=float).reshape(rows, columns)
    channels = (
        Channel("HAADF", ramp * 1e-4, (0.2, 0.3), "Å", "fraction of the beam"),
        Channel("Average pattern", ramp[::-1] + 5, (0.1, 0.1), "1/Å", "fraction of the beam per pixel"),
    )
    return SimulationResult(
        full(mode),
        ramp / ramp.max(),
        {
            "display_channel": "HAADF",
            "actual_sampling_angstrom": [0.2, 0.3],
            "zero_angle_index": [9, 6],
            "reciprocal_sampling_inverse_angstrom": [0.1, 0.1],
            "angular_sampling_mrad": [2.5, 2.5],
            "abtem_version": "1",
            "ase_version": "1",
        },
        "2026-01-02T03:04:05+00:00",
        1.0,
        channels,
        {"data_4d": np.ones((2, 2, 3, 3))},
    )


def test_choosing_a_picture(qtbot):
    view = ResultsView()
    qtbot.addWidget(view)
    result = several()
    view.add_result(result)
    assert [view.channel.itemText(i) for i in range(view.channel.count())] == ["HAADF", "Average pattern"]
    assert view.shown.channel == "HAADF" and not view.shown.is_reciprocal
    view.canvas.set_cursor(3, 2)
    assert f"value {(2 * 18 + 3) * 1e-4:.4g}" in view.readout.text() and "fraction of the beam" in view.readout.text()
    view.contrast.set_limits(0.2, 0.4)
    view.show_channel("Average pattern")
    assert view.shown.is_reciprocal and not view.brightness.isHidden()
    assert view.canvas.calibration.centre == (9.0, 5.0)  # row 0 is the top: 12 - 1 - 6
    view.canvas.set_cursor(9, 5)
    assert "Central beam" in view.readout.text()
    state = json.loads(json.dumps(view.display_state()))
    other = ResultsView()
    qtbot.addWidget(other)
    other.set_results([result])
    other.set_display_state(state)
    assert other.shown.channel == "Average pattern"
    other.show_channel("HAADF")
    assert other.contrast.limits == pytest.approx((0.2, 0.4))
    assert view.current is result and np.array_equal(view.current.image, result.image)


def test_details_and_raw_export(qtbot, tmp_path):
    result = several().showing("HAADF")
    rows = dict(detail_rows(result))
    assert rows["Picture shown"] == "HAADF" and rows["Values"] == "fraction of the beam"
    assert rows["Probe semi-angle"] == "21.23 mrad" and "9 copies" in rows["Vibration"]
    stem, saved, failed = export_items(result, tmp_path, "scan", ["result", "raw"], None)
    assert not failed and (tmp_path / "scan_raw-HAADF.tif").exists()
    data = np.load(tmp_path / "scan_raw.npz")
    np.testing.assert_array_equal(data["channel_0"], result.channels[0].array)
    np.testing.assert_array_equal(data["data_4d"], result.arrays["data_4d"])
    record = json.loads((tmp_path / "scan_result.json").read_text(encoding="utf-8"))
    assert record["picture"]["white"] == pytest.approx(result.channels[0].array.max())


def test_comparison_uses_the_shown_picture(qtbot):
    for name, reciprocal in (("HAADF", False), ("Average pattern", True)):
        dialog = CompareView(several().showing(name))
        qtbot.addWidget(dialog)
        assert dialog.diffraction == reciprocal


CHANGES = {
    "probe": {"stem", "cbed", "4dstem"},
    "position": {"cbed"},
    "source": {"stem", "4dstem"},
    "detectors": {"stem"},
    "step": {"stem", "4dstem"},
    "pattern": {"4dstem"},
    "vibration": {"tem", "diffraction", "stem", "cbed", "4dstem"},
    "slices": {"tem", "diffraction", "stem", "cbed", "4dstem", "exit_wave"},
    "thickness": {"tem", "diffraction", "exit_wave"},
    "aperture": {"tem"},
    "tilt": {"tem", "diffraction", "stem", "cbed", "4dstem", "exit_wave"},
    "higher": {"tem", "stem", "cbed", "4dstem"},
    "defocus": {"tem", "stem", "cbed", "4dstem"},
    "device": set(),
}


@pytest.mark.parametrize("name", list(CHANGES))
def test_a_result_is_out_of_date_only_if_its_own_inputs_changed(name):
    e = EVERYTHING
    change = {
        "probe": {"probe": replace(e["probe"], semiangle_mrad=5)},
        "position": {"probe": replace(e["probe"], position_angstrom=(0, 0))},
        "source": {"probe": replace(e["probe"], source_size_angstrom=0)},
        "detectors": {"scan": replace(e["scan"], detectors=DEFAULT_DETECTORS)},
        "step": {"scan": replace(e["scan"], step_angstrom=1)},
        "pattern": {"scan": replace(e["scan"], max_angle_mrad=1)},
        "vibration": {"thermal": replace(e["thermal"], seed=3)},
        "slices": {"numerics": replace(e["numerics"], slice_thickness_angstrom=2)},
        "thickness": {"thickness_step_angstrom": 1.0},
        "aperture": {"microscope": replace(e["microscope"], objective_aperture_mrad=None)},
        "tilt": {"microscope": replace(e["microscope"], beam_tilt_up_mrad=0)},
        "higher": {"microscope": replace(e["microscope"], higher_aberrations={})},
        "defocus": {"microscope": replace(e["microscope"], defocus_angstrom=0)},
        "device": {"numerics": replace(e["numerics"], device="gpu")},
    }[name]
    for mode in ("tem", "diffraction", "stem", "cbed", "4dstem", "exit_wave"):
        assert bool(changed_inputs(full(mode), full(mode, **change))) == (mode in CHANGES[name]), mode


# ------------------------------------------------------------------- sweeps
def test_sweeps_reach_probe_and_grid_settings(qtbot):
    dialog = SweepDialog(full("stem"))
    qtbot.addWidget(dialog)
    assert "probe.semiangle_mrad" in dialog.rows and "angular_spread_mrad" not in dialog.rows
    assert dialog.rows["numerics.grid_points"][1].value() == 320
    plan = SweepPlan(full("stem"), {"probe.semiangle_mrad": [10, 20], "numerics.grid_points": [64, 128]})
    runs = plan.requests()
    assert [(r.probe.semiangle_mrad, r.numerics.grid_points) for r in runs] == [
        (10, 64),
        (10, 128),
        (20, 64),
        (20, 128),
    ]
    assert all(r.numerics.parametrization == "kirkland" and r.probe.source_size_angstrom == 0.8765432 for r in runs)
    assert setting_value(runs[0], "microscope.voltage_kv") == 123.456789


# ------------------------------------------------------------------ scripts
def command(*args):
    return [sys.executable, "-m", "emworkbench.desktop", *args]


def test_script_window_runs_only_when_asked(window, qtbot, tmp_path, monkeypatch):  # noqa: F811
    marker, script = tmp_path / "ran", tmp_path / "my script.py"
    script.write_text(
        f"""
import numpy as np, pathlib
pathlib.Path({str(marker)!r}).touch()
print("atoms:", len(atoms), view_axes.tolist() == request.view_axes.tolist())
workbench.show("Ramp", np.arange(12.).reshape(3, 4), spacing=(0.5, 0.25), quantity="things")
atoms.positions += 1
workbench.open_atoms(atoms, "moved")
""",
        encoding="utf-8",
    )
    asked = []
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: asked.append(a[2]) or QMessageBox.StandardButton.No)
    window.open_script_window()
    dialog = window.tools.script_window
    assert not dialog.run_button.isEnabled()
    dialog.path.setText(str(script))
    qtbot.wait(100)
    assert not marker.exists() and dialog.run_button.isEnabled()
    atoms = len(window.view.model)
    with qtbot.waitSignal(dialog.finished_run, timeout=60000) as signal:
        dialog.run_button.click()
        assert not dialog.run_button.isEnabled() and dialog.stop_button.isEnabled()
    assert signal.args == [True], dialog.output.toPlainText()
    assert marker.exists() and f"atoms: {atoms} True" in dialog.output.toPlainText()
    result = window.results.current
    assert result.request.mode == "script" and result.channel == "Ramp" and result.pixel_size == (0.5, 0.25)
    np.testing.assert_array_equal(result.channels[0].array, np.arange(12.0).reshape(3, 4))
    assert not window.results.is_stale and not window.results.actions["use"].isEnabled()
    assert len(asked) == 1 and "Replace the current specimen" in asked[0]


def test_script_errors_and_stop(window, qtbot, tmp_path):  # noqa: F811
    window.open_script_window()
    dialog = window.tools.script_window
    broken, endless = tmp_path / "broken.py", tmp_path / "endless.py"
    broken.write_text("print('first')\nraise ValueError('my own mistake')\n")
    endless.write_text("import time\nprint('started', flush=True)\nwhile True: time.sleep(0.1)\n")
    dialog.path.setText(str(broken))
    with qtbot.waitSignal(dialog.finished_run, timeout=60000) as signal:
        dialog.run()
    assert signal.args == [False] and "ended with an error" in dialog.state.text()
    assert "my own mistake" in dialog.output.toPlainText() and "broken.py" in dialog.output.toPlainText()
    dialog.path.setText(str(endless))
    dialog.run()
    qtbot.waitUntil(lambda: "started" in dialog.output.toPlainText(), timeout=60000)
    folder = dialog.folder
    with qtbot.waitSignal(dialog.finished_run, timeout=10000):
        dialog.stop_button.click()
    assert dialog.state.text().startswith("Stopped") and not dialog.running
    dialog.shutdown()
    assert not Path(folder).exists()


def test_opening_documents_never_runs_code(window, tmp_path):  # noqa: F811
    marker = tmp_path / "ran"
    script = tmp_path / "evil.py"
    script.write_text(f"open({str(marker)!r}, 'w')")
    window._dirty = False
    assert window.open_document(script) is False
    assert not marker.exists() and window.tools.script_window is None


def test_missing_program_is_explained(window, qtbot, tmp_path):  # noqa: F811
    script = tmp_path / "a.py"
    script.write_text("pass")
    dialog = ScriptWindow(window.current_request, lambda *a: [str(tmp_path / "missing"), *a], window)
    qtbot.addWidget(dialog)
    dialog.path.setText(str(script))
    with qtbot.waitSignal(dialog.finished_run, timeout=5000) as signal:
        dialog.run()
    assert signal.args == [False] and not dialog.running


def test_ase_window_receives_specimen_and_angle(window, monkeypatch):  # noqa: F811
    calls = []
    monkeypatch.setattr(QProcess, "startDetached", staticmethod(lambda p, a: calls.append(a) or (True, 1)))
    window.open_ase_window()
    option, file = calls[0][-2:]
    assert option == "--ase-workbench"
    atoms = read(file)
    np.testing.assert_array_equal(atoms.positions, window.view.snapshot().arrays["positions"])
    np.testing.assert_array_equal(atoms.info["specimen_view_axes"], window.view.view_axes())


# -------------------------------------------------------- the real engine
@pytest.mark.slow
def test_scan_in_the_window_shows_progress_and_detectors(make_window, qtbot, tmp_path):  # noqa: F811
    window = make_window(None)  # noqa: F811
    window.view.set_specimen(bulk("Si", cubic=True), "silicon", np.eye(3))
    panel = window.panel
    panel.mode.setCurrentIndex(panel.mode.findData("stem"))
    panel.quality.setCurrentIndex(panel.quality.count() - 1)
    panel.grid_points.setValue(128)
    panel.extra["probe.minimum_box_angstrom"].setValue(10)
    panel.scan = replace(panel.scan, detectors=(Detector("ring", 20, 60), Detector("DPC", 0, 20, "quadrant")))
    panel._changed()
    seen = []
    window.jobs_adapter.event.connect(lambda event: seen.append(event.stage))
    window.simulate()
    finish(window, qtbot)
    result = window.results.current
    assert [c.name for c in result.channels] == ["ring", "DPC right − left", "DPC top − bottom"]
    assert any("%" in stage for stage in seen)
    window.save_to = window._save_to(tmp_path / "scan.emw")
    loaded = load_project(tmp_path / "scan.emw").results[0]
    np.testing.assert_array_equal(loaded.channels[1].array, result.channels[1].array)


@pytest.mark.slow
def test_scan_can_be_cancelled(make_window, qtbot):  # noqa: F811
    window = make_window(None)  # noqa: F811
    window.view.set_specimen(bulk("Si", cubic=True), "silicon", np.eye(3))
    window.panel.set_settings(
        SimulationRequest(
            SILICON,
            np.eye(3),
            mode="stem",
            numerics=NumericalSettings(256),
            scan=ScanSettings(step_angstrom=0.05, detectors=(Detector("a", 20, 90),)),
        )
    )
    window.simulate()
    qtbot.waitUntil(
        lambda: window.jobs_adapter.service.current is not None and "%" in window.jobs_adapter.service.current.stage,
        timeout=120000,
    )
    window.cancel()
    assert not window.jobs_adapter.busy and window.results.current is None
    assert "Cancelled" in window.status.text()


@pytest.mark.slow
def test_engine_refusals_reach_the_window(make_window, qtbot):  # noqa: F811
    """An explained refusal crosses the process boundary; it once stopped the worker instead."""
    window = make_window(None)  # noqa: F811
    window.view.set_specimen(bulk("Si", cubic=True), "silicon", np.eye(3))
    window.panel.set_settings(SimulationRequest(SILICON, np.eye(3), mode="stem", numerics=NumericalSettings(64)))
    window.simulate()
    finish(window, qtbot)
    (box,) = window.message_area.messages("run")
    assert box.isVisible() and "detector reaches 150 mrad" in box.text()
    button = next(b for b in box.buttons() if "grid points" in b.text())
    text = button.text()
    button.click()
    qtbot.waitUntil(lambda: not window.message_area.messages("run"))
    qtbot.wait(20)
    assert f"Use {window.panel.settings()['numerics'].grid_points} grid points" == text


@pytest.mark.slow
def test_vacuum_cbed_disc_is_centred(qtbot):
    """The displayed calibration puts zero angle in the middle of the undiffracted disc."""
    from ase import Atoms

    atoms = Atoms("H", positions=[[8, 9, 5]], cell=[16, 18, 10])
    for grid in (96, 97):
        result = run_simulation(
            SimulationRequest(
                SpecimenSnapshot.from_atoms(atoms), np.eye(3), mode="cbed", numerics=NumericalSettings(grid)
            )
        )
        view = ResultsView()
        qtbot.addWidget(view)
        view.add_result(result)
        picture = np.asarray(result.named("Pattern").array)
        rows, columns = np.indices(picture.shape)
        centre = ((columns * picture).sum() / picture.sum(), (rows * picture).sum() / picture.sum())
        assert view.canvas.calibration.centre == pytest.approx(centre, abs=0.05)
        disc = picture > picture.max() / 2
        edge = max(view.canvas.calibration.at(c, r)[4] for r, c in zip(rows[disc], columns[disc]))
        assert edge == pytest.approx(result.request.probe.semiangle_mrad, abs=4)
