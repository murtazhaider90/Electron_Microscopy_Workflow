"""Results, export and comparison widgets."""

from dataclasses import replace
import json
import math

import numpy as np
import pytest
from ase.build import bulk
from PIL import Image

pytest.importorskip("PySide6")
from PySide6.QtCore import QPoint, QPointF, Qt  # noqa: E402
from PySide6.QtWidgets import QLabel, QMessageBox, QWidget  # noqa: E402

from abtem_ase_workbench.application.experiment import Alignment, load_comparison_record  # noqa: E402
from abtem_ase_workbench.core import (
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,  # noqa: E402
    SimulationRequest,
    SpecimenSnapshot,
    TemSettings,
    WorkbenchError,
)
from abtem_ase_workbench.core.api import run_simulation  # noqa: E402
from abtem_ase_workbench.core.models import SimulationResult  # noqa: E402
from abtem_ase_workbench.gui_qt import compare_view, export_dialog, result_text  # noqa: E402
from abtem_ase_workbench.gui_qt.compare_view import CompareView  # noqa: E402
from abtem_ase_workbench.gui_qt.boundary import guarded  # noqa: E402
from abtem_ase_workbench.gui_qt.image_canvas import ImageCanvas  # noqa: E402
from abtem_ase_workbench.gui_qt.export_dialog import ExportDialog, export_items  # noqa: E402
from abtem_ase_workbench.gui_qt.result_text import changed_inputs  # noqa: E402
from abtem_ase_workbench.gui_qt.results_view import ResultsView  # noqa: E402
from abtem_ase_workbench.gui_qt.theme import apply_theme  # noqa: E402

pytestmark = pytest.mark.gui
SILICON = SpecimenSnapshot.from_atoms(bulk("Si", cubic=True))


@pytest.fixture(autouse=True)
def theme(qapp):
    apply_theme(qapp, "light")


def make(mode="tem", image=None, request=None, **metadata):
    request = request or SimulationRequest(SILICON, np.eye(3), mode=mode)
    image = np.random.default_rng(3).random((20, 30)) if image is None else image
    rows, columns = image.shape
    if request.mode == "tem":
        data = {"actual_sampling_angstrom": [0.2, 0.4]}
    else:
        data = {
            "reciprocal_sampling_inverse_angstrom": [0.1, 0.05],
            "angular_sampling_mrad": [2.5, 1.25],
            "reciprocal_crop_offset_inverse_angstrom": [-(columns // 2) * 0.1, -(rows // 2) * 0.05],
            "returned_axis_order": ["ky_down", "kx"],
            "block_direct": True,
            "log_scale": False,
        }
    data["preparation"] = {"prepared_cell_angstrom": [[6, 0, 0], [0, 8, 0], [0, 0, 43.4]], "prepared_atom_count": 64}
    return SimulationResult(request, image, {**data, **metadata}, "2026-01-02T03:04:05+00:00", 1.5)


def shown(qtbot, widget, width=560, height=800):
    qtbot.addWidget(widget)
    widget.resize(width, height)
    widget.show()
    qtbot.waitExposed(widget)
    return widget


def color(widget, point):
    return widget.grab().toImage().pixelColor(point.toPoint()).red()


# ------------------------------------------------------------------- canvas
def test_orientation_and_physical_aspect(qtbot):
    """Asymmetric array: each corner is drawn where the array has it."""
    data = np.full((4, 6), 0.5)
    data[0, 0], data[0, -1], data[-1, 0], data[-1, -1] = 0.0, 0.2, 0.8, 1.0
    canvas = shown(qtbot, ImageCanvas(), 500, 400)
    canvas.set_image(data, (0.1, 0.3))
    rect = canvas.image_rect()
    assert rect.width() / rect.height() == pytest.approx((6 * 0.1) / (4 * 0.3))
    assert rect.height() == pytest.approx(400)
    canvas.zoom_by(0.7)  # clear of the scale bar
    for (column, row), value in {(0, 0): 0, (5, 0): 51, (0, 3): 204, (5, 3): 255}.items():
        assert abs(color(canvas, canvas.pixel_rect(column, row).center()) - value) <= 1


def test_magnified_pixels_have_square_edges(qtbot):
    canvas = shown(qtbot, ImageCanvas(), 400, 400)
    canvas.set_image(np.array([[0.0, 1.0], [1.0, 0.0]]), (1, 1))
    rect = canvas.pixel_rect(1, 0)
    assert color(canvas, rect.topLeft() + QPointF(-4, 20)) == 0
    assert color(canvas, rect.topLeft() + QPointF(4, 20)) == 255


def test_zoom_keeps_the_point_under_the_cursor(qtbot):
    canvas = shown(qtbot, ImageCanvas(), 400, 300)
    canvas.set_image(np.zeros((100, 100)), (1, 2))
    spot = QPointF(230, 110)
    before = canvas.to_image(spot)
    canvas.zoom_by(3, spot)
    assert canvas.to_image(spot) == pytest.approx(before, abs=0.2)
    canvas.actual_size()
    assert canvas.zoom == pytest.approx(1 / canvas.devicePixelRatioF())
    canvas.fit()
    canvas.resize(200, 300)
    assert canvas.image_rect().height() <= 300


def test_scale_bar_length_matches_pixels(qtbot):
    canvas = shown(qtbot, ImageCanvas(), 400, 400)
    canvas.set_image(np.zeros((100, 200)), (0.05, 0.1))  # 10 Å × 10 Å
    for factor in (1, 3.7, 12):
        canvas.fit()
        canvas.zoom_by(factor)
        length, pixels, label = canvas.scale_bar()
        left, right = canvas.to_widget((0, 0)).x(), canvas.to_widget((length / 0.05, 0)).x()
        assert right - left == pytest.approx(pixels)
        assert float(f"{length:.0e}"[0]) in (1, 2, 5) and label.endswith("Å")
        assert pixels <= 0.3 * 400 + 1
    canvas.set_image(np.zeros((1000, 1000)), (1, 1))
    assert canvas.scale_bar()[2] == "20 nm"
    canvas.set_image(np.zeros((10, 10)), None)
    assert canvas.scale_bar() is None and "uncalibrated" in canvas.position_text((1, 1))


def test_readout_by_mouse_and_keyboard(qtbot):
    data = np.arange(50.0).reshape(5, 10)
    canvas = shown(qtbot, ImageCanvas(), 400, 400)
    canvas.set_image(data, (2.0, 4.0))
    qtbot.mouseMove(canvas, canvas.pixel_rect(7, 1).center().toPoint())
    qtbot.waitUntil(lambda: canvas.cursor_pixel == (7, 1))
    assert canvas.readout() == "1.500 nm from left   0.600 nm from top   value 17"
    qtbot.keyClick(canvas, Qt.Key.Key_Down)
    qtbot.keyClick(canvas, Qt.Key.Key_Left)
    assert canvas.cursor_pixel == (6, 2) and canvas.value_at(canvas.cursor_pixel) == 26
    assert canvas.accessibleDescription() == canvas.readout()


def test_measured_distance_uses_both_pixel_sides(qtbot):
    canvas = shown(qtbot, ImageCanvas(), 400, 400)
    canvas.set_image(np.zeros((50, 50)), (0.3, 0.4))
    canvas.set_tool("measure")
    start, end = (canvas.to_widget(p).toPoint() for p in ((10, 10), (20, 20)))
    qtbot.mousePress(canvas, Qt.MouseButton.LeftButton, pos=start)
    qtbot.mouseMove(canvas, end)
    qtbot.mouseRelease(canvas, Qt.MouseButton.LeftButton, pos=end)
    assert canvas.line_length() == pytest.approx(5, rel=0.03)
    canvas.set_line(None)
    canvas.set_cursor(10, 10)
    qtbot.keyClick(canvas, Qt.Key.Key_Space)
    canvas.set_cursor(20, 20)
    qtbot.keyClick(canvas, Qt.Key.Key_Space)
    assert canvas.line_length() == pytest.approx(5) and canvas.line_text() == "5 Å"


def test_single_pixel_spot_survives_reduction(qtbot):
    data = np.zeros((1500, 1500))
    data[300, 900] = 1.0
    canvas = shown(qtbot, ImageCanvas(), 200, 200)
    canvas.set_image(data, (1, 1), peaks=True)
    assert color(canvas, QPointF(120, 40)) == 255
    canvas.set_image(data, (1, 1), peaks=False)
    assert color(canvas, QPointF(120, 40)) < 60


def test_guarded_slots_show_a_message_instead_of_raising(qtbot):
    class Probe(QLabel):
        @guarded
        def slot(self):
            raise RuntimeError("secret detail")

    probe = shown(qtbot, Probe(), 50, 50)
    probe.slot(True)
    box = probe.findChild(QMessageBox)
    assert box is not None and "secret" not in box.text() + box.informativeText()
    box.close()


# -------------------------------------------------------------- stale logic
TEM_ONLY = {
    name: 1.5
    for name in (
        "defocus_angstrom",
        "cs_angstrom",
        "c5_angstrom",
        "astigmatism_angstrom",
        "astigmatism_angle_deg",
        "coma_angstrom",
        "coma_angle_deg",
        "focal_spread_angstrom",
        "angular_spread_mrad",
    )
}


def variants():
    microscope = MicroscopeSettings()
    moved = bulk("Si", cubic=True)
    moved.positions[0, 0] += 1e-9
    turned = np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 1]])
    both = [
        ("specimen", {"specimen": SpecimenSnapshot.from_atoms(moved)}),
        ("axes", {"view_axes": turned}),
        ("voltage", {"microscope": replace(microscope, voltage_kv=300)}),
        ("grid", {"numerics": NumericalSettings(256)}),
    ]
    tem = [(name, {"microscope": replace(microscope, **{name: value})}) for name, value in TEM_ONLY.items()]
    tem += [("dose", {"tem": TemSettings(dose_per_angstrom2=10)}), ("seed", {"tem": TemSettings(seed=1)})]
    base = DiffractionSettings()
    diffraction = [
        ("angle", {"diffraction": replace(base, max_angle_mrad=30)}),
        ("beam", {"diffraction": replace(base, block_direct_beam=not base.block_direct_beam)}),
        ("log", {"diffraction": replace(base, log_scale=not base.log_scale)}),
    ]
    neither = [
        ("preset", {"microscope": replace(microscope, preset_id="hr200")}),
        ("label", {"label": "x"}),
        ("mode", {"mode": "diffraction"}),
        ("mode", {"mode": "tem"}),
    ]
    for group, modes in (
        (both, {"tem", "diffraction"}),
        (tem, {"tem"}),
        (diffraction, {"diffraction"}),
        (neither, set()),
    ):
        for name, change in group:
            yield pytest.param(change, modes, id=name)


@pytest.mark.parametrize("change,modes", list(variants()))
def test_only_relevant_changes_make_a_result_stale(qtbot, change, modes):
    for mode in ("tem", "diffraction"):
        view = ResultsView()
        qtbot.addWidget(view)
        view.add_result(make(mode))
        base = view.current.request
        view.set_current_setup(base.with_changes())
        assert not view.is_stale
        view.set_current_setup(base.with_changes(**change))
        assert view.is_stale == (mode in modes)
        assert view.stale_label.isHidden() == (mode not in modes)
        assert bool(changed_inputs(base, base.with_changes(**change))) == (mode in modes)
        view.set_current_setup(None)
        assert not view.is_stale


# ------------------------------------------------------------- results view
def test_empty_state_and_narrow_layout(qtbot):
    view = shown(qtbot, ResultsView(), 360, 600)
    panels = [shown(qtbot, w, 250, 220) for w in (view.explorer, view.display, view.table)]
    assert "No results yet" in view.canvas.placeholder and view.current is None and not view.display.isEnabled()
    assert not any(view.actions[key].isEnabled() for key in ("use", "compare", "export", "remove", "measure"))
    view.export_current(), view.compare_current()
    view.add_result(make("diffraction"))
    qtbot.wait(20)
    assert view.display.isEnabled() and view.table.rowCount() > 10 and "Central beam hidden" in view.state_label.text()
    for root in (view, *panels):
        for widget in (root.canvas, root.toolbar) if root is view else root.findChildren(QWidget):
            if widget.isVisible() and root is not view.table and not view.history.isAncestorOf(widget):
                right = widget.mapTo(root, QPoint(widget.width(), 0)).x()
                assert right <= root.width(), widget


def test_history_selection_and_reuse(qtbot):
    view = shown(qtbot, ResultsView())
    first, second = make(), make("diffraction")
    view.set_results([first])
    view.add_result(second)
    view.results.clear()
    assert view.results == [first, second] and view.current is second and view.history.count() == 2
    view.add_result(make(), select=False)
    assert view.current is second
    view.history.setCurrentRow(0)
    assert view.current is first and view.brightness.isHidden()
    with qtbot.waitSignal(view.use_settings_requested) as signal:
        view.actions["use"].trigger()
    assert signal.args[0] is first.request
    view.clear()
    assert view.current is None and view.results == []


def test_display_changes_touch_neither_result_nor_staleness(qtbot):
    view = shown(qtbot, ResultsView())
    result = make()
    before = result.image.copy()
    view.add_result(result)
    view.set_current_setup(result.request)
    view.contrast.auto()
    view.colormap.setCurrentIndex(1)
    view.canvas.zoom_by(3)
    view.actions["measure"].setChecked(True)
    assert not view.is_stale
    np.testing.assert_array_equal(view.current.image, before)
    assert view.contrast.limits != (0.0, 1.0)
    view.contrast.reset()
    assert view.contrast.limits == (0.0, 1.0)


def test_contrast_slider_and_field_agree(qtbot):
    view = shown(qtbot, ResultsView())
    view.add_result(make(image=np.linspace(0, 1, 600).reshape(20, 30)))
    view.contrast.sliders[0].setValue(250)
    assert view.contrast.fields[0].value() == pytest.approx(0.25)
    view.contrast.fields[1].setValue(0.1)  # below the low limit: the pair stays ordered
    low, high = view.contrast.limits
    assert low < high == pytest.approx(0.1)


def test_diffraction_readout_and_compressed_brightness(qtbot):
    image = np.zeros((21, 31))
    image[10, 15], image[6, 18], image[0, 0] = 1.0, 0.01, 1e-6
    view = shown(qtbot, ResultsView())
    view.add_result(make("diffraction", image))
    assert view.display_notes()[:2] == ["Brightness compressed (display only)", "Central beam hidden"]
    assert view.canvas._shown[6, 18] == pytest.approx(0.5) and view.canvas._shown[0, 0] == 0
    view.canvas.set_cursor(18, 6)
    g = math.hypot(3 * 0.1, 4 * 0.05)
    assert f"|g| = {g:.4f} Å⁻¹" in view.readout.text() and f"d = {1 / g:.4g} Å" in view.readout.text()
    assert f"{g * 25:.4g} mrad" in view.readout.text()
    assert "value 0.01" in view.readout.text()  # linear value, not the displayed one
    view.canvas.set_cursor(15, 10)
    assert "Central beam" in view.readout.text()
    view.brightness.decades.setValue(2)
    assert view.canvas._shown[6, 18] == 0
    view.brightness.box.setChecked(False)
    assert "compressed" not in view.state_label.text() and view.canvas._shown[6, 18] == 0.01


def test_older_log_scaled_results_are_not_compressed_again(qtbot):
    view = shown(qtbot, ResultsView())
    view.add_result(make("diffraction", log_scale=True))
    assert (
        "logarithmic scale" in view.state_label.text()
        and "compressed" not in view.state_label.text()
        and not view.brightness.state[0]
    )
    view.add_result(make("diffraction"))
    assert view.brightness.state == (True, 4.0) and "logarithmic" not in view.state_label.text()


def test_display_state_round_trip(qtbot):
    view = shown(qtbot, ResultsView())
    results = [make("diffraction"), make()]
    view.set_results(results)
    view.contrast.set_limits(0.2, 0.7)
    view.colormap.setCurrentIndex(2)
    view.history.setCurrentRow(0)
    view.brightness.decades.setValue(6)
    view.actions["axes"].setChecked(False)
    state = json.loads(json.dumps(view.display_state(), allow_nan=False))
    other = shown(qtbot, ResultsView())
    other.set_results(results)
    other.set_display_state(state)
    assert other.display_state() == state and other.current is results[0]
    assert other.brightness.state == (True, 6.0) and not other.canvas.show_axes
    other.history.setCurrentRow(1)
    assert other.contrast.limits == pytest.approx((0.2, 0.7))
    for damaged in (
        None,
        [],
        {"contrast": 3, "compress_brightness": {"linear_results": ["a", None]}, "selected": 4},
        {"contrast": {"x": [1, "b"]}, "colormap": {}},
    ):
        other.set_display_state(damaged)
    assert other.current is results[1]


def test_details_use_human_units(qtbot):
    microscope = MicroscopeSettings(defocus_angstrom=-60, cs_angstrom=12000, preset_id="conv300")
    request = SimulationRequest(SILICON, np.eye(3), microscope=microscope, provenance={"zone_axis_uvw": [1, 1, 0]})
    view = shown(qtbot, ResultsView())
    view.add_result(make(request=request, ctf_unsupported_ignored={"C5": 1.0}))
    rows = dict(result_text.detail_rows(view.current))
    assert rows["Defocus"] == "-6 nm (overfocus)" and rows["Spherical aberration (Cs)"] == "1.2 µm"
    assert rows["Thickness along beam (box)"] == "4.34 nm" and rows["Atoms simulated"] == "64"
    assert rows["Pixel size"] == "0.2 × 0.4 Å" and rows["Field of view"] == "0.6 × 0.8 nm"
    assert "Zone axis [1 1 0]" in view.header.text() and "Conventional 300 kV" in view.header.text()
    assert "C5" in view.warning.text() and view.warning.isVisible()
    view._copy_metadata()
    from PySide6.QtGui import QGuiApplication

    assert json.loads(QGuiApplication.clipboard().text())["request"]["request_id"] == request.request_id


# ------------------------------------------------------------------- export
def test_export_writes_everything_and_replaces_nothing(qtbot, tmp_path):
    view = shown(qtbot, ResultsView())
    image = np.linspace(0, 1, 600).reshape(20, 30)
    view.add_result(make(image=image))
    view.contrast.set_limits(0.4, 0.6)
    assert "not detector counts" in " ".join(
        w.text() for w in ExportDialog(view.current, view.canvas, view).findChildren(QLabel)
    )
    (tmp_path / "run_result.json").write_text("mine")

    def export():
        dialog = ExportDialog(view.current, view.canvas, view)
        dialog.folder.setText(str(tmp_path))
        dialog.stem.setText("run")
        assert dialog.decorated.isChecked()  # as on screen
        dialog.decorated.setChecked(False)
        for box in dialog.boxes.values():
            box.setChecked(True)
        assert "already exists" in dialog.preview.text()
        dialog.accept()
        assert dialog.result() == 1, dialog.message.text()
        return dialog

    export()
    names = {"run_2_figure.png", "run_2_result.png", "run_2_result.json", "run_2_specimen.extxyz", "run_2_replay"}
    assert names | {"run_result.json"} == {p.name for p in tmp_path.iterdir()}
    assert (tmp_path / "run_result.json").read_text() == "mine"
    assert {"replay.py", "request.emwrun"} <= {p.name for p in (tmp_path / "run_2_replay").iterdir()}
    saved = np.asarray(Image.open(tmp_path / "run_2_result.png").convert("L"), float) / 255
    np.testing.assert_allclose(saved, image, atol=0.01)  # linear, ignoring the contrast limits
    with Image.open(tmp_path / "run_2_figure.png") as figure:
        assert figure.width / figure.height == pytest.approx(30 * 0.2 / (20 * 0.4), abs=0.01)
        assert np.asarray(figure.convert("L"))[5, 5] == 0  # contrast applied
    export()
    assert (tmp_path / "run_3_result.json").exists()


def test_export_reports_partial_failure(qtbot, tmp_path, monkeypatch):
    view = shown(qtbot, ResultsView())
    view.add_result(make())

    def fail(*_args):
        raise PermissionError("raw detail")

    monkeypatch.setattr(export_dialog, "save_oriented_specimen", fail)
    dialog = ExportDialog(view.current, view.canvas, view)
    dialog.folder.setText(str(tmp_path))
    dialog.boxes["specimen"].setChecked(True)
    dialog.accept()
    text = dialog.message.text()
    assert dialog.result() == 0 and "Not saved: Oriented specimen" in text and "_figure.png" in text
    assert "raw detail" not in text and dialog.chosen() == ["specimen"]
    dialog.folder.setText(str(tmp_path / "absent"))
    dialog.accept()
    assert "does not exist" in dialog.message.text()


def test_visible_region_export(qtbot, tmp_path):
    view = shown(qtbot, ResultsView())
    view.add_result(make())
    view.canvas.zoom_by(4)
    part = view.canvas.visible_pixels()
    assert part.width() < 30
    export_items(view.current, tmp_path, "z", ["figure"], lambda: view.canvas.render_figure(visible_only=True))
    with Image.open(tmp_path / "z_figure.png") as figure:
        assert figure.width / figure.height == pytest.approx(part.width() * 0.2 / (part.height() * 0.4), abs=0.01)


# --------------------------------------------------------------- comparison
@pytest.fixture
def comparison(qtbot, tmp_path):
    """A 16-bit experiment equal to the simulation but sampled on square 0.2 Å pixels."""
    image = np.zeros((40, 60))
    image[10, 15] = 1.0
    image[30, 45] = 0.5
    experiment = np.zeros((80, 60), np.uint16)
    experiment[20:22, 15], experiment[60:62, 45] = 60000, 30000
    Image.fromarray(experiment).save(tmp_path / "exp.tif")
    view = shown(qtbot, CompareView(make(image=image)), 1100, 760)
    view.open_experiment(tmp_path / "exp.tif")
    return view


def test_linking_needs_calibration(comparison):
    view = comparison
    assert not view.calibrated and not view.actions["link"].isEnabled() and view.calibration_label.isVisible()
    assert "ncalibrated" in view.experiment_pane.caption.text() and view.experiment_canvas.scale_bar() is None
    view.pixel_field.setValue(0.02)
    assert view.calibrated and view.experiment.calibration_source == "entered" and view.actions["link"].isEnabled()
    assert view.calibration_label.isHidden() and view.experiment_canvas.scale_bar() is not None
    view.actions["link"].setChecked(True)
    view.experiment_canvas.zoom_by(3, QPointF(60, 70))
    (a, scale_a), (b, scale_b) = view.experiment_canvas.view(), view.simulation_canvas.view()
    assert a == pytest.approx(b) and scale_a == pytest.approx(scale_b)
    # The same feature lies at the same offset from both canvas centres.
    offsets = []
    for canvas, pixel in ((view.experiment_canvas, (15, 20.5)), (view.simulation_canvas, (15, 10))):
        spot = canvas.to_widget(pixel)
        offsets += [(spot.x() - canvas.width() / 2, spot.y() - canvas.height() / 2)]
    assert offsets[0] == pytest.approx(offsets[1], abs=1.5)
    view.pixel_field.setValue(0)
    assert not view.actions["link"].isChecked() and not view.actions["link"].isEnabled()


def test_alignment_undo_reset_and_untouched_originals(comparison):
    view = comparison
    view.pixel_field.setValue(0.02)
    before, image = view.experiment.array.copy(), view.result_data.image.copy()
    assert np.nanargmax(view._aligned) == np.argmax(image)
    view.shift_right.setValue(0.1)  # 1 Å = 5 columns
    assert np.unravel_index(np.nanargmax(view._aligned), image.shape) == (10, 20)
    view.rotation.setValue(30)
    view.mirror.setChecked(True)
    assert view.mirror_note.isVisible()
    view._undo(), view._undo()
    assert view.alignment.rotation_deg == 0 and view.alignment.shift_right == pytest.approx(1)
    assert view.mirror_note.isHidden()
    view._reset()
    assert view.shift_right.value() == 0
    view._undo()
    assert view.shift_right.value() == pytest.approx(0.1)
    np.testing.assert_array_equal(view.experiment.array, before)
    np.testing.assert_array_equal(view.result_data.image, image)


def test_overlay_blink_and_profile(comparison):
    view = comparison
    view.pixel_field.setValue(0.02)
    view.set_view("overlay")
    assert view.experiment_pane.isHidden() and view.sections["overlay"].isVisible()
    view.opacity_slider.setValue(0)
    np.testing.assert_allclose(view.simulation_canvas._shown, view.result_data.image)
    view.set_view("blink")
    assert "Simulation" in view.simulation_pane.caption.text()
    view.actions["switch"].trigger()
    assert "Experiment" in view.simulation_pane.caption.text()
    view.set_view("side")
    view.actions["profile"].setChecked(True)
    view.simulation_canvas.set_line(((10, 10), (20, 10)))
    distance, unit, curves = view.profiles()
    assert unit == "nm" and distance[-1] == pytest.approx(0.2)
    assert [name for name, _ in curves] == ["Simulation", "Experiment"]
    assert np.nanargmax(curves[0][1]) == np.nanargmax(curves[1][1]) == 5
    assert view.experiment_canvas.line[0] == pytest.approx((10, 20.5))
    view.pixel_field.setValue(0)
    assert view.profiles()[1] == "simulation pixels"


def test_comparison_is_saved_with_a_complete_record(comparison, tmp_path):
    view = comparison
    view.pixel_field.setValue(0.02)
    view.set_alignment(Alignment(1.0, -0.5, 12.0, True, view.alignment.centre))
    view.actions["profile"].setChecked(True)
    (tmp_path / "cmp.json").write_text("mine")
    for mode, expected in (("side", "cmp_2"), ("overlay", "cmp_3")):
        view.set_view(mode)
        figure = view.save_comparison(tmp_path / "cmp.png")
        assert figure.stem == expected and "already existed" in view.status.text()
        record = load_comparison_record(figure.with_suffix(".json"))
        assert record == json.loads(json.dumps(view.record()))
        assert record["view"]["mode"] == mode
        assert record["simulation"]["request_id"] == view.result_data.request.request_id
        assert record["experiment"]["calibration_source"] == "entered"
        assert record["transform"]["mirror"] is True and record["transform"]["rotation_deg"] == 12
        assert Image.open(figure).width > 600
    assert (tmp_path / "cmp.json").read_text() == "mine"


def test_diffraction_comparison_units(qtbot, tmp_path):
    image = np.full((21, 31), 1e-3)
    image[10, 15], image[10, 18] = 1.0, 0.1
    pattern = np.zeros((101, 101), np.uint8)
    pattern[40, 60], pattern[40, 66] = 250, 100
    Image.fromarray(pattern).save(tmp_path / "p.png")
    view = shown(qtbot, CompareView(make("diffraction", image), brightness=(True, 3.0)), 1100, 760)
    assert view.simulation_brightness.state == (True, 3.0)
    view.open_experiment(tmp_path / "p.png")
    assert view.pixel_field.suffix() == " nm⁻¹"
    view.pixel_field.setValue(0.5)  # 1/nm = 0.05 1/Å, half a simulation column
    view.centre_fields[0].setValue(60)
    view.centre_fields[1].setValue(40)
    peaks = np.argwhere(view._aligned > 0.3 * np.nanmax(view._aligned)).tolist()
    assert [10, 15] in peaks and [10, 18] in peaks
    view.experiment_canvas.set_cursor(66, 40)
    assert "|g| = 0.3000 Å⁻¹" in view.experiment_canvas.readout()


def test_unreadable_experiment_is_explained(qtbot, tmp_path, monkeypatch):
    view = shown(qtbot, CompareView(make()), 1100, 760)
    with pytest.raises(WorkbenchError):
        view.open_experiment(tmp_path / "a.dm4")
    monkeypatch.setattr(compare_view.QFileDialog, "getOpenFileName", lambda *a, **k: (str(tmp_path / "a.dm4"), ""))
    view.actions["open"].trigger()
    (box,) = view.message_area.messages()
    assert box.isVisible() and "TIFF" in box.informativeText()
    box.close()


def test_every_control_has_an_accessible_name(comparison, qtbot):
    from PySide6.QtWidgets import QAbstractButton, QAbstractSpinBox, QComboBox, QSlider

    results = shown(qtbot, ResultsView())
    results.add_result(make("diffraction"))
    for root in (results, comparison):
        for kind in (QAbstractButton, QAbstractSpinBox, QComboBox, QSlider):
            for widget in root.findChildren(kind):
                text = widget.text() if isinstance(widget, QAbstractButton) else ""
                assert widget.accessibleName() or text or widget.objectName().startswith("qt_"), widget


@pytest.mark.slow
def test_real_diffraction_readout(qtbot):
    """End to end: the displayed silicon {220} spot reads a/√8 under the cursor."""
    view = shown(qtbot, ResultsView())
    view.add_result(
        run_simulation(
            SimulationRequest(
                SpecimenSnapshot.from_atoms(bulk("Si", "diamond", a=5.43, cubic=True) * (1, 1, 6)),
                np.eye(3),
                mode="diffraction",
                numerics=NumericalSettings(128),
                diffraction=DiffractionSettings(block_direct_beam=False, log_scale=False),
            )
        )
    )
    row, column = np.unravel_index(view.current.image.argmax(), view.current.image.shape)
    view.canvas.set_cursor(column, row)
    assert "Central beam" in view.readout.text()
    view.canvas.set_cursor(column + 2, row - 2)
    assert f"d = {5.43 / math.sqrt(8):.4g} Å" in view.readout.text()
