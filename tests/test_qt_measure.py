"""Automatic alignment, agreement and microscope files in the comparison window."""

import json

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pytestqt")
from test_alignment import scene
from test_qt_results import make, shown

from abtem_ase_workbench.application.experiment import Alignment, ExperimentImage, resample_to_frame
from abtem_ase_workbench.gui_qt.compare_view import CompareView

pytestmark = pytest.mark.gui


@pytest.fixture
def case(qtbot):
    """A window whose experiment is the simulation's scene, moved by a known shift, with gain and offset."""
    experiment = scene((260, 280))
    simulation, _ = resample_to_frame(experiment, Alignment(1.2, -0.8), (110, 120), (0.2, 0.4), 0.2)
    simulation = (simulation - np.nanmin(simulation)) / np.ptp(simulation)
    view = shown(qtbot, CompareView(make(image=simulation)), 1200, 800)
    view.set_experiment(ExperimentImage(300 * experiment + 5000, "scene.tif", 0.02, "from file"))
    return view


def test_button_finds_the_place_and_undo_takes_it_back(case):
    measure = case.measurements
    before = measure.comparison.ncc
    measure.align_button.click()
    assert (case.alignment.shift_right, case.alignment.shift_up) == pytest.approx((1.2, -0.8), abs=0.02)
    assert measure.comparison.ncc > 0.999 > before
    assert "Position found" in measure.fit_label.text() and measure.fit_label.isVisible()
    assert "Correlation: 1.000" in measure.numbers.text() and "× simulation" in measure.numbers.text()
    case.actions["undo"].trigger()
    assert case.alignment.shift_right == 0 and not measure.fit_label.isVisible()


def test_contrast_settings_do_not_change_the_numbers(case):
    before = case.measurements.comparison.record()
    case.simulation_contrast.set_limits(0.4, 0.5)
    case._refresh()
    assert case.measurements.comparison.record() == before


def test_difference_page_record_and_export(case, tmp_path):
    measure = case.measurements
    measure.align_button.click()
    measure.show_difference.setChecked(True)
    assert case.analysis.isVisible() and case.analysis.currentWidget() is measure.difference
    measure.show_difference.setChecked(False)
    assert not case.analysis.isVisible()
    path = measure.export(tmp_path / "numbers.npz")
    assert measure.export(tmp_path / "numbers.npz") != path  # the first file is kept
    with np.load(path) as stored:
        record = json.loads(str(stored["record"]))
        model = record["measurement"]["agreement"]["scale"] * stored["simulation"]
        model += record["measurement"]["agreement"]["offset"]
        np.testing.assert_allclose(stored["experiment"] - model, stored["residual"], atol=1e-6)
        assert stored["pixel_right_up"].tolist() == [0.2, 0.4] and str(stored["unit"]) == "Å"
    assert record["measurement"]["automatic_alignment"]["model"] == "translation"
    figure = case.save_comparison(tmp_path / "saved.png")
    assert "measurement" in json.loads(figure.with_suffix(".json").read_text(encoding="utf-8"))


def test_without_a_pixel_size_nothing_is_measured(case):
    case.set_experiment(ExperimentImage(scene((50, 50))))
    assert case.measurements.comparison is None and not case.measurements.align_button.isEnabled()
    assert "pixel size" in case.measurements.numbers.text()
    assert "measurement" not in case.record()


def test_stack_from_a_microscope_file(case, tmp_path):
    rsciio = pytest.importorskip("rsciio.mrc")
    del rsciio
    stack = np.stack([scene((60, 70), seed) for seed in (1, 2, 3)]).astype(np.float32)
    header = np.zeros(256, np.int32)
    header[[0, 1, 2, 3, 7, 8, 9]] = [70, 60, 3, 2, 70, 60, 3]
    header[10:16] = np.array([70 * 0.25, 60 * 0.25, 3, 90, 90, 90], np.float32).view(np.int32)
    header[16:19] = [1, 2, 3]
    header[52] = int.from_bytes(b"MAP ", "little")
    header[53] = 0x4444
    path = tmp_path / "stack.mrc"
    path.write_bytes(header.tobytes() + stack.tobytes())
    case.open_experiment(path)
    measure = case.measurements
    assert measure.stack.isVisible() and measure.stack.maximum() == 3 and measure.stack.value() == 1
    first = case.experiment.array.copy()
    measure.stack.setValue(3)
    measure.stack.editingFinished.emit()
    assert case.measured.frame == 2 and not np.array_equal(case.experiment.array, first)
    np.testing.assert_allclose(np.sort(case.experiment.array.ravel()), np.sort(stack[2].ravel()), rtol=1e-6)


def test_rings_and_wrong_kind_of_calibration(qtbot, tmp_path):
    pytest.importorskip("h5py")
    view = shown(qtbot, CompareView(make("diffraction")), 1200, 800)
    view.set_experiment(ExperimentImage(np.random.default_rng(0).random((40, 40)), "p.tif", 0.5, "entered"))
    view.measurements.show_rings.setChecked(True)
    assert view.analysis.currentWidget() is view.measurements.rings
    assert [name for name, _ in view.measurements.rings.curves] == ["Simulation", "Experiment"]


def test_a_single_cell_can_cover_the_image(qtbot):
    """make() is one box of 6 x 8 Å."""
    cell = scene((20, 30), blur=2)
    cell = (cell - cell.min()) / np.ptp(cell)
    view = shown(qtbot, CompareView(make(image=cell)), 1200, 800)
    across, up = view.measurements.copies
    across.setValue(3)
    up.setValue(2)
    assert view.result_data.image.shape == (40, 90)
    np.testing.assert_array_equal(view.result_data.image[20:, 60:], cell)
    assert view.aligned_pair() is None
    view.set_experiment(ExperimentImage(np.tile(cell, (2, 3)), "x.tif", 0.02))
    assert view.aligned_pair()[0].shape == (40, 90) == view.aligned_pair()[1].shape
    assert view.record()["measurement"]["simulation_repeated_across_up"] == [3, 2]


@pytest.mark.parametrize("mode, shown_channel", [("tem", ""), ("stem", "HAADF")])
def test_figure_for_print_and_hyperspy_file(qtbot, tmp_path, mode, shown_channel):
    """Limits on screen become values of the picture, in the file's own record."""
    h5py = pytest.importorskip("h5py")
    from test_qt_new_modes import several

    from abtem_ase_workbench.gui_qt.export_dialog import export_items, print_figure
    from abtem_ase_workbench.gui_qt.results_view import ResultsView

    result = several() if shown_channel else make()
    view = shown(qtbot, ResultsView())
    view.add_result(result)
    view.canvas.set_limits(0.25, 0.75)
    data = view.shown
    _, saved, failed = export_items(
        data, tmp_path, "x", ["print", "hyperspy"], None, lambda path: print_figure(data, view.canvas, path, 120)
    )
    assert not failed and [p.name for p in saved] == ["x_print.pdf", "x_raw.hspy"]
    record = json.loads((tmp_path / "x_print.pdf.json").read_text(encoding="utf-8"))
    values = np.asarray(data.named(shown_channel).array if shown_channel else data.image, float)
    low, high = (values.min(), values.max()) if shown_channel else (0, 1)
    assert record["display"]["black"] == pytest.approx(low + 0.25 * (high - low), rel=1e-6)
    assert record["display"]["white"] == pytest.approx(low + 0.75 * (high - low), rel=1e-6)
    assert record["figure"]["width_mm"] == 120
    with h5py.File(tmp_path / "x_raw.hspy") as file:
        stored = []
        file.visititems(lambda name, item: stored.append(item[()]) if name.endswith("/data") else None)
    np.testing.assert_allclose(stored[0], values)


def test_fitted_pixel_size_says_so_and_can_be_undone(case):
    measure = case.measurements
    case.set_experiment(case.experiment.with_calibration(0.0202))
    measure.model.setCurrentText("Shift, turn and pixel size")
    measure.align_button.click()
    assert case.experiment.pixel_nm == pytest.approx(0.02, rel=2e-3) and case.pixel_field.value() < 0.0201
    assert "fitted to the simulated crystal" in case.file_label.text()
    assert case.record()["experiment"]["calibration_source"] == "fitted"
    case.actions["undo"].trigger()
    assert case.experiment.pixel_nm == 0.0202 and case.pixel_field.value() == pytest.approx(0.0202)


def test_longer_texts_get_room(case, qtbot):
    """A label whose text wraps onto another line must grow with it."""
    measure = case.measurements
    measure.model.setCurrentText("Shift, turn and pixel size")
    measure.align_button.click()
    qtbot.wait(50)
    for label in (case.file_label, measure.fit_label, measure.numbers):
        assert label.height() >= label.heightForWidth(label.width()), label.text()
