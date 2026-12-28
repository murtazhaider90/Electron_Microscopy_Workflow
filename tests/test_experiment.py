"""Experiment reading, calibration and alignment. No Qt."""

import json
import math
import subprocess
import sys

import numpy as np
import pytest
from ase.build import bulk
from PIL import Image

from abtem_ase_workbench.application import experiment as ex
from abtem_ase_workbench.core import (
    DiffractionSettings,
    NumericalSettings,
    SimulationRequest,
    SpecimenSnapshot,
    WorkbenchError,
)
from abtem_ase_workbench.core.models import SimulationResult


def pattern(x, y):
    """Smooth, with no symmetry: a mirror, swap or wrong turn always shows."""
    return (
        np.exp(-((x - 6) ** 2 + (y - 3) ** 2) / 18)
        + 0.6 * np.exp(-((x + 5) ** 2 + (y - 7) ** 2) / 30)
        + 0.3 * np.exp(-((x + 2) ** 2 + (y + 9) ** 2) / 12)
    )


def sampled(shape, pixel, warp=lambda x, y: (x, y)):
    rows, columns = np.indices(shape, dtype=float)
    x = (columns - (shape[1] - 1) / 2) * pixel[0]
    y = ((shape[0] - 1) / 2 - rows) * pixel[1]
    return pattern(*warp(x, y))


def fake_result(shape=(6, 8), mode="tem", **metadata):
    request = SimulationRequest(SpecimenSnapshot.from_atoms(bulk("Si", cubic=True)), np.eye(3), mode=mode)
    return SimulationResult(request, np.zeros(shape), metadata)


def test_module_needs_no_gui():
    code = (
        "import sys, abtem_ase_workbench.application.experiment\n"
        "assert not {m.split('.')[0] for m in sys.modules} & {'PySide6', 'tkinter', 'abtem'}"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


# ------------------------------------------------------------------ reading
RAMP = np.arange(35).reshape(5, 7)


@pytest.mark.parametrize(
    "name,data",
    [
        ("a.png", (RAMP * 7).astype(np.uint8)),
        ("a.tif", (RAMP * 7).astype(np.uint8)),
        ("b.png", (RAMP * 1800).astype(np.uint16)),
        ("b.tiff", (RAMP * 1800).astype(np.uint16)),
        ("c.tif", (RAMP * 0.37 - 4).astype(np.float32)),
        ("d.tif", (RAMP * 70001).astype(np.int32)),
    ],
)
def test_values_and_orientation_survive_loading(tmp_path, name, data):
    Image.fromarray(data).save(tmp_path / name)
    image = ex.load_experiment(tmp_path / name)
    np.testing.assert_array_equal(image.array, data)
    assert image.array.dtype.kind == "f" and not image.array.flags.writeable
    assert image.pixel_nm is None and image.calibration_source == "unknown"


@pytest.mark.parametrize("channels", [3, 4])
def test_colour_becomes_luminance(tmp_path, channels):
    data = np.zeros((4, 5, channels), np.uint8)
    data[0, 0, 0], data[0, 1, 1], data[0, 2, 2] = 200, 200, 200
    data[1:, :, :3] = 90
    if channels == 4:
        data[..., 3] = 255
    Image.fromarray(data).save(tmp_path / "c.png")
    image = ex.load_experiment(tmp_path / "c.png")
    np.testing.assert_allclose(image.array[0, :3], [59.8, 117.4, 22.8], atol=1e-3)
    np.testing.assert_allclose(image.array[1:], 90, atol=1e-3)
    assert "Colour" in image.notes[0]


@pytest.mark.parametrize(
    "unit,resolution,expected", [(3, 2e7, 0.5), (2, 2.54e8, 0.1), (1, 2e7, None), (2, 300, None), (3, (2e7, 1e7), None)]
)
def test_tiff_calibration_is_only_trusted_with_a_length_unit(tmp_path, unit, resolution, expected):
    x, y = resolution if isinstance(resolution, tuple) else (resolution, resolution)
    Image.fromarray(RAMP.astype(np.uint8)).save(tmp_path / "r.tif", tiffinfo={296: unit, 282: x, 283: y})
    image = ex.load_experiment(tmp_path / "r.tif")
    assert image.pixel_nm == (None if expected is None else pytest.approx(expected))
    assert image.calibration_source == ("unknown" if expected is None else "from file")
    assert ex.load_experiment(tmp_path / "r.tif", reciprocal=True).pixel_nm is None


@pytest.mark.parametrize("name", ["scan.dm3", "scan.DM4", "scan.mrc"])
def test_microscope_formats_say_what_to_do(name):
    with pytest.raises(WorkbenchError) as caught:
        ex.load_experiment(name)
    assert "TIFF" in caught.value.action


def test_bad_files_are_explained(tmp_path):
    (tmp_path / "x.png").write_bytes(b"not an image")
    for path, code in (
        (tmp_path / "x.png", "bad_image"),
        (tmp_path / "gone.tif", "missing_file"),
        (tmp_path / "x.docx", "unsupported_image"),
    ):
        with pytest.raises(WorkbenchError) as caught:
            ex.load_experiment(path)
        assert caught.value.code == code


def test_first_frame_and_invalid_values_are_reported(tmp_path):
    data = RAMP.astype(np.float32)
    data[2, 2] = np.nan
    Image.fromarray(data).save(tmp_path / "s.tif", save_all=True, append_images=[Image.fromarray(data)])
    image = ex.load_experiment(tmp_path / "s.tif")
    assert np.isfinite(image.array).all() and len(image.notes) == 2


def test_experiment_detaches_from_the_callers_array():
    data = np.ones((3, 3))
    image = ex.ExperimentImage(data)
    data[:] = 5
    assert image.array.max() == 1
    calibrated = image.with_calibration(0.02)
    assert (calibrated.pixel_nm, calibrated.calibration_source) == (0.02, "entered")
    assert calibrated.with_calibration(0).calibration_source == "unknown"
    with pytest.raises(WorkbenchError):
        image.with_calibration(-1)


# ---------------------------------------------------------------- alignment
def test_identity_is_exact():
    data = np.random.default_rng(1).random((9, 14))
    out, _ = ex.resample_to_frame(data, ex.Alignment(), data.shape, (0.1, 0.1), 0.1)
    np.testing.assert_array_equal(out, data)


def test_quarter_turn_is_counter_clockwise_and_shift_goes_right_and_up():
    data = np.zeros((5, 5))
    data[2, 4] = 1  # middle right
    turned, _ = ex.resample_to_frame(data, ex.Alignment(rotation_deg=90), (5, 5), (1, 1), 1)
    assert np.argwhere(turned == 1).tolist() == [[0, 2]]  # top middle
    moved, _ = ex.resample_to_frame(data, ex.Alignment(shift_right=-1, shift_up=1), (5, 5), (1, 1), 1)
    assert np.argwhere(moved == 1).tolist() == [[1, 3]]
    assert np.isnan(moved[:, -1]).all() and np.isnan(moved[-1]).all()
    mirrored, _ = ex.resample_to_frame(data, ex.Alignment(mirror=True), (5, 5), (1, 1), 1)
    assert np.argwhere(mirrored == 1).tolist() == [[2, 0]]


@pytest.mark.parametrize("mirror", [False, True])
def test_resampling_matches_the_analytic_transform_with_unequal_pixels(mirror):
    """Rotate, shift, rescale and mirror into a frame with non-square pixels."""
    alignment = ex.Alignment(shift_right=1.7, shift_up=-2.3, rotation_deg=27, mirror=mirror)
    source = sampled((401, 521), (0.1, 0.1))
    before = source.copy()
    shape, pixel = (90, 130), (0.11, 0.17)
    out, record = ex.resample_to_frame(source, alignment, shape, pixel, 0.1)

    def inverse(x, y):
        c, s = math.cos(math.radians(27)), math.sin(math.radians(27))
        x, y = x - 1.7, y + 2.3
        return (-1 if mirror else 1) * (c * x + s * y), -s * x + c * y

    np.testing.assert_allclose(out, sampled(shape, pixel, inverse), atol=2e-3)
    np.testing.assert_array_equal(source, before)
    json.dumps(record, allow_nan=False)
    assert record["mirror"] is mirror and record["rotation_deg"] == 27


@pytest.mark.parametrize("pixel", [(0.25, 0.4), (0.4, 0.4)])
def test_shrinking_keeps_features_in_place(pixel):
    """Averaging blocks must not shift the image by a fraction of a block."""
    source = sampled((600, 803), (0.05, 0.05))
    turn = math.radians(50)
    out, record = ex.resample_to_frame(source, ex.Alignment(rotation_deg=50), (40, 50), pixel, 0.05)
    expected = sampled(
        (40, 50),
        pixel,
        lambda x, y: (math.cos(turn) * x + math.sin(turn) * y, -math.sin(turn) * x + math.cos(turn) * y),
    )
    valid = np.isfinite(out)
    assert record["averaged_block_pixels"] > 1 and valid.mean() > 0.9
    np.testing.assert_allclose(out[valid], expected[valid], atol=6e-3)


def test_whole_experiment_frame_agrees_with_the_simulation_frame():
    """The side-by-side view and the overlay must put a feature in the same physical place."""
    alignment = ex.Alignment(shift_right=2.0, shift_up=1.0, rotation_deg=-40, mirror=True)
    source = sampled((300, 420), (0.1, 0.1))
    shape, pixel, anchor = ex.experiment_frame(source.shape, alignment, 0.1)
    whole, _ = ex.resample_to_frame(source, alignment, shape, pixel, 0.1, anchor)
    small, _ = ex.resample_to_frame(source, alignment, (81, 101), (0.2, 0.2), 0.1)
    for row, column in ((40, 50), (22, 70), (60, 35)):
        x, y = (column - 50) * 0.2, (40 - row) * 0.2
        value = ex.ndimage.map_coordinates(
            np.nan_to_num(whole), [[anchor[1] - y / pixel[1]], [anchor[0] + x / pixel[0]]], order=1
        )
        assert value[0] == pytest.approx(small[row, column], abs=5e-3)


def test_large_experiments_are_reduced_for_display():
    shape, pixel, anchor = ex.experiment_frame((4096, 4096), ex.Alignment(), 0.1, max_side=1024)
    assert max(shape) <= 1024 and pixel[0] == pytest.approx(0.4)
    assert anchor[0] * pixel[0] == pytest.approx(2047.5 * 0.1)


def test_calibration_units():
    assert ex.pixel_in_simulation_units(0.02, "tem") == pytest.approx(0.2)  # nm -> Å
    assert ex.pixel_in_simulation_units(0.5, "diffraction") == pytest.approx(0.05)  # 1/nm -> 1/Å
    assert ex.fit_pixel((100, 200), (50, 50), (1.0, 2.0)) == pytest.approx(0.25)


# ------------------------------------------------------------------ display
def test_blend_limits_and_profile():
    simulation = np.full((3, 3), 0.2)
    experiment = np.full((3, 3), 1.0)
    experiment[0, 0] = np.nan
    mixed = ex.blend(simulation, experiment, 0.25)
    assert mixed[0, 0] == 0.2 and mixed[1, 1] == pytest.approx(0.4)
    np.testing.assert_allclose(ex.apply_limits(np.array([0, 5, 10, 20.0]), 5, 15), [0, 0, 0.5, 1])
    ramp = np.tile(np.arange(11.0), (7, 1))
    distance, values = ex.line_profile(ramp, (1.5, 2.25), (8.5, 2.25), (0.3, 0.5))
    np.testing.assert_allclose(values, 1.5 + distance / 0.3)
    distance, _ = ex.line_profile(ramp, (0, 0), (4, 3), (0.5, 2.0))
    assert distance[-1] == pytest.approx(math.hypot(2, 6))
    assert np.isnan(ex.line_profile(ramp, (-3, 0), (3, 0))[1][0])


def test_brightness_compression_formula():
    data = np.array([[2.0, 0.2, 2e-4], [2e-5, 0.0, np.nan]])
    before = data.copy()
    np.testing.assert_allclose(ex.compress_brightness(data, 4), [[1, 0.75, 0], [0, 0, np.nan]], atol=1e-12)
    np.testing.assert_allclose(ex.compress_brightness(data, 5)[0], [1, 0.8, 0.2])
    np.testing.assert_array_equal(data, before)
    assert (ex.compress_brightness(np.zeros((2, 2))) == 0).all()


def test_reduction_keeps_single_pixel_spots_in_place():
    data = np.zeros((300, 200))
    data[10, 150] = 1.0
    small = ex.reduce_keeping_peaks(data, (37, 41))
    assert small.shape == (37, 41) and np.argwhere(small == 1).tolist() == [[1, 30]]
    assert ex.reduce_keeping_peaks(data, (900, 900)) is data


def test_auto_limits_do_not_saturate_sparse_spots():
    spots = np.zeros((200, 200))
    spots[100, 100], spots[50, 50] = 1.0, 0.02
    assert ex.auto_limits(spots, "diffraction") == (0.0, pytest.approx(0.1))
    assert ex.auto_limits(np.zeros((4, 4)))[0] == 0


@pytest.mark.parametrize("longest,expected", [(1.0, 1), (4.99, 2), (7, 5), (0.034, 0.02), (230, 200), (0, 0)])
def test_scale_bar_lengths_are_round(longest, expected):
    assert ex.nice_length(longest) == pytest.approx(expected)


# -------------------------------------------------------------- diffraction
def test_centre_accounts_for_vertical_flip_and_odd_crops():
    """Asymmetric range: kx from -3 to +4 samples, ky from -1 to +4 samples."""
    result = fake_result(
        (6, 8),
        "diffraction",
        reciprocal_sampling_inverse_angstrom=[0.1, 0.2],
        reciprocal_crop_offset_inverse_angstrom=[-0.3, -0.2],
        angular_sampling_mrad=[2.5, 5.0],
        returned_axis_order=["ky_down", "kx"],
    )
    calibration = ex.DiffractionCalibration.from_result(result)
    assert calibration.centre == (3, 4)
    gx, gy, g, d, mrad = calibration.at(4, 2)  # one right, two up
    assert (gx, gy) == (pytest.approx(0.1), pytest.approx(0.4))
    assert d == pytest.approx(1 / math.hypot(0.1, 0.4)) and mrad == pytest.approx(25 * g)
    assert calibration.at(3, 4)[3] == math.inf
    assert ex.DiffractionCalibration.from_result(fake_result(mode="diffraction")) is None


@pytest.mark.slow
@pytest.mark.parametrize("repeat,grid", [((1, 1, 6), 128), ((2, 3, 6), 255), ((2, 3, 6), 192)])
def test_silicon_spots_have_the_right_spacing(repeat, grid):
    """Real engine output: g = 0 is the brightest pixel and {220} reads a/√8."""
    from abtem_ase_workbench.core.api import run_simulation

    result = run_simulation(
        SimulationRequest(
            SpecimenSnapshot.from_atoms(bulk("Si", "diamond", a=5.43, cubic=True) * repeat),
            np.eye(3),
            mode="diffraction",
            numerics=NumericalSettings(grid),
            diffraction=DiffractionSettings(block_direct_beam=False, log_scale=False),
        )
    )
    calibration = ex.DiffractionCalibration.from_result(result)
    row, column = np.unravel_index(result.image.argmax(), result.image.shape)
    assert calibration.centre == (column, row)
    near = result.image.copy()
    near[row, column] = 0
    rows, columns = np.indices(near.shape)
    g = np.hypot((columns - column) * calibration.spacing[0], (row - rows) * calibration.spacing[1])
    near[g > 0.6] = 0
    spots = np.argwhere(near > 0.5 * near.max())
    assert len(spots) == 4
    wavelength = 0.0250793  # Å at 200 kV
    for r, c in spots:
        gx, gy, length, d, mrad = calibration.at(c, r)
        assert d == pytest.approx(5.43 / math.sqrt(8), rel=1e-6)
        assert abs(gx) == pytest.approx(abs(gy)) == pytest.approx(2 / 5.43)
        assert mrad == pytest.approx(length * wavelength * 1e3, rel=1e-4)


# ------------------------------------------------------------------- record
def test_comparison_record_round_trip(tmp_path):
    result = fake_result((30, 40), actual_sampling_angstrom=[0.2, 0.3])
    experiment = ex.ExperimentImage(np.random.default_rng(0).random((50, 60)), "acquisition.tif", 0.02, "entered")
    alignment = ex.Alignment(1.5, -0.25, 12.5, True, (20.0, 31.5))
    _, transform = ex.resample_to_frame(experiment.array, alignment, (30, 40), (0.2, 0.3), 0.2)
    record = ex.comparison_record(
        result,
        experiment,
        transform,
        calibrated=True,
        contrast={"simulation": [0, 1], "experiment": [0.1, 0.9]},
        view={"mode": "overlay"},
    )
    loaded = ex.load_comparison_record(ex.save_comparison_record(record, tmp_path / "c.json"))
    assert loaded == record
    assert ex.alignment_from_record(loaded) == alignment
    assert loaded["simulation"]["request_id"] == result.request.request_id
    (tmp_path / "bad.json").write_text("{}")
    with pytest.raises(WorkbenchError):
        ex.load_comparison_record(tmp_path / "bad.json")


def test_free_stem_numbers_the_whole_group(tmp_path):
    assert ex.free_stem(tmp_path, "run", (".png", ".json")) == "run"
    (tmp_path / "run.json").touch()
    (tmp_path / "run_2.png").touch()
    assert ex.free_stem(tmp_path, "run", (".png", ".json")) == "run_3"


def test_absurd_pixel_sizes_are_explained_not_computed():
    """A unit mistake (1e-6) once asked for a blur wider than the image and froze."""
    import time

    from abtem_ase_workbench.application.experiment import Alignment, resample_to_frame
    from abtem_ase_workbench.core import WorkbenchError

    image = np.random.default_rng(0).random((600, 500))
    began = time.perf_counter()
    with pytest.raises(WorkbenchError) as caught:
        resample_to_frame(image, Alignment(), (256, 256), (0.03, 0.03), 1e-6)
    assert caught.value.code == "pixel_too_small"
    resample_to_frame(image, Alignment(), (256, 256), (0.03, 0.03), 1e-4)
    assert time.perf_counter() - began < 5
