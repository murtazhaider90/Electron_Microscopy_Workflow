"""Registration and calibration against pictures whose transformation is known exactly."""

import math

import numpy as np
import pytest

from abtem_ase_workbench.application.measured import MeasuredData
from abtem_ase_workbench.application.registration import (
    average_cell,
    calibrate_real,
    calibrate_reciprocal,
    correlation,
    describe_matrix,
    draw_periodic,
    find_shift,
    matrix_from,
    matrix_from_lattices,
    measure_lattice,
    register,
    register_periodic,
    resample,
    resample_measured,
)
from abtem_ase_workbench.application.measured import Calibration
from abtem_ase_workbench.core import WorkbenchError

RNG = np.random.default_rng(5)
SPOTS = [
    (rng_c, rng_r, h)
    for rng_c, rng_r, h in zip(RNG.uniform(-30, 160, 40), RNG.uniform(-30, 130, 40), RNG.uniform(0.3, 1, 40))
]


def scene(columns, rows):
    """A smooth picture without any symmetry, defined at every real coordinate."""
    return sum(h * np.exp(-((columns - c) ** 2 + 1.7 * (rows - r) ** 2) / 40) for c, r, h in SPOTS)


def picture(matrix=None, shape=(100, 130), noise=0.0, seed=1):
    """What ``matrix`` (reference to measured) makes of the scene: a point p of the reference is drawn at M p."""
    rows, columns = np.indices(shape, dtype=float)
    inverse = np.linalg.inv(np.eye(3) if matrix is None else matrix)
    where = inverse @ np.stack([columns.ravel(), rows.ravel(), np.ones(rows.size)])
    out = scene(where[0], where[1]).reshape(shape)
    return out + np.random.default_rng(seed).normal(0, noise, shape)


def test_matrix_turns_counter_clockwise_on_screen():
    # A quarter turn takes a point on the right of the centre to the top (a smaller row).
    turned = matrix_from(rotation_deg=90, about=(10, 10)) @ [15, 10, 1]
    assert turned == pytest.approx([10, 5, 1])


def test_matrix_description_is_the_inverse_of_its_construction():
    m = matrix_from(3.5, -2.25, 17, 1.04, about=(20, 30))
    found = describe_matrix(m, about=(20, 30))
    assert found == pytest.approx(
        {"shift_right_px": 3.5, "shift_down_px": -2.25, "rotation_deg": 17, "scale": 1.04, "shear": 0}, abs=1e-12
    )
    assert describe_matrix(np.diag([1.02, 0.98, 1]))["shear"] == pytest.approx(0.04)


@pytest.mark.parametrize("method", ["phase", "cross"])
@pytest.mark.parametrize("right, down", [(7, -4), (-3, 11), (1, 0), (0, 1), (0, 0)])
def test_whole_pixel_shifts_are_exact(method, right, down):
    a = np.random.default_rng(0).normal(size=(64, 81))
    found = find_shift(a, np.roll(a, (down, right), axis=(0, 1)), method, window=False)
    assert (found.right_px, found.down_px) == (right, down)
    assert found.peak == pytest.approx(1, abs=1e-9)
    assert found.second_peak < 0.3


def test_part_pixel_shift():
    # Shifted by a Fourier phase, so the picture wraps round and nothing enters or leaves at the border.
    a = picture()
    rows, columns = np.fft.fftfreq(100)[:, None], np.fft.fftfreq(130)[None]
    b = np.fft.ifft2(np.fft.fft2(a) * np.exp(-2j * np.pi * (2.37 * columns - 1.62 * rows))).real
    found = find_shift(a, b, "cross", window=False)
    assert (found.right_px, found.down_px) == pytest.approx((2.37, -1.62), abs=1e-9)


def test_ambiguous_shift_of_a_periodic_picture_is_visible_in_the_second_peak():
    x = np.arange(96)
    a = np.cos(2 * np.pi * x / 8)[None] * np.cos(2 * np.pi * x / 12)[:, None]
    found = find_shift(a, a, "cross", window=False)
    assert found.second_peak == pytest.approx(found.peak)


@pytest.mark.parametrize(
    "model, truth",
    [
        ("translation", matrix_from(3.3, -2.7)),
        ("rigid", matrix_from(2.2, 1.4, 2.5, about=(64.5, 49.5))),
        ("similarity", matrix_from(-1.6, 2.1, -3.0, 1.03, about=(64.5, 49.5))),
        ("affine", np.array([[1.02, 0.03, -2.0], [-0.01, 0.97, 1.5], [0, 0, 1]])),
    ],
)
def test_registration_recovers_the_transformation(model, truth):
    found = register(picture(), 3 * picture(truth) + 7, model)
    assert found.converged
    corners = np.array([[0, 0, 1], [129, 0, 1], [0, 99, 1], [129, 99, 1]]).T
    assert np.abs(found.matrix @ corners - truth @ corners).max() < 0.01
    assert found.ncc > 0.9999
    assert found.gain == pytest.approx(1 / 3, rel=1e-3)
    assert found.offset == pytest.approx(-7 / 3, rel=1e-3)
    # The direction matters: the inverse is a clearly different answer.
    assert np.abs(np.linalg.inv(found.matrix) @ corners - truth @ corners).max() > 1


def test_a_shift_of_one_pixel_is_not_taken_for_zero():
    a = picture()
    moved = register(a, picture(matrix_from(1, 0)))
    assert moved.parameters["shift_right_px"] == pytest.approx(1, abs=1e-3)
    assert moved.parameters["shift_down_px"] == pytest.approx(0, abs=1e-3)
    assert correlation(a, picture(matrix_from(1, 0))) < correlation(
        a, resample(picture(matrix_from(1, 0)), moved.matrix, a.shape)
    )


@pytest.mark.parametrize("model, truth", [("rigid", matrix_from(1.3, -0.8, 1.0, about=(64.5, 49.5)))])
def test_uncertainty_matches_the_scatter_of_repeated_noise(model, truth):
    found = [register(picture(), picture(truth, noise=0.2, seed=s), model) for s in range(30)]
    for name in ("shift_right_px", "shift_down_px", "rotation_deg"):
        scatter = np.std([f.parameters[name] for f in found], ddof=1)
        stated = np.median([f.uncertainty[name] for f in found])
        assert 0.6 < stated / scatter < 1.7, name
    # Noise must not pull the answer to a half pixel, which it does when a picture is interpolated unblurred.
    truth_px = describe_matrix(truth, about=(64.5, 49.5))
    for name in ("shift_right_px", "shift_down_px", "rotation_deg"):
        values = [f.parameters[name] for f in found]
        assert abs(np.mean(values) - truth_px[name]) < 0.35 * np.median([f.uncertainty[name] for f in found]) + 0.005


def test_resampling_marks_what_the_picture_does_not_cover():
    out = resample(np.arange(20.0).reshape(4, 5), matrix_from(2, 0), (4, 5))
    assert np.array_equal(out[:, :3], np.arange(20.0).reshape(4, 5)[:, 2:])
    assert np.isnan(out[:, 3:]).all()
    holed = np.ones((6, 6))
    holed[2, 3] = np.nan
    assert np.isnan(resample(holed, np.eye(3), (6, 6), "cubic")[2, 3])


def test_resampling_is_recorded_with_its_matrix():
    data = MeasuredData(np.arange(20, dtype="u2").reshape(4, 5)).process()
    out = resample_measured(data, matrix_from(1, 0), (4, 4), Calibration((0.2, 0.2), "Å", "entered"))
    assert out.steps[-1].parameters["matrix_reference_to_measured"][0] == [1, 0, 1]
    assert out.calibration.unit == "Å"


def test_lattice_of_an_oblique_pattern():
    rows, columns = np.indices((200, 240), dtype=float)
    a, b = np.array([17.3, 4.1]), np.array([-3.2, 21.7])
    f = np.linalg.inv(np.array([a, b]).T)
    image = sum(np.cos(2 * np.pi * (g[0] * columns + g[1] * rows + 0.2)) for g in f)
    image += np.random.default_rng(2).normal(0, 0.5, image.shape)
    found = measure_lattice(image, f[0] + 0.001, f[1] - 0.001)
    assert np.allclose(found.vectors, np.array([a, b]).T, atol=0.05)
    assert 0 < found.uncertainty_px < 0.1


def test_matrix_from_lattices_takes_one_lattice_to_the_other():
    one, two = np.array([[10.0, 1], [0, 12]]), np.array([[9.0, -3], [2, 13]])
    m = matrix_from_lattices(one, two, (5, 5), (40, 30))
    assert m @ [5, 5, 1] == pytest.approx([40, 30, 1])
    assert m @ [15, 5, 1] == pytest.approx([49, 32, 1])


def test_calibration_from_known_spacings():
    fit = calibrate_real([31.4, 62.7], [3.14, 6.27], 0.1)
    assert fit.calibration.pixel == pytest.approx((0.1, 0.1))
    assert fit.calibration.source == "measured"
    # Rings of gold at 0.00125 1/Å per pixel, with 0.5 px reading errors.
    a, squares = 4.0786, np.array([3, 4, 8, 11])
    radii = np.sqrt(squares) / a / 0.00125
    fit = calibrate_reciprocal(radii + [0.5, -0.5, 0.5, -0.5], a / np.sqrt(squares), 0.5)
    assert abs(fit.calibration.pixel[0] / 0.00125 - 1) < 3 * fit.calibration.relative_uncertainty
    assert fit.calibration.unit == "1/Å"
    # A wrong indexing shows in the residuals.
    wrong = calibrate_reciprocal(radii, a / np.sqrt([3, 8, 11, 12]))
    assert wrong.largest_residual > 0.05


def test_one_distance_gives_no_uncertainty_by_itself():
    assert calibrate_real(50, 3.905).calibration.relative_uncertainty is None


def test_impossible_requests_are_explained():
    with pytest.raises(WorkbenchError, match="same number"):
        find_shift(np.zeros((4, 4)), np.zeros((4, 5)))
    with pytest.raises(WorkbenchError, match="contrast"):
        find_shift(np.ones((8, 8)), np.ones((8, 8)))
    with pytest.raises(WorkbenchError, match="overlap"):
        register(picture(), picture(), start=matrix_from(500, 0))
    with pytest.raises(WorkbenchError):
        calibrate_real([0], [1])
    assert math.isfinite(correlation(np.ones((3, 3)), np.ones((3, 3))))


def test_average_cell_of_an_asymmetric_lattice():
    a, b, origin = np.array([20.37, 3.11]), np.array([-4.23, 16.61]), np.array([7.3, 5.1])
    rows, columns = np.indices((150, 170), dtype=float)
    u, v = np.linalg.solve(np.array([a, b]).T, np.stack([columns.ravel() - origin[0], rows.ravel() - origin[1]]))
    image = np.cos(2 * np.pi * u) + 0.5 * np.sin(2 * np.pi * (u + 2 * v)) + 0.2 * np.sin(2 * np.pi * v)
    noisy = image.reshape(150, 170) + np.random.default_rng(0).normal(0, 0.1, (150, 170))
    found = average_cell(noisy, origin + a - 2 * b, a, b, (8, 10))  # any lattice point will do
    v, u = np.meshgrid(np.arange(8) / 8, np.arange(10) / 10, indexing="ij")
    # A bin is the mean over its own area, which weakens a wave by sinc(cycles per bin).
    truth = np.sinc(0.1) * np.cos(2 * np.pi * u) + 0.2 * np.sinc(1 / 8) * np.sin(2 * np.pi * v)
    truth += 0.5 * np.sinc(0.1) * np.sinc(2 / 8) * np.sin(2 * np.pi * (u + 2 * v))
    assert np.abs(found.mean - truth).max() < 0.05
    assert np.abs(found.mean - np.roll(truth, 1, axis=1)).max() > 0.3  # one bin off is clearly wrong
    assert found.count.sum() == noisy.size
    assert np.all(found.error > 0) and found.error.max() < 0.05


def test_periodic_simulation_is_laid_over_a_distorted_lattice_image():
    """Pixel size 3 % wrong, angle 2° wrong, sheared, noisy, unknown position."""
    y, x = np.indices((16, 20), dtype=float)
    cell = np.exp(-((x - 6) ** 2 + (y - 9) ** 2) / 8) + 0.5 * np.exp(-((x - 14) ** 2 + (y - 5) ** 2) / 6)
    truth = matrix_from(3.7, -2.9, 12.0) @ np.array([[1.6 * 1.03, 0.03, 0], [0, 1.6, 0], [0, 0, 1]])
    clean = draw_periodic(cell, truth, (260, 300))
    image = 40 * clean + 100 + np.random.default_rng(4).normal(0, 12, clean.shape)
    found = register_periodic(cell, (0.2, 0.2), image, (0.125, 0.125), rotation_deg=10)
    assert np.allclose(found.matrix[:2, :2], truth[:2, :2], atol=0.002)
    # The position may differ by whole cells.
    left = np.linalg.inv(found.matrix) @ truth @ [0, 0, 1]
    assert np.abs(left[:2] / [20, 16] - np.round(left[:2] / [20, 16])).max() < 0.01
    assert correlation(found.model, clean) > 0.999
    assert found.rotation_deg == pytest.approx(12, abs=0.6)
    # Half a cell away the atoms of the two kinds are exchanged, which must fit clearly worse.
    wrong = draw_periodic(cell, found.matrix @ matrix_from(8, -4), image.shape)
    assert correlation(wrong, image) < correlation(found.model, image) - 0.2


def test_drawing_a_periodic_cell():
    cell = np.arange(12.0).reshape(3, 4)
    assert draw_periodic(cell, np.eye(3), (6, 8)) == pytest.approx(np.tile(cell, (2, 2)))
    assert draw_periodic(cell, matrix_from(1, 0), (3, 4)) == pytest.approx(np.roll(cell, 1, axis=1))
