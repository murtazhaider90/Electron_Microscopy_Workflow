"""Profiles, metrics and diffraction measurements against pictures with a known answer."""

import math

import numpy as np
import pytest

from abtem_ase_workbench.application.analysis import (
    RadialProfile,
    background,
    beam_stop_mask,
    compare_images,
    compare_reflections,
    find_ring_centre,
    fit_rings,
    measure_spots,
    radial_average,
    subtract_background,
    wide_profile,
)
from abtem_ase_workbench.application.measured import MeasuredData
from abtem_ase_workbench.core import WorkbenchError


def ramp(rows=20, columns=30):
    y, x = np.indices((rows, columns), dtype=float)
    return 3 * x + 10 * y


def test_profile_along_a_slanted_line():
    out = wide_profile(ramp(), (2, 3), (14, 8), pixel=(0.5, 0.5), unit="Å")
    assert out.values[0] == pytest.approx(3 * 2 + 10 * 3)
    assert out.values[-1] == pytest.approx(3 * 14 + 10 * 8)
    assert out.distance[-1] == pytest.approx(13 * 0.5)
    assert np.isnan(out.error).all()


def test_width_averages_at_right_angles_to_the_line():
    image = np.zeros((9, 20))
    image[4] = 30.0
    assert wide_profile(image, (2, 4), (12, 4), 1).values == pytest.approx(np.full(11, 30))
    assert wide_profile(image, (2, 4), (12, 4), 3).values == pytest.approx(np.full(11, 10))
    assert wide_profile(image, (2, 5), (12, 5), 1).values == pytest.approx(np.zeros(11))  # one row off
    assert wide_profile(image, (2, 4), (12, 4), 3).error == pytest.approx(np.full(11, 10))


def test_profile_with_oblong_pixels():
    out = wide_profile(ramp(), (0, 0), (3, 4), pixel=(1.0, 2.0))
    assert out.distance[-1] == pytest.approx(math.hypot(3, 8))


def test_background_models():
    y, x = np.indices((30, 40), dtype=float)
    plane = 5 + 0.3 * x - 0.1 * y
    assert background(plane, "plane") == pytest.approx(plane)
    holed = plane.copy()
    holed[3, 4] = np.nan
    assert background(holed, "plane") == pytest.approx(plane)
    assert background(plane, "constant", value=2)[0, 0] == 2
    assert background(plane, "gaussian", sigma_px=2)[15, 20] == pytest.approx(plane[15, 20])
    done = subtract_background(MeasuredData(plane).process(), "plane", order=1)
    assert np.abs(done.array).max() < 1e-9
    assert done.steps[-1].parameters == {"method": "plane", "order": 1}
    with pytest.raises(ValueError):
        background(plane, "magic")


def test_metrics_of_known_pictures():
    s = ramp()
    same = compare_images(2 * s + 5, s, "scale and offset")
    assert (same.scale, same.offset) == pytest.approx((2, 5))
    assert same.ncc == pytest.approx(1)
    assert same.r_factor == pytest.approx(0, abs=1e-12)
    only_scale = compare_images(2 * s, s, "scale")
    assert (only_scale.scale, only_scale.offset, only_scale.scaling) == (pytest.approx(2), 0.0, "scale")
    fixed = compare_images(1.1 * s, s, "fixed")
    assert (fixed.scale, fixed.offset) == (1, 0)
    assert fixed.r_factor == pytest.approx(0.1 / 1.1)
    assert fixed.ratio_median == pytest.approx(1.1)
    assert np.nanmax(fixed.residual) == pytest.approx(0.1 * s.max())


def test_flat_model_has_contrast_r_factor_one():
    m = ramp()
    found = compare_images(m, np.random.default_rng(0).normal(size=m.shape), "scale and offset")
    assert found.r_contrast == pytest.approx(1, abs=0.02)
    assert found.r_factor < 0.5  # the ordinary R factor looks good only because of the background


def test_metrics_leave_out_invalid_and_masked_pixels():
    m, s = ramp(), ramp()
    m[0, 0], s[1, 1] = np.nan, np.nan
    m[5, 5] = 1e9
    mask = np.ones(m.shape, bool)
    mask[5, 5] = False
    found = compare_images(m, s, "fixed", mask=mask)
    assert found.r_factor == 0 and found.pixels == m.size - 3
    assert np.isnan(found.residual[0, 0]) and np.isnan(found.residual[1, 1]) and np.isnan(found.residual[5, 5])


def test_scaling_must_be_chosen():
    with pytest.raises(TypeError):
        compare_images(ramp(), ramp())
    with pytest.raises(ValueError):
        compare_images(ramp(), ramp(), "auto")
    with pytest.raises(WorkbenchError):
        compare_images(ramp(), ramp(5, 5), "fixed")


CENTRE, RINGS = (131.3, 97.8), {"111": (40.0, 30.0), "200": (46.2, 12.0), "220": (65.3, 9.0)}


def ring_pattern(noise=0.0, centre=CENTRE):
    y, x = np.indices((210, 250), dtype=float)
    r = np.hypot(x - centre[0], y - centre[1])
    out = 400 * np.exp(-r / 30) + 5
    for radius, height in RINGS.values():
        out += height * np.exp(-0.5 * ((r - radius) / 1.5) ** 2)
    return out + np.random.default_rng(3).normal(0, noise, out.shape)


def test_radial_average_of_a_radial_function():
    y, x = np.indices((50, 60), dtype=float)
    out = radial_average(np.hypot((x - 31) * 0.5, (y - 22) * 0.5), (31, 22), (0.5, 0.5), "1/Å")
    # Ring 1 holds four pixels at distance 1 and four at the square root of 2, all times 0.5.
    assert out.values[1] == pytest.approx(0.5 * (1 + math.sqrt(2)) / 2)
    # Rings reach half a pixel to either side, so no mean radius can be further than that from its label.
    assert np.abs(out.values[:60] - out.radius[:60]).max() < 0.25
    assert out.pixels[0] == 1 and out.radius[1] == 0.5


def test_ring_centre_and_beam_stop():
    pattern = ring_pattern(0.5)
    pattern[90:104, 100:] = 0
    mask = beam_stop_mask(pattern, 2)
    assert not mask[96, 200] and mask[20, 20]
    centre, error = find_ring_centre(pattern, (128, 100), (30, 80), mask)
    assert centre == pytest.approx(CENTRE, abs=0.1)
    assert error < 0.2
    # The answer follows the pattern when that is moved by one pixel.
    moved, _ = find_ring_centre(ring_pattern(0.5, (132.3, 97.8)), (128, 100), (30, 80))
    assert moved == pytest.approx((132.3, 97.8), abs=0.1)


@pytest.mark.parametrize("shape", ["gaussian", "pseudo-voigt"])
def test_ring_fit_recovers_positions_and_integrated_intensities(shape):
    profile = radial_average(ring_pattern(0.3), CENTRE)
    fit = fit_rings(profile, [41, 46, 65], (32, 75), 4.0, shape=shape)
    assert fit.widths == pytest.approx(np.full(3, 1.5 * math.sqrt(8 * math.log(2))), rel=0.05)
    assert fit.lorentzian_part < 0.05 and fit.misfit < 0.01
    assert fit.positions == pytest.approx([r for r, _ in RINGS.values()], abs=0.1)
    truth = np.array([2 * math.pi * r * h * 1.5 * math.sqrt(2 * math.pi) for r, h in RINGS.values()])
    assert fit.areas / fit.areas.sum() == pytest.approx(truth / truth.sum(), rel=0.03)
    assert fit.areas == pytest.approx(truth, rel=0.05)
    assert np.all(fit.position_errors < 0.1) and np.all(fit.area_errors < 0.1 * truth)


def test_ring_fit_with_lorentzian_tails():
    r = np.arange(200.0) + 1
    v = 50 + 80 / (1 + ((r - 70) / 4) ** 2) + 40 / (1 + ((r - 120) / 4) ** 2)
    profile = RadialProfile(r, v, np.zeros(200), np.ones(200), (0, 0), "px")
    fit = fit_rings(profile, [71, 119], (30, 180), 6, background_order=1)
    assert fit.lorentzian_part == pytest.approx(1, abs=0.02)
    assert fit.areas == pytest.approx(
        [2 * math.pi * 70 * 80 * 4 * math.pi, 2 * math.pi * 120 * 40 * 4 * math.pi], rel=0.02
    )
    # The wrong shape shows in the misfit.
    assert fit_rings(profile, [71, 119], (30, 180), 6, 1, "gaussian").misfit > 10 * fit.misfit


def test_spots_are_integrated_above_their_surroundings():
    y, x = np.indices((60, 80), dtype=float)
    image = 7 + 0.0 * x
    truth = {(20.4, 15.7): 900.0, (55.0, 40.0): 300.0}
    for (c, r), total in truth.items():
        image += total / (2 * math.pi * 1.2**2) * np.exp(-((x - c) ** 2 + (y - r) ** 2) / 2 / 1.2**2)
    spots = measure_spots(image, [(21, 15), (54, 41)], 5)
    for spot, (place, total) in zip(spots, truth.items()):
        assert spot.position == pytest.approx(place, abs=0.02)
        assert spot.intensity == pytest.approx(total, rel=0.01)
        assert not spot.saturated
    assert measure_spots(image, [(21, 15)], 5, saturation=50)[0].saturated
    with pytest.raises(WorkbenchError):
        measure_spots(image, [(500, 500)], 5)


def test_reflections():
    found = compare_reflections(["111", "200"], [30.0, 10.0], [1.0, 1.0])
    assert found.scale == 20
    assert found.r_factor == pytest.approx(0.5)
    assert found.ratio == pytest.approx([1.5, 0.5])
    exact = compare_reflections(["111", "200"], [4, 1], [8, 2])
    assert exact.r_factor == 0 and exact.r_amplitude == pytest.approx(0)
    fixed = compare_reflections(["a"], [2.0], [1.0], "fixed", 1.0)
    assert fixed.r_factor == 0.5
