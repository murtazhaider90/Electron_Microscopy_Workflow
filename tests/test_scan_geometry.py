"""Where a scan point is, where it is drawn, and the same question for TEM images and patterns."""

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from hypothesis import given, settings
from hypothesis import strategies as st

from abtem_ase_workbench.core import (
    Detector,
    MicroscopeSettings,
    NumericalSettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SpecimenSnapshot,
)
from abtem_ase_workbench.core.api import run_simulation
from abtem_ase_workbench.core.engine import scan_points

slow = pytest.mark.slow


def pixel_middles(image, spacing):
    """(right, up) distance of every pixel's middle from the lower left corner of the drawn picture."""
    rows, columns = image.shape
    return (np.arange(columns) + 0.5) * spacing[0], (rows - np.arange(rows) - 0.5) * spacing[1]


def centroid(image, spacing):
    """Centre of the signal above the background, in Å from the lower left corner of the drawn picture."""
    signal = np.asarray(image, float) - np.min(image)
    x, y = pixel_middles(image, spacing)
    return np.array([(signal * x).sum(), (signal * y[:, None]).sum()]) / signal.sum()


@given(
    st.tuples(st.floats(-50, 50), st.floats(-50, 50)),
    st.tuples(st.floats(0.05, 60), st.floats(0.05, 60)),
    st.floats(0.05, 5),
)
def test_scan_points_are_the_middles_of_pixels_that_tile_the_area(corner, size, wanted):
    start, end = np.array(corner), np.array(corner) + size
    first, step, shape = scan_points(start, end, wanted)
    assert np.all(step <= wanted * (1 + 1e-8)) and np.all(shape >= 1)
    last = first + (shape - 1) * step
    assert np.allclose(first - step / 2, start, atol=1e-9) and np.allclose(last + step / 2, end, atol=1e-9)
    # An automatic area is one repeat: the point after the last one is the first one again.
    assert np.allclose(first + shape * step - first, end - start, atol=1e-9)


@slow
@pytest.mark.parametrize("prism", [0, 1])
def test_drawn_scan_shows_atoms_at_their_true_places(prism):
    """Three unequal atoms without symmetry; each one's centroid in the drawn picture against its coordinates.

    Before version 2.2 every point was drawn half a step (0.15 and 0.2 Å here) to the right and up.
    """
    from abtem_ase_workbench import backend

    if prism and not backend.prism_is_reliable():
        prism = 0  # refused on abTEM 1.0
    places = np.array([[4.03, 11.21], [12.37, 5.46], [10.9, 12.6]])
    atoms = Atoms("AuAgCu", np.column_stack([places, [4, 4, 4]]), cell=[18, 18, 8])
    middle = (places.min(axis=0) + places.max(axis=0)) / 2
    for place in places:
        # Area 2.4 x 2.4 Å around the atom, with a different number of points in the two directions.
        scan = ScanSettings(0.4, (*(place - middle), 2.4, 3.2), (Detector("ring", 40, 90),), prism_interpolation=prism)
        result = run_simulation(
            SimulationRequest(
                SpecimenSnapshot.from_atoms(atoms),
                np.eye(3),
                mode="stem",
                scan=scan,
                numerics=NumericalSettings(256, projection="infinite_exact"),
                probe=ProbeSettings(25.0),
            )
        )
        image = result.channels[0].array
        assert image.shape == (8, 6)
        # The area is symmetric about the atom, so the centroid is the middle of the picture.
        # Allowed: 0.01 Å, a fortieth of a step; the old convention missed by 0.2 Å.
        assert np.allclose(centroid(image, result.pixel_size), [1.2, 1.6], atol=0.01)
        first = np.array(result.metadata["scan_start_angstrom"])
        assert np.allclose(first, place - middle + 9 - [1.0, 1.4], atol=1e-6)


@slow
def test_automatic_area_is_one_exact_repeat_of_a_low_symmetry_crystal():
    """Scanning two cells instead of one must give the same picture twice."""
    crystal = Atoms("AuCO", scaled_positions=[[0.13, 0.27, 0.4], [0.6, 0.7, 0.9], [0.9, 0.4, 0.2]], cell=[5, 4, 4])
    crystal.pbc = True

    def image(atoms):
        request = SimulationRequest(
            SpecimenSnapshot.from_atoms(atoms),
            np.eye(3),
            mode="stem",
            scan=ScanSettings(0.5, None, (Detector("ring", 30, 70),)),
            numerics=NumericalSettings(240),
            probe=ProbeSettings(20.0, minimum_box_angstrom=19),
        )
        return run_simulation(request)

    one, two = image(crystal), image(crystal.repeat((2, 1, 1)))
    a, b = one.channels[0].array, two.channels[0].array
    assert a.shape == (8, 10) and b.shape == (8, 20)
    assert np.allclose(b, np.hstack([a, a]), rtol=2e-3)  # the box is 20 Å in both, the grid is the same
    # The gold column is covered by the brightest pixel (specimens are centred in the box).
    x, y = pixel_middles(a, one.pixel_size)
    row, column = np.unravel_index(a.argmax(), a.shape)
    heavy = (np.array([0.13, 0.27]) - [(0.13 + 0.9) / 2, (0.27 + 0.7) / 2]) * [5, 4] + [2.5, 2.0]
    assert abs(x[column] - heavy[0]) <= 0.25 + 1e-6 and abs(y[row] - heavy[1]) <= 0.25 + 1e-6


@slow
def test_tem_pixels_hold_the_value_at_their_lower_left_corner():
    """The stated convention of images: value (i, j) belongs to the point (i, j) * pixel of the box.

    A drawn image is therefore displaced by half a grid pixel to the right and up, as a whole.
    """
    box, grid = 12.0, 96
    pair = Atoms("AuAu", [[2.0, 7.0, 2.0], [6.0, 7.0, 2.0]], cell=[box, box, 4])
    request = SimulationRequest(
        SpecimenSnapshot.from_atoms(pair),
        np.eye(3),
        mode="exit_wave",
        numerics=NumericalSettings(grid, projection="infinite_exact"),
        microscope=MicroscopeSettings(voltage_kv=200.0),
    )
    result = run_simulation(request)
    phase, step = result.channels[0].array, box / grid
    row, column = np.unravel_index(phase.argmax(), phase.shape)
    # Atoms are centred, so they stand at x = 4 and 8 and y = 6 Å: exactly on grid points.
    assert column in (4 / step, 8 / step) and grid - 1 - row == 6 / step
    x, y = pixel_middles(phase, result.pixel_size)
    assert x[column] % 4 == pytest.approx(step / 2) and y[row] - 6 == pytest.approx(step / 2)


@slow
def test_zero_angle_is_the_middle_of_its_pixel():
    """A pattern's pixel stands for the spatial frequency at its middle, so nothing is displaced."""
    request = SimulationRequest(
        SpecimenSnapshot.from_atoms(bulk("Si", cubic=True).repeat((1, 1, 2))),
        np.eye(3),
        mode="diffraction",
        numerics=NumericalSettings(64),
    )
    pattern = run_simulation(request).channels[0].array
    row, column = np.unravel_index(pattern.argmax(), pattern.shape)
    # Friedel pairs of a thin centrosymmetric projection lie at equal distances on both sides.
    reach = min(row, column, pattern.shape[0] - 1 - row, pattern.shape[1] - 1 - column)
    around = pattern[row - reach : row + reach + 1, column - reach : column + reach + 1]
    # The [001] projection of silicon has a two-fold axis, so the pattern must have one too.
    assert np.abs(around - around[::-1, ::-1]).max() < 1e-5 * pattern.max()


settings.register_profile("workbench", deadline=None)
settings.load_profile("workbench")
