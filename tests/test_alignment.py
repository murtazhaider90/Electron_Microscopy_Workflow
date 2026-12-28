"""Automatic alignment, on pictures without any symmetry whose true place is known."""

import numpy as np
import pytest
from scipy import ndimage

from abtem_ase_workbench.application.alignment import find_alignment, repeated, repeats_at_its_borders
from abtem_ase_workbench.application.experiment import Alignment, resample_to_frame
from abtem_ase_workbench.core.errors import WorkbenchError


def scene(shape, seed=3, blur=4):
    """Random blobs: no symmetry and no repeat."""
    picture = ndimage.gaussian_filter(np.random.default_rng(seed).normal(size=shape), blur)
    return picture / picture.std()


@pytest.mark.parametrize("mirror", [False, True])
@pytest.mark.parametrize("model, turn", [("translation", 0.0), ("rigid", 2.5)])
def test_known_place_is_found(model, turn, mirror):
    experiment = scene((260, 300))
    true = Alignment(shift_right=1.3, shift_up=-0.7, rotation_deg=turn, mirror=mirror)
    simulation, _ = resample_to_frame(experiment, true, (150, 170), (0.2, 0.2), 0.2)
    noisy = 40 * experiment + 500 + np.random.default_rng(1).normal(0, 8, experiment.shape)
    found, pixel, fit = find_alignment(noisy, simulation, Alignment(mirror=mirror), (0.2, 0.2), 0.2, model)
    assert (found.shift_right, found.shift_up) == pytest.approx((1.3, -0.7), abs=0.01)
    assert found.rotation_deg == pytest.approx(turn, abs=0.05)
    assert found.mirror == mirror and pixel == pytest.approx(0.2, rel=1e-12) and fit["ncc"] > 0.95 and fit["converged"]


def test_other_pixel_sizes_and_an_anchor_off_the_middle():
    experiment = scene((400, 400), blur=8)
    true = Alignment(shift_right=-1.1, shift_up=2.0)
    sizes = (0.2, 0.15)
    simulation, _ = resample_to_frame(experiment, true, (150, 140), sizes, 0.1, anchor=(60.0, 85.0))
    for model in ("translation", "rigid"):
        found, _, _ = find_alignment(experiment, simulation, Alignment(), sizes, 0.1, model, anchor=(60.0, 85.0))
        assert (found.shift_right, found.shift_up) == pytest.approx((-1.1, 2.0), abs=0.02)
        assert found.rotation_deg == pytest.approx(0, abs=0.05)


def test_pixel_size_is_found_with_place_and_turn():
    """The file says 0.2, the truth is 0.206."""
    experiment = scene((300, 320), blur=6)
    true = Alignment(shift_right=0.9, shift_up=1.4, rotation_deg=-1.5)
    simulation, _ = resample_to_frame(experiment, true, (150, 170), (0.25, 0.2), 0.206)
    found, pixel, fit = find_alignment(experiment, simulation, Alignment(), (0.25, 0.2), 0.2, "similarity")
    assert pixel == pytest.approx(0.206, rel=5e-4) and fit["ncc"] > 0.99
    assert (found.shift_right, found.shift_up) == pytest.approx((0.9, 1.4), abs=0.02)
    assert found.rotation_deg == pytest.approx(-1.5, abs=0.03)


def test_one_cell_continues_without_a_seam():
    """A repeated scan equals the scan of a larger area, point by point."""
    pytest.importorskip("abtem")
    from ase.build import bulk

    from abtem_ase_workbench.core import (
        Detector,
        NumericalSettings,
        ProbeSettings,
        ScanSettings,
        SimulationRequest,
        SpecimenSnapshot,
    )
    from abtem_ase_workbench.core.api import run_simulation

    a = 5.64
    scan = ScanSettings(a / 6, None, (Detector("ADF", 20, 40),))
    request = SimulationRequest(
        SpecimenSnapshot.from_atoms(bulk("NaCl", "rocksalt", a=a, cubic=True)),
        np.eye(3),
        mode="stem",
        numerics=NumericalSettings(96),
        probe=ProbeSettings(15, minimum_box_angstrom=11),
        scan=scan,
    )
    cell = run_simulation(request)
    assert repeats_at_its_borders(cell)
    wide = repeated(cell, 2, 1)
    # Region: right and up of the middle of the box, width and height.
    middle = np.array(cell.metadata["preparation"]["prepared_cell_angstrom"]).diagonal()[:2] / 2
    area = (*(np.array([a, a / 2]) - middle), 2 * a, a)
    direct = run_simulation(request.with_changes(scan=ScanSettings(a / 6, area, scan.detectors)))
    assert wide.channels[0].array.shape == direct.channels[0].array.shape == (6, 12)
    np.testing.assert_allclose(wide.channels[0].array, direct.channels[0].array, rtol=1e-4)
    assert not repeats_at_its_borders(direct)
    with pytest.raises(WorkbenchError):
        repeated(direct, 2, 2)
