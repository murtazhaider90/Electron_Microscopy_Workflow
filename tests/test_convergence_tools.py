"""The convergence helper: arithmetic on pictures made here, then real runs with a known answer."""

from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms

from abtem_ase_workbench.core import (
    Channel,
    Detector,
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SpecimenSnapshot,
    ThermalSettings,
)
from abtem_ase_workbench.core import convergence as cv


def picture(function, points, box=10.0, unit="Å"):
    """A channel from ``function(x, y)``, stored as every channel is: row 0 at the top."""
    x = np.arange(points) * box / points
    return Channel("p", function(x[:, None], x[None]).T[::-1], (box / points,) * 2, unit, "test")


def wave(x, y, box=10.0):
    return 3 + np.cos(2 * np.pi * (2 * x + y) / box + 0.4) + 0.5 * np.sin(2 * np.pi * 5 * y / box)


@pytest.mark.parametrize("sizes", [(32, 48), (33, 48), (32, 45)])
def test_images_of_one_function_on_two_grids_are_equal(sizes):
    a, b = cv.on_common_points(picture(wave, sizes[0]), picture(wave, sizes[1]))
    assert a.shape == b.shape == (sizes[0],) * 2 and np.allclose(a, b, atol=1e-12)
    assert cv.difference(picture(wave, sizes[0]), picture(wave, sizes[1]))["rms_of_mean"] < 1e-12


def test_a_known_difference_has_the_known_size():
    changed = picture(lambda x, y: wave(x, y) + 0.3 * np.cos(2 * np.pi * x / 10), 32)
    row = cv.difference(changed, picture(wave, 48))
    assert row["rms_of_mean"] == pytest.approx(0.3 / np.sqrt(2) / 3)
    assert row["rms_of_contrast"] == pytest.approx(0.3 / np.sqrt(2) / np.sqrt(0.5 + 0.125))
    assert row["mean"] == pytest.approx(0, abs=1e-12)
    assert cv.difference(picture(lambda x, y: x * y * 0 + 1, 8), picture(lambda x, y: x * y * 0, 8))["mean"] is None


def test_patterns_are_cut_about_the_central_beam():
    def pattern(size):
        k = np.arange(size) - size // 2
        return Channel("p", np.exp(-((k[:, None] - 1) ** 2) / 9 - k[None] ** 2 / 4).T[::-1], (0.1, 0.1), "1/Å", "test")

    for sizes in ((20, 31), (21, 30)):
        assert cv.difference(*map(pattern, sizes))["rms_of_mean"] < 1e-12
    other = Channel("p", np.ones((8, 8)), (0.2, 0.2), "1/Å", "test")
    with pytest.raises(ValueError, match="scales"):
        cv.on_common_points(pattern(20), other)
    with pytest.raises(ValueError, match="areas"):
        cv.on_common_points(picture(wave, 32), picture(wave, 48, box=11.0))


def specimen():
    return SpecimenSnapshot.from_atoms(Atoms("AuSiC", [[5, 6, 2], [8, 9, 5], [11, 7, 8]], cell=[16, 16, 10]))


def test_each_line_changes_one_setting_only():
    asked = []

    def run(request):
        asked.append(request)
        noise = np.random.default_rng(request.thermal.seed).normal(size=(200, 200))
        channel = Channel("ring", 1 + 0.1 * noise, (1.0, 1.0), "Å", "fraction of the beam")
        counts = Channel("counts", np.ones((3, 3)), (1.0, 1.0), "Å", "electrons")
        return SimpleNamespace(channels=(counts, channel), metadata={"largest_angle_mrad": 99.0}, elapsed_seconds=1.0)

    scan = ScanSettings(1.0, None, (Detector("ring", 40, None),), prism_interpolation=1)
    base = SimulationRequest(
        specimen(), np.eye(3), mode="stem", scan=scan, numerics=NumericalSettings(256), thermal=ThermalSettings(16)
    )
    rows = cv.convergence_check(base, run=run)
    assert [(r.setting, r.used, r.compared_with) for r in rows[:2]] == [("grid", 256, 384), ("slices", 1.0, 0.5)]
    assert [r.setting for r in rows] == ["grid", "slices", "seed", "prism"]
    assert all(list(r.channels) == ["ring"] for r in rows)  # counting noise is no convergence error
    assert all(r.scan.detectors[0].outer_mrad == 99.0 for r in asked[1:])  # the ring does not grow with the grid
    for request, name in zip(asked[1:], ("numerics", "numerics", "thermal", "scan")):
        a, b = base.settings_dict(), request.settings_dict()
        b["scan"]["detectors"] = a["scan"]["detectors"]
        assert {k for k in a if a[k] != b[k]} <= {name, "occupancy"}
    assert rows[0].channels["ring"]["rms_of_mean"] == 0  # the seed stayed the same
    # Two pictures with an error of 0.1 each: the seed line must report 0.1. 40 000 points: 0.4 %.
    assert rows[2].channels["ring"]["rms_of_mean"] == pytest.approx(0.1, rel=0.02)
    assert cv.copies_for(base, rows, 0.05) == {"ring": pytest.approx(64, rel=0.05)}
    with pytest.raises(ValueError, match="no comparison"):
        cv.copies_for(base, rows[:2], 0.05)
    assert "ring" in cv.as_text(rows)


@pytest.mark.slow
def test_real_runs_show_which_setting_matters():
    """High angles on a coarse grid depend on the grid; exact placement and a fine grid cure light atoms."""
    light = SpecimenSnapshot.from_atoms(Atoms("C3", [[5, 6, 2], [8.03, 9, 5], [11, 7.02, 8]], cell=[16, 16, 10]))

    def grid_change(projection):
        base = SimulationRequest(
            light,
            np.eye(3),
            mode="stem",
            numerics=NumericalSettings(256, projection=projection),
            probe=ProbeSettings(20.0),
            scan=ScanSettings(1.0, None, (Detector("high", 80, 110), Detector("low", 0, 10))),
        )
        rows = cv.convergence_check(base, grid=2, slices=None)
        assert [r.setting for r in rows] == ["grid"]
        return {k: v["rms_of_mean"] for k, v in rows[0].channels.items()}

    default, exact = grid_change("infinite"), grid_change("infinite_exact")
    assert default["high"] > 0.1 and default["low"] < 0.001
    assert exact["high"] < 0.01


@pytest.mark.slow
@pytest.mark.parametrize("mode", ["tem", "diffraction", "exit_wave", "cbed", "4dstem"])
def test_every_mode_can_be_checked(mode):
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(Atoms("OSiC", [[5, 6, 2], [8, 9, 5], [11, 7, 8]], cell=[16, 16, 10])),
        np.eye(3),
        mode=mode,
        # Light atoms on a fine grid with an aperture: known to be close to convergence, so that a
        # shift of the pictures against each other cannot hide behind a real change.
        microscope=MicroscopeSettings(objective_aperture_mrad=20.0),
        numerics=NumericalSettings(256, projection="infinite_exact"),
        diffraction=DiffractionSettings(max_angle_mrad=30.0),
        probe=ProbeSettings(15.0),
        scan=ScanSettings(4.0, None, max_angle_mrad=30.0),
    )
    rows = cv.convergence_check(base)
    assert [r.setting for r in rows] == ["grid", "slices"]
    # No aperture limits an exit wave, so the sharp centres of the atoms keep changing with the grid.
    limit = 0.25 if mode == "exit_wave" else 0.01
    for row in rows:
        for name, values in row.channels.items():
            # Misplaced pictures would differ by about sqrt(2) times their contrast.
            assert values["rms_of_contrast"] < limit, (mode, row.setting, name)
