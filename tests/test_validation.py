"""Validation of hand-made and damaged requests, and the limits on both of their sides."""

import json
from dataclasses import replace

import numpy as np
import pytest
from ase.build import bulk

from abtem_ase_workbench.core import (
    Detector,
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SpecimenSnapshot,
    TemSettings,
    ThermalSettings,
)
from abtem_ase_workbench.core.api import validate_request

SILICON = SpecimenSnapshot.from_atoms(bulk("Si", "diamond", a=5.43, cubic=True))


def request(**changes):
    return SimulationRequest(SILICON, np.eye(3), **changes)


def codes(**changes):
    return [error.code for error in validate_request(request(**changes)).errors]


def test_a_slice_thickness_that_is_no_number_is_explained():
    """Up to 2.1 this raised TypeError when a thickness step was set too."""
    assert codes(numerics=NumericalSettings(slice_thickness_angstrom="1"), thickness_step_angstrom=2.0) == [
        "bad_slices"
    ]


@pytest.mark.parametrize("value", ["20", [20], float("nan")])
def test_microscope_values_that_are_no_numbers_are_explained(value):
    assert codes(microscope=MicroscopeSettings(objective_aperture_mrad=value)) == ["bad_microscope"]


def test_numbers_from_numpy_loops_are_accepted():
    for defocus in np.arange(0, 20, 10):
        assert codes(microscope=MicroscopeSettings(defocus_angstrom=defocus)) == []


# (smallest allowed, largest allowed, how to set it, code outside)
LIMITS = [
    (16, 4096, lambda v: dict(numerics=NumericalSettings(grid_points=v)), "bad_grid"),
    (0.1, 10, lambda v: dict(numerics=NumericalSettings(slice_thickness_angstrom=v)), "bad_slices"),
    (3, 101, lambda v: dict(numerics=NumericalSettings(focal_samples=v)), "bad_focus_samples"),
    (0, 1000, lambda v: dict(thermal=ThermalSettings(configurations=v)), "bad_vibration"),
    (0, 1, lambda v: dict(thermal=ThermalSettings(8, rms_displacement_angstrom=v)), "bad_vibration"),
    (20, 1500, lambda v: dict(microscope=MicroscopeSettings(voltage_kv=v)), "bad_microscope"),
    (-50, 50, lambda v: dict(microscope=MicroscopeSettings(beam_tilt_up_mrad=v)), "bad_microscope"),
    (1, 1e5, lambda v: dict(thickness_step_angstrom=v), "bad_thickness"),
    (0.05, 200, lambda v: dict(mode="cbed", probe=ProbeSettings(semiangle_mrad=v)), "bad_probe"),
    (0, 100, lambda v: dict(mode="cbed", probe=ProbeSettings(source_size_angstrom=v)), "bad_probe"),
    (0, 1000, lambda v: dict(mode="cbed", probe=ProbeSettings(minimum_box_angstrom=v)), "bad_probe"),
    (0.01, 100, lambda v: dict(mode="stem", scan=ScanSettings(step_angstrom=v)), "bad_scan"),
    (1e-6, 1e15, lambda v: dict(mode="stem", scan=ScanSettings(dose_per_angstrom2=v)), "bad_dose"),
]


@pytest.mark.parametrize("low, high, settings, code", LIMITS)
def test_limits_are_allowed_and_values_beyond_are_not(low, high, settings, code):
    whole = isinstance(low, int) and isinstance(high, int) and high > 100
    below, above = (low - 1, high + 1) if whole else (low - 1e-3 * abs(low) - 1e-9, high * (1 + 1e-9))
    assert codes(**settings(low)) == codes(**settings(high)) == []
    assert codes(**settings(below)) == codes(**settings(above)) == [code]


def test_values_that_must_exceed_zero():
    tiny = 1e-300
    for code, settings in (
        ("bad_dose", lambda v: dict(tem=TemSettings(dose_per_angstrom2=v))),
        ("bad_angle", lambda v: dict(mode="diffraction", diffraction=DiffractionSettings(max_angle_mrad=v))),
        ("bad_microscope", lambda v: dict(microscope=MicroscopeSettings(objective_aperture_mrad=v))),
        ("bad_scan", lambda v: dict(mode="stem", scan=ScanSettings(region_angstrom=(0, 0, 5, v)))),
    ):
        assert codes(**settings(tiny)) == [] and codes(**settings(0)) == [code]
    assert codes(microscope=MicroscopeSettings(focal_spread_angstrom=0, angular_spread_mrad=0)) == []
    assert codes(microscope=MicroscopeSettings(angular_spread_mrad=-tiny)) == ["bad_microscope"]


def test_a_detector_needs_an_outer_angle_above_its_inner_one():
    def ring(inner, outer):
        return codes(mode="stem", scan=ScanSettings(detectors=(Detector("ring", inner, outer),)))

    assert ring(10, 10.001) == ring(0, 5) == ring(10, None) == []
    assert ring(10, 10) == ring(-1, 5) == ring(10, "20") == ring(2001, None) == ["bad_detectors"]


# --------------------------------------------------------------- stored requests
STORED = json.loads(json.dumps(request(mode="stem", scan=ScanSettings(region_angstrom=(0, 0, 5, 5))).to_dict()))


def test_a_stored_request_comes_back_unchanged():
    again = SimulationRequest.from_dict(STORED, SILICON)
    assert json.loads(json.dumps(again.to_dict())) == STORED and again.scan.region_angstrom == (0, 0, 5, 5)


@pytest.mark.parametrize(
    "section, name, value",
    [
        ("microscope", "objective_aperture_mrad", "20"),
        ("microscope", "higher_aberrations", ["C23"]),
        ("microscope", "higher_aberrations", {"C23": None}),
        ("numerics", "slice_thickness_angstrom", None),
        ("numerics", "projection", 3),
        ("tem", "dose_per_angstrom2", None),
        ("thermal", "configurations", "many"),
        ("thermal", "rms_displacement_angstrom", {"Si": "0.1"}),
        ("probe", "position_angstrom", 4),
        ("probe", "semiangle_mrad", {}),
        ("scan", "region_angstrom", [0, 0, "5", 5]),
        ("scan", "detectors", [{"name": ["a"], "inner_mrad": 1}]),
        ("scan", "detectors", [{"name": "a", "inner_mrad": 1, "outer_mrad": "2"}]),
        ("scan", "seed", None),
    ],
)
def test_stored_settings_of_the_wrong_type_are_refused_at_opening(section, name, value):
    """They used to reach the window and the checks, which raised TypeError or AttributeError."""
    damaged = {**STORED, section: {**STORED[section], name: value}}
    with pytest.raises(ValueError):
        SimulationRequest.from_dict(damaged, SILICON)


def test_no_combination_of_wrong_types_raises():
    odd = [None, "x", float("nan"), -1, True, 1e9]
    base = request(mode="stem", thickness_step_angstrom=2.0, thermal=ThermalSettings(8))
    for section, names in (
        ("numerics", ("grid_points", "slice_thickness_angstrom", "focal_samples", "device", "projection")),
        ("thermal", ("configurations", "rms_displacement_angstrom")),
        ("probe", ("semiangle_mrad", "source_size_angstrom", "minimum_box_angstrom")),
        ("scan", ("step_angstrom", "dose_per_angstrom2", "prism_interpolation")),
        ("microscope", ("defocus_angstrom", "objective_aperture_mrad", "higher_aberrations")),
    ):
        for name in names:
            for value in odd:
                changed = {section: replace(getattr(base, section), **{name: value})}
                validate_request(base.with_changes(**changed))
