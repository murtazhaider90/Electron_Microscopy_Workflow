"""The program against published measurements (slow).

Tolerances are of two kinds. Geometry (at which tilt a spot vanishes) must agree
closely. Intensities are compared with the known error of the independent-atom
model, which ignores chemical bonding: these tests fix the size of that error so
that the documentation stays true, and would catch any change to it.
"""

import numpy as np
import pytest

import published_experiments as lab

pytestmark = pytest.mark.slow


def test_bilayer_spots_vanish_at_the_published_tilt():
    """End to end for a finite particle turned out of plane: angle and stacking."""
    zero = lab.extremum(range(3, 10), lab.tilt_curve(2, range(3, 10)))
    maximum = lab.extremum(range(-16, -7), lab.tilt_curve(2, range(-16, -7)))
    other = lab.extremum(range(18, 27), lab.tilt_curve(2, range(18, 27)))
    assert zero == pytest.approx(lab.BILAYER_ZERO, abs=1.0)
    assert maximum == pytest.approx(lab.BILAYER_MAXIMA[0], abs=1.0)
    assert other == pytest.approx(lab.BILAYER_MAXIMA[1], abs=1.5)
    at_zero, at_maximum = lab.tilt_curve(2, [lab.BILAYER_ZERO, lab.BILAYER_MAXIMA[0]])
    assert at_zero < 0.02 * at_maximum


def test_second_order_bilayer_spot_vanishes_near_eleven_degrees():
    angles = range(7, 14)
    assert lab.extremum(angles, lab.tilt_curve(2, angles, order=3)) == pytest.approx(
        lab.BILAYER_SECOND_ORDER_ZERO, abs=1.0
    )


def test_single_layer_has_no_minimum_when_tilted():
    """Meyer et al., Nature 446, 60 (2007): weak, monotonic change marks one layer."""
    values = lab.tilt_curve(1, [0, 6, 12, 18, 26])
    assert np.all(np.diff(values) < 0.02 * values[0])
    assert values[-1] > 0.7 * values[0]


def test_graphene_spot_intensities():
    found = lab.relative_orders(lab.sheet())
    # Within the interlaboratory uncertainty; low by the missing bonds.
    assert abs(found[3] - lab.MONOLAYER_RATIO) < lab.MONOLAYER_UNCERTAINTY
    assert found[3] == pytest.approx(0.89, abs=0.01)  # independent atoms, Susi et al. 2019
    for order, measured in lab.GRAPHENE_ORDERS.items():
        assert found[order] == pytest.approx(measured, rel=0.20)


def test_boron_nitride_sublattices_are_told_apart():
    raw = lab.order_intensities(lab.sheet(symbols="BN", a=2.504), (1, 3))
    weak, strong = np.split(np.sort(raw[1]), 2)
    assert strong.mean() / weak.mean() == pytest.approx(lab.HBN_ORDERS["first, other sublattice"], abs=0.02)
    assert np.mean(raw[3]) / weak.mean() == pytest.approx(lab.HBN_ORDERS["second"], rel=0.15)


def test_silicon_111_scattering_factor():
    electron, xray = lab.silicon_111()
    # The neutral atom of the published table, once vibration is included.
    assert xray * lab.silicon_vibration() == pytest.approx(lab.SI_111_NEUTRAL, abs=0.02)
    measured = lab.xray_to_electron(lab.SI_111 / lab.silicon_vibration())
    assert 1.04 < electron / measured < 1.08  # bonding moves charge between the atoms


def test_mean_inner_potential_error_is_as_documented():
    ratios = {name: lab.inner_potential(name) / value for name, (value, _) in lab.INNER_POTENTIAL.items()}
    assert 1.4 < ratios["Si"] < 1.6 and 1.3 < ratios["MgO"] < 1.5
    assert 0.9 < ratios["PbS"] < 1.1 and 1.0 < ratios["GaAs"] < 1.1
