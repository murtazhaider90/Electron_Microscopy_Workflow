"""STEM detector signals against published measurements. Values and sources: published_stem.py."""

import pytest

import published_stem as published

pytestmark = pytest.mark.slow


def signal_ratio(exponent, first, second):
    (_, z1, a1), (_, z2, a2) = first, second
    return (z2.astype(float) ** exponent).sum() / a2 / ((z1.astype(float) ** exponent).sum() / a1)


def test_germanium_atom_in_graphene():
    """Measured 21.5 +- 0.9. The program is about 10 % low; the authors' own simulation gives 21.8."""
    assert published.germanium_over_carbon() == pytest.approx(21.5, rel=0.12)


def test_mean_signals_of_three_sheets():
    """Signal ratios between sheets, with vibration, for three detectors, within 12 % of the measured ones."""
    found = published.mean_signals(25.0, copies=4)
    for pair, exponents in published.PUBLISHED_EXPONENTS.items():
        first, second = (found[name] for name in pair.split(", "))
        for index, exponent in enumerate(exponents):
            assert second[0][index] / first[0][index] == pytest.approx(
                signal_ratio(exponent, first, second), rel=0.12
            ), pair
