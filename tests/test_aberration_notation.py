"""The three aberration notations against phase functions written out here, term by term.

The Uhlemann-Haider expression is typed from the published formula (Erni's book, repeated as
eq. 5 of arXiv:2603.23958), the Krivanek one from Krivanek, Dellby and Lupini (1999). Neither
uses the tables of ``core.aberrations``. abTEM's own ``CTF`` is the third, independent party.
"""

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from abtem_ase_workbench.core import aberrations as ab
from abtem_ase_workbench.core import MicroscopeSettings

ANGLES = np.random.default_rng(4).uniform([0.002, -np.pi], [0.04, np.pi], (60, 2)).T
FOLDS = {name: int(name[2]) for name in ab.NAMES}
values = st.floats(-1e6, 1e6, allow_nan=False).map(lambda v: round(v, 6))


def haider_length(c, alpha, phi):
    w = alpha * np.exp(1j * phi)
    v = w.conj()
    g = lambda name: c.get(name, 0)  # noqa: E731
    return np.real(
        g("C1") * w * v / 2
        + g("A1") * v**2 / 2
        + g("B2") * w**2 * v
        + g("A2") * v**3 / 3
        + g("C3") * (w * v) ** 2 / 4
        + g("S3") * w**3 * v
        + g("A3") * v**4 / 4
        + g("B4") * w**3 * v**2
        + g("D4") * w**4 * v
        + g("A4") * v**5 / 5
        + g("C5") * (w * v) ** 3 / 6
        + g("S5") * w**4 * v**2
        + g("R5") * w**5 * v
        + g("A5") * v**6 / 6
    )


def krivanek_length(c, alpha, phi):
    total = 0
    for n in range(1, 6):
        for m in range(n + 1, -1, -2):
            if m == 0:
                part = c.get(f"C{n}0", 0)
            else:
                part = c.get(f"C{n}{m}a", 0) * np.cos(m * phi) + c.get(f"C{n}{m}b", 0) * np.sin(m * phi)
            total = total + alpha ** (n + 1) / (n + 1) * part
    return total


def polar_length(c, alpha, phi):
    total = 0
    for name, value in c.items():
        if not name.startswith("phi"):
            n, m = int(name[1]), int(name[2])
            direction = np.radians(c.get(f"phi{name[1:]}", 0))
            total = total + alpha ** (n + 1) / (n + 1) * value * np.cos(m * (phi - direction))
    return total


def close(a, b, size):
    # Both sides are sums of terms of at most ``size``; 64-bit rounding leaves about 1e-15 of it.
    assert np.abs(np.asarray(a) - np.asarray(b)).max() <= 1e-12 * max(size, 1e-300)


@settings(deadline=None)
@given(st.dictionaries(st.sampled_from([k for k in ab.FROM_HAIDER]), st.tuples(values, values), min_size=1))
def test_haider_coefficients_describe_the_same_wave(parts):
    given_ = {k: complex(a, 0 if k in ("C1", "C3", "C5") else b) for k, (a, b) in parts.items()}
    alpha, phi = ANGLES
    size = sum(abs(v) for v in given_.values()) * alpha.max() ** 2
    polar = ab.from_haider(given_)
    close(haider_length(given_, alpha, phi), polar_length(polar, alpha, phi), size)
    back = ab.to_haider(polar)
    assert back.keys() == given_.keys()
    assert all(abs(back[k] - given_[k]) <= 1e-9 * abs(given_[k]) for k in given_)


@settings(deadline=None)
@given(st.dictionaries(st.sampled_from(ab.NAMES), st.tuples(values, values), min_size=1))
def test_krivanek_coefficients_describe_the_same_wave(parts):
    given_ = {}
    for name, (a, b) in parts.items():
        given_.update({name: a} if FOLDS[name] == 0 else {f"{name}a": a, f"{name}b": b})
    alpha, phi = ANGLES
    size = sum(abs(v) for v in given_.values()) * alpha.max() ** 2
    polar = ab.from_krivanek(given_)
    close(krivanek_length(given_, alpha, phi), polar_length(polar, alpha, phi), size)
    back = ab.to_krivanek(polar)
    assert back.keys() == given_.keys()
    assert all(abs(back[k] - v) <= 1e-9 * np.hypot(*parts[k[:3]]) for k, v in given_.items())


def test_single_values_by_hand():
    """One case per trap, worked out on paper."""
    assert ab.from_haider({"C1": -100.0}) == {"C10": -100.0}
    coma = ab.from_haider({"B2": (100.0, 30.0)})  # Re(B2 w^2 w*) = 100 a^3 cos(phi + 30°) = 300/3 a^3 cos(phi - (-30°))
    assert coma["C21"] == pytest.approx(300) and coma["phi21"] == pytest.approx(-30)
    trefoil = ab.from_haider({"A2": (50.0, 30.0)})  # 1/3 50 a^3 cos(3 phi - 30°) = cos(3 (phi - 10°))
    assert trefoil["C23"] == pytest.approx(50) and trefoil["phi23"] == pytest.approx(10)
    star = ab.from_haider({"S3": (10.0, 40.0)})
    assert star["C32"] == pytest.approx(40) and star["phi32"] == pytest.approx(-20)
    assert ab.from_krivanek({"C12a": 0.0, "C12b": 5.0}) == pytest.approx({"C12": 5.0, "phi12": 45.0})


def test_unknown_or_impossible_names_are_refused():
    for bad in ({"C12": 1.0}, {"C30a": 1.0}, {"C99a": 1.0}, {"x": 1.0}):
        with pytest.raises(ValueError, match="Unknown aberration"):
            ab.from_krivanek(bad)
    with pytest.raises(ValueError, match="Unknown aberration"):
        ab.from_haider({"B3": 1.0})
    with pytest.raises(ValueError, match="real number"):
        ab.from_haider({"C3": 1j})
    with pytest.raises(ValueError, match="Unknown aberration"):
        ab.to_haider({"C99": 1.0})


def test_turned_axes():
    lens = {"C12": 3.0, "phi12": 10.0, "C23": 5.0, "C30": 7.0}
    alpha, phi = ANGLES
    close(polar_length(ab.rotated(lens, 25), alpha, phi + np.radians(25)), polar_length(lens, alpha, phi), 1e-2)


@pytest.mark.slow
def test_a_corrector_report_reaches_the_image_with_the_right_phase():
    """From complex coefficients through the request to abTEM's transfer function, against the formula above."""
    abtem = pytest.importorskip("abtem")
    from abtem_ase_workbench.core import SimulationRequest, SpecimenSnapshot
    from abtem_ase_workbench.core.engine import electron_wavelength, options_from
    from ase import Atoms

    report = {  # Å; every term of the notation, no two phases related
        "C1": -40.0,
        "A1": 25 * np.exp(0.4j),
        "B2": 300 * np.exp(-1.1j),
        "A2": 400 * np.exp(2.0j),
        "C3": -1.5e4,
        "S3": 3e3 * np.exp(0.9j),
        "A3": 8e3 * np.exp(-2.5j),
        "B4": 8e4 * np.exp(1.7j),
        "D4": 9e4 * np.exp(-0.6j),
        "A4": 5e5 * np.exp(2.9j),
        "C5": 5e6,
        "S5": 3e6 * np.exp(0.2j),
        "R5": 2e6 * np.exp(-1.9j),
        "A5": 9e6 * np.exp(1.3j),
    }
    lens = MicroscopeSettings(voltage_kv=300.0, **ab.microscope_settings(ab.from_haider(report)))
    assert not lens.problems()
    box, grid = 24.0, 96
    atoms = SpecimenSnapshot.from_atoms(Atoms("C", [[12, 12, 5]], cell=[box, box, 10]))
    kwargs = SimulationRequest(atoms, np.eye(3), microscope=lens).to_backend_kwargs()
    names = ("defocus", "Cs", "C5", "astigmatism", "astigmatism_angle", "coma", "coma_angle")
    options = options_from(SimulationRequest(atoms, np.eye(3), microscope=lens))
    abtem.config.set({"precision": "float64"})
    try:
        ctf = abtem.CTF(energy=3e5, extent=box, gpts=grid, **{k: kwargs[k] for k in names}, **options.aberrations)
        alpha_x, alpha_y = (np.fft.fftfreq(grid, box / grid) * electron_wavelength(300.0) for _ in range(2))
        alpha = np.hypot(alpha_x[:, None], alpha_y[None])
        phi = np.arctan2(alpha_y[None], alpha_x[:, None])
        array = np.asarray(ctf._evaluate_from_angular_grid(alpha, phi))
    finally:
        abtem.config.set({"precision": "float32"})
    inside = alpha < 0.03
    expected = np.exp(-2j * np.pi / electron_wavelength(300.0) * haider_length(report, alpha, phi))
    # Phases reach tens of radians; the wavelengths of ASE and abTEM agree to about 1e-9.
    assert np.abs(array - expected)[inside].max() < 1e-6
    wrong = np.exp(
        -2j * np.pi / electron_wavelength(300.0) * haider_length({k: np.conj(v) for k, v in report.items()}, alpha, phi)
    )
    assert np.abs(array - wrong)[inside].max() > 1  # the test can tell the sign of the angles
