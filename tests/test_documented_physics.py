"""Every number and formula in ``docs/MICROSCOPY_PHYSICS.md``, computed here.

Numbers in the page carry a hidden name, as in ``test_documented_mathematics.py``. The
quantities below are written out from constants of nature and published tables, without the
program or abTEM's own functions. The statements after them compare the formulas in the
page with abTEM; those need abTEM and run with ``--run-slow``.
"""

import re
from functools import cache
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms, units
from ase.build import bulk, graphene
from test_documented_mathematics import MARK, printed

DOCS = Path(__file__).resolve().parents[1] / "docs"
PAGE = (DOCS / "MICROSCOPY_PHYSICS.md").read_text(encoding="utf-8")

H, M0, C, E = units._hplanck, units._me, units._c, units._e  # SI
VOLTS = H**2 / (2 * np.pi * M0 * E) * 1e20  # V Å^2
BOHR = units.Bohr
SI_A = 5.431


# -- formulas of the page, written out ----------------------------------------
def gamma(kv):
    return 1 + kv * 1e3 * E / (M0 * C**2)


def wavelength(kv):
    energy = kv * 1e3 * E
    return H / np.sqrt(2 * M0 * energy * (1 + energy / (2 * M0 * C**2))) * 1e10


def sigma(kv):
    return 2 * np.pi * gamma(kv) * M0 * E * wavelength(kv) * 1e-10 / H**2 * 1e-10


def lobato(symbol, g):
    """f_e(g) in Å from the five published pairs of numbers."""
    import json

    import abtem

    table = Path(abtem.__file__).parent / "parametrizations/data/lobato.json"
    a, b = np.array(json.loads(table.read_text())[symbol])
    x = b * np.asarray(g, float)[..., None] ** 2
    return (a * (2 + x) / (1 + x) ** 2).sum(axis=-1)


def cross_section(symbol, low, high, kv=200):
    """Electrons that one atom sends between two angles [mrad], first Born approximation."""
    g = np.linspace(low, high, 4001) * 1e-3 / wavelength(kv)
    return np.trapezoid(2 * np.pi * g * (gamma(kv) * wavelength(kv) * lobato(symbol, g)) ** 2, g)


def z_exponent(low, high):
    return np.log(cross_section("Au", low, high) / cross_section("C", low, high)) / np.log(79 / 6)


def exact_minus_fresnel(angle, distance, kv=200):
    """Phase between the two propagators [rad] for a transverse frequency angle/λ."""
    x = angle**2
    return 2 * np.pi * distance / wavelength(kv) * (1 - x / 2 - np.sqrt(1 - x))


def temporal(k, spread, kv):
    return np.exp(-((np.pi * wavelength(kv) * spread * k**2 / 2) ** 2))


def spatial(k, spread, defocus, cs, kv):
    angle = wavelength(kv) * k
    slope = 2 * np.pi / wavelength(kv) * (-defocus * angle + cs * angle**3)
    return np.exp(-((spread * slope / 2) ** 2))


@cache
def loss_between_grid_points(n):
    """Dark-field signal that one carbon atom loses half a pixel away from the grid, abTEM itself, per cent."""
    import abtem

    abtem.config.set({"diagnostics.progress_bar": False})
    side, signal = 15.0, []
    for offset in (0, 0.5):
        x = (n // 2 + offset) * side / n
        potential = abtem.Potential(
            Atoms("C", [[x, x, 1.0]], cell=[side, side, 2.0]), gpts=n, slice_thickness=1, periodic=False
        )
        found = abtem.Probe(energy=200e3, semiangle_cutoff=20).scan(
            potential, scan=abtem.CustomScan([(x, x)]), detectors=abtem.AnnularDetector(80, 135)
        )
        signal.append(np.asarray(found.compute().array).item())
    return 100 * (1 - signal[1] / signal[0])


CS, L300, L200 = 1.2e7, wavelength(300), wavelength(200)
SCHERZER = np.sqrt(1.5 * CS * L300)
POINT = (CS * L300**3 / 6) ** 0.25
PIXEL = 18 / 512
U_SI = np.sqrt(0.0058)


def graphene_first_order(kv=80):
    """Kinematic intensity of one {10} spot: |γ λ F / A|^2 with |F| = f_C."""
    a = 2.46
    area, g = a**2 * np.sqrt(3) / 2, 2 / (np.sqrt(3) * a)
    return (gamma(kv) * wavelength(kv) * lobato("C", g) / area) ** 2


QUANTITIES = {
    **{f"lambda{kv}": lambda kv=kv: wavelength(kv) for kv in (60, 80, 200, 300)},
    **{f"sigma{kv}": lambda kv=kv: 1e3 * sigma(kv) for kv in (60, 80, 200, 300)},
    **{f"beta{kv}": lambda kv=kv: np.sqrt(1 - gamma(kv) ** -2) for kv in (60, 80, 200, 300)},
    "dropped": lambda: 100 * 1000 * E / (2 * gamma(200) * M0 * C**2),
    "volts": lambda: VOLTS,
    "mott": lambda: 1 / (2 * np.pi**2 * BOHR),
    "si_f0": lambda: lobato("Si", 0.0),
    "si_v0": lambda: 8 * VOLTS * lobato("Si", 0.0) / SI_A**3,
    "si_phase": lambda: 100 * sigma(200) * 8 * VOLTS * lobato("Si", 0.0) / SI_A**3,
    "graphene": lambda: 1e3 * graphene_first_order(),
    "kerr50": lambda: exact_minus_fresnel(0.05, 100),
    "kerr100": lambda: exact_minus_fresnel(0.1, 100),
    "between256": lambda: loss_between_grid_points(256),
    "between512": lambda: loss_between_grid_points(512),
    "cutoff": lambda: 1e3 * 2 / 3 * L200 / (2 * PIXEL),
    "angle_pixel": lambda: 1e3 * L200 / 18,
    "scherzer": lambda: SCHERZER,
    "extended": lambda: 1.2 * np.sqrt(CS * L300),
    "point": lambda: POINT,
    "point_extended": lambda: L300 * np.sqrt(CS / (2 * 1.2 * np.sqrt(CS * L300))),
    "crossover": lambda: 1e3 * L300 / POINT,
    "et_point": lambda: temporal(1 / POINT, 8, 300),
    "et_limit": lambda: np.sqrt(np.pi * L300 * 8 / 2),
    "es_point": lambda: spatial(1 / POINT, 5e-4, SCHERZER, CS, 300),
    "es_angstrom": lambda: spatial(1.0, 5e-4, SCHERZER, CS, 300),
    "counts": lambda: 5e4 * PIXEL**2,
    "noise": lambda: 100 / np.sqrt(5e4 * PIXEL**2),
    "si220": lambda: 1e3 * L200 * np.sqrt(8) / SI_A,
    "airy": lambda: 0.61 * L200 / 0.02,
    "probe_width": lambda: 0.514 * L200 / 0.02,
    "depth": lambda: 1.772 * L200 / 0.02**2,
    "nyquist": lambda: L200 / (4 * 0.02),
    "step": lambda: 0.9 * L200 / (4 * 0.02),
    "z_haadf": lambda: z_exponent(80, 150),
    "z_adf": lambda: z_exponent(30, 80),
    "source": lambda: np.exp(-2 * (np.pi * 0.8 / 2.35482 / (SI_A / 4)) ** 2),
    "stem_counts": lambda: 0.02 * 1e4 * (0.9 * L200 / 0.08) ** 2,
    "deflection": lambda: 1e3 * L200 * sigma(200) * 100 / (2 * np.pi),
    "b_default": lambda: 8 * np.pi**2 * 0.08**2,
    "u_si": lambda: U_SI,
    "b_si": lambda: 8 * np.pi**2 * U_SI**2,
    "dw_80": lambda: 100 * np.exp(-((2 * np.pi * U_SI * 0.08 / L200) ** 2)),
    "tilt_shift": lambda: 100 * np.tan(0.01),
}


@pytest.mark.slow  # the scattering factors are read from abTEM's data files
@pytest.mark.parametrize("number,kind,name", MARK.findall(PAGE), ids=lambda value: str(value)[:30])
def test_number(number, kind, name):
    number, value = number.replace("−", "-"), float(QUANTITIES[name]())
    if kind == "<":
        assert value <= float(number)
    else:
        assert printed(value, number) == number


def test_every_quantity_is_used():
    assert {mark[2] for mark in MARK.findall(PAGE)} == set(QUANTITIES)


def test_named_tests_and_figures_exist():
    """The page must not point to a test or a picture that is gone."""
    defined = set()
    for path in Path(__file__).parent.glob("test_*.py"):
        defined |= {path.name, *re.findall(r"^def (test_\w+)", path.read_text(encoding="utf-8"), re.M)}
    named = set(re.findall(r"`(test_\w+(?:\.py)?)`", PAGE))
    assert named and named <= defined, named - defined
    for picture in re.findall(r"\]\((images/[^)]+)\)", PAGE):
        assert (DOCS / picture).is_file()


# -- statements that need only numpy --------------------------------------------
def test_interaction_constant_is_the_relativistic_phase():
    """k'(V) from the energy-momentum relation, against k + σV/(2π)."""
    for kv in (60, 200, 300):
        total, rest = gamma(kv) * M0 * C**2, M0 * C**2

        def wave_number(volts, total=total, rest=rest):
            return np.sqrt((total + E * volts) ** 2 - rest**2) / (H * C) * 1e-10

        assert wave_number(0) == pytest.approx(1 / wavelength(kv), rel=1e-12)
        volts = 10.0
        assert 2 * np.pi * (wave_number(volts) - wave_number(0)) == pytest.approx(sigma(kv) * volts, rel=1e-4)


def test_envelopes_are_gaussian_averages_with_these_widths():
    """Average exp(-iχ) over focus and over illumination angle, both with 1/e half-widths."""
    k, lam, spread = 0.6, wavelength(200), 60.0
    offset = np.linspace(-6 * spread, 6 * spread, 4001)
    weight = np.exp(-((offset / spread) ** 2))
    mean = (weight * np.exp(1j * np.pi * lam * offset * k**2)).sum() / weight.sum()
    assert mean == pytest.approx(temporal(k, spread, 200), abs=1e-9)
    slope, width = 3000.0, 4e-4  # dχ/dα and the angular spread in rad
    angle = np.linspace(-6 * width, 6 * width, 4001)
    weight = np.exp(-((angle / width) ** 2))
    assert (weight * np.exp(1j * slope * angle)).sum() / weight.sum() == pytest.approx(
        np.exp(-((width * slope / 2) ** 2)), abs=1e-9
    )


def test_scherzer_condition():
    """χ has its flat minimum -3π/4 at the chosen focus and first returns to zero at the point resolution."""
    alpha = np.linspace(0, 1.2 * L300 / POINT, 200_001)
    chi = 2 * np.pi / L300 * (-SCHERZER * alpha**2 / 2 + CS * alpha**4 / 4)
    assert chi.min() == pytest.approx(-0.75 * np.pi, rel=1e-6)
    assert alpha[chi.argmin()] ** 2 == pytest.approx(SCHERZER / CS, rel=1e-4)
    zero = alpha[np.flatnonzero(chi[1:] >= 0)[0] + 1]
    assert L300 / zero == pytest.approx(POINT, rel=1e-4)


def test_size_and_depth_of_an_ideal_probe():
    lam, alpha = L200, 0.02
    theta = (np.arange(4000) + 0.5) / 4000 * alpha
    from scipy.special import j0

    r = np.linspace(0, 1, 2001)
    across = np.array([(theta * j0(2 * np.pi * x * theta / lam)).sum() for x in r]) ** 2
    across /= across[0]
    assert 2 * r[np.argmax(across < 0.5)] == pytest.approx(0.514 * lam / alpha, abs=2e-3)
    assert r[np.argmax(np.diff(across) > 0)] == pytest.approx(0.61 * lam / alpha, abs=2e-3)
    z = np.linspace(0, 3 * lam / alpha**2, 3001)
    along = np.abs([(theta * np.exp(-1j * np.pi * x * theta**2 / lam)).sum() for x in z]) ** 2
    along /= along[0]
    assert 2 * z[np.argmax(along < 0.5)] == pytest.approx(1.772 * lam / alpha**2, rel=2e-3)
    assert z[np.argmax(np.diff(along) > 0)] == pytest.approx(2 * lam / alpha**2, rel=2e-3)


def test_quadrants_measure_a_shift_of_the_disc():
    """(right - left) / sum = 4θ/(πα) for a uniform disc of radius α shifted by a small θ."""
    x, y = np.meshgrid(np.linspace(-1.5, 1.5, 3000), np.linspace(-1.5, 1.5, 3000))
    shift = 0.03
    disc = (x - shift) ** 2 + y**2 < 1
    right = x > 0
    assert (disc & right).sum() / disc.sum() - (disc & ~right).sum() / disc.sum() == pytest.approx(
        4 * shift / np.pi, rel=0.02
    )


# -- the same calculation by hand -------------------------------------------------
BOX, GRID, KV = 12.8, 128, 200.0


def specimen():
    """Four different atoms without symmetry."""
    atoms = Atoms("AuCuSiC", [[0, 0, 0], [2.7, 0.6, 1.1], [-1.4, 2.9, 0.4], [0.7, -2.1, 2.6]], cell=[BOX, BOX, 6.0])
    atoms.center()
    return atoms


def frequencies(n=GRID, box=BOX):
    k = np.fft.fftfreq(n, box / n)
    return k[:, None], k[None]


def exact_propagation():
    """abTEM 1.1 propagates with the exact square root, 1.0 in the Fresnel approximation."""
    import abtem

    return tuple(int(v) for v in abtem.__version__.split(".")[:2]) >= (1, 1)


def aperture(k, pixel):
    """Two thirds of the band with a cosine edge inside it."""
    cutoff, taper = 2 / 3 / (2 * pixel), 0.01 / pixel
    return np.where(
        k > cutoff, 0, np.where(k > cutoff - taper, 0.5 * (1 + np.cos(np.pi * (k - cutoff + taper) / taper)), 1)
    )


def multislice(slices, thickness, wave, kv=KV, box=BOX, exact=True, limited=True):
    n = slices.shape[-1]
    k2 = np.add(*(v**2 for v in frequencies(n, box)))
    limit = aperture(np.sqrt(k2), box / n) if limited else 1
    lam = wavelength(kv)
    phase = 2 * np.pi / lam * (np.sqrt(np.maximum(1 - lam**2 * k2, 0)) - 1) if exact else -np.pi * lam * k2
    for v in slices:
        t = np.fft.ifft2(limit * np.fft.fft2(np.exp(1j * sigma(kv) * v)))
        wave = np.fft.ifft2(limit * np.exp(1j * phase * thickness) * np.fft.fft2(wave * t))
    return wave


@cache
def slices(atoms=None, **changes):
    import abtem

    abtem.config.set({"diagnostics.progress_bar": False})
    settings = dict(gpts=GRID, slice_thickness=1, parametrization="lobato", projection="infinite", periodic=False)
    potential = abtem.Potential(specimen(), **{**settings, **changes}).build().compute()
    return np.asarray(potential.array, float), float(potential.slice_thickness[0])


def native_exit_wave():
    import abtem

    abtem.config.set({"diagnostics.progress_bar": False})
    potential = abtem.Potential(
        specimen(), gpts=GRID, slice_thickness=1, parametrization="lobato", projection="infinite", periodic=False
    )
    return abtem.PlaneWave(energy=KV * 1e3).multislice(potential).compute()


@pytest.mark.slow
def test_multislice_written_by_hand_gives_abtems_exit_wave():
    v, dz = slices()
    native = np.asarray(native_exit_wave().array)
    ours = multislice(v, dz, np.ones((GRID, GRID), complex), exact=exact_propagation())
    assert np.abs(ours - 1).max() > 0.5  # strong scattering, so this is a real test
    assert np.abs(ours - native).max() < 2e-5
    other = multislice(v, dz, np.ones((GRID, GRID), complex), exact=not exact_propagation())
    assert np.abs(other - native).max() > 5 * np.abs(ours - native).max()  # the two propagators can be told apart


@pytest.mark.slow
def test_multislice_keeps_the_electrons_until_the_filter():
    v, dz = slices()
    free = multislice(v, dz, np.ones((GRID, GRID), complex), limited=False)
    assert np.mean(np.abs(free) ** 2) == pytest.approx(1, abs=1e-12)  # every step is unitary
    cut = np.mean(np.abs(multislice(v, dz, np.ones((GRID, GRID), complex))) ** 2)
    assert 0.98 < cut < 1  # the filter removes what is scattered beyond it


@pytest.mark.slow
def test_wavelength_and_interaction_constant_in_abtem():
    from abtem.core.energy import energy2sigma, energy2wavelength

    for kv in (60, 80, 200, 300):
        assert energy2wavelength(kv * 1e3) == pytest.approx(wavelength(kv), rel=1e-9)
        assert energy2sigma(kv * 1e3) == pytest.approx(sigma(kv), rel=1e-9)


@pytest.mark.slow
def test_mott_bethe_links_the_two_scattering_factors():
    from abtem.parametrizations import LobatoParametrization

    table, g = LobatoParametrization(), np.array([0.1, 0.5, 1.0, 2.0])
    for symbol, z in (("C", 6), ("Si", 14), ("Au", 79)):
        xray = table.x_ray_scattering_factor(symbol)(g)
        assert table.x_ray_scattering_factor(symbol)(np.zeros(1))[0] == pytest.approx(z, rel=1e-4)
        assert (z - xray) / (2 * np.pi**2 * BOHR * g**2) == pytest.approx(lobato(symbol, g), rel=3e-3)
        assert table.scattering_factor(symbol)(g**2) == pytest.approx(lobato(symbol, g), rel=1e-5)


def carried_by_four_pixels(position, pixel, kx, ky):
    """Factor on f_e(g) from abTEM's bilinear placement of atoms and its correction."""
    out = 1
    for x, k in zip(position, (kx, ky)):
        u = x / pixel % 1
        out = out * (1 - u + u * np.exp(-2j * np.pi * k * pixel)) * np.exp(2j * np.pi * k * pixel * u)
    q = np.hypot(kx, ky) * pixel
    return out / np.sinc(q / np.pi)


@pytest.mark.slow
def test_projected_potential_is_the_transform_of_the_scattering_factor():
    """One atom, summed here from f_e(g), against abTEM's slices; and the three tables."""
    import abtem

    kx, ky = frequencies()
    g = np.hypot(kx, ky)
    for position in ((5.0, 7.3), (5.05, 7.32)):  # on a grid point, and between grid points
        pure = VOLTS / BOX**2 * GRID**2 * lobato("Si", g) * np.exp(-2j * np.pi * (kx * position[0] + ky * position[1]))
        ours = pure * carried_by_four_pixels(position, BOX / GRID, kx, ky)
        atom = Atoms("Si", [[*position, 2.0]], cell=[BOX, BOX, 4.0])
        array = np.asarray(abtem.Potential(atom, gpts=GRID, slice_thickness=1, periodic=False).build().compute().array)
        found = np.fft.fft2(array.sum(axis=0))
        inner = (np.abs(kx) < 4.9) & (np.abs(ky) < 4.9)  # without the last frequency of an even grid
        assert np.abs(ours - found)[inner].max() < 1e-4 * np.abs(found).max()
        weakest = (np.abs(found) / np.abs(pure))[(g > 2) & (g < 3)].min()
        assert weakest > 0.99 if position[0] == 5.0 else weakest < 0.75
    for table in ("kirkland", "peng"):
        other = abtem.Potential(atom, gpts=GRID, slice_thickness=1, periodic=False, parametrization=table)
        assert np.asarray(other.build().compute().array).sum() == pytest.approx(array.sum(), rel=0.01)


@pytest.mark.slow
def test_mean_inner_potential_is_the_scattering_factor_at_zero():
    import abtem

    silicon = bulk("Si", cubic=True, a=SI_A)
    array = np.asarray(abtem.Potential(silicon, gpts=64, slice_thickness=1).build().compute().array)
    assert array.sum(axis=0).mean() / SI_A == pytest.approx(QUANTITIES["si_v0"](), rel=1e-3)


@pytest.mark.slow
def test_infinite_and_finite_projection():
    """The infinite one puts an atom into one slice, the finite one spreads the same total."""
    import abtem

    atom = Atoms("Si", [[6.4, 6.4, 5.5]], cell=[BOX, BOX, 11.0])
    total = {}
    for projection in ("infinite", "finite"):
        potential = abtem.Potential(atom, gpts=GRID, slice_thickness=1, periodic=False, projection=projection)
        array = np.asarray(potential.build().compute().array)
        total[projection] = array.sum(axis=(1, 2)) * (BOX / GRID) ** 2
    assert np.count_nonzero(total["infinite"] > 1e-3 * total["infinite"].max()) == 1
    assert np.count_nonzero(total["finite"] > 1e-3 * total["finite"].max()) > 3
    assert total["finite"].sum() == pytest.approx(total["infinite"].sum(), rel=0.03)


@pytest.mark.slow
def test_the_box_wraps_sideways_even_for_a_finite_specimen():
    """The potential and the wave leave on one side and come back on the other."""
    import abtem

    atom = Atoms("Au", [[0.3, 6.4, 1.0]], cell=[BOX, BOX, 2.0])
    array = np.asarray(abtem.Potential(atom, gpts=GRID, slice_thickness=1, periodic=False).build().compute().array).sum(
        axis=0
    )
    far, middle = array[-3, 64], array[64, 64]
    assert far > 20 * middle


@pytest.mark.slow
def test_one_sheet_scatters_as_the_kinematic_formula_says():
    import abtem

    abtem.config.set({"diagnostics.progress_bar": False})
    sheet = graphene(a=2.46, vacuum=2.0)
    sheet.pbc = True
    cell = abtem.orthogonalize_cell(sheet)
    size = np.diag(cell.cell.array)
    waves = abtem.PlaneWave(energy=80e3).multislice(abtem.Potential(cell, gpts=(96, 96), slice_thickness=1))
    pattern = np.asarray(waves.diffraction_patterns(max_angle="cutoff").compute().array)
    middle = np.array(pattern.shape) // 2
    i, j = np.indices(pattern.shape)
    g = np.hypot((i - middle[0]) / size[0], (j - middle[1]) / size[1])
    ring = np.abs(g - 2 / (np.sqrt(3) * 2.46)) < 0.01
    assert ring.sum() == 6
    assert pattern[ring].mean() == pytest.approx(graphene_first_order(80), rel=0.03)


# -- the lens ----------------------------------------------------------------
LENS = {
    "C10": -300.0,
    "C12": 80.0,
    "phi12": 0.4,
    "C21": 900.0,
    "phi21": -0.7,
    "C23": 700.0,
    "phi23": 0.2,
    "C30": 4e5,
    "C32": 2e5,
    "phi32": 1.1,
    "C34": 3e5,
    "phi34": 0.5,
    "C41": 1e6,
    "phi41": 0.3,
    "C43": 2e6,
    "phi43": -0.2,
    "C45": 3e6,
    "phi45": 0.9,
    "C50": 5e7,
    "C52": 2e7,
    "phi52": 0.6,
    "C54": 1e7,
    "phi54": 1.3,
    "C56": 4e7,
    "phi56": -0.4,
}


def chi(alpha, phi, coefficients, kv):
    """The sum of the page: C_nm α^(n+1)/(n+1) cos(m(φ - φ_nm))."""
    total = 0.0
    for name, value in coefficients.items():
        if name.startswith("C"):
            n, m = int(name[1]), int(name[2])
            total = total + value * alpha ** (n + 1) / (n + 1) * np.cos(m * (phi - coefficients.get(f"phi{n}{m}", 0.0)))
    return 2 * np.pi / wavelength(kv) * total


@pytest.mark.slow
def test_aberration_function_is_abtems():
    import abtem

    alpha, phi = np.meshgrid(np.linspace(1e-4, 0.025, 60), np.linspace(-np.pi, np.pi, 41))
    native = abtem.CTF(energy=KV * 1e3, **LENS)._evaluate_from_angular_grid(alpha, phi)
    assert np.abs(native - np.exp(-1j * chi(alpha, phi, LENS, KV))).max() < 2e-3
    for alias, name in {"Cs": "C30", "C5": "C50", "astigmatism": "C12", "coma": "C21"}.items():
        native = abtem.CTF(energy=KV * 1e3, **{alias: LENS[name]})._evaluate_from_angular_grid(alpha, phi)
        assert np.abs(native - np.exp(-1j * chi(alpha, phi, {name: LENS[name]}, KV))).max() < 2e-3
    native = abtem.CTF(energy=KV * 1e3, defocus=300.0)._evaluate_from_angular_grid(alpha, phi)
    assert np.abs(native - np.exp(-1j * chi(alpha, phi, {"C10": -300.0}, KV))).max() < 2e-3


@pytest.mark.slow
def test_envelope_formulas_are_abtems():
    import abtem

    alpha, phi = np.meshgrid(np.linspace(1e-4, 0.025, 200), np.linspace(-np.pi, np.pi, 41))
    native = np.abs(abtem.CTF(energy=KV * 1e3, focal_spread=60.0)._evaluate_from_angular_grid(alpha, phi))
    assert np.abs(native - temporal(alpha / wavelength(KV), 60.0, KV)).max() < 1e-5
    coefficients = {name: LENS[name] for name in ("C10", "C12", "phi12", "C21", "phi21", "C30")}
    native = np.abs(
        abtem.CTF(energy=KV * 1e3, angular_spread=0.4, **coefficients)._evaluate_from_angular_grid(alpha, phi)
    )
    step = 1e-6
    along = (chi(alpha + step, phi, coefficients, KV) - chi(alpha - step, phi, coefficients, KV)) / (2 * step)
    around = (chi(alpha, phi + step, coefficients, KV) - chi(alpha, phi - step, coefficients, KV)) / (2 * step) / alpha
    assert np.abs(native - np.exp(-((0.4e-3 / 2) ** 2) * (along**2 + around**2))).max() < 1e-4


@pytest.mark.slow
def test_scherzer_values_are_abtems():
    import abtem

    lens = abtem.CTF(energy=300e3, Cs=CS)
    assert lens.scherzer_defocus == pytest.approx(SCHERZER, rel=1e-6)
    assert lens.point_resolution == pytest.approx(POINT, rel=1e-6)


def test_defocus_undoes_the_way_to_the_exit_face():
    """A lens focused d above the exit face returns the wave as it was there."""
    rng = np.random.default_rng(1)
    k2 = np.add(*(v**2 for v in frequencies()))
    spectrum = np.where(k2 < 0.7**2, rng.normal(size=k2.shape), 0) + 0j
    distance, alpha2 = 90.0, wavelength(KV) ** 2 * k2
    later = spectrum * np.exp(-1j * np.pi * wavelength(KV) * k2 * distance)
    lens = np.exp(-1j * 2 * np.pi / wavelength(KV) * (-distance * alpha2 / 2))
    assert np.allclose(later * lens, spectrum, atol=1e-12)
    # With exact propagation a rest remains: that of a spherical aberration of half the distance.
    exact = spectrum * np.exp(2j * np.pi * distance / wavelength(KV) * (np.sqrt(1 - alpha2) - 1))
    rest = np.exp(-1j * 2 * np.pi / wavelength(KV) * (distance / 2) * alpha2**2 / 4)
    assert np.allclose(exact * lens, spectrum * rest, atol=1e-4)


@pytest.mark.slow
def test_envelope_loses_electrons_that_a_focus_average_keeps():
    from abtem_ase_workbench import backend

    backend._load_abtem()
    wave = native_exit_wave()
    lens = {"defocus": 200.0, "focal_spread": 80.0}
    envelope, average = (np.asarray(backend._image_intensity(wave, KV * 1e3, lens, n).array).mean() for n in (0, 41))
    incoming = np.mean(np.abs(wave.array) ** 2)
    assert average == pytest.approx(incoming, rel=1e-4)
    assert envelope < average - 5e-4


# -- probes ------------------------------------------------------------------
def small_object(n=48, box=9.6):
    """Projected potential [V Å] of a few light atoms, from the scattering factors, thin and weak."""
    kx, ky = frequencies(n, box)
    total = 0
    for symbol, x, y in (("C", 3.0, 4.1), ("C", 4.4, 4.6), ("Si", 6.1, 6.0)):
        total = total + lobato(symbol, np.hypot(kx, ky)) * np.exp(-2j * np.pi * (kx * x + ky * y))
    limit = np.hypot(kx, ky) < 2 / 3 * n / (2 * box)
    return VOLTS / box**2 * n**2 * np.fft.ifft2(total * limit).real


@cache
def every_probe(alpha=0.02, n=48, box=9.6):
    """Diffraction patterns for a probe at every grid point, through one thin slice."""
    v = small_object(n, box)
    kx, ky = frequencies(n, box)
    disc = (np.hypot(kx, ky) * wavelength(KV) <= alpha).astype(complex)
    disc /= np.sqrt((abs(disc) ** 2).sum())
    probe = np.fft.ifft2(disc) * n**2 / n  # every pattern then adds up to 1
    transmission = np.exp(1j * sigma(KV) * v)
    waves = np.stack([np.roll(probe, (i, j), (0, 1)) * transmission for i in range(n) for j in range(n)])
    patterns = np.abs(np.fft.fft2(waves) / n) ** 2
    return v, np.abs(probe) ** 2, patterns.reshape(n, n, n, n)


@pytest.mark.slow
def test_centre_of_mass_is_the_blurred_gradient_of_the_potential():
    v, intensity, patterns = every_probe()
    kx, ky = frequencies(48, 9.6)
    assert patterns.sum(axis=(2, 3)) == pytest.approx(np.ones((48, 48)), abs=1e-9)
    found = (patterns * kx).sum(axis=(2, 3))
    gradient = np.fft.ifft2(2j * np.pi * kx * np.fft.fft2(v)).real
    expected = sigma(KV) / (2 * np.pi) * np.fft.ifft2(np.fft.fft2(gradient) * np.fft.fft2(intensity).conj()).real
    expected /= intensity.sum()
    assert np.abs(found - expected).max() < 0.03 * np.abs(found).max()


@pytest.mark.slow
def test_scan_images_hold_nothing_finer_than_the_nyquist_step_allows():
    """For every detector: no frequency above 2α/λ."""
    alpha = 0.02
    _, _, patterns = every_probe(alpha)
    kx, ky = frequencies(48, 9.6)
    k = np.hypot(kx, ky)
    for detector in (k * wavelength(KV) < 0.01, k * wavelength(KV) > 0.03):
        spectrum = np.abs(np.fft.fft2((patterns * detector).sum(axis=(2, 3))))
        spectrum[0, 0] = 0
        assert spectrum[k > 2 * alpha / wavelength(KV) + 1e-9].max() < 1e-9 * spectrum.max()


@pytest.mark.slow
def test_reciprocity_of_tem_and_stem():
    """A scanned probe with an axial point detector equals an image with the slices in reverse order."""
    v, dz = slices()
    kx, ky = frequencies()
    alpha2 = wavelength(KV) ** 2 * (kx**2 + ky**2)
    lens = np.where(alpha2 <= 0.015**2, np.exp(-1j * 2 * np.pi / wavelength(KV) * (-150 * alpha2 / 2)), 0)
    # Image: the plane wave passes the slices from last to first, with free space before each slice.
    back = multislice(v[::-1], dz, np.ones((GRID, GRID), complex), limited=False)
    k2 = kx**2 + ky**2
    last = np.exp(-2j * np.pi / wavelength(KV) * (np.sqrt(1 - wavelength(KV) ** 2 * k2) - 1) * dz)
    image = np.abs(np.fft.ifft2(np.fft.fft2(back) * last * lens)) ** 2
    probe = np.fft.ifft2(lens)
    for i, j in ((40, 61), (64, 64), (77, 50)):
        wave = multislice(v, dz, np.roll(probe, (i, j), (0, 1)), limited=False)
        assert np.abs(wave.sum()) ** 2 == pytest.approx(image[i, j], rel=1e-9)
    assert image.std() > 0.02 * image.mean()


@pytest.mark.slow
def test_prism_interpolation_shrinks_the_window_of_the_probe():
    import abtem

    matrix = {
        f: abtem.SMatrix(semiangle_cutoff=20, energy=200e3, extent=30.0, gpts=256, interpolation=f) for f in (1, 2)
    }
    assert matrix[1].window_extent == pytest.approx((30, 30), rel=0.02)
    assert matrix[2].window_extent == pytest.approx((15, 15), rel=0.02)
    assert len(matrix[1]) / len(matrix[2]) == pytest.approx(4, rel=0.15)


# -- vibration, tilt, thickness --------------------------------------------------
@pytest.mark.slow
def test_vibration_amplitude_is_per_axis_and_independent():
    import abtem

    atoms = Atoms("C400", np.random.default_rng(0).uniform(1, 9, (400, 3)), cell=[10] * 3)
    copies = np.array(
        [
            a.positions - atoms.positions
            for a in abtem.FrozenPhonons(atoms, 30, 0.08, seed=1).to_atoms_ensemble().trajectory
        ]
    )
    assert copies.std(axis=(0, 1)) == pytest.approx([0.08] * 3, rel=0.03)
    assert np.sqrt((copies**2).sum(axis=-1).mean()) == pytest.approx(0.08 * np.sqrt(3), rel=0.02)
    neighbours = np.corrcoef(copies[:, :-1].ravel(), copies[:, 1:].ravel())[0, 1]
    assert abs(neighbours) < 0.02


def request(**changes):
    from abtem_ase_workbench.core import NumericalSettings, SimulationRequest, SpecimenSnapshot

    atoms = Atoms("AuC", [[6, 6, 2], [7, 5, 9]], cell=[12, 12, 12])
    return SimulationRequest(SpecimenSnapshot.from_atoms(atoms), np.eye(3), numerics=NumericalSettings(96), **changes)


@pytest.mark.slow
def test_a_tilted_beam_stays_in_the_middle_of_the_pattern():
    """The wave is stored relative to the tilted beam, so lens and pattern are centred on it."""
    from abtem_ase_workbench.core import MicroscopeSettings
    from abtem_ase_workbench.core.api import run_simulation

    pattern = (
        run_simulation(request(mode="diffraction", microscope=MicroscopeSettings(beam_tilt_right_mrad=20.0)))
        .named("Intensity")
        .array
    )
    assert np.unravel_index(pattern.argmax(), pattern.shape) == tuple(n // 2 for n in pattern.shape)


@pytest.mark.slow
def test_thickness_series_focuses_on_the_middle_of_what_was_passed():
    from abtem_ase_workbench.core import MicroscopeSettings
    from abtem_ase_workbench.core.api import run_simulation

    result = run_simulation(request(thickness_step_angstrom=4.0, microscope=MicroscopeSettings(defocus_angstrom=50.0)))
    # Centred atoms at depths 2.5 and 9.5 Å in a box of 12 Å.
    assert result.metadata["thicknesses_angstrom"] == pytest.approx([4, 8, 12])
    assert result.metadata["engine_defocus_series_angstrom"] == pytest.approx([50 + 1.5, 50 + 5.5, 50 + 6.0])


# -- docs/NUMERICS.md ------------------------------------------------------------
def test_numbers_of_the_numerics_page():
    from abtem_ase_workbench.core.api import PENG_LIMIT
    from abtem_ase_workbench.core.engine import electron_wavelength, largest_angle, placement_loss

    text = (Path(__file__).parents[1] / "docs" / "NUMERICS.md").read_text(encoding="utf-8")
    expected = {"peng_angle": PENG_LIMIT * electron_wavelength(200) * 1e3}
    for grid in (256, 512, 1024):
        expected[f"angle_{grid}"] = largest_angle(200, 16 / grid)
        for angle in (80, 150):
            expected[f"loss_{grid}_{angle}"] = 100 * placement_loss(200, 16 / grid, angle)
    found = {key: value for value, key in re.findall(r"([\d.]+)<!--=(\w+)-->", text)}
    assert set(expected) - set(found) == {"loss_256_150"}
    for key, value in found.items():
        digits = len(value.partition(".")[2])
        assert f"{expected[key]:.{digits}f}" == value, key
