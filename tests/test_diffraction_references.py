"""Diffraction compared with an independent program and method (slow).

``reference_data/bloch_references.json`` holds diffracted intensities calculated
by py4DSTEM with Bloch waves. See ``make_bloch_references.py`` there. These tests
go through the same entry point as the windows and need only the stored numbers.
"""

import json
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.build import make_supercell

from abtem_ase_workbench.core import (
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    SimulationRequest,
    SpecimenSnapshot,
    TemSettings,
)
from abtem_ase_workbench.core.api import run_simulation

DATA = json.loads((Path(__file__).parent / "reference_data" / "bloch_references.json").read_text())
CASES = DATA["cases"]


def unit(vector):
    return np.asarray(vector, float) / np.linalg.norm(vector)


def view(case, cell):
    """Beam along [uvw], first in-plane lattice vector to the right on screen."""
    beam, right = unit(np.array(case["uvw"]) @ cell), unit(np.array(case["plane"][0]) @ cell)
    return np.column_stack([right, np.cross(beam, right), beam])


def crystal(case):
    return Atoms(case["numbers"], scaled_positions=case["scaled_positions"], cell=case["cell"], pbc=True)


def thickened(case, repeats):
    """The crystal in a cell along the beam, ``repeats`` lattice periods thick."""
    atoms, plane = crystal(case), np.array(case["plane"])
    if np.linalg.det(np.vstack([plane, case["uvw"]]) @ atoms.cell.array) < 0:
        plane = plane * [[1], [-1]]
    return make_supercell(atoms, np.vstack([plane, np.array(case["uvw"]) * repeats]))


def pattern(case, repeats, grid=256):
    """Run the program. Returns image, metadata, cell of the crystal and view."""
    atoms = crystal(case)
    axes, thick = view(case, atoms.cell.array), thickened(case, repeats)
    result = run_simulation(
        SimulationRequest(
            SpecimenSnapshot.from_atoms(thick),
            axes,
            mode="diffraction",
            microscope=MicroscopeSettings(voltage_kv=case["voltage"] / 1e3),
            numerics=NumericalSettings(grid),
            diffraction=DiffractionSettings(block_direct_beam=False),
        )
    )
    return result.image, result.metadata, atoms.cell.array, axes


def intensities(case, image, meta, cell, axes):
    """Fraction of the beam at each reference (hkl), looked up by its position."""
    step = np.array(meta["reciprocal_sampling_inverse_angstrom"])
    origin = np.array(meta["reciprocal_crop_offset_inverse_angstrom"])
    out = {}
    for key in case["beams"]:
        g = np.array([int(v) for v in key.split()]) @ np.linalg.inv(cell).T @ axes
        column, up = (g[:2] - origin) / step
        assert abs(column - round(column)) < 1e-3 and abs(up - round(up)) < 1e-3, key  # spot centre
        row = image.shape[0] - 1 - round(up)
        if 0 <= row < image.shape[0] and 0 <= round(column) < image.shape[1]:
            out[key] = image[row, round(column)] / image.sum()
    return out


def r_factor(values, reference):
    """Sum of absolute differences over the sum of the reference, as in crystallography."""
    keys = [key for key in reference if key in values]
    a, b = (np.array([source[key] for key in keys]) for source in (values, reference))
    return np.abs(a - b).sum() / b.sum()


def reference(case, index, table="Lobato"):
    return {key: both[table][index] for key, both in case["beams"].items()}


@pytest.mark.slow
@pytest.mark.parametrize("name", CASES)
def test_engine_matches_bloch_waves(name):
    """Same averaged crystal, two methods: multislice (abTEM) and Bloch waves.

    The program's own potential for one period is spread evenly along the beam,
    as the reference assumes. Up to about 60 Å the two must agree to 1 %. Gold is
    allowed 4 %: cutting the reference at 5 1/Å alone shifts its central beam by
    up to 0.012 there (see make_bloch_references.py).
    """
    from abtem.core.energy import energy2sigma, energy2wavelength

    from abtem_ase_workbench import backend

    case, grid = CASES[name], 256
    backend._load_abtem()
    atoms = crystal(case)
    axes = view(case, atoms.cell.array)
    potential, prepared = backend._prepare_potential(backend.apply_view_rotation(thickened(case, 1), axes), grid)
    total = np.asarray(potential.build().compute().array).sum(axis=0)
    size = np.diagonal(prepared["prepared_cell_angstrom"])
    steps = int(np.ceil(size[2] / 0.5))
    transmit = np.exp(1j * energy2sigma(case["voltage"]) * total / steps)
    kx, ky = (np.fft.fftfreq(grid, size[axis] / grid) for axis in (0, 1))
    k2 = kx[:, None] ** 2 + ky[None] ** 2
    limit = 2 / 3 * min(np.abs(kx).max(), np.abs(ky).max())
    propagate = np.exp(-1j * np.pi * energy2wavelength(case["voltage"]) * size[2] / steps * k2) * (k2 < limit**2)
    for index in (0, 1):
        wave = np.ones((grid, grid), complex)
        for _ in range(case["repeats"][index] * steps):
            wave = np.fft.ifft2(np.fft.fft2(wave * transmit) * propagate)
        beams = np.abs(np.fft.fft2(wave) / grid**2) ** 2
        got = {}
        for key in case["beams"]:
            g = np.array([int(v) for v in key.split()]) @ np.linalg.inv(atoms.cell.array).T @ axes
            got[key] = beams[round(g[0] * size[0]) % grid, round(g[1] * size[1]) % grid]
        assert r_factor(got, reference(case, index)) < (0.04 if name.startswith("Au") else 0.01)


@pytest.mark.slow
@pytest.mark.parametrize("name", CASES)
def test_program_matches_bloch_waves(name):
    """The whole program, with real atomic layers, against the averaged reference.

    Layers matter more for heavier atoms and greater thickness, so this is a looser
    check than the one above: 10 % at about 20 Å, where layers hardly matter, and the
    central beam within 0.03 up to about 60 Å while it falls to as little as 0.33.
    """
    case = CASES[name]
    for index in (0, 1):
        got = intensities(case, *pattern(case, case["repeats"][index]))
        known = reference(case, index)
        if index == 0:
            assert r_factor(got, known) < 0.10
        assert got["0 0 0"] == pytest.approx(known["0 0 0"], abs=0.03)
        # The rest is scattered beyond 5 1/Å or into upper Laue zones, which the
        # reference leaves out (5 % for 61 Å of gold).
        assert sum(got.values()) > 0.90


@pytest.mark.slow
@pytest.mark.parametrize("name", ["Au [001]", "GaAs [110]", "NaCl [001]"])
def test_no_intensity_away_from_lattice_points(name):
    """Face-centred lattices scatter only where h, k, l are all even or all odd."""
    case = CASES[name]
    image, meta, cell, axes = pattern(case, case["repeats"][1])
    step = np.array(meta["reciprocal_sampling_inverse_angstrom"])
    origin = np.array(meta["reciprocal_crop_offset_inverse_angstrom"])
    hkl = np.array(np.meshgrid(*[np.arange(-32, 33)] * 3, indexing="ij")).reshape(3, -1).T
    hkl = hkl[np.isin((hkl % 2).sum(axis=1), (0, 3))]  # upper Laue zones included
    spots = np.rint(((hkl @ np.linalg.inv(cell).T @ axes)[:, :2] - origin) / step).astype(int)
    height, width = image.shape
    spots = spots[np.all((spots >= 0) & (spots < [width, height]), axis=1)]
    allowed = np.zeros(image.shape, bool)
    allowed[height - 1 - spots[:, 1], spots[:, 0]] = True
    x, y = origin[0] + np.arange(width) * step[0], origin[1] + (height - 1 - np.arange(height)) * step[1]
    inside = np.hypot(x[None], y[:, None]) < 5  # 1/Å, covered by the indices above
    assert np.sum(inside & ~allowed) > 100
    assert image[inside & ~allowed].sum() < 1e-6 * image.sum()


@pytest.mark.slow
def test_polar_crystal_shows_the_right_way_round():
    """Ga and As differ, so hkl and -h-k-l do too. A reversed pattern must not fit."""
    case = CASES["GaAs [110]"]
    got = intensities(case, *pattern(case, case["repeats"][1]))
    reversed_pattern = {" ".join(str(-int(v)) for v in key.split()): value for key, value in got.items()}
    known = reference(case, 1)
    assert 2 * r_factor(got, known) < r_factor(reversed_pattern, known)


@pytest.mark.parametrize(
    "name, absent",
    [
        ("Si [001]", ["2 0 0", "0 2 0", "4 2 0"]),
        ("Si [110]", ["0 0 2"]),
        ("Au [001]", ["1 0 0", "1 1 0", "2 1 0"]),
        ("NaCl [001]", ["1 0 0", "1 1 0"]),
    ],
)
def test_reference_has_the_textbook_absences(name, absent):
    """Guards the stored data. Si (002) near [110] is allowed only by double diffraction."""
    beams = CASES[name]["beams"]
    for key in absent:
        assert key not in beams or (name, key) == ("Si [110]", "0 0 2")


@pytest.mark.slow
def test_absent_reflections_are_absent_in_the_program():
    case = dict(CASES["Si [001]"], beams=dict.fromkeys(["2 0 0", "0 2 0", "4 2 0", "2 2 0"]))
    got = intensities(case, *pattern(case, 5))
    assert max(got[key] for key in ("2 0 0", "0 2 0", "4 2 0")) < 1e-3 * got["2 2 0"]


LENSES = {  # defocus [Å], Cs [Å], focal spread [Å]
    "corrected, underfocus": (50.0, 0.0, 4.0),
    "corrected, overfocus": (-80.0, 0.0, 4.0),
    "uncorrected, 1.2 mm": (583.0, 1.2e7, 8.0),
}


def electron_wavelength(voltage):
    """Relativistic wavelength [Å] from CODATA constants."""
    from scipy import constants as c

    energy = c.e * voltage
    return 1e10 * c.h / np.sqrt(2 * c.m_e * energy * (1 + energy / (2 * c.m_e * c.c**2)))


def micrographs(case, lens, grid=128, conjugate=False):
    """``(program, reference)`` images. The second uses py4DSTEM's wave and the
    textbook lens formula, and nothing from the program except the pixel grid."""
    defocus, cs, spread = lens
    atoms = crystal(case)
    axes, voltage = view(case, atoms.cell.array), case["voltage"]
    result = run_simulation(
        SimulationRequest(
            SpecimenSnapshot.from_atoms(thickened(case, case["wave"]["repeats"])),
            axes,
            microscope=MicroscopeSettings(
                voltage_kv=voltage / 1e3, defocus_angstrom=defocus, cs_angstrom=cs, focal_spread_angstrom=spread
            ),
            numerics=NumericalSettings(grid),
            tem=TemSettings(dose_per_angstrom2=1e14),
        )
    )
    # The wave leaves the crystal half a box beyond the middle, where defocus is measured.
    focus = defocus + result.metadata["preparation"]["specimen_centre_to_exit_face_angstrom"]
    size = np.array(result.pixel_size) * grid
    wavelength, spectrum = electron_wavelength(voltage), np.zeros((grid, grid), complex)
    for key, (real, imaginary) in case["wave"]["beams"].items():
        g = (np.array([int(v) for v in key.split()]) @ np.linalg.inv(atoms.cell.array).T @ axes)[:2]
        column, row = np.rint(g * size).astype(int)
        if max(abs(column), abs(row)) < grid / 2:
            k2 = g @ g
            phase = np.pi * wavelength * k2 * (cs * wavelength**2 * k2 / 2 - focus)
            damping = np.exp(-((np.pi * wavelength * k2 * spread / 2) ** 2))
            amplitude = complex(real, -imaginary if conjugate else imaginary)
            spectrum[row % grid, column % grid] += amplitude * np.exp(-1j * phase) * damping
    image = np.abs(np.fft.ifft2(spectrum)) ** 2
    return result.image, image[::-1]  # row 0 is the top of the screen


def correlation(image, reference):
    """Best correlation over shifts: the two choose different crystal origins."""
    a, b = image - image.mean(), reference - reference.mean()
    shifted = np.fft.ifft2(np.fft.fft2(a) * np.conj(np.fft.fft2(b))).real
    return shifted.max() / np.sqrt((a**2).sum() * (b**2).sum())


@pytest.mark.slow
@pytest.mark.parametrize("lens", LENSES)
@pytest.mark.parametrize("name", CASES)
def test_micrograph_matches_independent_wave_and_lens(name, lens):
    """About 60 Å thick. Gold is left at 0.8: its atomic layers, which the reference
    averages out, already change a fifth of the diffracted intensity."""
    program, known = micrographs(CASES[name], LENSES[lens])
    agreement = correlation(program, known)
    assert agreement > (0.80 if name.startswith("Au") else 0.97)
    _, wrong = micrographs(CASES[name], LENSES[lens], conjugate=True)
    # The check can fail: a wave of the wrong sign leaves at least twice the mismatch.
    assert 1 - correlation(program, wrong) > 2 * (1 - agreement)


if __name__ == "__main__":  # prints the comparison table
    for name, case in CASES.items():
        for i, (n, t) in enumerate(zip(case["repeats"], case["thickness_angstrom"])):
            got = intensities(case, *pattern(case, n))
            ref = reference(case, i)
            mirrored = {" ".join(str(-int(v)) for v in k.split()): v for k, v in got.items()}
            central = "0 0 0"
            print(
                f"{name:11s} t={t:6.1f} Å beams={len(got):3d} R={r_factor(got, ref):.4f} "
                f"tables differ R={r_factor(reference(case, i, 'WK'), ref):.4f} inverted R={r_factor(mirrored, ref):.4f} "
                f"I0 app={got[central]:.4f} ref={ref[central]:.4f}"
            )
