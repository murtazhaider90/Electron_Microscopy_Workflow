"""Averages over random copies: partly occupied sites, and the error of any such average."""

import json
from dataclasses import replace

import numpy as np
import pytest
from ase import Atoms
from ase.io import read
from ase.spacegroup import crystal

from abtem_ase_workbench.core import (
    Detector,
    MicroscopeSettings,
    NumericalSettings,
    OccupancySettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SpecimenSnapshot,
    ThermalSettings,
    WorkbenchError,
)
from abtem_ase_workbench.core.api import run_simulation, validate_request
from abtem_ase_workbench.core.engine import build_native, copies_needed, statistical_error
from abtem_ase_workbench.core.specimen_tools import make_supercell, occupied_copies
from abtem_ase_workbench.occupancy import site_occupancies

CIF = """data_alloy
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 1'
loop_
_symmetry_equiv_pos_as_xyz
'x, y, z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Au1 Au 0 0 0.5 0.7
Cu1 Cu 0 0 0.5 0.3
C1 C 0.5 0.5 0.5 1.0
O1 O 0.5 0 0.5 0.25
"""


@pytest.fixture
def alloy(tmp_path):
    (tmp_path / "alloy.cif").write_text(CIF)
    return read(tmp_path / "alloy.cif")


def sheet(repeats, fraction=0.6, a=4.0, heavy="Cu", light="C"):
    """One layer of atoms on a square net, shared by two elements."""
    atoms = Atoms(heavy, [[a / 2, a / 2, 1.0]], cell=[a, a, 2.0], pbc=(True, True, False)).repeat((repeats, repeats, 1))
    atoms.set_array("spacegroup_kinds", np.zeros(len(atoms), int))
    atoms.info["occupancy"] = {"0": {heavy: fraction, light: 1 - fraction}}
    return atoms


def test_sites_are_read_from_a_cif_file(alloy):
    sites = [(sorted(set(alloy.numbers[m])), f) for m, f in site_occupancies(alloy)]
    assert ([79], {"Au": 0.7, "Cu": 0.3}) in sites and ([8], {"O": 0.25}) in sites and len(sites) == 2
    again = SpecimenSnapshot.from_atoms(alloy).to_atoms()  # the way through projects and requests
    assert [f for _, f in site_occupancies(again)] == [f for _, f in sites]


def test_sites_are_filled_with_the_given_probabilities(alloy):
    """Counts against the binomial distribution, five standard deviations."""
    big = alloy.repeat((12, 12, 10))
    copies = occupied_copies(big, 5, seed=3)
    places = 5 * 1440
    for symbol, fraction in (("Au", 0.7), ("Cu", 0.3), ("O", 0.25), ("C", 1.0)):
        found = sum(int((c.symbols == symbol).sum()) for c in copies)
        assert abs(found - fraction * places) <= 5 * np.sqrt(places * fraction * (1 - fraction))
    # No short-range order: neighbours along x agree as often as independent draws, p^2 + q^2.
    gold = np.array([c.symbols == "Au" for c in occupied_copies(sheet(60, 0.7, heavy="Au"), 4, 1)]).reshape(4, 60, 60)
    alike = np.mean(gold == np.roll(gold, 1, axis=1))
    assert alike == pytest.approx(0.58, abs=5 * np.sqrt(0.58 * 0.42 / gold.size) * 2)


def test_copies_repeat_with_the_seed_and_differ_between_copies(alloy):
    big = alloy.repeat((4, 4, 4))
    one, two = occupied_copies(big, 3, 7), occupied_copies(big, 5, 7)
    assert all(np.array_equal(a.numbers, b.numbers) for a, b in zip(one, two))  # more copies extend the series
    assert not np.array_equal(one[0].numbers, one[1].numbers)
    assert not np.array_equal(one[0].numbers, occupied_copies(big, 1, 8)[0].numbers)
    assert np.array_equal(big.numbers, alloy.repeat((4, 4, 4)).numbers)  # the input is untouched


def test_bad_occupancies_are_explained():
    atoms = sheet(2)
    for table in ({"Cu": 0.9, "C": 0.3}, {"Cu": 0.5, "Vac": 0.5}):
        atoms.info["occupancy"] = {"0": table}
        with pytest.raises(WorkbenchError) as caught:
            occupied_copies(atoms, 1, 1)
        assert caught.value.code == "bad_occupancy"
    atoms.info["occupancy"] = {"0": {"Cu": 0.333, "C": 0.333, "Au": 0.333}}  # rounded thirds leave no holes
    assert all(len(c) == 4 for c in occupied_copies(atoms, 200, 1))


def test_pdb_occupancy_leaves_places_empty():
    atoms = Atoms("CO", [[1, 1, 1], [3, 3, 3]], cell=[6, 6, 6]).repeat((10, 10, 10))
    atoms.set_array("occupancy", np.where(atoms.numbers == 8, 0.4, 1.0))
    kept = np.mean([(c.numbers == 8).sum() for c in occupied_copies(atoms, 10, 2)])
    assert kept == pytest.approx(400, abs=5 * np.sqrt(240 / 10))


def request(atoms, **changes):
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(atoms),
        np.eye(3),
        mode="diffraction",
        microscope=MicroscopeSettings(voltage_kv=200.0),
        numerics=NumericalSettings(256),
        occupancy=OccupancySettings(40, 5),
    )
    return base.with_changes(**changes)


def test_settings_are_stored_and_checked(alloy):
    new = request(alloy)
    data = json.loads(json.dumps(new.to_dict()))
    assert data["schema"] == 3  # version 2.1 refuses it instead of simulating full atoms
    assert SimulationRequest.from_dict(data, new.specimen).occupancy == OccupancySettings(40, 5)
    old = request(alloy, occupancy=OccupancySettings())
    data = old.to_dict()
    assert data["schema"] == 2
    del data["occupancy"]
    assert SimulationRequest.from_dict(data, old.specimen).occupancy == OccupancySettings()
    assert any("full atom" in w for w in validate_request(old).warnings)
    assert not any("full atom" in w for w in validate_request(new).warnings)
    pure = Atoms("C", [[2, 2, 2]], cell=[4, 4, 4], pbc=True)
    assert [e.code for e in validate_request(request(pure)).errors] == ["no_shared_sites"]
    assert [e.code for e in validate_request(request(alloy, mode="exit_wave")).errors] == ["phase_of_average"]
    # Amplitudes are needed for elements that only the random copies contain.
    thermal = ThermalSettings(8, {"Au": 0.1, "C": 0.1, "O": 0.1})
    assert [e.code for e in validate_request(request(alloy, thermal=thermal)).errors] == ["bad_vibration"]


@pytest.mark.slow
def test_random_alloy_has_the_mean_spots_and_laue_diffuse_scattering():
    """A single layer against the theory of a random alloy.

    For one layer the wave after the specimen is 1 + sum of one contribution per atom. With
    contributions a (fraction c) and b, N atoms and no order:
    spots between the beams: |N (c a + (1 - c) b)|^2, plus everywhere N c (1 - c) |a - b|^2
    (Laue's monotonic scattering). a and b come from sheets of pure elements, which have
    spots only, so nothing about random copies enters the expected values.
    """
    repeats, c = 6, 0.6
    number = repeats**2
    size = 256
    pure = {}
    for element in ("Cu", "C"):
        run = run_simulation(
            request(
                Atoms(element, [[12, 12, 1]], cell=[24, 24, 2], pbc=(True, True, False)),
                mode="exit_wave",
                occupancy=OccupancySettings(),
                numerics=NumericalSettings(size, projection="infinite_exact"),
            )
        )
        wave = run.arrays["exit_wave"].astype(complex) - 1
        pure[element] = np.fft.fftshift(np.fft.fft2(wave)) / size**2
    copies = 150
    result = run_simulation(
        request(
            sheet(repeats, c),
            occupancy=OccupancySettings(copies, 11),
            numerics=NumericalSettings(size, projection="infinite_exact"),
        )
    )
    pattern = np.asarray(result.channels[0].array, float)[::-1].T  # back to [kx, ky]
    a, b = (pure[e] for e in ("Cu", "C"))
    middle = np.array(pattern.shape) // 2
    offset = size // 2 - middle
    crop = tuple(slice(o, o + n) for o, n in zip(offset, pattern.shape))
    a, b = a[crop], b[crop]
    h, k = (np.arange(n) - m for n, m in zip(pattern.shape, middle))
    radius = np.hypot(h[:, None], k[None]) / 24
    spot = (h[:, None] % repeats == 0) & (k[None] % repeats == 0)
    inside = radius < 1.5  # 1/Å, 38 mrad
    diffuse = number * c * (1 - c) * np.abs(a - b) ** 2
    between = inside & ~spot
    # The order of the 36 sites repeats from one Brillouin zone to the next, so a copy holds only
    # the 35 pixels of one zone as independent values, in 17 Friedel pairs. The intensity of each
    # is distributed exponentially: relative error 1 per pair, 1/sqrt(17 M) = 2 % for M copies.
    error = 1 / np.sqrt(copies * (number - 1) // 2)
    for low, high in ((0.05, 0.4), (0.4, 0.8), (0.8, 1.5)):
        ring = between & (radius >= low) & (radius < high)
        assert pattern[ring].sum() / diffuse[ring].sum() == pytest.approx(1, abs=3 * error)
    mean = number**2 * np.abs(c * a + (1 - c) * b) ** 2
    beams = inside & spot & (radius > 0)
    assert pattern[beams].sum() / (mean + diffuse)[beams].sum() == pytest.approx(1, abs=0.02)
    # The present approximation, full atoms of the main element, is wrong by a factor.
    full = number**2 * np.abs(a) ** 2
    assert full[beams].sum() / (mean + diffuse)[beams].sum() > 1.5
    assert pattern.sum() <= 1 + 1e-5


@pytest.mark.slow
def test_filling_happens_after_the_box_is_repeated(alloy):
    """Repeats of a small cell must not share one random choice, and nothing is lost on the way."""
    native = build_native(
        request(alloy.repeat((1, 1, 2)), mode="cbed", probe=ProbeSettings(20.0, minimum_box_angstrom=19))
    )
    first = native.potential.frozen_phonons.trajectory[0]
    record = native.preparation
    assert record["probe_box_repeats_xy"] == [5, 5] and record["prepared_atom_count"] == 3 * 50
    kinds = {
        tuple(sorted(first.symbols[(first.positions[:, :2] // 4 == cell).all(axis=1)])) for cell in np.ndindex(5, 5)
    }
    assert len(kinds) > 1
    assert (first.symbols == "C").sum() == 50
    assert sorted(site["atoms"] for site in record["filled_sites"]) == [50, 50]
    tilted = make_supercell(alloy, [[1, 1, 0], [-1, 1, 0], [0, 0, 1]])
    assert site_occupancies(tilted)  # the supercell of the workbench keeps the table


@pytest.mark.slow
def test_vibration_and_occupancy_together(alloy):
    thermal = ThermalSettings(6, {"Au": 0.05, "Cu": 0.07, "C": 0.1, "O": 0.0}, 4)
    native = build_native(request(alloy.repeat((3, 3, 1)), thermal=thermal, occupancy=OccupancySettings(4, 9)))
    copies = native.potential.frozen_phonons.trajectory
    assert len(copies) == 6
    still = build_native(request(alloy.repeat((3, 3, 1)), occupancy=OccupancySettings(6, 9))).potential
    moved = []
    for copy, rest in zip(copies, still.frozen_phonons.trajectory):
        assert np.array_equal(copy.numbers, rest.numbers)
        shift = copy.positions - rest.positions
        shift -= np.rint(shift / 12) * 12
        assert np.all(shift[copy.symbols == "O"] == 0) and np.all(shift[copy.symbols == "C"] != 0)
        moved.append(shift[copy.symbols == "C"])
    assert np.std(moved) == pytest.approx(0.1, rel=5 / np.sqrt(2 * np.size(moved)))
    assert len({m.tobytes() for m in moved}) == 6  # every copy vibrates differently


# -- the error of an average ---------------------------------------------------
def scan_request(copies, seed, **changes):
    atoms = Atoms("AuCSi", [[2, 2, 1], [5, 4, 2], [3, 6, 3]], cell=[8, 8, 4], pbc=True)
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(atoms),
        np.eye(3),
        mode="stem",
        numerics=NumericalSettings(128),
        probe=ProbeSettings(20.0, minimum_box_angstrom=7),
        scan=ScanSettings(2.0, None, (Detector("ring", 40, 80), Detector("bf", 0, 10))),
        thermal=ThermalSettings(copies, 0.12, seed),
    )
    return base.with_changes(**changes)


def test_number_of_copies_for_a_wanted_error():
    assert copies_needed(10, 0.10, 0.05) == 40 and copies_needed(10, 0.02, 0.05) == 2
    assert copies_needed(8, 0.1, 0.1) == 8
    for bad in ((0, 0.1, 0.1), (8, 0.1, 0.0), (8, -0.1, 0.1)):
        with pytest.raises(ValueError):
            copies_needed(*bad)


def test_error_of_a_constant_offset_is_zero_and_formula_is_the_textbook_one():
    data = np.random.default_rng(1).normal(5, 2, (50, 6, 7))
    out = statistical_error(data.mean(axis=0), data.var(axis=0, ddof=1), data.mean(axis=(1, 2)))
    assert out["standard_error_of_a_point"] == pytest.approx(2 / np.sqrt(50), rel=0.05)  # known sigma
    assert out["standard_error_of_the_mean"] == pytest.approx(2 / np.sqrt(50 * 42), rel=0.35)  # 3.5 / sqrt(2*49)
    assert statistical_error(np.zeros((2, 2)), np.zeros((2, 2)), np.zeros(4))["relative_error_of_a_point"] is None


@pytest.mark.slow
@pytest.mark.parametrize("prism", [0, 1])
def test_reported_error_is_the_scatter_between_independent_runs(prism):
    """The error that one run reports, against the spread of 24 runs with other seeds."""
    from abtem_ase_workbench import backend

    if prism and not backend.prism_is_reliable():
        prism = 0
    copies, runs = 8, 24
    scan = replace(scan_request(copies, 0).scan, prism_interpolation=prism)
    results = [run_simulation(scan_request(copies, seed, scan=scan)) for seed in range(runs)]
    for name in ("ring", "bf"):
        images = np.array([r.named(name).array for r in results], float)
        told = [r.metadata["statistical_error"][name] for r in results]
        assert all(t["copies"] == copies for t in told)
        point = np.sqrt(images.var(axis=0, ddof=1).mean())
        whole = images.mean(axis=(1, 2)).std(ddof=1)
        # Relative error of a standard deviation from 23 degrees of freedom: 1/sqrt(46) = 15 %.
        # The mean over the image has only those; three sigma is 45 %. Points add a few more.
        assert np.sqrt(np.mean([t["standard_error_of_the_mean"] ** 2 for t in told])) == pytest.approx(whole, rel=0.45)
        assert np.sqrt(np.mean([t["standard_error_of_a_point"] ** 2 for t in told])) == pytest.approx(point, rel=0.3)


@pytest.mark.slow
def test_error_is_reported_for_patterns_and_left_out_where_it_is_unknown():
    cbed = run_simulation(scan_request(4, 1, mode="cbed")).metadata["statistical_error"]["Pattern"]
    assert cbed["copies"] == 4 and cbed["standard_error_of_a_point"] > 0
    assert "statistical_error" not in run_simulation(scan_request(0, 1)).metadata
    assert "statistical_error" not in run_simulation(scan_request(1, 1)).metadata
    lens = MicroscopeSettings(focal_spread_angstrom=40.0)
    stepped = scan_request(2, 1, microscope=lens, numerics=NumericalSettings(128, focal_samples=3))
    assert "statistical_error" not in run_simulation(stepped).metadata


def test_occupancy_of_an_ase_crystal_works_like_a_file():
    """``ase.spacegroup.crystal`` stores occupancies in the same place."""
    atoms = crystal(
        ["Si", "Ge"],
        [(0, 0, 0)] * 2,
        spacegroup=227,
        cellpar=[5.5] * 3 + [90] * 3,
        occupancies=[0.75, 0.25],
        onduplicates="keep",
    )
    found = site_occupancies(atoms)
    assert len(found) == 1 and found[0][1] == {"Si": 0.75, "Ge": 0.25} and len(found[0][0]) == len(atoms) == 8
