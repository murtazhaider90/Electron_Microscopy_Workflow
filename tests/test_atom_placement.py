"""How the grid treats atoms between its points, conservation of electrons, and the average potential."""

from dataclasses import replace

import numpy as np
import pytest
from ase import Atoms, units
from ase.build import bulk

from abtem_ase_workbench.core import (
    Detector,
    MicroscopeSettings,
    NumericalSettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SpecimenSnapshot,
    WorkbenchError,
)
from abtem_ase_workbench.core.api import run_simulation, validate_request
from abtem_ase_workbench.core.engine import build_native, electron_wavelength, placement_loss

pytestmark = pytest.mark.slow
BOX, GRID = 16.0, 256


def atom_at(offset, symbol="Au"):
    """One atom ``offset`` pixels away from a grid point."""
    return Atoms(symbol, [[8 + offset[0] * BOX / GRID, 8 + offset[1] * BOX / GRID, 1.0]], cell=[BOX, BOX, 2.0])


def scattering(offset, projection):
    """|transform of the projected potential| of one atom, from the options of the workbench."""
    from abtem_ase_workbench import backend

    backend._load_abtem()
    options = replace(backend.DEFAULT_OPTIONS, projection=projection)
    potential, _ = backend._prepare_potential(atom_at(offset), GRID, options)
    array = np.asarray(potential.build().compute().array, float).sum(axis=0)
    return np.abs(np.fft.fft2(array)) * (BOX / GRID) ** 2


def test_default_projection_weakens_atoms_between_grid_points_and_exact_placement_does_not():
    k = np.fft.fftfreq(GRID, BOX / GRID)
    keep = np.hypot(k[:, None], k[None]) < (2 / 3) * k.max()  # what the anti-aliasing filter leaves
    on = scattering((0, 0), "infinite_exact")
    for offset in ((0.5, 0.0), (0.31, 0.77), (0.5, 0.5)):
        # 32-bit arithmetic: 1e-6 of the largest value.
        assert np.abs(scattering(offset, "infinite_exact") - on)[keep].max() < 3e-6 * on.max()
    # abTEM's own way: cos(pi k d) along each axis for half a pixel, the formula of the warning.
    shared, whole = scattering((0.5, 0), "infinite"), scattering((0, 0), "infinite")
    expected = np.cos(np.pi * k * BOX / GRID)
    column = np.abs(k) < (2 / 3) * k.max()
    assert np.allclose(shared[column, 0] / whole[column, 0], expected[column], atol=2e-4)
    frequency = 80e-3 / electron_wavelength(200)
    assert placement_loss(200, BOX / GRID, 80) == pytest.approx(1 - np.cos(np.pi * frequency * BOX / GRID) ** 2)


def test_exact_placement_is_the_analytic_scattering_factor():
    """The transform of an isolated atom's potential is its scattering factor. Its value comes from
    the published coefficients through a direct sum, not from the integrator."""
    from abtem.parametrizations import LobatoParametrization

    table = LobatoParametrization().projected_scattering_factor("Au")
    k = np.fft.fftfreq(GRID, BOX / GRID)
    found = scattering((0.31, 0.77), "infinite_exact")
    for i, j in ((0, 0), (3, 0), (20, 31), (60, 11), (80, 0)):
        assert found[i, j] == pytest.approx(float(table(np.array(k[i] ** 2 + k[j] ** 2))), rel=1e-4)


def dark_field(offset, projection, grid=GRID, ring=(80, 110)):
    """High-angle signal with the probe exactly on an atom that lies anywhere on the grid."""
    # A crystal is not centred by its atoms' outline but by its cell: use two atoms to shift the grid.
    pair = Atoms("CC", [[3.0, 3.0, 2.0], [11.0 + 2 * offset[0] * BOX / GRID, 11.0 + 2 * offset[1] * BOX / GRID, 2.0]])
    pair.set_cell([BOX, BOX, 4.0])
    request = SimulationRequest(
        SpecimenSnapshot.from_atoms(pair),
        np.eye(3),
        mode="stem",
        numerics=NumericalSettings(grid, projection=projection),
        probe=ProbeSettings(20.0),
        scan=ScanSettings(
            0.1,
            (4.0 + offset[0] * BOX / GRID, 4.0 + offset[1] * BOX / GRID, 0.1, 0.1),
            (Detector("ring", *ring),),
        ),
    )
    return run_simulation(request).channels[0].array.item()


def test_equal_atoms_look_equal_with_exact_placement():
    signals = {
        p: [dark_field(offset, p) for offset in ((0, 0), (0.5, 0.0), (0.25, 0.5))]
        for p in ("infinite", "infinite_exact")
    }
    spread = {p: np.ptp(v) / max(v) for p, v in signals.items()}
    assert spread["infinite"] > 0.25  # a grid effect of a quarter or more between equal atoms
    # What is left: the probe itself and 32-bit sums at a signal of 1e-5 of the beam.
    assert spread["infinite_exact"] < 2e-3
    # At 1024 points the default loses at most 5 % at 110 mrad, and 2 % on average over all places.
    # Four times as many points bring the default way to the answer that exact placement gives at once.
    fine = np.mean([dark_field(offset, "infinite", 1024) for offset in ((0, 0), (0.5, 0.0))])
    assert signals["infinite_exact"][0] == pytest.approx(fine, rel=0.03)


def test_the_outermost_ring_of_a_grid_is_incomplete_and_warned_about():
    """A probe of 20 mrad needs the potential up to 20 mrad beyond the detector, where the grid ends."""
    inner, outer = (dark_field((0, 0), "infinite_exact", ring=r) for r in ((90, 100), (120, 130)))
    full_inner, full_outer = (dark_field((0, 0), "infinite_exact", 512, r) for r in ((90, 100), (120, 130)))
    assert inner == pytest.approx(full_inner, rel=0.005)  # below 134 - 20 mrad nothing is missing
    assert outer < 0.7 * full_outer
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(atom_at((0, 0))),
        np.eye(3),
        mode="stem",
        numerics=NumericalSettings(GRID),
        probe=ProbeSettings(20.0),
    )
    for ring, warned in (((90, 100), False), ((120, 130), True)):
        report = validate_request(base.with_changes(scan=ScanSettings(1.0, None, (Detector("ring", *ring),))))
        assert any("too weak" in w for w in report.warnings) == warned


def test_warning_about_placement_goes_away_with_exact_placement():
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(atom_at((0, 0))),
        np.eye(3),
        mode="stem",
        numerics=NumericalSettings(GRID),
        scan=ScanSettings(1.0, None, (Detector("ring", 80, 130),)),
    )
    exact = base.with_changes(numerics=NumericalSettings(GRID, projection="infinite_exact"))
    assert any("fall between" in w for w in validate_request(base).warnings)
    assert not any("fall between" in w for w in validate_request(exact).warnings)
    assert base.to_dict()["schema"] == 2 and exact.to_dict()["schema"] == 3
    assert SimulationRequest.from_dict(exact.to_dict(), exact.specimen).numerics.projection == "infinite_exact"


# -- electrons are neither made nor lost ----------------------------------------
@pytest.mark.parametrize("projection", ["infinite", "infinite_exact"])
def test_electrons_leave_only_through_the_filter(projection):
    """The whole pattern of a thick, heavy particle: its sum is never above 1, and the loss falls with the grid."""
    rng = np.random.default_rng(3)
    atoms = Atoms("Au60", rng.uniform([4, 4, 1], [12, 12, 29], (60, 3)), cell=[BOX, BOX, 30.0])
    lost = []
    for grid in (128, 256, 512):
        request = SimulationRequest(
            SpecimenSnapshot.from_atoms(atoms),
            np.eye(3),
            mode="diffraction",
            microscope=MicroscopeSettings(voltage_kv=100.0),
            numerics=NumericalSettings(grid, projection=projection),
        )
        lost.append(1 - float(run_simulation(request).channels[0].array.astype(float).sum()))
    assert all(value > -2e-5 for value in lost)  # 32-bit rounding over 30 slices
    assert lost[0] > lost[1] > lost[2] - 2e-5 and lost[2] < 0.01


def test_detectors_that_cover_everything_collect_the_whole_beam():
    """Inner disc, ring and the rest add up to the electrons in the wave, at every scan point."""
    atoms = Atoms("AuSiC", [[5, 6, 2], [8, 9, 5], [11, 7, 8]], cell=[BOX, BOX, 10])
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(atoms),
        np.eye(3),
        mode="stem",
        numerics=NumericalSettings(GRID),
        probe=ProbeSettings(20.0),
        scan=ScanSettings(
            1.5, None, (Detector("a", 0, 15), Detector("b", 15, 60), Detector("c", 60, None), Detector("all", 0, None))
        ),
    )
    result = run_simulation(base)
    a, b, c, everything = (np.asarray(x.array, float) for x in result.channels)
    assert np.allclose(a + b + c, everything, atol=1e-6)
    assert np.all(everything < 1 + 1e-5) and np.all(everything > 0.97)  # the rest went beyond the grid's limit


# -- the average potential -------------------------------------------------------
def test_mean_inner_potential_is_a_sum_over_free_atoms():
    """V0 = h^2 / (2 pi m e) sum f(0) / volume, without abTEM's potential, against it and the literature.

    Mizzi and Marks, J. Appl. Phys. 129, 224102 (2021), section IV, obtain 13.8 V (Si) and
    18.4 V (MgO) from tabulated factors of neutral atoms, and 12.6 V for MgO made of ions.
    """
    from abtem.parametrizations import KirklandParametrization, LobatoParametrization

    constant = units._hplanck**2 / (2 * np.pi * units._me * units._e) * 1e20  # V Å^2
    assert constant == pytest.approx(47.878, abs=0.001)
    crystals = {
        "Si": (bulk("Si", cubic=True, a=5.431), 13.8, 9.26),
        "MgO": (bulk("MgO", "rocksalt", a=4.212, cubic=True), 18.4, 13.01),
    }
    for _name, (atoms, published, measured) in crystals.items():
        totals = []
        for table in (LobatoParametrization(), KirklandParametrization()):
            factors = {s: float(table.scattering_factor(s)(np.array(0.0))) for s in set(atoms.symbols)}
            totals.append(constant * sum(factors[s] for s in atoms.symbols) / atoms.get_volume())
        assert totals[0] == pytest.approx(totals[1], rel=0.02)  # two tables fitted by different people
        # Their tables and lattice constants are not known to three digits, so 2 %.
        assert np.mean(totals) == pytest.approx(published, rel=0.02)
        assert np.mean(totals) > 1.35 * measured  # the disagreement with experiment belongs to the model
        native = build_native(
            SimulationRequest(SpecimenSnapshot.from_atoms(atoms), np.eye(3), numerics=NumericalSettings(64))
        )
        array = np.asarray(native.potential.build().compute().array, float)
        assert array.sum(axis=0).mean() / atoms.cell[2, 2] == pytest.approx(totals[0], rel=1e-3)


def test_hydrogen_has_the_exact_factor_of_quantum_mechanics():
    """f(0) = a0 for the hydrogen atom in the first Born approximation: a check of the units of both tables."""
    from abtem.parametrizations import KirklandParametrization, LobatoParametrization

    for table in (LobatoParametrization(), KirklandParametrization()):
        assert float(table.scattering_factor("H")(np.array(0.0))) == pytest.approx(units.Bohr, rel=0.01)


def test_exact_placement_does_not_lift_the_limit_of_the_grid():
    """A detector beyond the grid is refused for the exact projection as well."""
    request = SimulationRequest(
        SpecimenSnapshot.from_atoms(atom_at((0, 0))),
        np.eye(3),
        mode="stem",
        numerics=NumericalSettings(128, projection="infinite_exact"),
        scan=ScanSettings(1.0, None, (Detector("ring", 80, 130),)),
    )
    with pytest.raises(WorkbenchError, match="only holds angles"):
        run_simulation(request)


def test_slices_that_do_not_fit_the_layers_displace_them_and_are_warned_about():
    """Silicon along [110] has 26 layers here, 1.9201 Å apart. "1.92 Å" makes 27 steps for them.

    Slices that fit and slices of half the distance agree (0.4 %; 6 % with abTEM 1.0.10).
    The uneven ones do not, and abTEM 1.1 then also
    makes the two halves of the cell differ, which are the same crystal 1.92 Å apart along the beam.
    """
    a, c = 5.431, 5.431 / np.sqrt(2)
    places = [(1 / 8, 0, 1 / 4), (3 / 8, 0, 3 / 4), (5 / 8, 1 / 2, 3 / 4), (7 / 8, 1 / 2, 1 / 4)]
    cell = Atoms("Si4", scaled_positions=places, cell=[a, c, c], pbc=True).repeat((1, 1, 13))
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(cell),
        np.eye(3),
        mode="stem",
        numerics=NumericalSettings(192, projection="infinite_exact"),
        probe=ProbeSettings(20, minimum_box_angstrom=7.5),
        scan=ScanSettings(c / 4, None, (Detector("ring", 70, 110),)),  # 6 x 4 points
    )

    def scan(slices):
        request = base.with_changes(numerics=NumericalSettings(192, slices, projection="infinite_exact"))
        return run_simulation(request).channels[0].array.astype(float), validate_request(request).warnings

    def change(image, other):
        return np.sqrt(np.mean((image - other) ** 2)) / other.mean()

    fitting, _ = scan(c / 2 * (1 + 1e-9))
    thin, quiet = scan(0.96)
    uneven, warned = scan(1.92)
    half = np.roll(fitting, (fitting.shape[0] // 2, fitting.shape[1] // 2), (0, 1))
    assert change(half, fitting) < 0.03 and change(thin, fitting) < 0.1 and change(uneven, fitting) > 0.15
    assert [w for w in warned if "layers" in w] and not [w for w in quiet if "layers" in w]
