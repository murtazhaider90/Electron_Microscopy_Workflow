"""The workbench against abTEM used directly, and against physics that needs no abTEM.

"Native" results below come from short scripts written only with abTEM's public
classes on atoms that this file turns itself. Any wrong unit, sign, plane or axis
in the workbench shows up as a difference.
"""

from dataclasses import replace
import json

import numpy as np
import pytest
from ase import Atoms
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
    WorkbenchError,
)
from abtem_ase_workbench.core.api import run_simulation, validate_request
from abtem_ase_workbench.core.engine import build_native, electron_wavelength, largest_angle

abtem = pytest.importorskip("abtem")
pytestmark = pytest.mark.slow
abtem.config.set({"diagnostics.progress_bar": False})

BOX, GRID, KV = 18.0, 192, 200.0
LENS = MicroscopeSettings(
    voltage_kv=KV,
    defocus_angstrom=120.0,
    cs_angstrom=2e5,
    c5_angstrom=3e6,
    astigmatism_angstrom=40.0,
    astigmatism_angle_deg=25.0,
    coma_angstrom=300.0,
    coma_angle_deg=-40.0,
    focal_spread_angstrom=30.0,
    angular_spread_mrad=0.4,
)


def particle():
    """Four elements without symmetry, in a box that allows the tilt used here."""
    atoms = Atoms("AuCuSiC", [[0, 0, 0], [2.7, 0.6, 1.1], [-1.4, 2.9, 0.4], [0.7, -2.1, 2.6]], cell=[BOX] * 3)
    atoms.center()
    return atoms


def tilted_axes():
    a, b = np.radians(23), np.radians(-31)
    rx = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])
    rz = np.array([[np.cos(b), -np.sin(b), 0], [np.sin(b), np.cos(b), 0], [0, 0, 1]])
    return rx @ rz


def request(**changes):
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(particle()),
        tilted_axes(),
        microscope=LENS,
        numerics=NumericalSettings(GRID),
        probe=ProbeSettings(15.0),
        tem=TemSettings(1e4, 7),
    )
    return base.with_changes(**changes)


def native_atoms():
    """Turned and centred without any workbench code."""
    atoms = particle()
    positions = atoms.positions @ tilted_axes()
    atoms.positions = positions - (positions.min(axis=0) + positions.max(axis=0)) / 2 + BOX / 2
    return atoms


def native_potential(atoms=None, **changes):
    atoms = native_atoms() if atoms is None else atoms
    settings = dict(gpts=GRID, slice_thickness=1, parametrization="lobato", projection="infinite", periodic=False)
    return abtem.Potential(atoms, **{**settings, **changes})


def to_middle(from_exit=False):
    """Distance from the middle of the atoms to the face where the beam enters or leaves."""
    return BOX / 2


def native_lens(**changes):
    settings = dict(
        energy=KV * 1e3,
        defocus=120.0 + to_middle(),
        Cs=2e5,
        C5=3e6,
        astigmatism=40.0,
        astigmatism_angle=np.radians(25),
        coma=300.0,
        coma_angle=np.radians(-40),
        focal_spread=30.0,
        angular_spread=0.4,
    )
    return abtem.CTF(**{**settings, **changes})


def native_probe(**changes):
    settings = dict(
        energy=KV * 1e3,
        semiangle_cutoff=15,
        defocus=120.0 + to_middle(),
        Cs=2e5,
        C5=3e6,
        astigmatism=40.0,
        astigmatism_angle=np.radians(25),
        coma=300.0,
        coma_angle=np.radians(-40),
    )
    return abtem.Probe(**{**settings, **changes})


def on_screen(measurement):
    """abTEM's [x, y] array as a picture: y up, x right."""
    return np.asarray(measurement.compute().array).T[::-1]


def same(ours, native, tolerance=2e-5):
    assert ours.shape == native.shape
    assert np.abs(ours - native).max() <= tolerance * np.abs(native).max()


# -- the same calculation, written twice -------------------------------------
def test_tem_image_equals_native_abtem():
    result = run_simulation(request())
    native = abtem.PlaneWave(energy=KV * 1e3).multislice(native_potential()).apply_ctf(native_lens()).intensity()
    same(result.named("No noise").array, on_screen(native))
    assert result.metadata["engine_defocus_angstrom"] == pytest.approx(120 + BOX / 2)


def test_noise_is_poisson_counts_of_the_native_intensity():
    result = run_simulation(request())
    counts, mean = result.named("Counts").array, result.named("No noise").array * 1e4 * np.prod(result.pixel_size)
    assert np.array_equal(counts, np.rint(counts))
    normalised = (counts - mean) / np.sqrt(mean)
    assert abs(normalised.mean()) < 0.02 and normalised.std() == pytest.approx(1, abs=0.02)
    low, high = counts.min(), counts.max()
    assert np.allclose(result.image, (counts - low) / (high - low), atol=1e-6)  # the picture is these counts


def test_diffraction_equals_native_abtem():
    result = run_simulation(request(mode="diffraction", diffraction=DiffractionSettings(block_direct_beam=True)))
    native = abtem.PlaneWave(energy=KV * 1e3).multislice(native_potential()).diffraction_patterns(max_angle="cutoff")
    ours = result.named("Intensity").array
    same(ours, on_screen(native))
    assert ours.max() > 0.9  # raw data keep the direct beam even when the picture hides it
    assert result.pixel_size == pytest.approx((1 / BOX, 1 / BOX))


def test_exit_wave_equals_native_abtem():
    result = run_simulation(request(mode="exit_wave"))
    native = np.asarray(abtem.PlaneWave(energy=KV * 1e3).multislice(native_potential()).compute().array)
    same(result.arrays["exit_wave"], native)
    same(result.named("Phase").array, np.angle(native).T[::-1])


def scan_settings(**changes):
    return ScanSettings(
        **{
            **dict(
                step_angstrom=1.0,
                region_angstrom=(1.0, -0.5, 5.0, 7.0),
                detectors=(Detector("ADF", 40.0, 85.0), Detector("BF", 0.0, 8.0)),
            ),
            **changes,
        }
    )


def native_scan():
    centre = np.array([BOX / 2 + 1.0, BOX / 2 - 0.5])
    # 5 x 7 pixels of 1 Å cover the area; the probe stands in the middle of each.
    return abtem.GridScan(start=tuple(centre - [2, 3]), end=tuple(centre + [2, 3]), gpts=(5, 7), endpoint=True)


def test_stem_equals_native_abtem():
    result = run_simulation(request(mode="stem", scan=scan_settings()))
    native = native_probe().scan(
        native_potential(), scan=native_scan(), detectors=[abtem.AnnularDetector(40, 85), abtem.AnnularDetector(0, 8)]
    )
    for channel, measured in zip(result.channels, native):
        same(channel.array, on_screen(measured))
    assert [c.name for c in result.channels] == ["ADF", "BF"]
    assert result.pixel_size == (1.0, 1.0)


def test_prism_without_interpolation_equals_multislice():
    from abtem_ase_workbench import backend

    if not backend.prism_is_reliable():  # abTEM 1.0.10 makes electrons out of nothing here
        probe = dict(energy=KV * 1e3, semiangle_cutoff=15.0)
        matrix = abtem.SMatrix(potential=native_potential(), interpolation=1, **probe)
        beam = matrix.scan(
            scan=native_scan(), detectors=abtem.AnnularDetector(0, 85), ctf=abtem.CTF(defocus=129, **probe)
        )
        assert np.asarray(beam.compute().array).mean() > 2  # fractions of the beam cannot exceed 1
        with pytest.raises(WorkbenchError, match="PRISM"):
            run_simulation(request(mode="stem", scan=scan_settings(prism_interpolation=1)))
        return
    exact, fast = (run_simulation(request(mode="stem", scan=scan_settings(prism_interpolation=p))) for p in (0, 1))
    for a, b in zip(exact.channels, fast.channels):
        same(b.array, a.array)  # 32-bit rounding; 1 % was allowed until 2.1, and 1e-6 was found


def test_cbed_equals_native_abtem():
    result = run_simulation(request(mode="cbed", probe=ProbeSettings(15.0, position_angstrom=(0.8, -1.3))))
    waves = native_probe(extent=BOX, gpts=GRID).build(abtem.CustomScan([(BOX / 2 + 0.8, BOX / 2 - 1.3)], squeeze=True))
    native = waves.multislice(native_potential()).diffraction_patterns(max_angle="cutoff")
    same(result.named("Pattern").array, on_screen(native))


def test_4dstem_equals_native_abtem_and_adds_up():
    result = run_simulation(request(mode="4dstem", scan=scan_settings(max_angle_mrad=40.0)))
    data = result.arrays["data_4d"]
    native = (
        native_probe()
        .scan(native_potential(), scan=native_scan(), detectors=abtem.PixelatedDetector(max_angle=40.0))
        .compute()
    )
    same(data, np.asarray(native.array))
    total = result.named("Virtual bright field").array + result.named("Virtual dark field").array
    assert np.allclose(total, data.sum(axis=(2, 3)).T[::-1], rtol=1e-5)
    ours = result.named("Centre of mass, right").array
    centre = np.asarray(native.center_of_mass(units="mrad").compute().array)
    weight = data.sum(axis=(2, 3))
    # abTEM does not divide by the recorded intensity, which is slightly below 1.
    assert np.allclose(ours, (centre.real / weight).T[::-1], atol=0.02 * np.abs(ours).max())


@pytest.mark.parametrize(
    "settings, engine",
    [
        ({"parametrization": "kirkland"}, {"parametrization": "kirkland"}),
        ({"parametrization": "peng"}, {"parametrization": "peng"}),
        ({"slice_thickness_angstrom": 0.5}, {"slice_thickness": 0.5}),
        ({"projection": "finite"}, {"projection": "finite"}),
    ],
)
def test_potential_choices_reach_the_engine(settings, engine):
    result = run_simulation(request(numerics=replace(NumericalSettings(GRID), **settings)))
    native = (
        abtem.PlaneWave(energy=KV * 1e3).multislice(native_potential(**engine)).apply_ctf(native_lens()).intensity()
    )
    same(result.named("No noise").array, on_screen(native))
    default = run_simulation(request())
    assert not np.allclose(result.named("No noise").array, default.named("No noise").array, rtol=1e-6)


def test_aperture_and_higher_aberrations_reach_the_engine():
    lens = replace(LENS, objective_aperture_mrad=12.0, higher_aberrations={"C23": 500.0, "phi23": 20.0, "C34": 4e4})
    result = run_simulation(request(microscope=lens))
    ctf = native_lens(semiangle_cutoff=12.0, C23=500.0, phi23=np.radians(20), C34=4e4)
    native = abtem.PlaneWave(energy=KV * 1e3).multislice(native_potential()).apply_ctf(ctf).intensity()
    same(result.named("No noise").array, on_screen(native))
    spectrum = np.abs(np.fft.fft2(result.named("No noise").array - 1))
    k = np.hypot(*np.meshgrid(*[np.fft.fftfreq(GRID, BOX / GRID)] * 2)) * electron_wavelength(KV) * 1e3
    assert spectrum[k > 26].max() < 1e-3 * spectrum.max()  # an image holds at most twice the aperture


def test_vibration_equals_native_frozen_phonons():
    thermal = ThermalSettings(4, {"Au": 0.05, "Cu": 0.1, "Si": 0.2, "C": 0.0}, 11)
    result = run_simulation(request(thermal=thermal))
    phonons = abtem.FrozenPhonons(native_atoms(), 4, {"Au": 0.05, "Cu": 0.1, "Si": 0.2, "C": 0.0}, seed=11)
    waves = abtem.PlaneWave(energy=KV * 1e3).multislice(native_potential(phonons))
    images = np.asarray(waves.apply_ctf(native_lens()).intensity().compute().array)
    assert images.shape[0] == 4
    same(result.named("No noise").array, images.mean(axis=0).T[::-1])


# -- physics that does not use abTEM's answer --------------------------------
def test_wavelength_is_the_published_one():
    # Reimer and Kohl, Transmission Electron Microscopy, relativistic values [pm].
    for kv, picometres in ((100, 3.701), (200, 2.508), (300, 1.969)):
        assert electron_wavelength(kv) * 100 == pytest.approx(picometres, abs=0.001)


def test_vibration_weakens_spots_by_the_debye_waller_factor():
    """One light layer: every spot must fall by exp(-(2 pi g u)^2), the rest is diffuse."""
    import published_experiments as lab

    sheet = lab.sheet().repeat((4, 4, 1))
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(sheet),
        np.eye(3),
        mode="diffraction",
        microscope=MicroscopeSettings(voltage_kv=80.0),
        numerics=NumericalSettings(256),
    )
    u, configurations = np.sqrt(lab.GRAPHENE_U2), 200
    still = run_simulation(base).named("Intensity").array
    moving = run_simulation(base.with_changes(thermal=ThermalSettings(configurations, u, 5)))
    pattern, step = moving.named("Intensity").array, moving.pixel_size
    rows, columns = np.indices(still.shape)
    g = np.hypot((columns - still.shape[1] // 2) * step[0], (rows - still.shape[0] // 2) * step[1])
    spots = (still > 1e-3 * np.sort(still.ravel())[-2]) & (g > 0.1) & (g < 1.8)
    diffuse = np.median(pattern[~spots & (g > 0.3) & (g < 1.8)])
    for low, high in ((0.3, 0.6), (0.7, 0.9), (0.9, 1.0), (1.2, 1.3)):
        ring = spots & (g > low) & (g < high)
        assert ring.any()
        found = (pattern[ring] - diffuse).sum() / still[ring].sum()
        expected = np.exp(-((2 * np.pi * u * g[ring][0]) ** 2))
        assert found == pytest.approx(expected, abs=0.02)
    assert diffuse > 0 and pattern.sum() == pytest.approx(still.sum(), rel=1e-3)  # nothing is lost


def test_probe_comes_to_its_focus_where_the_settings_say():
    """Propagate the probe through empty space with a Fresnel propagator written here."""
    for defocus in (0.0, 60.0, -40.0):
        run = build_native(request(mode="cbed", microscope=MicroscopeSettings(voltage_kv=KV, defocus_angstrom=defocus)))
        wave = np.fft.fft2(np.asarray(run.wave.build((BOX / 2, BOX / 2)).compute().array))
        k2 = np.add.outer(*[np.fft.fftfreq(GRID, BOX / GRID) ** 2] * 2)
        depths = np.arange(0, 121, 1.0)
        peak = [
            np.abs(np.fft.ifft2(wave * np.exp(-1j * np.pi * electron_wavelength(KV) * k2 * z))).max() for z in depths
        ]
        middle = BOX / 2
        if middle + defocus >= 0:
            assert depths[int(np.argmax(peak))] == pytest.approx(middle + defocus, abs=2.0)
        else:  # focused before the specimen: the probe only spreads
            assert np.argmax(peak) == 0


def test_positive_beam_tilt_sends_electrons_to_the_right():
    """Beam tilt against really turning the specimen by the same angle."""
    column = Atoms("Au2", [[12, 12, 2], [12, 12, 102]], cell=[24, 24, 106])
    column.center()
    angle = 0.02
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(column),
        np.eye(3),
        numerics=NumericalSettings(256),
        microscope=MicroscopeSettings(voltage_kv=KV),
    )

    def likeness(a, b):
        a, b = (np.fft.fft2(x - x.mean()) for x in (a, b))
        peak = np.fft.ifft2(a * b.conj()).real.max() * a.size
        return peak / np.sqrt((abs(a) ** 2).sum() * (abs(b) ** 2).sum())

    c, s = np.cos(angle), np.sin(angle)
    right, up = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]]), np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
    assert (np.array([0, 0, 1.0]) @ right)[0] < 0  # turned like this, deeper atoms move left ...
    assert right[0, 2] > 0  # ... because the beam axis now points to the right
    for field, axes in (("beam_tilt_right_mrad", right), ("beam_tilt_up_mrad", up)):
        tilted = run_simulation(base.with_changes(microscope=MicroscopeSettings(voltage_kv=KV, **{field: 1e3 * angle})))
        scores = [
            likeness(
                tilted.named("No noise").array, run_simulation(base.with_changes(view_axes=a)).named("No noise").array
            )
            for a in (axes, axes.T)
        ]
        assert scores[0] > 0.9 and scores[1] < 0.6


def test_electrons_are_deflected_towards_an_atom():
    atom = Atoms("Au", [[8, 8, 4]], cell=[16, 16, 8])
    scan = ScanSettings(0.5, (0, 0, 3, 3), (Detector("DPC", 0, 30, "quadrant"),), max_angle_mrad=30.0)
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(atom),
        np.eye(3),
        numerics=NumericalSettings(256),
        probe=ProbeSettings(10.0),
        scan=scan,
    )
    for mode, right, up in (
        ("stem", "DPC right − left", "DPC top − bottom"),
        ("4dstem", "Centre of mass, right", "Centre of mass, up"),
    ):
        result = run_simulation(base.with_changes(mode=mode))
        a, b = result.named(right).array, result.named(up).array
        assert np.all(a[2:4, :3] > 0) and np.all(a[2:4, 3:] < 0)  # probe left of the atom: pushed right
        assert np.all(b[:3, 2:4] < 0) and np.all(b[3:, 2:4] > 0)  # probe above the atom: pushed down


def test_scan_shows_atoms_where_the_viewer_does():
    atoms = Atoms("AuC", [[5, 10, 4], [11, 6, 4]], cell=[16, 16, 8])
    scan = ScanSettings(0.4, (0, 0, 16, 16), (Detector("ADF", 40, 90),))
    result = run_simulation(
        SimulationRequest(
            SpecimenSnapshot.from_atoms(atoms),
            np.eye(3),
            mode="stem",
            scan=scan,
            numerics=NumericalSettings(192),
            probe=ProbeSettings(20.0),
        )
    )
    row, column = np.unravel_index(result.channels[0].array.argmax(), result.channels[0].array.shape)
    # The two atoms are centred in the box: gold at (-3, +2) from the middle.
    # The brightest pixel, drawn 0.4 Å wide, must cover it: its middle is at most 0.2 Å away.
    assert (column + 0.5) * 0.4 - 8 == pytest.approx(-3, abs=0.2 + 1e-9)
    assert (result.channels[0].array.shape[0] - row - 0.5) * 0.4 - 8 == pytest.approx(2, abs=0.2 + 1e-9)


def test_detectors_beyond_the_calculated_angles_are_refused():
    """abTEM accepts these although its filter has already removed the electrons."""
    limit = largest_angle(KV, BOX / GRID)
    assert limit == pytest.approx(min(native_probe(extent=BOX, gpts=GRID).build((9, 9)).cutoff_angles), rel=0.02)
    pattern = np.asarray(
        native_probe(extent=BOX, gpts=GRID)
        .build((9, 9))
        .multislice(native_potential())
        .diffraction_patterns(max_angle="full")
        .compute()
        .array
    )
    k = np.hypot(*np.meshgrid(*[(np.arange(n) - n // 2) / BOX for n in pattern.shape], indexing="ij"))
    angle = k * electron_wavelength(KV) * 1e3
    assert pattern[angle > 1.03 * limit].sum() < 1e-9  # nothing there to detect
    with pytest.raises(WorkbenchError) as caught:
        run_simulation(request(mode="stem", scan=scan_settings(detectors=(Detector("HAADF", 80, 1.2 * limit),))))
    assert caught.value.code == "detector_too_wide" and "grid points" in caught.value.action


def test_repeating_the_probe_box_changes_nothing():
    """Two box sizes of the same crystal, same pixel size."""
    silicon = SpecimenSnapshot.from_atoms(bulk("Si", cubic=True))
    scan = ScanSettings(1.4, None, (Detector("ADF", 40, 70),))
    images = []
    for repeats in (4, 6):
        base = SimulationRequest(
            silicon,
            np.eye(3),
            mode="stem",
            scan=scan,
            numerics=NumericalSettings(48 * repeats),
            probe=ProbeSettings(20.0, minimum_box_angstrom=5.43 * repeats - 0.1),
        )
        result = run_simulation(base)
        assert result.metadata["preparation"]["probe_box_repeats_xy"] == [repeats, repeats]
        images.append(result.channels[0].array)
    same(images[1], images[0], 0.02)


def test_thickness_series_equals_separate_thinner_crystals():
    """The plane inside a thick crystal is the exit face of a thin one."""
    unit = bulk("Si", cubic=True)
    base = SimulationRequest(
        SpecimenSnapshot.from_atoms(unit.repeat((1, 1, 6))),
        np.eye(3),
        mode="diffraction",
        numerics=NumericalSettings(96),
        microscope=MicroscopeSettings(voltage_kv=KV),
    )
    series = run_simulation(base.with_changes(thickness_step_angstrom=1.0))
    depths = np.array(series.metadata["thicknesses_angstrom"])
    for cells in (2, 4):
        thin = run_simulation(base.with_changes(specimen=SpecimenSnapshot.from_atoms(unit.repeat((1, 1, cells)))))
        # Compare just before the first atomic layer of the next cell.
        wanted = cells * 5.43 - 0.6
        depth = depths[np.argmin(np.abs(depths - wanted))]
        channel = next(c for c in series.channels if c.name == f"Intensity, {depth:.1f} Å")
        same(channel.array, thin.named("Intensity").array, 5e-3)


def test_focus_average_agrees_with_the_envelope_for_a_weak_object():
    """They must agree where the quasi-coherent approximation holds, and differ where it does not."""
    difference = {}
    for name, atoms in {
        "weak": Atoms("C", [[9, 9, 9]], cell=[BOX] * 3),
        "strong": Atoms("Au6", [[9, 9, z] for z in range(2, 14, 2)], cell=[BOX] * 3),
    }.items():
        base = SimulationRequest(
            SpecimenSnapshot.from_atoms(atoms),
            np.eye(3),
            numerics=NumericalSettings(128),
            microscope=MicroscopeSettings(voltage_kv=KV, defocus_angstrom=300, focal_spread_angstrom=80),
        )
        envelope, average = (
            run_simulation(base.with_changes(numerics=NumericalSettings(128, focal_samples=n))).named("No noise").array
            for n in (0, 31)
        )
        difference[name] = np.abs(envelope - average).max() / np.abs(average - 1).max()
    assert difference["weak"] < 0.005 and difference["strong"] > 5 * difference["weak"]


# -- records ------------------------------------------------------------------
def test_every_new_setting_survives_storage(tmp_path):
    from abtem_ase_workbench.application.project_store import (
        ProjectState,
        load_project,
        load_request,
        save_project,
        save_request,
    )

    original = request(
        mode="4dstem",
        thermal=ThermalSettings(2, {"Au": 0.1, "Cu": 0.1, "Si": 0.1, "C": 0.1}, 3),
        microscope=replace(LENS, higher_aberrations={"C23": 10.0, "phi23": 5.0}, beam_tilt_up_mrad=1.0),
        numerics=NumericalSettings(96, 2.0, "kirkland", "infinite", 0),
        probe=ProbeSettings(12.0, 0.5, (1.0, 2.0), 10.0),
        scan=scan_settings(step_angstrom=2.5, max_angle_mrad=20.0),
    )
    loaded = load_request(save_request(original, tmp_path / "run.emwrun"))
    assert json.dumps(loaded.to_dict()) == json.dumps(original.to_dict())
    result = run_simulation(original).showing("Average pattern")
    again = load_project(save_project(ProjectState(original, [result]), tmp_path / "p.emw")).results[0]
    assert np.array_equal(again.arrays["data_4d"], result.arrays["data_4d"])
    assert again.channel == "Average pattern" and again.unit == "1/Å" and again.pixel_size == result.pixel_size
    assert np.array_equal(again.image, result.image)
    repeated = run_simulation(again.request)
    assert np.array_equal(repeated.arrays["data_4d"], result.arrays["data_4d"])  # replay is exact


def test_records_from_version_2_0_still_load():
    data = json.loads(json.dumps(request().to_dict()))
    data["schema"] = 1
    for name in ("thermal", "probe", "scan", "thickness_step_angstrom"):
        del data[name]
    for name in ("objective_aperture_mrad", "beam_tilt_right_mrad", "beam_tilt_up_mrad", "higher_aberrations"):
        del data["microscope"][name]
    data["numerics"] = {"grid_points": GRID}
    old = SimulationRequest.from_dict(data, SpecimenSnapshot.from_atoms(particle()))
    assert old.thermal == ThermalSettings() and old.numerics == NumericalSettings(GRID)


@pytest.mark.parametrize(
    "changes, code",
    [
        ({"mode": "exit_wave", "thermal": ThermalSettings(4)}, "phase_of_average"),
        ({"mode": "stem", "thickness_step_angstrom": 5.0}, "bad_thickness"),
        (
            {
                "mode": "stem",
                "scan": ScanSettings(prism_interpolation=1),
                "microscope": MicroscopeSettings(beam_tilt_right_mrad=1.0),
            },
            "prism_tilt",
        ),
        ({"mode": "stem", "scan": ScanSettings(detectors=())}, "bad_detectors"),
        ({"mode": "stem", "scan": ScanSettings(detectors=(Detector("A", 50, 20),))}, "bad_detectors"),
        ({"mode": "cbed", "probe": ProbeSettings(0.0)}, "bad_probe"),
        ({"numerics": NumericalSettings(128, slice_thickness_angstrom=0.0)}, "bad_slices"),
        ({"numerics": NumericalSettings(128, parametrization="invented")}, "bad_potential"),
        ({"thermal": ThermalSettings(4, -1.0)}, "bad_vibration"),
        ({"microscope": MicroscopeSettings(higher_aberrations={"C99": 1.0})}, "bad_microscope"),
    ],
)
def test_impossible_settings_are_explained(changes, code, monkeypatch):
    monkeypatch.setattr("abtem_ase_workbench.backend.prism_is_reliable", lambda: True)
    assert code in [e.code for e in validate_request(request(**changes)).errors]


def test_missing_vibration_amplitude_is_an_error():
    incomplete = request(thermal=ThermalSettings(2, {"Au": 0.1}))
    with pytest.raises(WorkbenchError, match="for every element"):
        run_simulation(incomplete)
    with pytest.raises(ValueError, match="No vibration amplitude"):  # scripts can reach the engine layer directly
        build_native(incomplete)


# -- the box given to the engine ----------------------------------------------
def surroundings(atoms, reach=5.0):
    """For every element: the sorted neighbour distances of its atoms, one row per atom."""
    from ase.neighborlist import neighbor_list

    i, d = neighbor_list("id", atoms, reach)
    return {
        symbol: [np.sort(d[i == k]) for k in np.flatnonzero(atoms.symbols == symbol)]
        for symbol in sorted(set(atoms.symbols))
    }


def largest_change(one, many):
    out = 0.0
    for symbol, rows in many.items():
        for row in rows:
            if len(row) != len(one[symbol][0]):
                return np.inf
            out = max(out, np.abs(row - one[symbol][0]).max())
    return out


def test_supercell_keeps_every_distance_where_abtem_would_move_atoms():
    """abTEM 1.1.0 pulls atoms within 0.01 Å of a face onto it while making a rectangular cell."""
    from abtem_ase_workbench import backend

    cell = np.array([[3.2, 0, 0], [-1.6, 1.6 * np.sqrt(3), 0], [0, 0, 5.2]])
    atoms = Atoms(
        "AuCSi", scaled_positions=[[0.0022, 0.0, 0.0], [0.31, 0.62, 0.41], [0.7, 0.2, 0.9985]], cell=cell, pbc=True
    )
    potential, record = backend._prepare_potential(atoms, 48)
    prepared = potential.get_transformed_atoms()
    assert record["method"] == "exact_integer_supercell" and len(prepared) % 3 == 0
    assert largest_change(surroundings(atoms), surroundings(prepared)) < 1e-9
    moved = abtem.orthogonalize_cell(atoms.copy(), allow_transform=False)
    if abtem.__version__.startswith("1.1"):
        assert largest_change(surroundings(atoms), surroundings(moved)) > 1e-3  # the reason for this test


@pytest.mark.parametrize(
    "uvw", [(0, 0, 1), (1, 1, 0), (1, 1, 1), (1, 1, 2), (1, 2, 3), (1, 3, 4), (0, 1, 3), (1, 2, 5)]
)
def test_cubic_zone_axes_get_an_exact_box(uvw):
    from abtem_ase_workbench import backend
    from abtem_ase_workbench.core.specimen_tools import zone_axis_view

    silicon = bulk("Si", cubic=True)
    turned = backend.apply_view_rotation(silicon, zone_axis_view(uvw, silicon.cell.array))
    potential, record = backend._prepare_potential(turned, 32)
    prepared = potential.get_transformed_atoms()
    assert len(prepared) / prepared.get_volume() == pytest.approx(8 / silicon.get_volume(), rel=1e-9)
    from ase.neighborlist import neighbor_list

    counts = np.bincount(neighbor_list("i", prepared, 2.4), minlength=len(prepared))
    assert np.all(counts == 4)  # every silicon atom still has its four neighbours


def test_centred_lattice_is_rolled_so_that_it_can_repeat():
    """The shortest horizontal vector has no rectangular partner here; another one has."""
    from abtem_ase_workbench import backend
    from abtem_ase_workbench.core.specimen_tools import zone_axis_view

    a, c = 4.0, 5.0
    tin = Atoms("Sn", cell=[[-a / 2, a / 2, c / 2], [a / 2, -a / 2, c / 2], [a / 2, a / 2, -c / 2]], pbc=True)
    uvw = np.rint(np.array([a, a, 0]) @ np.linalg.inv(tin.cell.array)).astype(int)
    axes = zone_axis_view(uvw, tin.cell.array)
    assert np.allclose(axes[:, 2], np.array([1, 1, 0]) / np.sqrt(2))
    _, record = backend._prepare_potential(backend.apply_view_rotation(tin, axes), 32)
    assert record["prepared_atom_count"] == 4


@pytest.mark.slow
@pytest.mark.parametrize("name", ["particle", "crystal", "sheet"])
def test_scan_area_and_probe_are_placed_on_the_chosen_atom(name):
    """Coordinates count from the middle of the specimen on screen, whatever box and repeats are used."""
    from abtem_ase_workbench.core.specimen_tools import zone_axis_view

    if name == "particle":
        atoms = Atoms("CCAuC", positions=[[2, 3, 9], [9, 4, 4], [7, 8.5, 6], [3, 9, 3]], cell=[16, 16, 16])
        axes = np.array([[0.36, 0.48, -0.8], [-0.8, 0.6, 0.0], [0.48, 0.64, 0.6]])
    elif name == "crystal":  # a zone axis whose exact box holds several cells
        atoms = Atoms(
            "AuCC", scaled_positions=[[0.13, 0.27, 0.4], [0.6, 0.7, 0.9], [0.9, 0.5, 0.2]], cell=[6, 6, 4], pbc=True
        )
        axes = zone_axis_view([1, 1, 0], atoms.cell)
    else:
        atoms = Atoms(
            "CAuC",
            positions=[[0.5, 0.4, 5], [3.1, 2.2, 5], [1.0, 3.9, 5]],
            cell=[[5, 0, 0], [-2.5, 5 * 0.75**0.5, 0], [0, 0, 10]],
            pbc=(True, True, False),
        )
        axes = np.eye(3)
    seen = (atoms.positions @ axes)[:, :2]
    place = seen[atoms.numbers == 79][0] - (seen.min(axis=0) + seen.max(axis=0)) / 2
    common = dict(
        specimen=SpecimenSnapshot.from_atoms(atoms),
        view_axes=axes,
        numerics=NumericalSettings(256),
        probe=ProbeSettings(25.0, position_angstrom=tuple(place), minimum_box_angstrom=11),
    )
    scan = ScanSettings(0.25, (*place, 2.25, 2.25), (Detector("ring", 40, 90),))
    image = run_simulation(SimulationRequest(mode="stem", scan=scan, **common)).channels[0].array
    assert image.shape == (9, 9)
    assert np.unravel_index(image.argmax(), image.shape) == (4, 4)  # the middle of the area

    # Exactly on the atom the pattern has no preferred side; beside it, it has.
    def lopsided(**changes):
        probe = replace(common["probe"], **changes)
        pattern = run_simulation(SimulationRequest(mode="cbed", **{**common, "probe": probe})).channels[0].array
        middle = pattern.shape[1] // 2
        x = np.arange(pattern.shape[1]) - middle
        return abs((pattern * x).sum() / (pattern * np.abs(x)).sum())

    assert lopsided() < 0.2 * lopsided(position_angstrom=(place[0] + 0.3, place[1]))


@pytest.mark.slow
def test_thickness_series_keeps_the_requested_step():
    """abTEM may use thinner slices than asked for; the planes must still lie near multiples of the step."""
    silicon = bulk("Si", "diamond", a=5.431, cubic=True).repeat((1, 1, 8))
    for step in (20.0, 7.0):
        result = run_simulation(
            SimulationRequest(
                SpecimenSnapshot.from_atoms(silicon),
                np.eye(3),
                mode="diffraction",
                numerics=NumericalSettings(64),
                thickness_step_angstrom=step,
            )
        )
        found = result.metadata["thicknesses_angstrom"]
        whole = 8 * 5.431
        expected = [step * n for n in range(1, int(np.ceil(whole / step)))] + [whole]
        assert np.allclose(found, expected, atol=0.51) and found[-1] == pytest.approx(whole)


@pytest.mark.slow
@pytest.mark.parametrize("grid", [512, 1024])
def test_loss_between_grid_points_is_what_the_warning_says(grid):
    import abtem

    from abtem_ase_workbench.core.engine import placement_loss

    signal = []
    for shift in (0.0, 0.5):
        at = (7.5 + shift * 15 / grid,) * 2
        potential = abtem.Potential(Atoms("C", [[*at, 3]], cell=[15, 15, 6]), gpts=grid, slice_thickness=1)
        probe = abtem.Probe(energy=200e3, semiangle_cutoff=20)
        probe.grid.match(potential)
        found = probe.scan(potential, scan=abtem.CustomScan([at]), detectors=abtem.AnnularDetector(100, 104)).compute()
        signal.append(float(np.ravel(found.array)[0]))
    assert 1 - signal[1] / signal[0] == pytest.approx(placement_loss(200, 15 / grid, 100), rel=0.15)


def test_probe_warnings():
    def warnings(**changes):
        report = validate_request(request(mode="stem", **changes))
        return " ".join(report.warnings)

    coarse = ScanSettings(detectors=(Detector("HAADF", 80, 100),))
    assert "between grid points" in warnings(scan=coarse, numerics=NumericalSettings(256))
    assert "between grid points" not in warnings(scan=coarse, numerics=NumericalSettings(2048))
    assert "ring detectors only" in warnings(
        scan=ScanSettings(detectors=(Detector("q", 0, 20, "quadrant"),), dose_per_angstrom2=1e4)
    )
    peng = NumericalSettings(1024, parametrization="peng")
    assert "Peng" in warnings(numerics=peng) and "Peng" not in warnings()
    assert "Peng" not in warnings(numerics=peng, scan=ScanSettings(detectors=(Detector("ADF", 30, 80),)))
    assert "thin slices" in warnings(numerics=NumericalSettings(projection="finite"))
    assert "thin slices" not in warnings(numerics=NumericalSettings(projection="finite", slice_thickness_angstrom=0.25))


@pytest.mark.slow
def test_prism_interpolation_keeps_room_for_the_probe(monkeypatch):
    crystal = SpecimenSnapshot.from_atoms(bulk("Si", "diamond", a=5.431, cubic=True))
    for factor, repeats in ((0, 2), (1, 2), (2, 4)):
        run = build_native(
            SimulationRequest(
                crystal,
                np.eye(3),
                mode="stem",
                numerics=NumericalSettings(128),
                probe=ProbeSettings(20, minimum_box_angstrom=10),
                scan=ScanSettings(prism_interpolation=factor),
            )
        )
        assert run.preparation["probe_box_repeats_xy"] == [repeats, repeats]


@pytest.mark.slow
@pytest.mark.parametrize("element", ["C", "Sr", "Au"])
def test_atom_tables_agree_where_the_program_says_so(element):
    import abtem

    from abtem_ase_workbench.core.api import PENG_LIMIT

    amplitude = {}
    for table in ("lobato", "kirkland", "peng"):
        potential = (
            abtem.Potential(
                Atoms(element, [[7.5, 7.5, 3]], cell=[15, 15, 6]), gpts=512, slice_thickness=1, parametrization=table
            )
            .build()
            .compute()
        )
        amplitude[table] = np.abs(np.fft.fft2(potential.array.sum(axis=0)))[1:90, 0]  # up to 6 1/Å
    k = np.arange(1, 90) / 15
    assert np.allclose(amplitude["kirkland"] / amplitude["lobato"], 1, atol=0.03)
    ratio = amplitude["peng"] / amplitude["lobato"]
    assert np.allclose(ratio[k < PENG_LIMIT], 1, atol=0.04)
    assert np.abs(ratio[k > PENG_LIMIT] - 1).max() > 0.04  # the warning is needed
