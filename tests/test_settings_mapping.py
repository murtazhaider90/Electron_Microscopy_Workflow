"""Every setting: stored without loss, listed in the mapping page, and found again in abTEM's objects."""

from dataclasses import fields, is_dataclass
import json
import math
from pathlib import Path
import re

from ase import Atoms
from ase.constraints import FixAtoms, FixedPlane
from hypothesis import HealthCheck, assume, given, settings
from hypothesis import strategies as st
import numpy as np
import pytest

from abtem_ase_workbench import backend
from abtem_ase_workbench.application.project_store import load_request, save_request
from abtem_ase_workbench.core import (
    Detector,
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    OccupancySettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SpecimenSnapshot,
    TemSettings,
    ThermalSettings,
)
from abtem_ase_workbench.core.api import validate_request
from abtem_ase_workbench.core.engine import build_native, options_from
from abtem_ase_workbench.core.models import HIGHER_ABERRATIONS, PARAMETRIZATIONS

PAGE = Path(__file__).resolve().parents[1] / "docs" / "capabilities" / "SETTINGS_TO_ENGINE.md"
NOT_PHYSICS = {"mode", "purpose", "label", "provenance", "request_id"}
quick = settings(deadline=None, max_examples=40, suppress_health_check=[HealthCheck.too_slow])


def number(low, high):
    return st.floats(low, high, allow_nan=False)


def optional(strategy):
    return st.one_of(st.none(), strategy)


@st.composite
def structures(draw):
    """A few atoms with tags, moments, identities, fixed atoms, a plane, and any boundaries."""
    count = draw(st.integers(2, 5))
    rng = np.random.default_rng(draw(st.integers(0, 10_000)))
    atoms = Atoms(
        rng.choice([6, 8, 14, 29, 79], count),
        rng.uniform(4, 10, (count, 3)),
        cell=rng.uniform(13, 15, 3),
        pbc=draw(st.sampled_from([False, True, (True, True, False)])),
    )
    atoms.set_tags(rng.integers(0, 9, count))
    atoms.set_array("identity", rng.permutation(1000)[:count])
    atoms.set_initial_magnetic_moments(rng.normal(size=count))
    atoms.info["note"] = draw(st.text(max_size=8))
    atoms.set_constraint([FixAtoms([0]), FixedPlane([1], [1, 2, 3])])
    return atoms


microscopes = st.builds(
    MicroscopeSettings,
    voltage_kv=number(30, 1000),
    defocus_angstrom=number(-1e4, 1e4),
    cs_angstrom=number(-1e7, 1e7),
    c5_angstrom=number(-1e8, 1e8),
    astigmatism_angstrom=number(-100, 100),
    astigmatism_angle_deg=number(-180, 180),
    coma_angstrom=number(-1e3, 1e3),
    coma_angle_deg=number(-180, 180),
    focal_spread_angstrom=number(0, 100),
    angular_spread_mrad=number(0, 2),
    objective_aperture_mrad=optional(number(1, 40)),
    beam_tilt_right_mrad=number(-20, 20),
    beam_tilt_up_mrad=number(-20, 20),
    higher_aberrations=st.dictionaries(st.sampled_from(HIGHER_ABERRATIONS), number(-1e3, 1e3)),
)
numerics = st.builds(
    NumericalSettings,
    grid_points=st.integers(48, 96),
    slice_thickness_angstrom=number(0.5, 4),
    parametrization=st.sampled_from(PARAMETRIZATIONS),
    projection=st.sampled_from(["infinite", "infinite_exact", "finite"]),
    focal_samples=st.sampled_from([0, 3, 11]),
)
detectors = st.lists(
    st.builds(
        Detector, st.just("d"), number(0, 10), optional(number(11, 40)), st.sampled_from(["annular", "quadrant"])
    ),
    min_size=1,
    max_size=3,
).map(tuple)


@st.composite
def requests(draw, modes=("tem", "diffraction", "stem", "cbed", "4dstem", "exit_wave")):
    turn, _ = np.linalg.qr(np.random.default_rng(draw(st.integers(0, 999))).normal(size=(3, 3)))
    atoms = draw(structures())
    return SimulationRequest(
        SpecimenSnapshot.from_atoms(atoms),
        turn * np.sign(np.linalg.det(turn)),
        mode=draw(st.sampled_from(modes)),
        microscope=draw(microscopes),
        numerics=draw(numerics),
        tem=TemSettings(draw(number(1, 1e6)), draw(st.integers(0, 99))),
        diffraction=DiffractionSettings(draw(optional(number(5, 40))), draw(st.booleans()), draw(st.booleans())),
        thermal=ThermalSettings(draw(st.integers(0, 3)), draw(number(0, 0.2)), draw(st.integers(0, 99))),
        occupancy=OccupancySettings(draw(st.integers(0, 3)), draw(st.integers(0, 99))),
        probe=ProbeSettings(
            draw(number(1, 40)), draw(number(0, 2)), (draw(number(-3, 3)), draw(number(-3, 3))), draw(number(5, 30))
        ),
        scan=ScanSettings(
            draw(optional(number(0.1, 3))),
            draw(optional(st.tuples(number(-3, 3), number(-3, 3), number(0.5, 5), number(0.5, 5)))),
            draw(detectors),
            draw(optional(number(1, 1e6))),
            draw(st.integers(0, 99)),
            draw(st.integers(0, 4)),
            draw(optional(number(5, 40))),
        ),
        thickness_step_angstrom=draw(optional(number(1, 9))),
    )


def leaves():
    """``section.field`` of every setting in a request."""
    found = set()
    example = SimulationRequest(SpecimenSnapshot.from_atoms(Atoms("H", cell=[9, 9, 9])), np.eye(3))
    for item in fields(SimulationRequest):
        value = getattr(example, item.name)
        if is_dataclass(value) and item.name != "specimen":
            found |= {f"{item.name}.{inner.name}" for inner in fields(value)}
        else:
            found.add(item.name)
    return found - NOT_PHYSICS


def test_the_page_lists_every_setting_once():
    rows = re.findall(r"^\| `([a-z_.]+[a-z0-9_]*)` \|", PAGE.read_text(encoding="utf-8"), re.MULTILINE)
    assert len(rows) == len(set(rows))
    assert set(rows) == leaves()


@quick
@given(request=requests())
def test_requests_survive_text_and_file(request, tmp_path_factory):
    text = json.loads(json.dumps(request.to_dict()))
    again = SimulationRequest.from_dict(text, request.specimen)
    assert again.settings_dict() == request.settings_dict() and np.array_equal(again.view_axes, request.view_axes)
    stored = load_request(save_request(request, tmp_path_factory.mktemp("r") / "r.emwrun"))
    assert stored.settings_dict() == request.settings_dict()
    assert stored.view_axes.tobytes() == request.view_axes.tobytes()  # not one bit is lost
    assert stored.specimen.content_key == request.specimen.content_key
    before, after = request.specimen.to_atoms(), stored.specimen.to_atoms()
    assert before.arrays.keys() == after.arrays.keys()
    assert [type(c) for c in after.constraints] == [FixAtoms, FixedPlane]


@quick
@given(request=requests(("tem",)))
def test_values_that_the_image_path_receives(request):
    kwargs, options, m = request.to_backend_kwargs(), options_from(request), request.microscope
    assert kwargs["voltage"] == m.voltage_kv * 1e3 and kwargs["wave_resolution"] == request.numerics.grid_points
    assert (kwargs["defocus"], kwargs["Cs"], kwargs["C5"]) == (m.defocus_angstrom, m.cs_angstrom, m.c5_angstrom)
    assert kwargs["astigmatism_angle"] == pytest.approx(m.astigmatism_angle_deg * math.pi / 180)
    assert kwargs["coma_angle"] == pytest.approx(m.coma_angle_deg * math.pi / 180)
    assert backend.angular_spread_to_engine(kwargs["angular_spread"]) == pytest.approx(m.angular_spread_mrad)
    assert options.aperture == m.objective_aperture_mrad
    for name, value in m.higher_aberrations.items():
        assert options.aberrations[name] == pytest.approx(value * math.pi / 180 if name[0] == "p" else value)


@pytest.mark.slow
@settings(deadline=None, max_examples=25, suppress_health_check=[HealthCheck.too_slow])
@given(request=requests(("stem", "cbed", "4dstem")))
def test_values_inside_abtems_objects(request):
    # A freely turned crystal has no exact box, and an exit through the faces is refused: look along [001].
    request = request.with_changes(
        view_axes=np.eye(3), occupancy=OccupancySettings(), scan=ScanSettings(), thickness_step_angstrom=None
    )
    assume(not validate_request(request).errors)
    native = build_native(request)
    m, n, probe, potential = request.microscope, request.numerics, native.wave, native.potential
    box = potential.get_transformed_atoms()
    middle = np.mean([box.positions[:, 2].min(), box.positions[:, 2].max()])
    assert probe.energy == pytest.approx(m.voltage_kv * 1e3)
    assert probe.semiangle_cutoff == pytest.approx(request.probe.semiangle_mrad)
    assert (probe.tilt.tilt_x, probe.tilt.tilt_y) == (m.beam_tilt_right_mrad, m.beam_tilt_up_mrad)
    lens = probe.aberrations.aberration_coefficients
    expected = {
        "C10": -(m.defocus_angstrom + middle),
        "C30": m.cs_angstrom,
        "C50": m.c5_angstrom,
        "C12": m.astigmatism_angstrom,
        "phi12": np.radians(m.astigmatism_angle_deg),
        "C21": m.coma_angstrom,
        "phi21": np.radians(m.coma_angle_deg),
        **{k: np.radians(v) if k[0] == "p" else v for k, v in m.higher_aberrations.items()},
    }
    for name, value in lens.items():
        assert value == pytest.approx(expected.get(name, 0.0), abs=1e-9), name
    assert potential.gpts == (n.grid_points,) * 2 and probe.gpts == potential.gpts
    assert max(potential.slice_thickness) <= n.slice_thickness_angstrom + 1e-9
    assert potential.integrator.finite == (n.projection == "finite")
    assert (type(potential.integrator).__name__ == "ExactPlacementIntegrals") == (n.projection == "infinite_exact")
    assert type(potential.integrator.parametrization).__name__.lower().startswith(n.parametrization)
    phonons = potential.frozen_phonons
    if request.thermal.configurations:
        assert phonons.num_configs == request.thermal.configurations
        sigmas = phonons.sigmas  # one number per element and direction
        sigmas = np.concatenate([np.ravel(v) for v in sigmas.values()]) if isinstance(sigmas, dict) else sigmas
        assert np.allclose(sigmas, request.thermal.rms_displacement_angstrom)


@quick
@given(atoms=structures(), seed=st.integers(0, 999))
def test_every_atom_keeps_its_identity_up_to_the_engine(atoms, seed):
    """Tags, own arrays and the pairing of element and place, through snapshot, turn and supercell."""
    if atoms.pbc.any():
        axes = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1.0]])
    else:
        axes, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
        axes *= np.sign(np.linalg.det(axes))
    request = SimulationRequest(SpecimenSnapshot.from_atoms(atoms), axes)
    atoms_again = request.specimen.to_atoms()
    turned = backend.apply_view_rotation(atoms_again, request.view_axes, recenter=False)
    assert np.array_equal(turned.pbc, atoms.pbc)
    assert all(np.array_equal(turned.arrays[k], v) for k, v in atoms.arrays.items() if k != "positions")
    # Written out for one atom at a time; only 64-bit rounding is allowed.
    for place, was in zip(turned.positions, atoms.positions):
        assert np.allclose(place, [sum(was[i] * axes[i, j] for i in range(3)) for j in range(3)], atol=1e-12)
    if atoms.pbc.all():
        cell = turned.cell.array
        matrix = backend.rectangular_supercell(cell, turned.pbc) @ np.diag([2, 1, 1])
        big = backend._exact_supercell(turned, matrix)
        assert len(big) == 2 * len(atoms)
        for number, place, identity in zip(big.numbers, big.positions, big.arrays["identity"]):
            source = np.flatnonzero(turned.arrays["identity"] == identity)
            assert len(source) == 1 and turned.numbers[source[0]] == number
            steps = (place - turned.positions[source[0]]) @ np.linalg.inv(cell)
            assert np.allclose(steps, np.rint(steps), atol=1e-9)


@pytest.mark.parametrize("page", ["ABTEM", "ASE"])
def test_capability_tables_are_complete_and_modest(page):
    """Every feature has a class, and nothing counts as tested whose own row says that it was not."""
    text = (PAGE.parent / f"{page}_CAPABILITIES.md").read_text(encoding="utf-8")
    seen = 0
    for table in re.split(r"\n\s*\n", text):
        lines = [line for line in table.splitlines() if line.startswith("|")]
        if not lines or not lines[0].rstrip(" |").endswith("Class"):
            continue
        for line in lines[2:]:
            cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
            letters = set(cells[-1].split())
            assert len(cells) == lines[0].count("|") - 1 and "S" in letters and letters <= set("GSTtIR"), line
            assert len(letters & set("TtI")) == 1, line
            if re.search(r"^(Not verified|Never run|\*\*Never|Loads|Ran$)", cells[-2]):
                assert "I" in letters, line
            seen += 1
    assert seen > 40
