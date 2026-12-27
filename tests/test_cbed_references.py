"""Convergent-beam discs against Bloch waves from py4DSTEM (stored; see reference_data)."""

import json
from pathlib import Path

from ase.build import bulk
import numpy as np
import pytest

from abtem_ase_workbench.core import (
    MicroscopeSettings,
    NumericalSettings,
    ProbeSettings,
    SimulationRequest,
    SpecimenSnapshot,
)
from abtem_ase_workbench.core.api import run_simulation
from abtem_ase_workbench.core.engine import build_native

pytestmark = pytest.mark.slow
REFERENCE = json.loads((Path(__file__).parent / "reference_data" / "cbed_references.json").read_text())["cases"]
STRUCTURES = {"Si [001]": ("Si", "diamond"), "Au [001]": ("Au", "fcc")}
# Largest allowed root mean square difference inside a disc, as a fraction of the incident beam, and
# lowest correlation of the disc's own pattern. Gold: the reference averages its layers along the beam.
LIMITS = {"Si [001]": (0.016, 0.98), "Au [001]": (0.025, None)}


def discs(name, index, slices=1.0):
    """``{hkl: (program, reference)}``: intensity in every direction of each disc, incident beam = 1."""
    case = REFERENCE[name]
    symbol, structure = STRUCTURES[name]
    a, repeats, cells = case["lattice_constant"], case["box_repeats"], case["cells"][index]
    atoms = bulk(symbol, structure, a=a, cubic=True).repeat((1, 1, cells))
    request = SimulationRequest(
        SpecimenSnapshot.from_atoms(atoms),
        np.eye(3),
        mode="cbed",
        numerics=NumericalSettings(1024, slices),
        microscope=MicroscopeSettings(voltage_kv=case["voltage"] / 1e3),
        probe=ProbeSettings(case["semiangle_mrad"], minimum_box_angstrom=repeats * a - 1),
    )
    result = run_simulation(request)
    assert result.metadata["preparation"]["probe_box_repeats_xy"] == [repeats, repeats]
    pattern = np.asarray(result.named("Pattern").array)[::-1].T  # to [k right, k up]
    middle = np.array(result.metadata["zero_angle_index"])
    empty = build_native(request).wave.build(lazy=False).diffraction_patterns(max_angle="cutoff").array
    empty = np.asarray(empty).reshape(pattern.shape)  # the cone before the crystal
    points = np.array(case["points"])
    # py4DSTEM states the direction towards the source, so its tilt has the opposite sign.
    inside = [q for q, (i, j) in enumerate(-points) if empty[middle[0] + i, middle[1] + j] > 0.999 * empty.max()]
    assert len(inside) > 0.8 * len(points)
    out = {}
    for key, reference in case["discs"].items():
        h, k, _ = (int(v) for v in key.split(","))
        at = middle + np.array([h, k]) * repeats - points[inside]
        out[key] = pattern[at[:, 0], at[:, 1]] / empty.max(), np.array(reference[index])[inside]
    return out


@pytest.mark.parametrize("name,index", [("Si [001]", 0), ("Si [001]", 1), ("Au [001]", 0), ("Au [001]", 1)])
def test_every_point_of_every_disc_agrees_with_bloch_waves(name, index):
    largest, correlation = LIMITS[name]
    for key, (program, reference) in discs(name, index).items():
        difference = float(np.sqrt(np.mean((program - reference) ** 2)))
        assert difference < largest, (key, difference)
        if correlation and reference.std() > 0.002:
            assert np.corrcoef(program, reference)[0, 1] > correlation, key


if __name__ == "__main__":
    for crystal in REFERENCE:
        for number, count in enumerate(REFERENCE[crystal]["cells"]):
            for beam, (ours, theirs) in discs(crystal, number).items():
                print(
                    f"{crystal} {count * REFERENCE[crystal]['lattice_constant']:5.0f} Å  {beam:6s} mean {ours.mean():.4f} "
                    f"{theirs.mean():.4f}  rms {np.sqrt(np.mean((ours - theirs) ** 2)):.4f}  "
                    f"range {np.ptp(theirs):.3f}  correlation {np.corrcoef(ours, theirs)[0, 1]:.3f}"
                )
