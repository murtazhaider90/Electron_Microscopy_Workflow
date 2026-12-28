"""Simulations for the experimental validation cases. Run by hand; the results are stored in ``data/``.

    python docs/validation/simulate.py gold | silicon | strontium_titanate

Every number that is not in a data file is listed here with its origin. Nothing in this file was changed
after a comparison with the measurement: alternatives are further entries, all of which are reported.
"""

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.spacegroup import crystal
from scipy.stats import qmc

from abtem_ase_workbench.application.analysis import radial_average
from abtem_ase_workbench.application.experiment import DiffractionCalibration
from abtem_ase_workbench.core import (
    Detector,
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SpecimenSnapshot,
    ThermalSettings,
)
from abtem_ase_workbench.core.api import run_simulation

DATA = Path(__file__).resolve().parent / "data"


def rms(b):
    """Vibration amplitude along one axis [Å] from a temperature factor B [Å²]."""
    return math.sqrt(b / (8 * math.pi**2))


# B at 295 K from Peng, Ren, Dudarev and Whelan, Acta Cryst. A 52, 456 (1996). Lattice constants: CODATA for
# silicon, otherwise the usual room-temperature values.
RINGS = {"gold": ("Au", 4.0786, 0.624)}  # name: (element, lattice constant [Å], B [Å²])
# From the measured width of the rings, about 0.040 1/Å at half maximum: 0.9 / 0.040 = 23 Å, if grain size alone
# causes the width. Only the shape of the rings depends on it, not their positions or total intensities.
GRAIN_ANGSTROM = 25.0
ORIENTATIONS = 512


def rotation(point):
    """Rotation matrix from a point of the unit cube; uniform points give uniform rotations (Shoemake's method)."""
    a, b, c = point
    x, y, z, w = (
        math.sqrt(1 - a) * math.sin(2 * math.pi * b),
        math.sqrt(1 - a) * math.cos(2 * math.pi * b),
        math.sqrt(a) * math.sin(2 * math.pi * c),
        math.sqrt(a) * math.cos(2 * math.pi * c),
    )
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    )


def ball(element, a, diameter):
    atoms = bulk(element, "fcc", a=a, cubic=True).repeat(math.ceil(diameter / a) + 2)
    atoms.positions -= atoms.positions.mean(axis=0) + a * np.array([0.13, 0.21, 0.08])  # no special centre
    atoms = Atoms(atoms.symbols, atoms.positions)[np.linalg.norm(atoms.positions, axis=1) <= diameter / 2]
    atoms.cell, atoms.pbc = np.eye(3) * (diameter + 16), False
    atoms.center()
    return atoms


def rings(name):
    """Mean radial profile of one round grain in random orientations, each a finite particle at 200 kV."""
    element, a, b = RINGS[name]
    grain, profiles = SpecimenSnapshot.from_atoms(ball(element, a, GRAIN_ANGSTROM)), []
    # Sobol points cover all orientations more evenly than random ones.
    points = qmc.Sobol(3, seed=1).random(ORIENTATIONS)
    for number, point in enumerate(points):
        thermal = ThermalSettings(1, rms(b), seed=number + 1)
        request = SimulationRequest(
            grain,
            rotation(point),
            mode="diffraction",
            microscope=MicroscopeSettings(voltage_kv=200),
            numerics=NumericalSettings(320, projection="infinite_exact"),
            diffraction=DiffractionSettings(max_angle_mrad=42, block_direct_beam=False),
            thermal=thermal,
        )
        result = run_simulation(request)
        channel = result.channels[0]
        centre = DiffractionCalibration.from_result(result).centre
        profile = radial_average(channel.array, centre, channel.spacing, "1/Å", step=min(channel.spacing) / 2)
        profiles.append((profile.radius, np.nan_to_num(profile.values), profile.pixels, channel.spacing))
    size = min(len(p[0]) for p in profiles)
    # Sum over all pixels at one radius, so that rings with few pixels do not count too much.
    weights = np.array([p[2][:size] for p in profiles], float)
    values = np.array([p[1][:size] for p in profiles])
    radius = np.arange(size) * profiles[0][0][1]
    total = weights.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = (values * weights).sum(axis=0) / total
        error = np.sqrt((weights**2 * (values - mean) ** 2).sum(axis=0)) / total
    # Density per (1/Å)², independent of the size of the box.
    area = profiles[0][3][0] * profiles[0][3][1]
    return {"radius": radius, "density": mean / area, "error": error / area, "atoms": len(grain)}


# HAADF images. Unknown quantities are varied over a range chosen before the first comparison.
DETECTORS = tuple(Detector(f"{inner} mrad", inner, 160.0) for inner in (50.0, 70.0, 90.0))


def silicon_cell():
    """Silicon along [110]: right = [001], up = [1-10]. Four atoms, 5.431 x 3.840 x 3.840 Å."""
    a = 5.4310
    cubic = bulk("Si", "diamond", a=a, cubic=True)
    axes = np.array([[0, 0, 1], [1, -1, 0], [1, 1, 0]]) / np.array([[1], [math.sqrt(2)], [math.sqrt(2)]])
    big = cubic.repeat(4)
    positions = (big.positions - big.positions.mean(axis=0)) @ axes.T
    size = np.array([a, a / math.sqrt(2), a / math.sqrt(2)])
    inside = np.all((positions >= -1e-6) & (positions < size - 1e-6), axis=1)
    cell = Atoms(big.symbols[inside], positions[inside], cell=size, pbc=True)
    if len(cell) != 4:
        raise ValueError("The cell does not hold its four atoms.")
    return cell


def titanate_cell():
    a = 3.905
    return crystal(
        ["Sr", "Ti", "O"], [(0, 0, 0), (0.5, 0.5, 0.5), (0.5, 0.5, 0)], spacegroup=221, cellpar=[a] * 3 + [90] * 3
    )


def scan(cell, depth, voltage, semiangle, slices, vibration, copies=20):
    layers = max(1, round(depth / cell.cell[2, 2]))
    specimen = cell.repeat((1, 1, layers))
    result = run_simulation(
        SimulationRequest(
            SpecimenSnapshot.from_atoms(specimen),
            np.eye(3),
            mode="stem",
            microscope=MicroscopeSettings(voltage_kv=voltage),
            numerics=NumericalSettings(256, slice_thickness_angstrom=slices, projection="infinite_exact"),
            probe=ProbeSettings(semiangle, minimum_box_angstrom=10.8),
            scan=ScanSettings(0.3, None, DETECTORS),
            thermal=ThermalSettings(copies, vibration),
        )
    )
    return layers * cell.cell[2, 2], {c.name: np.asarray(c.array) for c in result.channels}, result


CASES = {
    # cell, kV, slices [Å], vibration, [(thickness [Å], probe semi-angle [mrad]), ...]
    # One slice for each layer of atoms. 1.92 Å would give 27 steps for 26 layers.
    "silicon": (
        silicon_cell,
        200,
        5.4310 / math.sqrt(8) * (1 + 1e-9),
        rms(0.488),
        [(50, 20), (100, 20), (50, 15), (50, 25), (200, 20)],
    ),
    "strontium_titanate": (
        titanate_cell,
        200,
        1.9525,
        # Assumed amplitudes [Å], typical of room temperature; no source with a checked DOI was found.
        {"Sr": 0.088, "Ti": 0.077, "O": 0.10},
        [(50, 25), (100, 25)],
    ),
}


def images(name):
    make, voltage, slices, vibration, points = CASES[name]
    file, arrays, index = DATA / f"{name}_simulated.npz", {}, []
    if file.exists():  # continue an interrupted series
        with np.load(file) as stored:
            index = json.loads(str(stored["index"]))
            arrays = {item["key"]: stored[item["key"]] for item in index}
    for number, (depth, semiangle) in enumerate(points[len(index) // len(DETECTORS) :], len(index) // len(DETECTORS)):
        clock = time.time()
        thickness, channels, result = scan(make(), depth, voltage, semiangle, slices, vibration)
        for channel, array in channels.items():
            key = f"image_{len(index)}"
            arrays[key] = array.astype(np.float32)
            index.append(
                {
                    "key": key,
                    "thickness_angstrom": thickness,
                    "semiangle_mrad": semiangle,
                    "detector": channel,
                    "pixel_angstrom": list(result.channels[0].spacing),
                }
            )
        print(name, number, f"{thickness:.0f} Å, {semiangle} mrad: {time.time() - clock:.0f} s", flush=True)
        np.savez_compressed(file, index=json.dumps(index), **arrays)


if __name__ == "__main__":
    DATA.mkdir(exist_ok=True)
    if sys.argv[1] in CASES:
        images(sys.argv[1])
    else:
        found = {f"{sys.argv[1]}_{key}": value for key, value in rings(sys.argv[1]).items()}
        np.savez_compressed(DATA / "rings_simulated.npz", **found)
