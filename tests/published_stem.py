"""Detector signals of the STEM mode against published measurements. Run by hand to print every value.

    python tests/published_stem.py

1. Germanium in graphene. M. Tripathi et al., ACS Nano 12, 4641 (2018), arXiv:1802.04660: HAADF signal of a
   Ge atom over that of a C atom, 60 kV, 30 mrad probe, 80 to 300 mrad detector.
2. Mean dark-field signal of graphene, MoS2 and WS2. S. Yamashita et al., Sci. Rep. 8, 12325 (2018):
   exponent n that makes the signal proportional to the sum of Z^n per area, 80 kV, three detectors.
"""

import numpy as np
from ase.build import graphene, make_supercell, mx2
from scipy.ndimage import gaussian_filter
from scipy.optimize import brentq

from abtem_ase_workbench.core import (
    Detector,
    MicroscopeSettings,
    NumericalSettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SpecimenSnapshot,
    ThermalSettings,
)
from abtem_ase_workbench.core.api import run_simulation

INNER_MRAD = (48.4, 62.3, 96.9)  # Yamashita: camera lengths i, ii, iii
PUBLISHED_EXPONENTS = {"graphene, MoS2": (1.69, 1.74, 1.90), "MoS2, WS2": (1.33, 1.30, 1.33)}
PUBLISHED_GE_OVER_C = (21.5, 0.9)  # and 21.8 in the authors' own simulation


def rectangular(sheet):
    out = make_supercell(sheet, [[1, 0, 0], [1, 2, 0], [0, 0, 1]])
    out.pbc = (True, True, False)
    return out


def scan(atoms, kv, semiangle, detectors, grid, box, step=None, region=None, thermal=ThermalSettings()):
    return run_simulation(
        SimulationRequest(
            SpecimenSnapshot.from_atoms(atoms),
            np.eye(3),
            mode="stem",
            microscope=MicroscopeSettings(voltage_kv=kv),
            numerics=NumericalSettings(grid),
            probe=ProbeSettings(semiangle, minimum_box_angstrom=box),
            scan=ScanSettings(step, region, detectors),
            thermal=thermal,
        )
    )


def germanium_over_carbon(blur=0.0):
    """Ratio of peak signals of a substitutional Ge (kept in the plane) and a distant C atom."""
    sheet = rectangular(graphene(a=2.46, vacuum=5)).repeat((6, 4, 1))
    flat = sheet.positions[:, :2]
    middle = (flat.min(axis=0) + flat.max(axis=0)) / 2
    host = int(np.argmin(np.linalg.norm(flat - sheet.cell.array.diagonal()[:2] / 2, axis=1)))
    size = sheet.cell.array.diagonal()[:2]
    apart = np.linalg.norm((flat - flat[host] + size / 2) % size - size / 2, axis=1)
    sheet.numbers[host] = 32
    peaks = []
    for atom in (host, int(apart.argmax())):
        image = scan(sheet, 60, 30, (Detector("HAADF", 80, 300),), 512, 14, 0.2, (*(flat[atom] - middle), 3.0, 3.0))
        array = gaussian_filter(np.asarray(image.channels[0].array, float), blur / 2.3548 / 0.2)
        peaks.append(array[5:10, 5:10].max())
    return peaks[0] / peaks[1]


def mean_signals(semiangle=25.0, copies=0, grid=512):
    """``{material: (mean signal for each detector, elements per cell, cell area)}``."""
    detectors = tuple(Detector(f"from {inner}", inner, 200) for inner in INNER_MRAD)
    out = {}
    for name, sheet, vibration in (
        ("graphene", graphene(a=2.46, vacuum=5), {"C": 0.06}),
        ("MoS2", mx2("MoS2", "2H", a=3.16, thickness=3.17, vacuum=5), {"Mo": 0.06, "S": 0.07}),
        ("WS2", mx2("WS2", "2H", a=3.153, thickness=3.14, vacuum=5), {"W": 0.05, "S": 0.07}),
    ):
        cell = rectangular(sheet)
        result = scan(cell, 80, semiangle, detectors, grid, 16, thermal=ThermalSettings(copies, vibration))
        out[name] = (
            [float(np.mean(c.array)) for c in result.channels],
            cell.numbers,
            abs(np.linalg.det(cell.cell.array[:2, :2])),
        )
    return out


def exponents(signals):
    out = {}
    for pair in PUBLISHED_EXPONENTS:
        (one, z1, a1), (two, z2, a2) = (signals[name] for name in pair.split(", "))
        out[pair] = [
            brentq(lambda n: (z2**n).sum() / a2 / ((z1**n).sum() / a1) - q2 / q1, 0.3, 3.0)
            for q1, q2, z1, z2 in ((q1, q2, z1.astype(float), z2.astype(float)) for q1, q2 in zip(one, two))
        ]
    return out


if __name__ == "__main__":
    for width in (0.0, 0.5, 0.8, 1.0):
        print(f"Ge over C, {width} Å blur: {germanium_over_carbon(width):.2f}   published {PUBLISHED_GE_OVER_C}")
    for semiangle, copies in ((20.0, 0), (30.0, 0), (25.0, 8)):
        found = mean_signals(semiangle, copies)
        print(semiangle, "mrad,", copies, "copies", {k: [f"{q:.3%}" for q in v[0]] for k, v in found.items()})
        for pair, values in exponents(found).items():
            print("   ", pair, [round(v, 2) for v in values], "published", PUBLISHED_EXPONENTS[pair])
