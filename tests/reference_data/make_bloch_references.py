"""Generate bloch_references.json with py4DSTEM, which the program does not use.

py4DSTEM (GPL-3.0, pip install py4DSTEM) solves the dynamical diffraction problem
with Bloch waves, following De Graef's textbook. The program uses abTEM, which
uses the multislice method. The two share neither code nor algorithm.

Two sets of scattering factors are stored. "Lobato" is the published table that
abTEM uses too, so it tests the method. "WK" (Weickenmeier & Kohl) is independent,
so the difference between the two shows how far the physics input itself is known.

Only beams of the zero-order Laue zone are included, so the crystal is averaged along
the beam. K_MAX = 5 1/Å is converged: going to 6.5 changes the central beam by less
than 0.01 up to 60 Å of gold, the heaviest case, and by 0.001 for Si. At 2.2 it is
badly wrong (0.99 instead of 0.72 for 61 Å of gold with upper-zone beams included).

Run:  python make_bloch_references.py      (only to refresh the stored numbers)
"""

import importlib.metadata
import json
from pathlib import Path

from ase import Atoms
from ase.build import bulk
import numpy as np
from py4DSTEM.process.diffraction import Crystal


def rutile():
    u = 0.305
    return Atoms(
        "Ti2O4",
        cell=[4.594, 4.594, 2.959],
        pbc=True,
        scaled_positions=[
            (0, 0, 0),
            (0.5, 0.5, 0.5),
            (u, u, 0),
            (1 - u, 1 - u, 0),
            (0.5 + u, 0.5 - u, 0.5),
            (0.5 - u, 0.5 + u, 0.5),
        ],
    )


# name: crystal, beam direction [uvw], two in-plane lattice vectors, voltage [V]
CASES = {
    "Si [001]": (bulk("Si", "diamond", a=5.431, cubic=True), (0, 0, 1), ((1, 0, 0), (0, 1, 0)), 200e3),
    "Si [110]": (bulk("Si", "diamond", a=5.431, cubic=True), (1, 1, 0), ((0, 0, 1), (1, -1, 0)), 300e3),
    "GaAs [110]": (bulk("GaAs", "zincblende", a=5.653, cubic=True), (1, 1, 0), ((0, 0, 1), (1, -1, 0)), 200e3),
    "Au [001]": (bulk("Au", "fcc", a=4.078, cubic=True), (0, 0, 1), ((1, 0, 0), (0, 1, 0)), 300e3),
    "NaCl [001]": (bulk("NaCl", "rocksalt", a=5.640, cubic=True), (0, 0, 1), ((1, 0, 0), (0, 1, 0)), 80e3),
    "Ti [001]": (bulk("Ti", "hcp", a=2.951, c=4.684), (0, 0, 1), ((1, 0, 0), (1, 2, 0)), 200e3),
    "TiO2 [100]": (rutile(), (1, 0, 0), ((0, 1, 0), (0, 0, 1)), 200e3),
}
TARGETS = (20, 60, 120, 240)  # approximate thicknesses [Å]
IMAGE_INDEX = 1  # thickness for which the complex wave is stored
K_MAX = 5.0  # 1/Å


def main():
    out = {
        "generator": "py4DSTEM Bloch waves",
        "version": importlib.metadata.version("py4DSTEM"),
        "note": "Fractions of the incident beam, no absorption, no thermal vibration.",
        "cases": {},
    }
    for name, (atoms, uvw, plane, voltage) in CASES.items():
        period = float(np.linalg.norm(np.array(uvw) @ atoms.cell.array))
        repeats = sorted({max(1, round(t / period)) for t in TARGETS})
        case = {
            "numbers": atoms.numbers.tolist(),
            "scaled_positions": atoms.get_scaled_positions().tolist(),
            "cell": atoms.cell.array.tolist(),
            "uvw": uvw,
            "plane": plane,
            "voltage": voltage,
            "repeats": repeats,
            "thickness_angstrom": [r * period for r in repeats],
            "beams": {},
        }
        for table in ("Lobato", "WK"):
            crystal = Crystal.from_ase(atoms)
            crystal.setup_diffraction(voltage)
            crystal.calculate_structure_factors(k_max=2 * K_MAX, tol_structure_factor=-1.0)
            crystal.calculate_dynamical_structure_factors(
                voltage, table, k_max=2 * K_MAX, thermal_sigma=0.0, tol_structure_factor=-1.0
            )
            # Generous excitation error: no beam in the zone is left out.
            beams = crystal.generate_diffraction_pattern(
                zone_axis_lattice=np.array(uvw, float),
                sigma_excitation_error=1.0,
                tol_excitation_error_mult=3,
                tol_intensity=-1.0,
                k_max=K_MAX,
            )
            beams.remove(sum(n * beams.data[key] for n, key in zip(uvw, "hkl")) != 0)
            patterns = crystal.generate_dynamical_diffraction_pattern(
                beams,
                thickness=case["thickness_angstrom"],
                zone_axis_lattice=np.array(uvw, float),
                always_return_list=True,
                return_complex=True,
            )
            for index, pattern in enumerate(patterns):
                if table == "Lobato" and index == IMAGE_INDEX:  # the wave itself, for images
                    case["wave"] = {
                        "repeats": repeats[index],
                        "beams": {
                            "{:.0f} {:.0f} {:.0f}".format(h, k, l): [float(f"{a.real:.6g}"), float(f"{a.imag:.6g}")]
                            for h, k, l, a in zip(*(pattern.data[key] for key in ("h", "k", "l", "amplitude")))
                            if abs(a) > 1e-4
                        },
                    }
                for h, k, l, value in zip(*(pattern.data[key] for key in ("h", "k", "l", "intensity"))):
                    hkl = tuple(int(v) for v in (h, k, l))
                    if np.dot(hkl, uvw) == 0:
                        case["beams"].setdefault("{} {} {}".format(*hkl), {}).setdefault(table, []).append(float(value))
            print(
                name,
                table,
                "beams",
                len(beams.data),
                "sum",
                [round(float(p.data["intensity"].sum()), 4) for p in patterns],
            )
        # Keep what is ever visible; the rest is checked through the total.
        case["beams"] = {
            key: {t: [float(f"{x:.6g}") for x in v] for t, v in both.items()}
            for key, both in case["beams"].items()
            if len(both) == 2 and max(max(v) for v in both.values()) > 1e-5
        }
        out["cases"][name] = case
    path = Path(__file__).with_name("bloch_references.json")
    path.write_text(json.dumps(out, indent=0))
    print(path.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
