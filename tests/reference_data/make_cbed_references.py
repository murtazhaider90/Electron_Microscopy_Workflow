"""Generate cbed_references.json: convergent-beam discs from py4DSTEM's Bloch waves.

The program calculates a convergent-beam pattern by sending a focused probe through the
crystal slice by slice (abTEM). py4DSTEM solves the Bloch-wave eigenvalue problem anew for
every direction inside the cone. The two share the published Lobato scattering table and
nothing else. Where the discs do not overlap, both must give the same intensity at every
point of every disc, independent of where the probe stands.

Zero-order Laue zone only, no absorption, no vibration, as in make_bloch_references.py.

Run:  python make_cbed_references.py      (only to refresh the stored numbers; needs py4DSTEM)
"""

import importlib.metadata
import json
from pathlib import Path

from ase.build import bulk
import numpy as np
from py4DSTEM.process.diffraction import Crystal

K_MAX = 4.0
# name: crystal, lattice constant, volts, cone half-angle [mrad], box repeats, thicknesses [cells], reflections kept
CASES = {
    "Si [001]": (
        bulk("Si", "diamond", a=5.431, cubic=True),
        5.431,
        200e3,
        5.0,
        10,
        (20, 40),
        [(0, 0, 0), (2, 2, 0), (4, 0, 0), (4, 4, 0)],
    ),
    "Au [001]": (
        bulk("Au", "fcc", a=4.078, cubic=True),
        4.078,
        200e3,
        5.0,
        13,
        (5, 15),
        [(0, 0, 0), (2, 0, 0), (2, 2, 0), (4, 0, 0)],
    ),
}


def main():
    out = {
        "generator": "py4DSTEM Bloch waves, one solution per direction",
        "version": importlib.metadata.version("py4DSTEM"),
        "cases": {},
    }
    for name, (atoms, a, volts, cone, repeats, cells, kept) in CASES.items():
        crystal = Crystal.from_ase(atoms)
        crystal.setup_diffraction(volts)
        crystal.calculate_structure_factors(k_max=2 * K_MAX, tol_structure_factor=-1.0)
        crystal.calculate_dynamical_structure_factors(
            volts, "Lobato", k_max=2 * K_MAX, thermal_sigma=0.0, tol_structure_factor=-1.0
        )
        beams = crystal.generate_diffraction_pattern(
            zone_axis_lattice=np.array([0, 0, 1.0]),
            sigma_excitation_error=1.0,
            tol_excitation_error_mult=3,
            tol_intensity=-1.0,
            k_max=K_MAX,
        )
        beams.remove(beams.data["l"] != 0)
        # Face-centred lattices scatter along [001] only into beams with h and k both even.
        beams.remove((beams.data["h"] % 2 != 0) | (beams.data["k"] % 2 != 0))
        wavelength = crystal.wavelength
        pixel = 1 / (repeats * a)  # the grid of directions of the program's own box
        reach = int(cone * 1e-3 / wavelength / pixel)
        points = [
            (i, j)
            for i in range(-reach, reach + 1)
            for j in range(-reach, reach + 1)
            if np.hypot(i, j) * pixel * wavelength < cone * 1e-3
        ]
        discs = {",".join(map(str, hkl)): [[] for _ in cells] for hkl in kept}
        for i, j in points:
            # Electrons travelling towards +x, +y: transverse wave vector (i, j) * pixel.
            t = np.array([i, j]) * pixel * wavelength
            beam = np.array([t[0], t[1], np.sqrt(1 - t @ t)])
            patterns = crystal.generate_dynamical_diffraction_pattern(
                beams,
                thickness=[n * a for n in cells],
                zone_axis_cartesian=beam,
                foil_normal_cartesian=np.array([0, 0, 1.0]),
                always_return_list=True,
            )
            for index, pattern in enumerate(patterns):
                data = pattern.data
                for h, k, l in kept:
                    row = (data["h"] == h) & (data["k"] == k) & (data["l"] == l)
                    discs[f"{h},{k},{l}"][index].append(float(f"{data['intensity'][row][0]:.5g}"))
        out["cases"][name] = {
            "lattice_constant": a,
            "voltage": volts,
            "semiangle_mrad": cone,
            "box_repeats": repeats,
            "cells": cells,
            "points": points,
            "discs": discs,
        }
        print(name, len(points), {k: [round(float(np.mean(v)), 4) for v in d] for k, d in discs.items()})
    path = Path(__file__).with_name("cbed_references.json")
    path.write_text(json.dumps(out, indent=0))
    print(path.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
