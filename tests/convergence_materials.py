"""Convergence of scans for a light and a heavy crystal, with statistical errors. Run it by hand.

    python tests/convergence_materials.py [results.json] [Si|Au]

Silicon and gold along [001], about 40 Å thick, 200 kV, 20 mrad probe without aberrations,
focused on the middle. One conventional cell is scanned with 5 x 5 points. Printed: the root
mean square change of each detector's image against the finest calculation, as a fraction of its
mean, for the default and the exact placement of atoms; then the effect of the detector's inner
angle; then the errors of vibration averages with the number of copies that 2 % and 5 % need.
About 40 minutes on two cores.
"""

import json
import sys

import numpy as np
from ase.build import bulk

from abtem_ase_workbench import backend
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
from abtem_ase_workbench.core.api import _load_engine, run_simulation
from abtem_ase_workbench.core.engine import copies_needed

# cells along the beam, cells in the box, vibration per axis [Å] at room temperature.
# B = 0.46 Å^2 for silicon (tests/published_experiments.py); for gold 0.085 Å is a round value.
CRYSTALS = {
    "Si": (dict(name="Si", crystalstructure="diamond", a=5.431, cubic=True), 7, 3, 0.076),
    "Au": (dict(name="Au", crystalstructure="fcc", a=4.078, cubic=True), 10, 4, 0.085),
}
RINGS = (Detector("HAADF", 80, 150), Detector("ADF", 30, 80), Detector("BF", 0, 10))
MOVED = tuple(Detector(f"from {inner}", inner, 150) for inner in (60, 76, 80, 84, 100))


def scan(name, grid, slices=1.0, projection="infinite_exact", detectors=RINGS, copies=0, seed=1, points=5, prism=0):
    builder, thick, wide, vibration = CRYSTALS[name]
    atoms = bulk(**builder).repeat((1, 1, thick))
    side = atoms.cell[0, 0]
    request = SimulationRequest(
        SpecimenSnapshot.from_atoms(atoms),
        np.eye(3),
        mode="stem",
        microscope=MicroscopeSettings(voltage_kv=200),
        numerics=NumericalSettings(grid, slices, projection=projection),
        probe=ProbeSettings(20, minimum_box_angstrom=wide * side - 0.1),
        scan=ScanSettings(side / points, None, detectors, prism_interpolation=prism),
        thermal=ThermalSettings(copies, vibration, seed),
    )
    result = run_simulation(request)
    return {c.name: np.asarray(c.array, float) for c in result.channels}, result


def change(values, best):
    return {k: float(np.sqrt(np.mean((values[k] - best[k]) ** 2)) / best[k].mean()) for k in best}


def printer(name, out):
    def show(label, numbers):
        out[label] = numbers
        print(f"{name} {label:44s}", "  ".join(f"{k} {100 * v:7.3f} %" for k, v in numbers.items()), flush=True)

    return show


def grid_and_slices(name):
    out = {}
    show = printer(name, out)
    best, result = scan(name, 1152, 0.5)
    print(name, "pixel of 1152 points", result.metadata["actual_real_space_sampling_angstrom"][0], flush=True)
    show("mean signal, finest", {k: float(v.mean()) for k, v in best.items()})
    for grid in (384, 512, 768):
        for projection in ("infinite", "infinite_exact"):
            show(f"grid {grid}, {projection}", change(scan(name, grid, 0.5, projection)[0], best))
    middle = scan(name, 512, 0.5)[0]
    for slices in (2.0, 1.0, 0.25):
        show(f"slices {slices} against 0.5, grid 512", change(scan(name, 512, slices)[0], middle))
    return out


def prism_and_chance(name):
    """PRISM, the detector's inner angle, and the errors of averages over vibrating copies."""
    out = {}
    show = printer(name, out)
    if backend.prism_is_reliable():
        # The scattering matrix holds 500 waves; on 512 points that is 1 GB, hence the smaller grid.
        rings = (Detector("80 to 110", 80, 110), *RINGS[1:])
        exact = scan(name, 256, detectors=rings)[0]
        for f in (1, 2):
            # The box grows f-fold by itself; the grid follows, so that the pixel stays the same.
            fast = scan(name, 256 * f, prism=f, detectors=rings)[0]
            show(f"PRISM {f} against exact, grid 256", change(fast, exact))
    moved = scan(name, 768, detectors=MOVED)[0]
    show(
        "signal of a ring to 150 mrad over that from 80",
        {k: float(v.mean() / moved["from 80"].mean()) for k, v in moved.items()},
    )
    still = scan(name, 384, points=3)[0]
    for copies in (8, 32):
        images, result = scan(name, 384, copies=copies, points=3)
        errors = result.metadata["statistical_error"]
        show(f"{copies} copies, error of a point", {k: e["relative_error_of_a_point"] for k, e in errors.items()})
        show(f"{copies} copies, error of the mean", {k: e["relative_error_of_the_mean"] for k, e in errors.items()})
        for target in (0.05, 0.02):
            needed = {k: copies_needed(copies, e["relative_error_of_a_point"], target) for k, e in errors.items()}
            out[f"copies for {target} from {copies}"] = needed
            print(name, f"copies for {target:.0%} per point", needed, flush=True)
        show(f"{copies} copies over atoms at rest", {k: float(images[k].mean() / still[k].mean()) for k in images})
    return out


if __name__ == "__main__":
    _load_engine()
    backend.abtem.config.set({"diagnostics.progress_bar": False})
    names = [a for a in sys.argv[1:] if a in CRYSTALS] or list(CRYSTALS)
    found = {name: {**grid_and_slices(name), **prism_and_chance(name)} for name in names}
    paths = [a for a in sys.argv[1:] if a not in CRYSTALS]
    if paths:
        with open(paths[0], "w", encoding="utf-8") as stream:
            json.dump({"abtem": backend.ABTEM_VERSION, **found}, stream, indent=1)
