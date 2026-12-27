"""How much the numerical settings change scans and convergent-beam patterns. Run it by hand.

    python tests/convergence_modes.py [results.json]

SrTiO3 along [001], 39 Å thick, 200 kV, 20 mrad probe without aberrations, focused on the
middle. One unit cell is scanned. Printed: the largest and the root mean square change of
each detector's image against the finest calculation, as a fraction of its mean.
"""

import json
import sys

from ase import Atoms
import numpy as np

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

A = 3.905
DETECTORS = (Detector("HAADF", 80, 150), Detector("ADF", 30, 80), Detector("BF", 0, 10))
VIBRATION = {"Sr": 0.088, "Ti": 0.075, "O": 0.097}  # rounded room-temperature amplitudes


def specimen(cells=10):
    return Atoms(
        "SrTiO3",
        scaled_positions=[(0.1, 0.1, 0.25), (0.6, 0.6, 0.75), (0.6, 0.6, 0.25), (0.6, 0.1, 0.75), (0.1, 0.6, 0.75)],
        cell=[A, A, A],
        pbc=True,
    ).repeat((1, 1, cells))


def scan(
    grid=1152,
    slices=0.5,
    box=15.0,
    prism=0,
    projection="infinite",
    table="lobato",
    step=A / 6,
    thermal=ThermalSettings(),
):
    request = SimulationRequest(
        SpecimenSnapshot.from_atoms(specimen()),
        np.eye(3),
        mode="stem",
        microscope=MicroscopeSettings(voltage_kv=200),
        numerics=NumericalSettings(grid, slices, table, projection),
        probe=ProbeSettings(20, minimum_box_angstrom=box),
        scan=ScanSettings(step, None, DETECTORS, prism_interpolation=prism),
        thermal=thermal,
    )
    result = run_simulation(request)
    return {c.name: np.asarray(c.array, float) for c in result.channels}, result.elapsed_seconds


def change(values, best):
    return {
        name: [
            float(np.abs(values[name] - best[name]).max() / best[name].mean()),
            float(np.sqrt(np.mean((values[name] - best[name]) ** 2)) / best[name].mean()),
        ]
        for name in best
    }


def main():
    _load_engine()
    backend.abtem.config.set({"diagnostics.progress_bar": False})
    out = {}
    best, seconds = scan()
    print("reference", {k: round(float(v.mean()), 5) for k, v in best.items()}, f"{seconds:.0f} s", flush=True)

    def row(label, against=best, **settings):
        values, seconds = scan(**settings)
        out[label] = {**change(values, against), "seconds": seconds}
        print(
            f"{label:34s}",
            "  ".join(f"{k} {100 * v[0]:6.2f} {100 * v[1]:6.2f} %" for k, v in out[label].items() if k != "seconds"),
            f"{seconds:.0f} s",
            flush=True,
        )
        return values

    for grid in (384, 512, 768):
        row(f"grid {grid}", grid=grid)
    middle = scan(grid=512)[0]
    row("slices 1.0 against 0.5, grid 512", against=middle, grid=512, slices=1.0)
    row("slices 2.0 against 0.5, grid 512", against=middle, grid=512, slices=2.0)
    row("slices 0.25 against 0.5, grid 512", against=middle, grid=512, slices=0.25)
    row("finite projection against infinite", against=middle, grid=512, projection="finite")
    row("Kirkland against Lobato", against=middle, grid=512, table="kirkland")
    row("Peng against Lobato", against=middle, grid=512, table="peng")
    # The box: the same pixel size, more room for the probe.
    wide = scan(grid=768, box=8 * A - 0.1, slices=1.0)[0]
    for cells in (2, 3, 4, 6):
        row(
            f"box {cells * A:.1f} Å against {8 * A:.1f} Å",
            against=wide,
            grid=96 * cells,
            box=cells * A - 0.1,
            slices=1.0,
        )
    # PRISM with interpolation 2 doubles the box by itself, so that the probe keeps its room.
    row(
        "PRISM 1 against exact",
        against=scan(grid=384, box=4 * A - 0.1, slices=1.0)[0],
        grid=384,
        box=4 * A - 0.1,
        slices=1.0,
        prism=1,
    )
    row("PRISM 2 against exact", against=wide, grid=768, box=4 * A - 0.1, slices=1.0, prism=2)
    # Vibration: spread between independent seeds, which falls as one over the root of the number of copies.
    for copies in (4, 8, 16):
        runs = [
            scan(grid=384, slices=1.0, step=A / 3, thermal=ThermalSettings(copies, VIBRATION, seed))[0]
            for seed in (1, 2, 3, 4)
        ]
        out[f"vibration {copies}"] = {}
        for name in best:
            stack = np.array([r[name] for r in runs])
            out[f"vibration {copies}"][name] = [
                float(stack.mean()),
                float(np.sqrt((stack.var(axis=0, ddof=1)).mean()) / stack.mean()),
            ]
        print(
            f"vibration, {copies} copies: spread",
            {k: f"{v[1]:.2%}" for k, v in out[f"vibration {copies}"].items()},
            flush=True,
        )
    still = scan(grid=384, slices=1.0, step=A / 3)[0]
    out["vibration effect"] = {k: out["vibration 16"][k][0] / float(v.mean()) for k, v in still.items()}
    print("vibrating over still, mean signal", out["vibration effect"])
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w", encoding="utf-8") as stream:
            json.dump(out, stream, indent=1)


if __name__ == "__main__":
    main()
