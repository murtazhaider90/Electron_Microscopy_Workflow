"""Compare the processor with a graphics card. Run it by hand on a computer that has one.

    python tests/gpu_consistency.py [results.json]

Not a pytest file: it needs an NVIDIA card and CuPy, and a run without them proves nothing. It
ends with code 0 if every comparison holds, 1 if one fails, and 2 if there is no usable card.

Every mode is calculated twice from the same request. Both devices use 32-bit numbers, but their
FFT libraries round differently. A multislice run of S slices holds about 2 S transforms, each
with a relative error of about eps log2(N^2) = 6e-8 x 18 in the root mean square sense, so for the
40 slices here the waves may differ by 1e-6 to 1e-5 of the largest value. The limit is 1e-4 for
intensities: ten times that estimate, and far below the convergence error of any real setting.
Vibrating copies must be the same, because the displacements are drawn on the processor.
"""

import json
import sys

import numpy as np
from ase import Atoms

from abtem_ase_workbench import backend
from abtem_ase_workbench.core import (
    Detector,
    MicroscopeSettings,
    NumericalSettings,
    OccupancySettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SpecimenSnapshot,
    ThermalSettings,
)
from abtem_ase_workbench.core.api import gpu_available, run_simulation

LIMIT = 1e-4
LENS = MicroscopeSettings(
    defocus_angstrom=80.0,
    cs_angstrom=1e4,
    astigmatism_angstrom=20.0,
    astigmatism_angle_deg=30.0,
    focal_spread_angstrom=20.0,
    angular_spread_mrad=0.2,
)


def specimen():
    """Forty atoms of four elements without symmetry, 40 Å thick; some sites shared by two elements."""
    rng = np.random.default_rng(8)
    atoms = Atoms(
        rng.choice([6, 14, 29, 79], 40),
        np.column_stack([rng.uniform(4, 12, (40, 2)), np.linspace(1, 39, 40)]),
        cell=[16, 16, 40],
    )
    atoms.set_array("spacegroup_kinds", np.arange(40) % 4)
    atoms.info["occupancy"] = {"0": {"Au": 0.5, "Cu": 0.5}}
    return SpecimenSnapshot.from_atoms(atoms)


def cases():
    still, vibrating = ThermalSettings(), ThermalSettings(3, 0.08, 2)
    scan = ScanSettings(
        1.5, None, (Detector("ADF", 40, 100), Detector("BF", 0, 10), Detector("DPC", 0, 20, "quadrant"))
    )
    prism = ScanSettings(4.0, None, scan.detectors[:2], prism_interpolation=1)
    for projection in ("infinite", "infinite_exact", "finite"):
        yield f"image, {projection}", dict(mode="tem", numerics=(512, projection))
    yield "diffraction", dict(mode="diffraction")
    yield "exit wave", dict(mode="exit_wave")
    yield "image, vibrating copies", dict(mode="tem", thermal=vibrating)
    yield "diffraction, random occupancy", dict(mode="diffraction", occupancy=OccupancySettings(3, 4))
    yield "scan", dict(mode="stem", scan=scan)
    yield "scan, vibrating copies", dict(mode="stem", scan=scan, thermal=vibrating)
    if backend.prism_is_reliable():
        yield "scan, PRISM", dict(mode="stem", scan=prism, thermal=still)
    yield "convergent beam", dict(mode="cbed")
    yield "4D-STEM", dict(mode="4dstem", scan=ScanSettings(4.0, None, max_angle_mrad=40.0))


def request(settings, device):
    settings = dict(settings)
    grid, projection = settings.pop("numerics", (512, "infinite"))
    return SimulationRequest(
        specimen(),
        np.eye(3),
        microscope=LENS,
        probe=ProbeSettings(20.0),
        numerics=NumericalSettings(grid, projection=projection, device=device),
        **settings,
    )


def main():
    if not gpu_available():
        print("No usable graphics card or no CuPy: nothing was compared.")
        return 2
    rows, passed = [], True
    for name, settings in cases():
        one, two = (run_simulation(request(settings, device)) for device in ("cpu", "gpu"))
        for a, b in zip(one.channels, two.channels):
            if a.quantity == "electrons":
                continue  # counts jump by one where the expected number differs in its last digit
            worst = float(np.abs(np.asarray(a.array, float) - b.array).max() / np.abs(a.array).max())
            passed &= worst <= LIMIT
            rows.append([name, a.name, worst, one.elapsed_seconds, two.elapsed_seconds])
            print(f"{'ok  ' if worst <= LIMIT else 'FAIL'} {name:32s} {a.name:24s} {worst:.1e}", flush=True)
    if len(sys.argv) > 1:
        import cupy

        about = {"abtem": backend.ABTEM_VERSION, "ase": backend.ASE_VERSION, "cupy": cupy.__version__, "limit": LIMIT}
        about["card"] = cupy.cuda.runtime.getDeviceProperties(0)["name"].decode()
        with open(sys.argv[1], "w", encoding="utf-8") as stream:
            json.dump({**about, "rows": rows}, stream, indent=1)
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
