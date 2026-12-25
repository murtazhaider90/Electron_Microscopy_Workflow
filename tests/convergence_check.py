"""How much grid and slice thickness change an image. Not a test: run it by hand.

    python tests/convergence_check.py

Two tilted particles are imaged without noise at 200 kV with a corrected lens and
compared with a finer calculation (1536 points, 0.5 Å slices). Printed: the root
mean square difference divided by the contrast (standard deviation) of the image.
"""
import abtem
import numpy as np
from ase.build import bulk
from ase.cluster import Octahedron

from abtem_ase_workbench import backend
from abtem_ase_workbench.particle import as_viewed

VOLTAGE, COMMON = 200e3, 128


def image(atoms, grid, thickness):
    potential = abtem.Potential(atoms, gpts=grid, slice_thickness=thickness, parametrization="lobato",
                                projection="infinite")
    lens = abtem.CTF(energy=VOLTAGE, defocus=50 + atoms.cell[2, 2] / 2, Cs=10.0, focal_spread=4.0,
                     angular_spread=0.3)
    wave = abtem.PlaneWave(energy=VOLTAGE).multislice(potential).apply_ctf(lens)
    spectrum = np.fft.fft2(np.asarray(wave.intensity().compute().array))
    keep = np.r_[0:COMMON // 2, -COMMON // 2:0]  # the same frequencies for every grid
    return np.fft.ifft2(spectrum[np.ix_(keep, keep)]).real / spectrum.size * COMMON ** 2


def specimens():
    silicon = bulk("Si", cubic=True).repeat(8)
    offset = np.linalg.norm(silicon.positions - silicon.positions.mean(axis=0), axis=1)
    return {"gold, 561 atoms": Octahedron("Au", 11, 5), "silicon, 3.6 nm sphere": silicon[offset < 18]}


if __name__ == "__main__":
    abtem.config.set({"diagnostics.progress_bar": False, "precision": "float64"})
    backend._load_abtem()
    axes, _ = np.linalg.qr(np.array([[1.0, 0.2, 0.1], [-0.3, 1.0, 0.4], [0.2, -0.1, 1.0]]))
    axes[:, 2] *= np.sign(np.linalg.det(axes))
    for name, atoms in specimens().items():
        atoms.pbc = False
        turned = backend.apply_view_rotation(as_viewed(atoms, axes)[0], axes)
        best = image(turned, 1536, 0.5)
        for grid, thickness in ((256, 1), (512, 1), (1024, 1), (1536, 1), (1536, 2)):
            error = (image(turned, grid, thickness) - best).std() / best.std()
            print(f"{name}: {grid} points, {turned.cell[0, 0] / grid:.3f} Å pixels, {thickness} Å slices: {error:.1%}")
