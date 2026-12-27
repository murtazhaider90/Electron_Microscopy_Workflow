"""Published measurements, and the same quantities from this program.

``test_published_experiments.py`` checks them. Run this file to print every number
and redraw the figure in ``docs/VERIFICATION.md``::

    python tests/published_experiments.py docs/images/experiment_check.png

All simulated numbers go through ``as_viewed`` and ``run_simulation``, as in the
windows, except the potentials, which are what the program hands to the engine.
"""

import json
import sys

import numpy as np
from ase.build import bulk, graphene

from abtem_ase_workbench import backend
from abtem_ase_workbench.core import (
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    SimulationRequest,
    SpecimenSnapshot,
)
from abtem_ase_workbench.core.api import run_simulation
from abtem_ase_workbench.core.specimen_tools import zone_axis_view
from abtem_ase_workbench.particle import as_viewed

# Intensities relative to the weakest first-order spot, 80 kV, integrated, in order
# of rising angle. Susi et al., Ultramicroscopy 197, 16 (2019), tables 1 and 2.
GRAPHENE_ORDERS = {3: 1.03, 4: 0.16, 7: 0.05, 9: 0.12}
HBN_ORDERS = {"first, other sublattice": 1.05, "second": 1.07}
# Second over first order for one layer: Tillotson et al., 2D Mater. 13, 025007 (2026),
# an interlaboratory study, 294 patterns, value and expanded uncertainty (k = 2); and
# Shevitski et al., Phys. Rev. B 87, 045417 (2013).
MONOLAYER_RATIO, MONOLAYER_UNCERTAINTY, MONOLAYER_RATIO_2013 = 0.95, 0.14, 1.05
# In-plane mean square displacement of graphene at room temperature [Å^2], +/- 10e-4.
# Shevitski et al. 2013.
GRAPHENE_U2 = 40e-4
# AB bilayer, first-order spot against tilt [degrees]: Sung et al., Phys. Rev.
# Materials 3, 064003 (2019). The sign depends on which spot and stacking is meant.
BILAYER_ZERO, BILAYER_MAXIMA = 6.0, (-12.0, 23.0)
# Second-order spot of the bilayer, first minimum: Shevitski et al. 2013 (calculated).
BILAYER_SECOND_ORDER_ZERO = 11.0
# X-ray scattering factor per atom for Si (111) at room temperature from electron
# diffraction: Ren et al., Micron 28, 459 (1997); 10.603(3) with X-rays.
SI_111, SI_111_NEUTRAL = 10.615, 10.413
SI_U = 58e-4  # Å^2 at 300 K; 57.7 and 59.5e-4 in PMC8086158, table 2
# Mean inner potential [V] by electron holography:
# Gajdardziska-Josifovska et al., Ultramicroscopy 50, 285 (1993).
INNER_POTENTIAL = {"Si": (9.26, 0.08), "MgO": (13.01, 0.08), "GaAs": (14.53, 0.17), "PbS": (17.19, 0.12)}

LATTICE, SPACING = 2.461, 3.35  # graphene [Å]
CRYSTALS = {
    "Si": ("diamond", 5.431),
    "MgO": ("rocksalt", 4.212),
    "GaAs": ("zincblende", 5.653),
    "PbS": ("rocksalt", 5.936),
}


def sheet(layers=1, symbols="CC", a=LATTICE):
    """One or two (AB stacked) layers, repeating in the plane."""
    atoms = graphene(a=a, vacuum=None)
    atoms.symbols = symbols
    atoms.cell[2], atoms.pbc = [0, 0, 20], (True, True, False)
    if layers == 2:
        top = atoms.copy()
        top.positions += [0, 0, SPACING]
        top.positions += (2 * atoms.cell[0] + atoms.cell[1]) / 3
        atoms += top
    atoms.positions[:, 2] += 5
    return atoms


def flake(layers, radius=22.0):
    """A round, finite piece of the sheet."""
    atoms = sheet(layers).repeat((30, 30, 1))
    atoms.pbc = False
    offset = atoms.positions[:, :2] - atoms.positions[:, :2].mean(axis=0)
    return atoms[np.hypot(*offset.T) < radius]


def diffraction(atoms, axes, kv=80.0, grid=256):
    work, _ = as_viewed(atoms, axes)
    result = run_simulation(
        SimulationRequest(
            SpecimenSnapshot.from_atoms(work),
            axes,
            mode="diffraction",
            microscope=MicroscopeSettings(voltage_kv=kv),
            numerics=NumericalSettings(grid),
            diffraction=DiffractionSettings(block_direct_beam=False),
        )
    )
    return result.image, result.metadata


def spot(image, meta, g, radius):
    """Integrated intensity around g = (right, up) [1/Å], as a fraction of the beam."""
    step = np.array(meta["reciprocal_sampling_inverse_angstrom"])
    origin = np.array(meta["reciprocal_crop_offset_inverse_angstrom"])
    x = origin[0] + np.arange(image.shape[1]) * step[0]
    y = origin[1] + (image.shape[0] - 1 - np.arange(image.shape[0])) * step[1]
    return image[np.hypot(x[None] - g[0], y[:, None] - g[1]) < radius].sum() / image.sum()


def order_intensities(atoms, orders=(1, 3, 4, 7, 9)):
    """Plan view: every spot of each order, keyed by (g / g1)^2."""
    reciprocal = np.linalg.inv(atoms.cell.array).T
    image, meta = diffraction(atoms, np.eye(3))
    out = {order: [] for order in orders}
    for h in range(-4, 5):
        for k in range(-4, 5):
            order = h * h + h * k + k * k  # in units of g1^2, for vectors at 60 degrees
            if order in out:
                out[order].append(spot(image, meta, (h * reciprocal[0] + k * reciprocal[1])[:2], 0.05))
    return out


def relative_orders(atoms):
    """Mean of each order over the mean of the first."""
    raw = {order: np.mean(values) for order, values in order_intensities(atoms).items()}
    return {order: value / raw[1] for order, value in raw.items() if order != 1}


def vibration_factor(order):
    """Loss of intensity through measured thermal motion, relative to the first order."""
    g1 = 2 / (np.sqrt(3) * LATTICE)
    return np.exp(-((2 * np.pi * g1) ** 2) * (order - 1) * GRAPHENE_U2)


def tilt_curve(layers, angles, order=1, grid=512):
    """Tilt a finite flake about the axis perpendicular to g. Mean of +g and -g."""
    reciprocal = np.linalg.inv(sheet(layers).cell.array).T
    g = reciprocal[0] if order == 1 else reciprocal[0] + reciprocal[1]
    length, along = np.linalg.norm(g), g / np.linalg.norm(g)
    atoms, out = flake(layers), []
    for angle in np.radians(angles):
        beam = np.cos(angle) * np.array([0, 0, 1.0]) + np.sin(angle) * along
        right = np.cross(along, [0, 0, 1.0])
        up = np.cross(beam, right)
        image, meta = diffraction(atoms, np.column_stack([right, up, beam]), grid=grid)
        # The sheet's reciprocal rods are cut further out as it tilts.
        out.append(np.mean([spot(image, meta, (0, sign * length / np.cos(angle)), 0.04) for sign in (1, -1)]))
    return np.array(out)


def extremum(angles, values):
    """Vertex of a parabola through all points."""
    a, b, _ = np.polyfit(angles, values, 2)
    return -b / (2 * a)


def projected_potential(atoms, grid=512):
    """Projected potential [V Å] the program hands to the engine, and the box."""
    backend._load_abtem()
    potential, prepared = backend._prepare_potential(atoms, grid)
    return np.asarray(potential.build().compute().array).sum(axis=0), np.diagonal(prepared["prepared_cell_angstrom"])


def inner_potential(name):
    structure, a = CRYSTALS[name]
    total, size = projected_potential(bulk(name, structure, a, cubic=True))
    return total.mean() / size[2]


def silicon_111():
    """Scattering factors of a resting atom in the program: electrons [Å] and X-rays.

    The Mott-Bethe formula links the two. X-ray factors are what experiments quote.
    """
    a, volts = CRYSTALS["Si"][1], 47.87801  # h^2 / (2 pi m e) [V Å^2]
    silicon = bulk("Si", "diamond", a, cubic=True)
    axes = zone_axis_view([1, 1, 0], silicon.cell.array)
    total, size = projected_potential(backend.apply_view_rotation(silicon, axes))
    fourier = np.abs(np.fft.fft2(total)) / total.size / size[2]
    g = (np.array([1, -1, 1]) @ np.linalg.inv(silicon.cell.array).T) @ axes
    value = fourier[round(g[0] * size[0]), round(g[1] * size[1])]
    electron = value * a**3 / volts / (4 * np.sqrt(2))  # structure factor 4 sqrt(2) f
    return electron, electron_to_xray(electron, a)


def electron_to_xray(electron, a=5.431, z=14):
    return z - electron * (3 / (4 * a * a)) / 0.0239336


def xray_to_electron(xray, a=5.431, z=14):
    return 0.0239336 * (z - xray) / (3 / (4 * a * a))


def silicon_vibration():
    """Factor on the amplitude of (111) at room temperature."""
    return np.exp(-2 * np.pi**2 * SI_U * 3 / 5.431**2)


def collect():
    angles = np.arange(-30, 31, 1.5)
    rows = {
        "graphene": relative_orders(sheet()),
        "bilayer ratio": relative_orders(sheet(2))[3],
        "vibration": {order: vibration_factor(order) for order in GRAPHENE_ORDERS},
    }
    raw = order_intensities(sheet(symbols="BN", a=2.504), (1, 3))
    weak, strong = np.split(np.sort(raw[1]), 2)
    rows["hBN"] = {"first, other sublattice": strong.mean() / weak.mean(), "second": np.mean(raw[3]) / weak.mean()}
    rows["angles"] = angles.tolist()
    rows["one layer"], rows["two layers"] = (tilt_curve(n, angles).tolist() for n in (1, 2))
    rows["two layers, second order"] = tilt_curve(2, angles, order=3).tolist()
    rows["extrema"] = {
        "zero": extremum(range(3, 10), tilt_curve(2, range(3, 10))),
        "maximum": extremum(range(-16, -7), tilt_curve(2, range(-16, -7))),
        "other maximum": extremum(range(18, 27), tilt_curve(2, range(18, 27))),
        "second order zero": extremum(range(7, 14), tilt_curve(2, range(7, 14), order=3)),
    }
    rows["Si 111"] = silicon_111()
    rows["inner potential"] = {name: inner_potential(name) for name in INNER_POTENTIAL}
    return rows


def draw(rows, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False}
    )
    figure, (left, right) = plt.subplots(1, 2, figsize=(10, 4.2), width_ratios=(1, 1.25), layout="constrained")
    order, x = list(GRAPHENE_ORDERS), np.arange(4)
    left.plot(x - 0.12, [GRAPHENE_ORDERS[o] for o in order], "o", color="black", ms=8, label="Measured")
    left.plot(x, [rows["graphene"][o] for o in order], "D", color="#0072B2", ms=7, label="Program")
    left.plot(
        x + 0.12,
        [rows["graphene"][o] * rows["vibration"][o] for o in order],
        "D",
        mfc="white",
        color="#0072B2",
        ms=7,
        label="Program, with thermal\nvibration added by hand",
    )
    left.set(
        xticks=x,
        xticklabels=["2nd", "3rd", "4th", "5th"],
        xlabel="Diffraction order",
        ylim=(0, 1.15),
        ylabel="Intensity relative to 1st order",
    )
    left.set_title("One graphene layer: spot intensities", loc="left", fontsize=10)
    left.legend(loc="upper right", fontsize=9)
    angles = np.array(rows["angles"])
    for key, label, style, colour in (
        ("two layers", "Two layers", "-", "#0072B2"),
        ("one layer", "One layer", "--", "#A65E00"),
    ):
        values = np.array(rows[key]) / rows["one layer"][len(angles) // 2]
        right.plot(angles, values, style, color=colour, lw=2, label=f"Program: {label.lower()}")
    top = right.get_ylim()[1] * 1.1
    for index, (angle, text) in enumerate(
        ((BILAYER_MAXIMA[0], "maximum"), (BILAYER_ZERO, "zero"), (BILAYER_MAXIMA[1], "maximum"))
    ):
        right.plot(angle, top * 0.96, "v", color="black", ms=8, label=None if index else "Published angle, two layers")
        right.annotate(
            f"{text} {angle:+.0f}°".replace("-", "\u2212"), (angle, top * 0.985), ha="center", va="bottom", fontsize=9
        )
    right.set(xlabel="Tilt (degrees)", ylabel="1st-order spot intensity\n(one flat layer = 1)", ylim=(0, top * 1.06))
    right.set_title("Tilted finite graphene flakes", loc="left", fontsize=10, pad=12)
    right.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncols=3, fontsize=9, columnspacing=1.2)
    figure.savefig(path, dpi=160)


if __name__ == "__main__":
    import abtem

    abtem.config.set({"diagnostics.progress_bar": False})
    found = collect()
    print(json.dumps(found, indent=1))
    if len(sys.argv) > 1:
        draw(found, sys.argv[1])
