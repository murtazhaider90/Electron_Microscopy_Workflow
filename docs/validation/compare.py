"""Compare measured patterns and images with the stored simulations of ``simulate.py``.

    python docs/validation/compare.py [FOLDER]

Prints every number, writes ``data/results.json`` and redraws the figures. With FOLDER (see
``extract.py``) the complete original files are used, without it the small cut-outs in ``data/``.
What is fitted is named in each function; everything else is taken as it is.
"""

import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage

from abtem_ase_workbench.application.analysis import (
    RadialProfile,
    beam_stop_mask,
    compare_images,
    compare_reflections,
    find_ring_centre,
    fit_rings,
    radial_average,
)
from abtem_ase_workbench.application.measured import load_measured
from abtem_ase_workbench.application.registration import (
    average_cell,
    calibrate_reciprocal,
    correlation,
    draw_periodic,
    find_shift,
    matrix_from,
    measure_lattice,
    register,
)

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RINGS = {"111": 3, "200": 4, "220": 8, "311": 11, "222": 12, "400": 16, "331": 19, "420": 20}
MULTIPLICITY = {"111": 8, "200": 6, "220": 12, "311": 24, "222": 8, "400": 6, "331": 24, "420": 24}
LATTICE = {"gold": 4.0786, "gold_at_rest": 4.0786, "aluminium": 4.0495}


# --------------------------------------------------------------------- rings
def measured_rings(folder=None):
    """Radial profile against pixel number of the original image. Fitted: the centre."""
    if folder:
        pattern = load_measured(folder / "pyTEMlib/example_data/GOLD-NP-DIFF.dm3").array.astype(float)
        binning = 1
    else:
        with np.load(DATA / "gold_rings_measured.npz") as stored:
            pattern, binning = stored["counts"] / 16.0, 4
    # Pixel centres of the added-up image lie at 4 n + 1.5 of the original one.
    where = [(v - (binning - 1) / 2) / binning for v in (1055, 1100, 300, 900)]
    mask = beam_stop_mask(pattern, 600, 8 // binning + 1)
    centre, error = find_ring_centre(pattern, where[:2], (300 / binning, 900 / binning), mask, 40 / binning)
    profile = radial_average(pattern, centre, (binning, binning), "px", mask)
    original = tuple(v * binning + (binning - 1) / 2 for v in centre)
    return pattern, mask, centre, profile, {"centre_px": original, "centre_error_px": error * binning}


def ring_table(profile, scale, background_order=4, limits=(1.38, 4.72), width=0.040 * 4.0786):
    """Rings up to 420. ``scale``: radius of the profile that belongs to 1 / a, a guess for the measurement."""
    guess = np.sqrt(list(RINGS.values())) * scale
    return fit_rings(profile, guess, (limits[0] * scale, limits[1] * scale), width * scale, background_order)


def simulated_profile(name):
    with np.load(DATA / "rings_simulated.npz") as stored:
        radius, density, error = (stored[f"{name}_{k}"] for k in ("radius", "density", "error"))
    return RadialProfile(radius, density, error, np.ones(len(radius)), (0.0, 0.0), "1/Å")


def whole_profile(profile, pixel, simulated, order=4, window=(0.34, 1.35)):
    """Whole-pattern fit: smooth background + factor x simulated profile, blurred.

    Fitted: factor, blur, polynomial background, and one stretch of the radius of at most 1 %. Returns the
    model, its background and the correlation of the two after the background is taken away.
    """
    from scipy.optimize import least_squares

    use = (profile.radius * pixel > window[0]) & (profile.radius * pixel < window[1]) & np.isfinite(profile.values)
    g, v = profile.radius[use] * pixel, profile.values[use]
    x = np.log(g / 0.65)
    step = simulated.radius[1]
    fine = np.arange(0, simulated.radius[-1], step / 4)
    filled = np.isfinite(simulated.values)
    height = np.interp(fine, simulated.radius[filled], simulated.values[filled])

    def parts(p):
        blurred = ndimage.gaussian_filter1d(height, abs(p[1]) / (step / 4))
        return np.exp(np.polynomial.polynomial.polyval(x, p[3:])), p[0] * np.interp(g * (1 + p[2]), fine, blurred)

    start = [v.max() / height[fine > 0.35].max(), 0.01, 0, *np.polynomial.polynomial.polyfit(x, np.log(v * 0.7), order)]
    low, high = [0, 0.001, -0.01] + [-np.inf] * (order + 1), [np.inf, 0.05, 0.01] + [np.inf] * (order + 1)
    fit = least_squares(lambda p: sum(parts(p)) / v - 1, start, bounds=(low, high), x_scale="jac", max_nfev=3000)
    base, rings = parts(fit.x)
    return {
        "g": g,
        "measured": v,
        "background": base,
        "rings": rings,
        "blur": abs(fit.x[1]),
        "stretch": fit.x[2],
        "misfit": float(np.sqrt(np.mean(fit.fun**2))),
        "ncc": correlation(v - base, rings),
        "r_rings": float(np.abs(v - base - rings).sum() / np.abs(v - base).sum()),
    }


def rings(folder=None, candidates=("gold", "gold_at_rest", "aluminium")):
    """Ring positions and intensities. Fitted: centre, one pixel size, one intensity factor, peak shape."""
    pattern, mask, centre, profile, about = measured_rings(folder)
    fits = {order: ring_table(profile, 203.4, order) for order in (3, 4, 5)}
    fit = fits[4]
    names = list(RINGS)
    # Differences between background models are the honest uncertainty; the fit's own is much smaller.
    spread = np.std([f.areas / f.areas.sum() for f in fits.values()], axis=0) * fit.areas.sum()
    good = [n != "400" for n in names]  # not visible: its position means nothing
    out = {**about, "misfit": fit.misfit, "candidates": {}}
    root = np.sqrt(list(RINGS.values()))
    spacing = LATTICE["gold"] / root
    calibration = calibrate_reciprocal(fit.positions[good], spacing[good], np.maximum(fit.position_errors[good], 0.3))
    pixel = calibration.calibration.pixel[0]
    out |= {
        "pixel_inverse_angstrom": pixel,
        "pixel_relative_uncertainty": calibration.calibration.relative_uncertainty,
        "pixel_over_file": pixel / 0.0011116445995867253,
        "width_inverse_angstrom": fit.widths[0] * pixel,
        "ring_px": dict(zip(names, fit.positions.tolist())),
        "ring_px_error": dict(zip(names, fit.position_errors.tolist())),
        "position_deviation": dict(zip(np.array(names)[good], calibration.residuals)),
        "measured_share": dict(zip(names, (fit.areas / fit.areas.sum()).tolist())),
        "measured_share_spread": dict(zip(names, (spread / fit.areas.sum()).tolist())),
    }
    comparisons, profiles = {}, {}
    for name in candidates:
        simulated = simulated_profile(name)
        table = ring_table(simulated, 1 / LATTICE[name], 4)
        # The aluminium pattern is allowed its own pixel size, as anybody testing it would do.
        own = pixel * LATTICE["gold"] / LATTICE[name]
        whole = whole_profile(profile, own, simulated)
        compared = compare_reflections(names, fit.areas, table.areas)
        comparisons[name], profiles[name] = compared, whole
        moved = calibrate_reciprocal(fit.positions[good], 1 / table.positions[good])
        out["candidates"][name] = {
            # Overlap and the fall with g move a ring by up to 0.7 %; the simulated rings move as well.
            "position_deviation": dict(zip(np.array(names)[good], moved.residuals)),
            "share": dict(zip(names, (table.areas / table.areas.sum()).tolist())),
            "r_factor": compared.r_factor,
            "r_amplitude": compared.r_amplitude,
            "ratio": dict(zip(names, compared.ratio.tolist())),
            "profile_ncc": whole["ncc"],
            "profile_r": whole["r_rings"],
            "profile_misfit": whole["misfit"],
            "blur_inverse_angstrom": whole["blur"],
            "stretch": whole["stretch"],
        }
    kinematic = json.loads((DATA / "rings_diffsims.json").read_text(encoding="utf-8"))
    for name in ("gold", "aluminium"):
        table = dict(zip([round(g * LATTICE[name], 2) for g in kinematic[name]["g_inverse_angstrom"]],
                         kinematic[name]["relative_intensity"]))  # fmt: skip
        share = np.array([table[round(math.sqrt(n), 2)] / math.sqrt(n) for n in RINGS.values()])
        out[f"diffsims_{name}"] = {
            "share": dict(zip(names, (share / share.sum()).tolist())),
            "r_factor": compare_reflections(names, fit.areas, share).r_factor,
        }
        if name in comparisons:  # two programs with each other
            pair = compare_reflections(names, list(out["candidates"][name]["share"].values()), share)
            out[f"diffsims_{name}"]["r_factor_against_this_program"] = pair.r_factor
    return out, {"pattern": pattern, "mask": mask, "centre": centre, "whole": profiles, "fit": fit, "pixel": pixel}


# ------------------------------------------------------------ lattice images
CELLS = {  # lattice vectors of the simulated cell as (cycles of the first, of the second) measured Fourier peak
    "silicon": {"size": (5.4310, 5.4310 / math.sqrt(2)), "a_star": (0.5, -0.5), "b_star": (0.5, 0.5)},
    "strontium_titanate": {"size": (3.905, 3.905), "a_star": (0.5, 0.5), "b_star": (-0.5, 0.5)},
}
PEAKS = {  # approximate positions of two strong Fourier peaks, cycles per pixel (right, down)
    "silicon": ((0.01696, -0.02111), (-0.01382, -0.02285)),
    "strontium_titanate": ((0.0376, -0.0200), (-0.0198, -0.0368)),
}
FILES = {
    "silicon": ("openncem/silicon_110_measured.npz", "openNCEM/ncempy/data/01_Si110_5images.emi", 5),
    "strontium_titanate": ("openncem/titanate_001_measured.npz", "openNCEM/ncempy/data/Acquisition_18.emd", 1),
}
NOMINAL_PIXEL = {"silicon": 0.08674622114029559, "strontium_titanate": 0.12246524915099144}


def frames_of(case, folder=None):
    small, full, count = FILES[case]
    if folder:
        return [load_measured(folder / full, frame=i).array.astype(float) for i in range(count)]
    with np.load(DATA / small) as stored:
        return [frame.astype(float) for frame in stored["frames"]]


def simulations(case):
    with np.load(DATA / f"{case}_simulated.npz") as stored:
        return [{**item, "image": stored[item["key"]].astype(float)} for item in json.loads(str(stored["index"]))]


def lattice_image(case, folder=None, blurs=(0.0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0)):
    """Whole-image comparison of an atomic-resolution scan with a periodic simulation.

    Fitted for the image: the two lattice vectors (which holds pixel size, rotation and linear scan
    distortion), the position, a gain and an offset, and one Gaussian blur [Å, standard deviation].
    Compared for every simulated thickness, probe angle and detector.
    """
    frames, size = frames_of(case, folder), CELLS[case]["size"]
    image, about = frames[0], CELLS[case]
    lattice = measure_lattice(image, *PEAKS[case])
    peaks = np.array(lattice.frequencies)
    star = np.array([np.dot(about["a_star"], peaks), np.dot(about["b_star"], peaks)])
    vectors = np.linalg.inv(star)  # columns: a (to the right in the simulation) and b (up)
    items = simulations(case)
    grid = items[0]["image"].shape
    # Pixels of the simulated cell: column n lies at n a / columns; rows run down, against b.
    in_cell = np.array([[1 / grid[1], 0], [0, -1 / grid[0]]])
    start = np.eye(3)
    start[:2, :2] = vectors @ in_cell
    middle = (np.array(image.shape[::-1]) - 1) / 2

    def placed(cell, blur, frame, matrix):
        """Position by correlation over one cell, then least squares for all six parameters."""
        soft = [blur / size[1] * grid[0], blur / size[0] * grid[1]]
        drawn = draw_periodic(cell, matrix, frame.shape, soft)
        shift = find_shift(drawn, frame, "cross", largest_px=float(np.linalg.norm(vectors, axis=0).max()))
        matrix = matrix_from(shift.right_px, shift.down_px) @ matrix
        found = register(draw_periodic(cell, matrix, frame.shape, soft), frame, "affine", find_start=False)
        return found.matrix @ matrix, soft

    # Position and distortion from the 100 Å simulation; they hardly depend on which one is taken.
    reference = next(i for i in items if round(i["thickness_angstrom"], -1) == 100 and i["semiangle_mrad"] >= 20)
    matrix, _ = placed(reference["image"], 0.5, image, start)
    table = []
    for item in items:
        for blur in blurs:
            soft = [blur / size[1] * grid[0], blur / size[0] * grid[1]]
            model = draw_periodic(item["image"], matrix, image.shape, soft)
            table.append((correlation(image, model), blur, item))
    best_of = {}
    for ncc, blur, item in table:
        if ncc > best_of.get(item["key"], (-1,))[0]:
            best_of[item["key"]] = (ncc, blur, item)
    ncc, blur, item = max(best_of.values(), key=lambda v: v[0])
    soft = [blur / size[1] * grid[0], blur / size[0] * grid[1]]
    model = draw_periodic(item["image"], matrix, image.shape, soft)
    whole = compare_images(image, model, "scale and offset")

    linear = matrix[:2, :2] @ np.linalg.inv(in_cell) / np.array(size)  # measured px per Å along right and up
    lengths = np.linalg.norm(linear, axis=0)
    cosine = linear[:, 0] @ linear[:, 1] / lengths.prod()
    out = {
        "pixels": image.size,
        "pixel_along_right_angstrom": 1 / lengths[0],
        "pixel_along_up_angstrom": 1 / lengths[1],
        "pixel_file_angstrom": NOMINAL_PIXEL[case],
        "angle_between_axes_deg": math.degrees(math.acos(cosine)),
        "lattice_uncertainty_px": lattice.uncertainty_px,
        "best": {k: item[k] for k in ("thickness_angstrom", "semiangle_mrad", "detector")},
        "blur_angstrom": blur,
        "ncc": whole.ncc,
        "r_factor": whole.r_factor,
        "r_contrast": whole.r_contrast,
        "candidates": [
            {**{k: v[2][k] for k in ("thickness_angstrom", "semiangle_mrad", "detector")}, "ncc": v[0], "blur": v[1]}
            for v in sorted(best_of.values(), key=lambda v: -v[0])
        ],
    }
    # Null tests: the same picture in a wrong place must fit clearly worse.
    half = draw_periodic(item["image"], matrix @ matrix_from(grid[1] / 2, 0), image.shape, soft)
    out["ncc_half_cell_right"] = correlation(image, half)
    both = draw_periodic(item["image"], matrix @ matrix_from(grid[1] / 2, grid[0] / 2), image.shape, soft)
    out["ncc_half_cell_both"] = correlation(image, both)

    # Averaged cell: noise becomes small, so that the shape can be compared.
    bins = (24, round(24 * size[0] / size[1]))
    a, b, origin = matrix[:2, 0] * grid[1], matrix[:2, 1] * grid[0], matrix[:2, 2]
    cell = average_cell(image, origin, a, b, bins)
    simulated = average_cell(model, origin, a, b, bins)
    cells = compare_images(cell.mean, simulated.mean, "scale and offset")
    out |= {
        "cell_ncc": cells.ncc,
        "cell_r_contrast": cells.r_contrast,
        "cell_rms_over_noise": cells.rms / float(np.sqrt(np.mean(cell.error**2))),
        "cells_averaged": image.size / abs(float(np.cross(np.append(a, 0), np.append(b, 0))[2])),
    }
    # Noise ceiling: a perfect noise-free model reaches the square root of the correlation of two frames.
    if len(frames) > 1:
        second = register(frames[0], frames[1], "affine")
        out["frame_to_frame_ncc"] = second.ncc
        out["highest_possible_ncc"] = math.sqrt(second.ncc)
        out["ncc_corrected_for_noise"] = whole.ncc / math.sqrt(second.ncc)
    # What a straight lattice cannot follow: movement of 4 x 4 parts of the image against the model.
    moves = []
    r, c = (n // 4 for n in image.shape)
    for i in range(4):
        for j in range(4):
            part = np.s_[i * r : (i + 1) * r, j * c : (j + 1) * c]
            shift = find_shift(model[part], image[part], "cross", largest_px=8)
            moves.append(math.hypot(shift.right_px, shift.down_px) * NOMINAL_PIXEL[case])
    out["local_shift_rms_angstrom"] = float(np.sqrt(np.mean(np.square(moves))))
    drawn = {"image": image, "model": whole.scale * model + whole.offset, "residual": whole.residual, "cell": cell.mean}
    drawn |= {"cell_model": cells.scale * simulated.mean + cells.offset, "cell_error": cell.error, "size": size}
    drawn |= {"matrix": matrix, "middle": middle}
    return out, drawn


def extrema(case, cell, size):
    """Shape numbers of an averaged cell, independent of gain and offset."""
    fine = ndimage.zoom(np.pad(cell, 6, mode="wrap"), 8, order=3, mode="nearest", grid_mode=True)[48:-48, 48:-48]
    step = size[0] / fine.shape[1]
    if case == "silicon":  # along [001] through both atoms of a dumbbell
        row = fine[np.argmax(fine.max(axis=1))]
        peaks = np.flatnonzero((row > np.roll(row, 1)) & (row >= np.roll(row, -1)))
        peaks = np.sort(peaks[np.argsort(-row[peaks])][:2])
        gap = (peaks[1] - peaks[0]) * step
        gap = min(gap, size[0] - gap)
        between = np.roll(row, -peaks[0])[: peaks[1] - peaks[0]]
        between = (
            between
            if gap < size[0] / 2 and (peaks[1] - peaks[0]) * step == gap
            else np.roll(row, -peaks[1])[: round(gap / step)]
        )
        dip = (row[peaks].mean() - between.min()) / (row[peaks].mean() - fine.min())
        return {"dumbbell_angstrom": float(gap), "dip_between_atoms": float(dip)}
    n, m = fine.shape
    i, j = np.unravel_index(np.argmax(fine), fine.shape)
    centred = np.roll(fine, (n // 2 - i, m // 2 - j), axis=(0, 1))
    corner = np.roll(centred, (n // 2, m // 2), axis=(0, 1))[
        n // 2 - n // 8 : n // 2 + n // 8, m // 2 - m // 8 : m // 2 + m // 8
    ]
    return {"titanium_over_strontium": float((corner.max() - fine.min()) / (fine.max() - fine.min()))}


# ------------------------------------------------------------------- figures
def draw_rings(numbers, drawn, path):
    from matplotlib.figure import Figure

    figure = Figure(figsize=(10, 7.2), layout="constrained")
    axes = figure.subplot_mosaic([["pattern", "profile"], ["pattern", "bars"]], width_ratios=(1, 1.35))
    whole, pixel = drawn["whole"]["gold"], drawn["pixel"]
    pattern, centre, binning = drawn["pattern"], drawn["centre"], 2048 // drawn["pattern"].shape[0]
    rows, columns = np.indices(pattern.shape, dtype=float)
    g = np.hypot(columns - centre[0], rows - centre[1]) * binning * pixel
    model = np.interp(g, whole["g"], whole["background"] + whole["rings"], left=np.nan, right=np.nan)
    base = np.interp(g, whole["g"], whole["background"], left=np.nan, right=np.nan)
    both = np.where(columns < centre[0], np.where(drawn["mask"], pattern - base, np.nan), model - base)
    reach = 1.3 / pixel / binning
    ax = axes["pattern"]
    ax.imshow(np.sqrt(np.clip(both, 0, None)), cmap="gray", vmax=np.sqrt(0.6 * np.nanmax(whole["rings"])))
    ax.set(
        xlim=(centre[0] - reach, centre[0] + reach), ylim=(centre[1] + reach, centre[1] - reach), xticks=[], yticks=[]
    )
    ax.set_title("Left: measured. Right: simulated\n(fitted background removed, square-root brightness)", fontsize=9)
    bar = 0.5 / pixel / binning
    ax.plot([centre[0] - 0.95 * reach, centre[0] - 0.95 * reach + bar], [centre[1] + 0.92 * reach] * 2, "w", lw=3)
    ax.text(centre[0] - 0.95 * reach + bar / 2, centre[1] + 0.88 * reach, "0.5 Å⁻¹", color="w", ha="center")
    ax = axes["profile"]
    ax.plot(whole["g"], whole["measured"] - whole["background"], "k", lw=1.4, label="measured − background")
    ax.plot(whole["g"], whole["rings"], color="#d55e00", lw=1.2, label="gold, simulated")
    other = drawn["whole"].get("aluminium")
    if other:
        ax.plot(other["g"] * LATTICE["aluminium"] / LATTICE["gold"], other["rings"], color="#0072b2", lw=1, ls="--",
                label="aluminium, simulated")  # fmt: skip
    ax.set_yscale("symlog", linthresh=100)
    ax.set(xlabel="spatial frequency g = 1/d [Å⁻¹]", ylabel="counts per pixel", xlim=(0.34, 1.35), ylim=(-150, None))
    ax.legend(fontsize=8)
    ax = axes["bars"]
    names, x = list(RINGS), np.arange(len(RINGS))
    series = [("measured", numbers["measured_share"], "k"), ("gold", numbers["candidates"]["gold"]["share"], "#d55e00")]
    series += [("gold, single scattering (diffsims)", numbers["diffsims_gold"]["share"], "#e69f00")]
    if "aluminium" in numbers["candidates"]:
        series += [("aluminium", numbers["candidates"]["aluminium"]["share"], "#0072b2")]
    for i, (label, share, colour) in enumerate(series):
        errors = [numbers["measured_share_spread"][n] for n in names] if label == "measured" else None
        ax.bar(
            x + (i - 1.5) * 0.2, [share[n] for n in names], 0.2, color=colour, label=label, yerr=errors, ecolor="0.5"
        )
    ax.set_xticks(x, names)
    ax.set(xlabel="ring", ylabel="share of the intensity of all rings")
    ax.legend(fontsize=8)
    figure.savefig(path, dpi=130)


def draw_lattice(case, numbers, drawn, path):
    from matplotlib.figure import Figure

    figure = Figure(figsize=(10, 6.4), layout="constrained")
    axes = figure.subplots(2, 3)
    part = np.s_[60:260, 60:260]
    low, high = np.percentile(drawn["image"][part], (1, 99.5))
    pixel = NOMINAL_PIXEL[case]
    for ax, key, title in zip(
        axes[0], ("image", "model", "residual"), ("measured", "simulated", "measured − simulated")
    ):
        limits = (
            {"vmin": low, "vmax": high} if key != "residual" else {"vmin": -(high - low) / 2, "vmax": (high - low) / 2}
        )
        shown = ax.imshow(drawn[key][part], cmap="gray", **limits)
        ax.set_title(f"{title}, part of the image", fontsize=9)
        ax.plot([8, 8 + 5 / pixel], [190, 190], "w", lw=3)
        ax.text(8, 183, "5 Å", color="w")
        ax.set_axis_off()
        figure.colorbar(shown, ax=ax, shrink=0.8, label="detector counts")
    low, high = drawn["cell"].min(), drawn["cell"].max()
    for ax, key, title in zip(axes[1], ("cell", "cell_model"), ("measured, mean cell", "simulated")):
        ax.imshow(
            np.tile(drawn[key], (2, 2)),
            cmap="gray",
            vmin=low,
            vmax=high,
            extent=(0, 2 * drawn["size"][0], 0, 2 * drawn["size"][1]),
        )
        ax.set(title=title, xlabel="Å", ylabel="Å")
    ax = axes[1, 2]
    row = np.argmax(drawn["cell"].max(axis=1))
    x = np.arange(drawn["cell"].shape[1]) / drawn["cell"].shape[1] * drawn["size"][0]
    ax.errorbar(
        x, drawn["cell"][row], 2 * drawn["cell_error"][row], fmt="ko", ms=3, label="measured, ± 2 standard errors"
    )
    ax.plot(x, drawn["cell_model"][row], color="#d55e00", label="simulated, gain and offset fitted")
    ax.set(xlabel="Å", ylabel="detector counts", title="row through the brightest atom")
    ax.legend(fontsize=8)
    figure.savefig(path, dpi=130)


def main(folder=None):
    results = {"input": "complete original files" if folder else "cut-outs in data/"}
    results["gold_rings"], drawn = rings(folder)
    draw_rings(results["gold_rings"], drawn, HERE / "gold_rings.png")
    for case in ("silicon", "strontium_titanate"):
        results[case], drawn = lattice_image(case, folder)
        results[case]["measured_shape"] = extrema(case, drawn["cell"], drawn["size"])
        results[case]["simulated_shape"] = extrema(case, drawn["cell_model"], drawn["size"])
        draw_lattice(case, results[case], drawn, HERE / f"{case}.png")
    text = json.dumps(results, indent=1, default=float)
    (DATA / ("results_complete.json" if folder else "results_cutouts.json")).write_text(text, encoding="utf-8")
    return text


if __name__ == "__main__":
    print(main(Path(sys.argv[1]) if len(sys.argv) > 1 else None))
