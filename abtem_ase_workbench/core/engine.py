"""Convergent-beam and scanning modes, and the native abTEM objects behind a run.

Everything here is built from abTEM's public classes. This module chooses the
box, converts units, checks the limits that abTEM does not check, and turns the
results into channels with calibration. Specimen preparation is shared with the
imaging modes (``backend._prepare_potential``), so every mode sees the same atoms.
"""

import math
from dataclasses import dataclass

import numpy as np
from ase import Atoms

from .. import backend
from .errors import WorkbenchError
from .models import Channel

FWHM_TO_SIGMA = 1 / (2 * math.sqrt(2 * math.log(2)))
PROBE_MARGIN_ANGSTROM = 2.0
ROWS_PER_STEP = 4  # how often a scan reports progress
MAX_POTENTIAL_BYTES = 1024**3


Run = tuple[list[Channel], dict[str, np.ndarray], dict]  # channels, raw arrays, record


@dataclass
class NativeRun:
    """Native objects of one request. ``atoms`` are oriented, with the beam along +z."""

    atoms: object
    potential: object
    wave: object
    ctf_parameters: dict
    preparation: dict


def options_from(request) -> backend.EngineOptions:
    """Translate a request into the backend's :class:`EngineOptions`."""
    n, m, thermal = request.numerics, request.microscope, request.thermal
    aberrations = {}
    for name, value in m.higher_aberrations.items():
        aberrations[name] = math.radians(value) if name.startswith("phi") else float(value)
    sigmas = thermal.rms_displacement_angstrom
    return backend.EngineOptions(
        slice_thickness=n.slice_thickness_angstrom,
        parametrization=n.parametrization,
        projection=n.projection,
        phonon_configurations=thermal.configurations,
        phonon_sigmas=dict(sigmas) if isinstance(sigmas, dict) else sigmas,
        phonon_seed=thermal.seed,
        thickness_step=request.thickness_step_angstrom,
        device=None if n.device == "cpu" else n.device,
        beam_tilt=(m.beam_tilt_right_mrad, m.beam_tilt_up_mrad),
        aperture=m.objective_aperture_mrad,
        focal_samples=n.focal_samples,
        aberrations=aberrations,
        occupancy_copies=request.occupancy.configurations,
        occupancy_seed=request.occupancy.seed,
    )


def _probe_parameters(request, preparation):
    """Aberrations of the probe in abTEM's names and units.

    abTEM focuses the probe a distance ``defocus`` below the entrance face of the
    box. Ours is measured from the middle of the specimen, as in every other mode.
    """
    m = request.microscope
    kwargs = {
        "defocus": m.defocus_angstrom + preparation["entrance_face_to_specimen_centre_angstrom"],
        "Cs": m.cs_angstrom,
        "C5": m.c5_angstrom,
        "astigmatism": m.astigmatism_angstrom,
        "astigmatism_angle": math.radians(m.astigmatism_angle_deg),
        "coma": m.coma_angstrom,
        "coma_angle": math.radians(m.coma_angle_deg),
    }
    return {**kwargs, **options_from(request).aberrations}


def oriented_atoms(request) -> Atoms:
    return backend.apply_view_rotation(request.specimen.to_atoms(), request.view_axes)


def probe_room(request) -> float:
    """Smallest box side for a probe. PRISM with interpolation f sees only 1/f of the box."""
    factor = request.scan.prism_interpolation if request.mode in ("stem", "4dstem") else 0
    return request.probe.minimum_box_angstrom * max(1, factor)


def placement_loss(voltage_kv, pixel_angstrom, angle_mrad) -> float:
    """Largest fraction of one atom's signal at ``angle_mrad`` that its place on the grid can cost.

    abTEM's infinite projection shares an atom between its nearest grid points. Half a pixel off
    the grid along x, that multiplies the scattered wave by cos(pi k pixel) and the signal by its
    square, so equal atoms look unequal at high angles unless the pixels are fine. The projection
    ``infinite_exact`` has no such loss.
    """
    frequency = angle_mrad * 1e-3 / electron_wavelength(voltage_kv)
    return 1 - math.cos(min(math.pi * frequency * pixel_angstrom, math.pi / 2)) ** 2


def build_native(request, keep_copies=False) -> NativeRun:
    """Native abTEM objects for a request, for scripts that go beyond the window.

    ``keep_copies``: a scan returns one result per random copy, not their average.
    """
    backend._load_abtem()
    engine, options = backend.abtem, options_from(request)
    probe_mode = request.mode in ("stem", "cbed", "4dstem")
    atoms = oriented_atoms(request)
    potential, preparation = backend._prepare_potential(
        atoms,
        request.numerics.grid_points,
        options,
        minimum_extent=probe_room(request) if probe_mode else None,
        keep_copies=keep_copies,
    )
    energy = request.microscope.voltage_kv * 1e3
    if not probe_mode:
        return NativeRun(atoms, potential, backend._plane_wave(energy, 0.05, options), {}, preparation)
    kwargs = {"device": options.device} if options.device else {}
    parameters = _probe_parameters(request, preparation)
    probe = engine.Probe(
        energy=energy, semiangle_cutoff=request.probe.semiangle_mrad, tilt=options.beam_tilt, **parameters, **kwargs
    )
    probe.grid.match(potential)
    return NativeRun(atoms, potential, probe, parameters, preparation)


def electron_wavelength(voltage_kv) -> float:
    """Relativistic de Broglie wavelength [Å]."""
    from ase import units

    energy, rest = voltage_kv * 1e3, units._me * units._c**2 / units._e  # eV
    return units._hplanck * units._c / units._e / math.sqrt(energy * (2 * rest + energy)) * 1e10


def largest_angle(voltage_kv, pixel_angstrom) -> float:
    """Largest scattering angle [mrad] that survives abTEM's anti-aliasing filter.

    The filter keeps two thirds of the grid's band. abTEM itself accepts detectors
    up to the full band, where the wave has already been set to zero.
    """
    return 2 / 3 * electron_wavelength(voltage_kv) / (2 * pixel_angstrom) * 1e3


def _screen(array):
    return backend.abtem_array_to_ase_screen(np.asarray(array))


def _focus_samples(request):
    """Focus offsets and weights that describe the energy spread of the probe."""
    spread, samples = request.microscope.focal_spread_angstrom, request.numerics.focal_samples
    if not samples or not spread:
        return [(0.0, 1.0)]
    return list(zip(*(values.tolist() for values in backend.focal_distribution(spread, samples)), strict=True))


def _probe_at_focus(native, request, offset):
    if not offset:
        return native.wave
    kwargs = {"device": request.numerics.device} if request.numerics.device != "cpu" else {}
    probe = backend.abtem.Probe(
        energy=request.microscope.voltage_kv * 1e3,
        semiangle_cutoff=request.probe.semiangle_mrad,
        tilt=options_from(request).beam_tilt,
        **{**native.ctf_parameters, "defocus": native.ctf_parameters["defocus"] + offset},
        **kwargs,
    )
    probe.grid.match(native.potential)
    return probe


def _compute_together(measurements, copies=0):
    """``(averaged measurements, their arrays, spreads)`` from one pass through the specimen.

    abTEM's results are lazy. Computing them one by one would repeat the whole
    scattering calculation for every detector.

    With ``copies`` above 1 the first axis of every measurement must count the copies, and
    ``spreads`` holds for each measurement the variance between copies at every point, and
    the mean of every copy.
    """
    import dask

    single = measurements if isinstance(measurements, (list, tuple)) else [measurements]
    found = [backend._mean_over_ensemble(item) for item in single]
    wanted = [item.array for item in found]
    if copies > 1:
        if any(item.array.shape[0] != copies for item in single):
            raise ValueError("The measurement does not hold every copy; the error cannot be found.")
        wanted = [item.array.mean(axis=0) for item in single]
        for item in single:
            wanted += [item.array.var(axis=0, ddof=1), item.array.mean(axis=tuple(range(1, item.array.ndim)))]
    done = [np.asarray(array) for array in dask.compute(*wanted)]
    rest = done[len(found) :]
    return found, done[: len(found)], list(zip(rest[::2], rest[1::2], strict=True))


def statistical_error(mean, variance, copy_means) -> dict:
    """How far an average over random copies can be from the average over infinitely many.

    ``variance`` is the variance between copies at every point, ``copy_means`` the mean of the
    whole image for every copy. One standard error is s / sqrt(copies). Neighbouring points
    share the same atoms, so the error of the image's mean is not the error of a point divided
    by the root of the number of points; it is taken from the copies directly.
    """
    copies, average = len(copy_means), float(np.mean(mean))
    point = float(np.sqrt(np.mean(variance) / copies))
    whole = float(np.std(copy_means, ddof=1) / math.sqrt(copies))
    scale = abs(average) if average else math.nan
    return {
        "copies": copies,
        "standard_error_of_a_point": point,
        "standard_error_of_the_mean": whole,
        "relative_error_of_a_point": point / scale if average else None,
        "relative_error_of_the_mean": whole / scale if average else None,
    }


def copies_needed(copies, relative_error, target) -> int:
    """Copies that bring ``relative_error``, found with ``copies``, down to ``target``.

    The error of an average falls as 1/sqrt(copies), so n = copies (error / target)^2.
    """
    if min(copies, target) <= 0 or relative_error < 0:
        raise ValueError("Copies and target must be positive.")
    return max(2, math.ceil(copies * (relative_error / target) ** 2 - 1e-9))


def _error_copies(request):
    """Number of copies whose spread can be measured in one pass, else 0."""
    return 0 if len(_focus_samples(request)) > 1 else options_from(request).copies


def _scan_potential(native, request):
    """The potential of a rigid specimen, calculated once instead of once for every block of a scan."""
    slices, points = len(native.potential), np.prod(native.potential.gpts)
    if options_from(request).copies or slices * points * 4 > MAX_POTENTIAL_BYTES:
        return native.potential
    return native.potential.build().compute()


def specimen_middle(native) -> np.ndarray:
    """Middle of the specimen's outline as seen on screen, in box coordinates (right, up).

    A crystal's box can hold many copies of the specimen. They are all equivalent; the
    copy nearest to the middle of the box is used.
    """
    seen = native.atoms.positions[:, :2]
    middle = (seen.min(axis=0) + seen.max(axis=0)) / 2
    if native.preparation["potential_periodic"]:
        box = np.diag(np.asarray(native.preparation["prepared_cell_angstrom"]))[:2]
        unit = np.array(native.preparation["unit_box_angstrom"][:2])
        middle = middle + np.rint((box / 2 - middle) / unit) * unit
    return middle


def scan_region(request, native) -> tuple[np.ndarray, np.ndarray]:
    """``(start, end)`` of the scanned area in the box, in Å, with x along screen right.

    By default: one repeat of a crystal, or the outline of a particle plus a margin.
    The probe stops in the middle of each pixel of this area, see :func:`scan_points`.
    """
    box = np.diag(np.asarray(native.preparation["prepared_cell_angstrom"]))[:2]
    region = request.scan.region_angstrom
    if region is not None:
        centre, size = specimen_middle(native) + np.array(region[:2]), np.array(region[2:])
        start, end = centre - size / 2, centre + size / 2
    elif native.preparation["potential_periodic"]:
        return np.zeros(2), np.array(native.preparation["unit_box_angstrom"][:2])
    else:
        outline = native.atoms.positions[:, :2]
        start, end = outline.min(axis=0) - PROBE_MARGIN_ANGSTROM, outline.max(axis=0) + PROBE_MARGIN_ANGSTROM
        start, end = np.maximum(start, 0), np.minimum(end, box)
    if np.any(end <= start) or (
        not native.preparation["potential_periodic"] and (np.any(start < -1e-9) or np.any(end > box + 1e-9))
    ):
        raise WorkbenchError(
            "bad_scan", "The scan area lies outside the calculation box.", "Choose a smaller area, or fit a larger box."
        )
    return start, end


def scan_points(start, end, step) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(first point, step, shape)`` that divide an area into whole pixels.

    A picture draws point k as a square of one step. The probe therefore stands in the
    middle of that square, at start + (k + 1/2) step: the picture, its scale and the chosen
    area then agree with the true positions, and one repeat of a crystal stays exactly one
    repeat, because the points are still evenly spaced across it.
    """
    shape = np.maximum(1, np.ceil((end - start) / step - 1e-9)).astype(int)
    step = (end - start) / shape
    return start + step / 2, step, shape


def scan_step(request) -> float:
    """Requested step, or the largest that the probe's resolution allows (Nyquist)."""
    if request.scan.step_angstrom:
        return request.scan.step_angstrom
    return 0.9 * electron_wavelength(request.microscope.voltage_kv) / (4 * request.probe.semiangle_mrad * 1e-3)


def _check_angles(request, native, outer):
    """Refuse a detector that reaches past the last angle the wave still carries."""
    pixel = max(native.potential.sampling)
    limit = largest_angle(request.microscope.voltage_kv, pixel)
    if outer > limit:
        needed = math.ceil(request.numerics.grid_points * outer / limit / 16) * 16
        raise WorkbenchError(
            "detector_too_wide",
            f"A detector reaches {outer:g} mrad, but this calculation only holds angles up to {limit:.0f} mrad.",
            f"Use at least {needed} grid points, or a smaller outer angle.",
        )
    return limit


def _detectors(request, native):
    engine, limit = backend.abtem, _check_angles(request, native, request.probe.semiangle_mrad)
    out = []
    for detector in request.scan.detectors:
        outer = limit if detector.outer_mrad is None else detector.outer_mrad
        _check_angles(request, native, outer)
        if detector.kind == "annular":
            out.append(engine.AnnularDetector(inner=detector.inner_mrad, outer=outer))
        else:  # four quadrants, the first one from screen right to screen up
            out.append(
                engine.SegmentedDetector(
                    nbins_radial=1, nbins_azimuthal=4, inner=detector.inner_mrad, outer=outer, rotation=0.0
                )
            )
    return out


def _scan_blocks(start, step, shape):
    """Complete rows of the scan, a few at a time, at exactly the planned positions."""
    for first in range(0, shape[0], ROWS_PER_STEP):
        rows = min(ROWS_PER_STEP, shape[0] - first)
        yield (
            first,
            rows,
            backend.abtem.GridScan(
                start=(start[0] + first * step[0], start[1]),
                end=(start[0] + (first + rows) * step[0], start[1] + shape[1] * step[1]),
                gpts=(rows, shape[1]),
                endpoint=False,
            ),
        )


def _scan(request, native, detectors, progress, copies=0):
    """Measurements for every detector as arrays [scan x, scan y, ...], and their spreads.

    Returns ``(arrays, measurements, first point, step, spreads)``. ``copies`` above 1: the
    potential was built with ``keep_copies``, and the spreads between copies are wanted.
    """
    start, step, shape = scan_points(*scan_region(request, native), scan_step(request))
    focus = _focus_samples(request)
    totals = None
    if request.scan.prism_interpolation:
        matrix = backend.abtem.SMatrix(
            potential=native.potential,
            energy=request.microscope.voltage_kv * 1e3,
            semiangle_cutoff=request.probe.semiangle_mrad,
            interpolation=request.scan.prism_interpolation,
            **({"device": request.numerics.device} if request.numerics.device != "cpu" else {}),
        )
        area = backend.abtem.GridScan(
            start=tuple(start), end=tuple(start + shape * step), gpts=tuple(shape), endpoint=False
        )
        for offset, weight in focus:
            ctf = backend.abtem.CTF(
                energy=request.microscope.voltage_kv * 1e3,
                semiangle_cutoff=request.probe.semiangle_mrad,
                **{**native.ctf_parameters, "defocus": native.ctf_parameters["defocus"] + offset},
            )
            found = matrix.scan(scan=area, detectors=list(detectors), ctf=ctf)
            found, arrays, spreads = _compute_together(found, copies)
            totals = [a * weight + (0 if totals is None else t) for a, t in zip(arrays, totals or arrays, strict=True)]
        return totals, found, start, step, spreads
    blocks = list(_scan_blocks(start, step, shape))
    potential = _scan_potential(native, request)
    done, parts = 0, []
    for offset, weight in focus:
        probe = _probe_at_focus(native, request, offset)
        for first, rows, block in blocks:
            found, arrays, spreads = _compute_together(
                probe.scan(potential, scan=block, detectors=list(detectors)), copies
            )
            parts.append((rows, spreads))
            if totals is None:
                totals = [np.zeros((shape[0], *a.shape[1:]), np.float32) for a in arrays]
            for total, array in zip(totals, arrays, strict=True):
                total[first : first + rows] += array.reshape(rows, *total.shape[1:]) * weight
            done += 1
            progress(f"computing {100 * done // (len(blocks) * len(focus))}%")
    joined = []
    for index in range(len(totals) if copies > 1 else 0):
        weights = [rows / shape[0] for rows, _ in parts]
        variance = np.concatenate([s[index][0].reshape(rows, *totals[index].shape[1:]) for rows, s in parts])
        joined.append((variance, sum(w * s[index][1] for w, (_, s) in zip(weights, parts, strict=True))))
    return totals, found, start, step, joined


def _blur(image, request, native, step):
    """Finite source size: a Gaussian of the given full width at half maximum."""
    width = request.probe.source_size_angstrom
    if not width:
        return image
    from scipy.ndimage import gaussian_filter

    whole_crystal = native.preparation["potential_periodic"] and request.scan.region_angstrom is None
    return gaussian_filter(image, width * FWHM_TO_SIGMA / step, mode="wrap" if whole_crystal else "nearest")


def _scan_channel(name, image, step, quantity="fraction of the beam"):
    image = np.asarray(image, np.float64)
    spacing = (float(step[0]), float(step[1]))
    return Channel(name, _screen(image).astype(np.float32), spacing, "Å", quantity)


def _with_dose(image, request, step, rng):
    dose = request.scan.dose_per_angstrom2
    if dose is None:
        return None
    return rng.poisson(np.clip(image, 0, None) * dose * step[0] * step[1]).astype(np.float64)


def _dpc(quadrants):
    """Differences of opposite quadrants over their sum: right minus left, top minus bottom."""
    total = quadrants.sum(axis=-1)
    safe = np.where(total > 0, total, 1)
    # abTEM numbers segments by angle from +x; each one starts at its own edge.
    right = quadrants[..., 0] + quadrants[..., 3] - quadrants[..., 1] - quadrants[..., 2]
    top = quadrants[..., 0] + quadrants[..., 1] - quadrants[..., 2] - quadrants[..., 3]
    return right / safe, top / safe


def run_stem(request, progress) -> Run:
    copies = _error_copies(request)
    native = build_native(request, keep_copies=copies > 1)
    detectors = _detectors(request, native)
    totals, _, start, step, spreads = _scan(request, native, detectors, progress, copies)
    rng = np.random.default_rng(request.scan.seed)
    channels = []
    for detector, total in zip(request.scan.detectors, totals, strict=True):
        if detector.kind == "annular":
            image = _blur(total, request, native, step)
            counts = _with_dose(image, request, step, rng)
            if counts is not None:
                channels.append(_scan_channel(detector.name, counts, step, "electrons"))
            channels.append(_scan_channel(detector.name + (" (no noise)" if counts is not None else ""), image, step))
        else:
            segments = total.reshape(*total.shape[:2], -1)
            segments = np.stack([_blur(segments[..., i], request, native, step) for i in range(4)], axis=-1)
            for label, image in zip(("right − left", "top − bottom"), _dpc(segments), strict=True):
                channels.append(_scan_channel(f"{detector.name} {label}", image, step, "difference over sum"))
    record = _probe_metadata(request, native, start, step)
    if spreads:  # before blurring by the source size, which lowers the error of a point
        record["statistical_error"] = {
            detector.name: statistical_error(total, *spread)
            for detector, total, spread in zip(request.scan.detectors, totals, spreads, strict=True)
            if detector.kind == "annular"
        }
    return channels, {}, record


def run_4dstem(request, progress) -> Run:
    native = build_native(request)
    limit = _check_angles(request, native, request.scan.max_angle_mrad or request.probe.semiangle_mrad)
    engine = backend.abtem
    wide = request.scan.max_angle_mrad or min(limit, 2 * request.probe.semiangle_mrad)
    detector = engine.PixelatedDetector(max_angle=float(wide))
    totals, found, start, step, _ = _scan(request, native, [detector], progress)
    data, pattern = totals[0], found[0]
    angular = [float(v) for v in pattern.angular_sampling]
    reciprocal = [float(v) for v in pattern.sampling]
    half = [(size // 2) for size in data.shape[2:]]
    kx, ky = (
        (np.arange(size) - middle) * spacing
        for size, middle, spacing in zip(data.shape[2:], half, angular, strict=True)
    )
    radius = np.hypot(kx[:, None], ky[None])
    inside = radius <= request.probe.semiangle_mrad
    total = data.sum(axis=(2, 3))

    def scan(name, image, quantity="fraction of the beam"):
        return _scan_channel(name, _blur(image, request, native, step), step, quantity)

    safe = np.where(total > 0, total, 1)
    channels = [
        scan("Virtual bright field", (data * inside).sum(axis=(2, 3))),
        scan("Virtual dark field", (data * ~inside).sum(axis=(2, 3))),
        scan("Centre of mass, right", (data * kx[:, None]).sum(axis=(2, 3)) / safe, "mrad"),
        scan("Centre of mass, up", (data * ky[None]).sum(axis=(2, 3)) / safe, "mrad"),
        Channel(
            "Average pattern",
            _screen(data.mean(axis=(0, 1))).astype(np.float32),
            tuple(reciprocal),
            "1/Å",
            "fraction of the beam per pixel",
        ),
    ]
    record = _probe_metadata(request, native, start, step)
    record.update(
        data_axes=["scan right", "scan up", "k right", "k up"],
        angular_sampling_mrad=angular,
        reciprocal_sampling_inverse_angstrom=reciprocal,
        zero_angle_index=half,
    )
    return channels, {"data_4d": data}, record


def run_cbed(request, progress) -> Run:
    native = build_native(request)
    _check_angles(request, native, request.probe.semiangle_mrad)
    position = specimen_middle(native) + np.array(request.probe.position_angstrom, float)
    limit = "cutoff" if request.diffraction.max_angle_mrad is None else float(request.diffraction.max_angle_mrad)
    total = None
    for offset, weight in _focus_samples(request):
        probe = _probe_at_focus(native, request, offset)
        waves = probe.build(backend.abtem.CustomScan([tuple(position)], squeeze=True), lazy=True)
        pattern = waves.multislice(native.potential).diffraction_patterns(max_angle=limit)
        (pattern,), (array,), spreads = _compute_together(pattern, _error_copies(request))
        array = array.reshape(array.shape[-2:]) * weight
        total = array if total is None else total + array
        progress("computing")
    reciprocal = tuple(float(v) for v in pattern.sampling)
    channels = [
        Channel("Pattern", _screen(total).astype(np.float32), reciprocal, "1/Å", "fraction of the beam per pixel")
    ]
    record = _probe_metadata(request, native, position, None)
    record.update(
        probe_position_angstrom=position.tolist(),
        reciprocal_sampling_inverse_angstrom=list(reciprocal),
        angular_sampling_mrad=[float(v) for v in pattern.angular_sampling],
        zero_angle_index=[size // 2 for size in total.shape],
    )
    if spreads:
        record["statistical_error"] = {"Pattern": statistical_error(total, *spreads[0])}
    return channels, {}, record


def run_exit_wave(request, progress) -> Run:
    native = build_native(request)
    wave = native.wave.multislice(native.potential).compute()
    planes = backend._thickness_planes(native.potential, options_from(request))
    spacing = tuple(float(v) for v in native.potential.sampling)
    channels, arrays = [], {}
    for index, thickness in planes:
        values = np.asarray(wave.array if index is None else wave.array[index])
        label = "" if index is None else f", {thickness:.1f} Å"
        channels += [
            Channel(f"Phase{label}", _screen(np.angle(values)).astype(np.float32), spacing, "Å", "rad"),
            Channel(
                f"Amplitude{label}", _screen(np.abs(values)).astype(np.float32), spacing, "Å", "incident amplitude = 1"
            ),
        ]
    arrays["exit_wave"] = np.asarray(wave.array)
    record = _common_metadata(request, native)
    record.update(
        actual_sampling_angstrom=list(spacing),
        data_axes=["x (screen right)", "y (screen up)"],
        thicknesses_angstrom=[t for _, t in planes if t is not None],
    )
    return channels, arrays, record


def _common_metadata(request, native):
    options = options_from(request)
    return {
        "mode": request.mode,
        "ase_view_axes": request.view_axes.tolist(),
        "orientation_transform": "ase_view_matrix",
        "preparation": native.preparation,
        "accelerating_voltage": request.microscope.voltage_kv * 1e3,
        "engine_options": backend._options_record(options),
        "image_presentation": "ase_gui_screen",
        "abtem_version": backend.ABTEM_VERSION,
        "ase_version": backend.ASE_VERSION,
        "actual_real_space_sampling_angstrom": [float(v) for v in native.potential.sampling],
    }


def _probe_metadata(request, native, start, step):
    pixel = max(native.potential.sampling)
    record = _common_metadata(request, native)
    record.update(
        probe_semiangle_mrad=request.probe.semiangle_mrad,
        engine_probe_parameters={key: float(value) for key, value in native.ctf_parameters.items()},
        defocus_reference="specimen_centre",
        specimen_middle_angstrom=specimen_middle(native).tolist(),
        largest_angle_mrad=largest_angle(request.microscope.voltage_kv, pixel),
        focus_offsets_and_weights=_focus_samples(request),
    )
    if step is not None:
        record.update(
            actual_sampling_angstrom=[float(v) for v in step],
            scan_start_angstrom=[float(v) for v in start],  # where the probe stands for the first point
            scan_points="pixel_centres",  # absent in results of version 2.1, whose points are at pixel corners
        )
    return record


RUNNERS = {"stem": run_stem, "cbed": run_cbed, "4dstem": run_4dstem, "exit_wave": run_exit_wave}
