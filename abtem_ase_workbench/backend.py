"""The scripting surface for TEM images and diffraction patterns, on ASE and abTEM.

Front-end-agnostic: no Qt and no Tk. Every name that earlier versions offered here
can still be imported from here. The work is done in

    orientation.py   view matrices, turning a copy of the atoms
    cells.py         exact rectangular boxes for crystals
    preparation.py   abTEM's potential, checked against the box asked for
    imaging.py       plane wave, lens, focus
    pictures.py      counts, pictures, records and files

Pipeline: copy the atoms, turn them, find an exact box, build the potential,
multislice, lens, intensity, Poisson noise, picture and record.

ROTATE THE STRUCTURE, NOT THE CAMERA. abTEM always simulates along +z, so the
orientation is a rigid rotation of a *copy* of the atoms. The input for it is the
exact 3x3 view matrix of the window (``gui.axes`` in ASE). Angles about x, y and z
are accepted for scripts written for version 1.
"""

import datetime
import importlib
import importlib.metadata
import importlib.util
import json
import os
from typing import Any

import ase
import numpy as np
from ase import Atoms
from ase.io import read as _ase_read
from numpy.typing import ArrayLike

from .cells import (
    MAX_LATTICE_INDEX,
    MAX_PREPARED_ATOMS,
    rectangular_supercell,
)
from .cells import check_finite_box as _check_finite_box
from .cells import exact_supercell as _exact_supercell
from .imaging import angular_spread_to_engine, focal_distribution, lens_settings
from .imaging import image_intensity as _image_intensity
from .imaging import mean_over_ensemble as _mean_over_ensemble
from .imaging import plane_wave as _plane_wave
from .imaging import supported_lens_settings as _abtem_ctf_supported_keys
from .orientation import apply_view_rotation, apply_xyz_rotation, resolve_rotate_cell, rotation_mode_name
from .orientation import validated_view_axes as _validated_view_axes
from .pictures import abtem_array_to_ase_screen, poisson_noise, safe_normalize, save_gray_png, save_with_record
from .pictures import add_annotations as _add_annotations
from .pictures import center_crop as _center_crop
from .pictures import grid_record as _grid_metadata
from .pictures import validate_dose as _validate_dose
from .preparation import DEFAULT_OPTIONS, EngineOptions, _add_vibration, _count_sliced_atoms, _planes_nearest
from .preparation import options_record as _options_record
from .preparation import prepare_potential as _prepare_potential
from .preparation import thickness_planes as _thickness_planes

# Public names. The aliases above that begin with an underscore stay as well, because
# core/engine.py and older scripts use them; see docs/COMPATIBILITY.md.
__all__ = [
    "ABTEM_VERSION",
    "ASE_VERSION",
    "DEFAULT_OPTIONS",
    "HAVE_ABTEM",
    "MAX_LATTICE_INDEX",
    "MAX_PREPARED_ATOMS",
    "EngineOptions",
    "abtem",
    "abtem_array_to_ase_screen",
    "angular_spread_to_engine",
    "apply_view_rotation",
    "apply_xyz_rotation",
    "focal_distribution",
    "poisson_noise",
    "prism_is_reliable",
    "rectangular_supercell",
    "resolve_rotate_cell",
    "rotation_mode_name",
    "safe_normalize",
    "save_gray_png",
    "simulate_diffraction_from_atoms",
    "simulate_tem_from_atoms",
    "simulate_tem_from_file",
]

ASE_VERSION = ase.__version__

# abTEM is imported with the first simulation, because importing it takes longer
# than starting a window. Until then only its presence and version are looked up.
abtem: Any = None
HAVE_ABTEM = importlib.util.find_spec("abtem") is not None
try:
    ABTEM_VERSION = importlib.metadata.version("abtem") if HAVE_ABTEM else None
except importlib.metadata.PackageNotFoundError:  # a source folder on the path, without package data
    ABTEM_VERSION = None


def _load_abtem():
    """Import abTEM lazily on first simulation, not when the GUI starts."""
    global abtem, HAVE_ABTEM, ABTEM_VERSION
    if not HAVE_ABTEM:
        raise RuntimeError("abTEM is not installed. Install it with `pip install abtem`.")
    if abtem is not None:
        return abtem
    try:
        abtem = importlib.import_module("abtem")
    except Exception as exc:  # a broken engine or dependency can raise anything; the cause is kept
        HAVE_ABTEM = False
        raise RuntimeError(f"abTEM is installed but could not be imported: {exc}") from exc
    ABTEM_VERSION = getattr(abtem, "__version__", ABTEM_VERSION)
    return abtem


def prism_is_reliable() -> bool:
    """abTEM 1.0.10 returns wrong PRISM intensities with any aberration or defocus:
    more electrons than there are in the beam. Checked against its own multislice."""
    try:
        return tuple(int(part) for part in str(ABTEM_VERSION).split(".")[:2]) >= (1, 1)
    except ValueError:
        return True  # a development version


def _positive_integer(value, name):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a positive integer.")
    try:
        valid = np.ndim(value) == 0 and np.isfinite(value) and int(value) == value and value > 0
    except (TypeError, ValueError, OverflowError):
        valid = False
    if not valid:
        raise ValueError(f"{name} must be a positive integer.")
    return int(value)


# ---------------------------------------------------------------------------
# steps that both entry points share
# ---------------------------------------------------------------------------
def _turned_about_axis(atoms, angle, axis, rotate_cell):
    """Version 1: one rotation about one axis."""
    work = atoms.copy()
    work.rotate(float(angle), axis, rotate_cell=rotate_cell)
    if not rotate_cell:
        work.set_cell(atoms.cell, scale_atoms=False)
        work.set_pbc(atoms.pbc)
    work.center()
    return work


def _oriented_copy(atoms, view_axes, pre_rotation, rotation_angle, rotation_axis, rotate_cell):
    """``(turned copy, record)``. The first orientation given counts, in the order of the arguments."""
    rotate_cell = resolve_rotate_cell(atoms, rotate_cell)
    angles, axes, transform, turned = None, None, "none", False
    if view_axes is not None:
        axes = _validated_view_axes(view_axes)
        work = apply_view_rotation(atoms, axes, recenter=True, rotate_cell=rotate_cell)
        transform, turned = "ase_view_matrix", not np.allclose(axes, np.eye(3), atol=1e-12)
    elif pre_rotation is not None and any(float(angle) != 0.0 for angle in pre_rotation):
        x, y, z = (float(angle) for angle in pre_rotation)
        work = apply_xyz_rotation(atoms, x, y, z, recenter=True, rotate_cell=rotate_cell)
        angles, transform, turned = [x, y, z], "legacy_xyz", True
    elif rotation_angle and float(rotation_angle) != 0.0:
        work = _turned_about_axis(atoms, rotation_angle, rotation_axis, rotate_cell)
        transform, turned = "legacy_axis_angle", True
    else:
        work = atoms.copy()
    if np.any(atoms.pbc) and turned and not rotate_cell:
        raise ValueError("Periodic specimen rotations must rotate the lattice with the atoms; use rotate_cell=True.")
    return work, {
        "rotation_angle": float(rotation_angle),
        "rotation_axis": str(rotation_axis),
        "xyz_rotation": angles,
        "ase_view_axes": None if axes is None else axes.tolist(),
        "orientation_transform": transform,
        "rotate_cell": rotate_cell,
        "rotation_mode": rotation_mode_name(rotate_cell),
        "rotation_applied": turned,
    }


def _specimen_record(atoms, output_file, orientation, preparation):
    """The part of a record that describes the specimen and how it was prepared."""
    return {
        "input_file": None,
        "output_image": os.path.basename(output_file) if output_file else None,
        **orientation,
        "orthogonalized": preparation["orthogonalization_occurred"],
        "preparation": preparation,
        "structure_pbc": atoms.pbc.tolist(),
        "source_cell_angstrom": atoms.cell.array.tolist(),
    }


def _finished(img, metadata, grid_metadata, axis_names, as_seen, extra_metadata, output_file):
    """Turn the picture to the view that was simulated, complete its record, and save both.

    Runs with a view matrix give an ordinary picture, row 0 at the top. Runs with
    angles, or without any orientation, keep abTEM's array order, as in version 1.
    """
    right, up = axis_names
    if as_seen:
        img = abtem_array_to_ase_screen(img)
    metadata |= grid_metadata
    metadata["returned_array_shape"] = list(img.shape)
    metadata["returned_axis_order"] = [f"{up}_down", right] if as_seen else [right, up]
    _add_annotations(metadata, extra_metadata)
    if output_file:
        save_with_record(img, output_file, metadata)
    return img, metadata


def _presentation(as_seen):
    return "ase_gui_screen" if as_seen else "abtem_raw_array"


def _versions_record():
    return {
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "abtem_version": ABTEM_VERSION,
        "ase_version": ASE_VERSION,
    }


def _centre_to_plane(potential, depth):
    """Distance from the middle of the atoms above ``depth`` to that plane."""
    heights = np.asarray(potential.frozen_phonons.atoms.positions[:, 2])
    above = heights[heights <= depth]
    return float(depth - (above.min() + above.max()) / 2) if len(above) else 0.0


def _at_plane(measurement, index, options):
    if index is None:
        return measurement
    return measurement[(slice(None), index)] if options.phonon_configurations else measurement[index]


# ---------------------------------------------------------------------------
# main entry points
# ---------------------------------------------------------------------------
def simulate_tem_from_atoms(
    atoms: Atoms,
    output_file: str | None = None,
    rotation_angle: float = 0.0,
    rotation_axis: str = "z",
    pre_rotation: tuple[float, float, float] | None = None,
    rotate_cell: bool | None = None,
    view_axes: ArrayLike | None = None,
    voltage: float = 80e3,
    defocus: float = -3.0,
    sampling: float = 0.05,
    dose: float = 5e4,
    image_size: int = 512,
    wave_resolution: int = 512,
    Cs: float = 0.0,
    C5: float = 0.0,
    astigmatism: float = 0.5,
    astigmatism_angle: float = 0.0,
    coma: float = 5.0,
    coma_angle: float = 0.0,
    focal_spread: float = 8.0,
    angular_spread: float = 1.2e-3,
    gaussian_spread: float | None = None,
    rng_seed: int = 12345,
    extra_metadata: dict | None = None,
    defocus_reference: str = "exit_face",
    options: EngineOptions = DEFAULT_OPTIONS,
    collect: dict | None = None,
) -> tuple[np.ndarray, dict]:
    """Run a normal-mode TEM simulation from an already-loaded ASE ``Atoms``.

    Orientation of the (copied) structure, in priority order:
      * ``view_axes=gui.axes`` -- exact ASE GUI view matrix (preferred).  This
        is the canonical GUI pathway and avoids Euler reconstruction errors.
      * ``pre_rotation=(x, y, z)`` -- legacy fixed X -> Y -> Z degrees.
      * else single-axis ``rotation_angle`` about ``rotation_axis`` (legacy).

    ``defocus_reference`` says where ``defocus`` is measured from: the
    ``"exit_face"`` of the calculation box (abTEM's own plane, the default for
    existing scripts) or the ``"specimen_centre"``, which does not change when
    vacuum is added around the specimen.

    ``options`` (:class:`EngineOptions`) holds the settings added in version 2.1.
    ``collect``, if given, is a dictionary that receives what the picture is made
    from: ``intensity`` and ``counts`` as abTEM arrays (x first, nothing scaled), the
    ``exit_wave`` measurement, and ``series`` with one entry per thickness.

    Returns ``(image_array, metadata)`` -- a normalized [0, 1] grayscale image
    and a JSON-serializable metadata dict. The input ``atoms`` is never mutated.
    """
    if defocus_reference not in ("exit_face", "specimen_centre"):
        raise ValueError("defocus_reference must be 'exit_face' or 'specimen_centre'.")
    image_size = _positive_integer(image_size, "image_size")
    wave_resolution = _positive_integer(wave_resolution, "wave_resolution")
    dose = _validate_dose(dose)
    _load_abtem()  # lazy: first physics request pays the abTEM import cost
    if atoms is None or len(atoms) == 0:
        raise ValueError("No atoms to simulate.")

    # 1/2) Orient a copy -- never touch the caller's object.
    work, orientation = _oriented_copy(atoms, view_axes, pre_rotation, rotation_angle, rotation_axis, rotate_cell)

    # 3) PlaneWave (sampling only -> avoids overspecified-grid warning).
    wave = _plane_wave(voltage, sampling, options)
    potential, preparation = _prepare_potential(work, wave_resolution, options)
    exit_wave: Any = wave.multislice(potential)

    # 4) The exit wave must be refocused by the extra distance it travelled.
    engine_defocus = float(defocus)
    if defocus_reference == "specimen_centre":
        engine_defocus += preparation["specimen_centre_to_exit_face_angstrom"]
    lens = {
        "Cs": Cs,
        "C5": C5,
        "astigmatism": astigmatism,
        "astigmatism_angle": astigmatism_angle,
        "coma": coma,
        "coma_angle": coma_angle,
        "focal_spread": focal_spread,
        "angular_spread": angular_spread,
    }
    ctf_kwargs, unsupported_ctf = lens_settings(
        {"defocus": engine_defocus, **lens, "gaussian_spread": gaussian_spread}, options
    )

    # 5) Intensity (compute the lazy measurement into real numpy) and counts.
    planes = _thickness_planes(potential, options)
    if len(planes) > 1 or options.focal_samples:
        exit_wave = exit_wave.compute()
    rng = np.random.default_rng(rng_seed)
    series, intensity = [], None
    for index, thickness in planes:
        if index is not None and defocus_reference == "specimen_centre":
            engine_defocus = float(defocus) + _centre_to_plane(potential, thickness)
        intensity = _image_intensity(
            _at_plane(exit_wave, index, options),
            float(voltage),
            {**ctf_kwargs, "defocus": engine_defocus},
            options.focal_samples,
        )
        series.append(
            {
                "thickness_angstrom": thickness,
                "engine_defocus_angstrom": engine_defocus,
                "intensity": np.asarray(intensity.array),
                "counts": poisson_noise(intensity, dose, rng),
            }
        )
    if collect is not None:
        collect.update(
            series=series,
            intensity=series[-1]["intensity"],
            counts=series[-1]["counts"],
            exit_wave=exit_wave,
            potential=potential,
        )

    # 6) Crop, scale for display, and record. The picture shows the full thickness.
    img = safe_normalize(series[-1]["counts"][:image_size, :image_size])
    as_seen = view_axes is not None
    metadata = {
        **_specimen_record(atoms, output_file, orientation, preparation),
        "accelerating_voltage": float(voltage),
        "defocus": float(defocus),
        "engine_options": _options_record(options),
        "defocus_reference": defocus_reference,
        "engine_defocus_angstrom": engine_defocus,
        "sampling": float(sampling),
        "electron_dose": float(dose),
        "electron_dose_units": "electrons/angstrom^2",
        "image_size": image_size,
        "wave_resolution": wave_resolution,
        "ctf_parameters": {
            **{name: float(value) for name, value in lens.items()},
            "angular_spread_units": "rad",
            "engine_angular_spread_mrad": ctf_kwargs.get("angular_spread"),
            "gaussian_spread": None if gaussian_spread is None else float(gaussian_spread),
        },
        "ctf_unsupported_ignored": {name: float(value) for name, value in unsupported_ctf.items()},
        "noise_applied": True,  # zero dose intentionally yields zero electron counts
        "image_presentation": _presentation(as_seen),
        "rng_seed": int(rng_seed),
        **_versions_record(),
    }
    grid_metadata = _grid_metadata(intensity, img, (0, 0), sampling)
    return _finished(img, metadata, grid_metadata, ("x", "y"), as_seen, extra_metadata, output_file)


def simulate_tem_from_file(input_file: str, output_file: str | None, *arguments, **settings) -> tuple[np.ndarray, dict]:
    """Load a structure with ``ase.io.read`` and run :func:`simulate_tem_from_atoms`.

    Everything after ``output_file`` is passed on unchanged, in the same order and
    with the same defaults.
    """
    atoms: Any = _ase_read(input_file)  # the last image of a file with several, as ASE does
    img, metadata = simulate_tem_from_atoms(atoms, output_file, *arguments, **settings)
    metadata["input_file"] = os.path.basename(input_file)
    if output_file:
        with open(os.path.splitext(output_file)[0] + ".json", "w") as fh:
            json.dump(metadata, fh, indent=2)
    return img, metadata


def simulate_diffraction_from_atoms(
    atoms: Atoms,
    output_file: str | None = None,
    rotation_angle: float = 0.0,
    rotation_axis: str = "z",
    pre_rotation: tuple[float, float, float] | None = None,
    rotate_cell: bool | None = None,
    view_axes: ArrayLike | None = None,
    voltage: float = 80e3,
    sampling: float = 0.05,
    wave_resolution: int = 512,
    image_size: int = 512,
    max_angle: float | None = None,
    block_direct: bool = False,
    log_scale: bool = True,
    extra_metadata: dict | None = None,
    options: EngineOptions = DEFAULT_OPTIONS,
    collect: dict | None = None,
) -> tuple[np.ndarray, dict]:
    """Compute a plane-wave (SAED-style) diffraction pattern from ASE ``Atoms``.

    Same orientation handling as :func:`simulate_tem_from_atoms` (a rotated
    *copy*; the input is never mutated) — the beam travels along the current
    view direction. Instead of forming an image with a CTF, this returns the
    exit-wave diffraction pattern (reciprocal space). No imaging physics is
    changed; this is an independent pathway.

    Returns ``(image_array, metadata)``. ``max_angle`` is in mrad (None -> the
    grid antialiasing cutoff). ``log_scale`` compresses the large dynamic range
    for display. ``options`` and ``collect`` are as in
    :func:`simulate_tem_from_atoms`; ``series`` then holds diffraction intensities
    as fractions of the incident beam, always including the direct beam.
    """
    image_size = _positive_integer(image_size, "image_size")
    wave_resolution = _positive_integer(wave_resolution, "wave_resolution")
    _load_abtem()  # lazy: first physics request pays the abTEM import cost
    if atoms is None or len(atoms) == 0:
        raise ValueError("No atoms to simulate.")

    work, orientation = _oriented_copy(atoms, view_axes, pre_rotation, rotation_angle, rotation_axis, rotate_cell)
    wave = _plane_wave(voltage, sampling, options)
    potential, preparation = _prepare_potential(work, wave_resolution, options)
    exit_wave: Any = wave.multislice(potential)

    planes = _thickness_planes(potential, options)
    if len(planes) > 1:
        exit_wave = exit_wave.compute()

    def pattern(index, block):
        """Vibrating copies add as intensities; this produces thermal diffuse scattering."""
        limit = "cutoff" if max_angle is None else float(max_angle)  # abTEM: mrad
        waves = _at_plane(exit_wave, index, options)
        found = _mean_over_ensemble(waves.diffraction_patterns(max_angle=limit, block_direct=block))
        return found.compute() if hasattr(found, "compute") else found

    measured = pattern(planes[-1][0], bool(block_direct))
    if collect is not None:
        series = [
            {"thickness_angstrom": thickness, "intensity": np.asarray(pattern(index, False).array)}
            for index, thickness in planes
        ]
        collect.update(series=series, exit_wave=exit_wave, potential=potential)

    shown = np.asarray(measured.array, dtype=float)
    if log_scale:
        shown = np.log1p(np.clip(shown, 0.0, None))
    crop_origin = tuple(max(0, (size - image_size) // 2) for size in shown.shape)
    img = safe_normalize(_center_crop(shown, image_size))
    as_seen = view_axes is not None
    metadata = {
        "mode": "diffraction",
        **_specimen_record(atoms, output_file, orientation, preparation),
        "accelerating_voltage": float(voltage),
        "sampling": float(sampling),
        "wave_resolution": wave_resolution,
        "image_size": image_size,
        "max_angle_mrad": None if max_angle is None else float(max_angle),
        "engine_options": _options_record(options),
        "block_direct": bool(block_direct),
        "log_scale": bool(log_scale),
        "image_presentation": _presentation(as_seen),
        **_versions_record(),
    }
    grid_metadata = _grid_metadata(measured, img, crop_origin, sampling, reciprocal=True)
    grid_metadata["actual_real_space_sampling_angstrom"] = [float(v) for v in potential.sampling]
    return _finished(img, metadata, grid_metadata, ("kx", "ky"), as_seen, extra_metadata, output_file)
