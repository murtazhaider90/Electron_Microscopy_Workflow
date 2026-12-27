"""abtem_tem_backend.py -- reusable TEM simulation backend (abTEM).

Front-end-agnostic. No Qt, no Tkinter, no ASE-GUI imports, so it can be used
from the ASE GUI tool, a plain script, or the old standalone app unchanged.

Pipeline:  copy atoms -> optional rigid rotation -> PlaneWave -> Potential
           -> multislice -> CTF -> intensity -> Poisson noise -> safe
           normalization -> (optional) grayscale PNG + JSON metadata.

Principle: ROTATE THE STRUCTURE, NOT THE CAMERA. abTEM always simulates along
+z; orientation is a rigid rotation of a *copy* of the atoms. The caller's
Atoms object is never mutated.

For ASE-GUI driven runs, the canonical orientation input is the GUI's exact
3x3 ``gui.axes`` view matrix.  ASE projects coordinates as ``positions @
gui.axes``; applying that same matrix to a copied structure therefore makes
abTEM's +z propagation axis see exactly the projection that was on screen.
Euler X/Y/Z rotations are retained only as a backwards-compatible API.

Written against the probed API of abTEM 1.x (top-level `abtem.Potential /
PlaneWave / CTF`, lazy `Images` measurements that must be `.compute()`-d, and
aberrations passed as polar aliases through CTF's kwargs).
"""

import os
import json
import inspect
import datetime
import importlib
import importlib.util
from dataclasses import asdict, dataclass, field, replace

try:
    from importlib import metadata as _importlib_metadata
except Exception:  # pragma: no cover
    _importlib_metadata = None

import numpy as np

from ase.io import read as _ase_read

try:
    import ase

    ASE_VERSION = getattr(ase, "__version__", None)
except Exception:
    ASE_VERSION = None

# IMPORTANT FOR GUI STARTUP SPEED:
# Do not import abTEM at module import time. Importing the full scientific stack
# (abTEM/dask/numba/scipy/...) can dominate Windows/PyInstaller startup.  We
# only detect whether the package exists here, then import it on the first real
# simulation request.
abtem = None
try:
    HAVE_ABTEM = importlib.util.find_spec("abtem") is not None
except Exception:
    HAVE_ABTEM = False
try:
    ABTEM_VERSION = _importlib_metadata.version("abtem") if HAVE_ABTEM and _importlib_metadata is not None else None
except Exception:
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
    except Exception as exc:
        HAVE_ABTEM = False
        raise RuntimeError("abTEM is installed but could not be imported: {}".format(exc)) from exc
    ABTEM_VERSION = getattr(abtem, "__version__", ABTEM_VERSION)
    return abtem


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _abtem_ctf_supported_keys():
    """Set of CTF/aberration keyword names the *installed* abTEM understands.

    abTEM's CTF quietly accepts unknown ``**kwargs`` without error, so passing
    an unsupported key (e.g. ``gaussian_spread`` on abTEM 1.x) would be
    silently ignored. We filter against this set and report anything dropped
    in the metadata instead of pretending it was applied.
    """
    _load_abtem()
    supported = set()
    try:
        params = inspect.signature(abtem.CTF.__init__).parameters
        supported.update(k for k in params if k not in ("self", "kwargs"))
    except Exception:
        pass
    try:
        from abtem.transfer import polar_aliases, polar_symbols

        supported.update(polar_aliases.keys())
        supported.update(polar_symbols.keys())
    except Exception:
        supported.update(
            {
                "defocus",
                "Cs",
                "C5",
                "astigmatism",
                "astigmatism_angle",
                "coma",
                "coma_angle",
            }
        )
    return supported


def angular_spread_to_engine(angular_spread):
    """Convert the workbench angular spread [rad] to abTEM's unit [mrad].

    The public API, presets and GUI express the illumination semi-angle in
    radians.  ``abtem.CTF(angular_spread=...)`` expects milliradians (checked
    in abTEM 1.0.10 and 1.1.0: the envelope divides by 1e3).  Passing radians
    straight through made the spatial-coherence envelope ~1000x too weak.
    """
    return float(angular_spread) * 1e3


def _validate_dose(dose):
    try:
        if isinstance(dose, (bool, np.bool_)) or np.ndim(dose) != 0:
            raise ValueError("Dose must be a scalar number.")
        value = float(dose)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("Electron dose must be finite and nonnegative (electrons/Å²).") from exc
    if not np.isfinite(value) or value < 0:
        raise ValueError("Electron dose must be finite and nonnegative (electrons/Å²).")
    return value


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


def _check_finite_box(work):
    """Reject insufficient vacuum; never resize or tile implicitly."""
    if np.any(work.pbc):
        return
    cell = np.asarray(work.cell)
    # The physical rotation helper may return a skewed cell when explicitly
    # requested. Only the calculation boundary requires an axis-aligned box.
    if not np.allclose(cell, np.diag(np.diag(cell)), atol=1e-9, rtol=0) or np.any(np.diag(cell) <= 0):
        raise ValueError(
            "Finite specimens require a positive axis-aligned calculation box; keep rotate_cell=False and add vacuum."
        )
    if not np.all(np.isfinite(work.positions)):
        raise ValueError("Specimen positions must be finite.")
    if np.any(work.positions < -1e-9) or np.any(work.positions > np.diag(cell) + 1e-9):
        raise ValueError(
            "Oriented finite specimen exceeds its calculation box. Expand the vacuum box before simulation."
        )


@dataclass(frozen=True)
class EngineOptions:
    """Engine settings beyond the original interface. The defaults reproduce it.

    ``beam_tilt``, ``aperture`` are in mrad and lengths in Å, as in abTEM.
    ``phonon_sigmas`` is the root mean square displacement along *one* axis in Å,
    one number or ``{element: number}``. ``aberrations`` uses abTEM's polar names
    (``C12``, ``phi12``, ...) with angles in radians.

    ``projection`` is ``"infinite"`` or ``"finite"`` as in abTEM, or ``"infinite_exact"``:
    infinite projection with atoms placed exactly (see ``core.placement``).
    ``occupancy_copies`` random arrangements fill partly occupied sites; 0 keeps the
    element that ASE loaded.
    """

    slice_thickness: float = 1.0
    parametrization: str = "lobato"
    projection: str = "infinite"
    phonon_configurations: int = 0
    phonon_sigmas: object = None
    phonon_seed: int = 0
    thickness_step: float | None = None
    device: str | None = None
    beam_tilt: tuple = (0.0, 0.0)
    aperture: float | None = None
    focal_samples: int = 0
    aberrations: dict = field(default_factory=dict)
    occupancy_copies: int = 0
    occupancy_seed: int = 1

    @property
    def copies(self):
        """Number of specimens that are averaged; 0 for one specimen at rest."""
        return max(self.phonon_configurations, self.occupancy_copies)


DEFAULT_OPTIONS = EngineOptions()


def prism_is_reliable():
    """abTEM 1.0.10 returns wrong PRISM intensities with any aberration or defocus:
    more electrons than there are in the beam. Checked against its own multislice."""
    try:
        return tuple(int(part) for part in str(ABTEM_VERSION).split(".")[:2]) >= (1, 1)
    except ValueError:
        return True  # a development version


def _options_record(options):
    record = asdict(options)
    record["beam_tilt"] = [float(angle) for angle in options.beam_tilt]
    return record


def _count_sliced_atoms(potential, kwargs):
    """Atoms that abTEM puts into slices, each counted once."""
    if kwargs["projection"] != "infinite":  # there an atom belongs to every slice it reaches
        potential = abtem.Potential(atoms=potential.get_transformed_atoms(), **{**kwargs, "projection": "infinite"})
    slices = potential.get_sliced_atoms()
    return sum(len(slices.get_atoms_in_slices(index)) for index in range(len(potential)))


def _add_arrangements(potential_kwargs, atoms, options, sites, keep_copies=False):
    """Potential of copies in which partly occupied sites are filled at random.

    With vibration, every copy has its own arrangement and its own displacements.
    """
    from .core.specimen_tools import occupied_copies

    if not sites:
        raise ValueError("The specimen has no partly occupied sites to fill; simulation blocked.")
    trajectory = occupied_copies(atoms, options.copies, options.occupancy_seed, sites)
    if options.phonon_configurations:
        trajectory = [
            _phonons(copy, replace(options, phonon_configurations=1), np.random.SeedSequence([options.phonon_seed, i]))
            .to_atoms_ensemble()
            .trajectory[0]
            for i, copy in enumerate(trajectory)
        ]
    for number, copy in enumerate(trajectory):
        _check_all_sliced(copy, potential_kwargs, number)
    ensemble = abtem.AtomsEnsemble(trajectory, ensemble_mean=not keep_copies)
    return abtem.Potential(atoms=ensemble, **potential_kwargs)


def _check_all_sliced(copy, potential_kwargs, number):
    used = _count_sliced_atoms(abtem.Potential(atoms=copy, **potential_kwargs), potential_kwargs)
    if used != len(copy):
        raise ValueError(
            f"Vibration moved atoms out of the box in copy {number + 1}: {used} of {len(copy)} "
            "remain. Add vacuum; simulation blocked."
        )


def _phonons(atoms, options, seed, keep_copies=False):
    """abTEM's displaced copies of ``atoms``."""
    sigmas = options.phonon_sigmas
    if isinstance(sigmas, dict):
        missing = sorted(set(atoms.get_chemical_symbols()) - set(sigmas))
        if missing:
            raise ValueError(f"No vibration amplitude is given for {', '.join(missing)}.")
        sigmas = {symbol: float(sigmas[symbol]) for symbol in sorted(set(atoms.get_chemical_symbols()))}
    if isinstance(seed, np.random.SeedSequence):
        seed = int(seed.generate_state(1)[0])
    return abtem.FrozenPhonons(
        atoms,
        num_configs=int(options.phonon_configurations),
        sigmas=sigmas,
        seed=int(seed),
        ensemble_mean=not keep_copies,
    )


def _add_vibration(potential_kwargs, atoms, options, keep_copies=False):
    """Potential of randomly displaced copies of ``atoms`` (frozen phonons)."""
    phonons = _phonons(atoms, options, options.phonon_seed, keep_copies)
    for number, displaced in enumerate(phonons.to_atoms_ensemble().trajectory):
        _check_all_sliced(displaced, potential_kwargs, number)
    return abtem.Potential(atoms=phonons, **potential_kwargs)


MAX_LATTICE_INDEX = 100  # largest repeat of a lattice vector along a box axis
MAX_PREPARED_ATOMS = 500_000  # larger boxes are refused instead of exhausting memory


def rectangular_supercell(cell, pbc):
    """Integer matrix ``P`` with ``P @ cell`` exactly rectangular along x, y and z.

    Returns ``None`` if there is none with indices up to ``MAX_LATTICE_INDEX``.
    A box axis e needs a lattice vector n @ cell parallel to it, so n must be
    proportional to ``e @ inverse(cell)``. The smallest integer multiple is found by
    trying denominators, and accepted only if the vector is parallel to 1e-8 Å.
    """
    cell = np.asarray(cell, float)
    out = np.eye(3, dtype=int)
    inverse = np.linalg.inv(cell)
    for axis in range(3):
        if not pbc[axis]:
            continue  # the vacuum vector is used once, as it is
        ratio = inverse[axis] / inverse[axis][np.argmax(np.abs(inverse[axis]))]
        for scale in range(1, MAX_LATTICE_INDEX + 1):
            vector = np.rint(ratio * scale).astype(int)
            along = vector @ cell
            if abs(along[axis]) > 1e-6 and np.all(np.abs(np.delete(along, axis)) <= 1e-8):
                out[axis] = vector if along[axis] > 0 else -vector
                break
        else:
            return None
    return out


def _exact_supercell(work, matrix):
    """The atoms of ``matrix @ cell``, made only by adding lattice vectors.

    abTEM 1.1.0 moves atoms that lie within 0.01 Å of a face onto it when it makes
    such a cell, which changes distances. ASE's own supercell does not.
    """
    from ase.build import make_supercell

    source = work.copy()
    source.set_constraint()
    if np.linalg.det(matrix) * np.linalg.det(source.cell.array) < 0:
        raise ValueError("The supercell must be right-handed; simulation blocked.")
    if np.linalg.det(matrix) < 0:  # left-handed input cell: describe the same lattice with c reversed
        source.set_cell(source.cell.array * [[1], [1], [-1]], scale_atoms=False)
        matrix = matrix * [1, 1, -1]
    out = make_supercell(source, matrix, wrap=True)
    shift = (out.positions - np.tile(work.positions, (len(out) // len(work), 1))) @ np.linalg.inv(work.cell.array)
    if not np.allclose(shift, np.rint(shift), atol=1e-6, rtol=0):
        raise ValueError("The supercell moved atoms off their lattice positions; simulation blocked.")
    return out


def _planes_nearest(potential, step):
    """Slice boundaries nearest to every multiple of ``step``, and the exit face.

    abTEM counts whole slices and may make them thinner than requested, so a fixed
    number of slices would give a shorter step. -1 is the entrance face.
    """
    depths = np.cumsum(potential.slice_thickness)
    wanted = np.arange(1, int(np.ceil(depths[-1] / step - 1e-6))) * step
    planes = {int(np.argmin(np.abs(depths - depth))) for depth in wanted}
    return (-1, *sorted(planes | {len(depths) - 1}))


def _prepare_potential(work, resolution, options=DEFAULT_OPTIONS, minimum_extent=None, keep_copies=False):
    """Exact box for abTEM: lattice repeats only, never an affine deformation.

    Exact here means Cartesian equality within 1e-8 Å numerical tolerance. The
    search is bounded, so an orientation that needs a very long repeat is refused
    although it is commensurate. No approximate orientation is accepted.

    ``keep_copies`` makes abTEM return a scan for every random copy instead of the average.
    """
    work = work.copy()
    cell = np.asarray(work.cell).copy()
    pbc = work.pbc.copy()
    if not np.all(np.isfinite(cell)) or not np.all(np.isfinite(work.positions)) or abs(np.linalg.det(cell)) < 1e-12:
        raise ValueError("Specimen requires finite positions and a nonzero calculation cell.")
    finite = not np.any(pbc)
    kind = "finite" if finite else ("3d_periodic" if np.all(pbc) else "2d_periodic")
    if finite:
        _check_finite_box(work)
        candidate = work.copy()
        method = "finite_axis_aligned_box"
    else:
        if np.sum(pbc) != 3:
            # Current supported slab convention is periodic xy, vacuum z.
            if (
                not np.array_equal(pbc, [True, True, False])
                or not np.allclose(cell[:2, 2], 0, atol=1e-8, rtol=0)
                or not np.allclose(cell[2, :2], 0, atol=1e-8, rtol=0)
                or cell[2, 2] <= 0
            ):
                raise ValueError(
                    "Periodic slab orientation is not exactly representable: periodic directions must lie in xy and the nonperiodic vacuum vector along z. Use an aligned slab or an explicitly finite specimen."
                )
            # A sheet thicker than its vacuum vector would wrap onto itself.
            if len(work) and np.ptp(work.positions[:, 2]) > cell[2, 2] + 1e-9:
                raise ValueError(
                    "Periodic slab is thicker than its vacuum cell vector. Add vacuum along z before simulation."
                )
        matrix = rectangular_supercell(cell, pbc)
        if matrix is None:
            raise ValueError(
                "Periodic orientation is not exactly representable by an axis-aligned commensurate cell within the bounded search. Simulation blocked to prevent affine strain; choose an exactly commensurate orientation or an explicitly finite specimen."
            )
        needed = round(abs(np.linalg.det(matrix))) * len(work)
        if needed > MAX_PREPARED_ATOMS:
            raise ValueError(
                f"This orientation repeats exactly only in a cell of {needed:,} atoms, beyond the bounded search; simulation blocked."
            )
        candidate = _exact_supercell(work, matrix)
        diagonal = np.diag(np.diag(candidate.cell.array))
        if not np.allclose(candidate.cell.array, diagonal, atol=1e-8, rtol=0) or np.any(np.diag(diagonal) <= 0):
            raise ValueError("The prepared cell is not rectangular; simulation blocked.")
        lattice = candidate.cell.array @ np.linalg.inv(cell)
        integer_lattice = np.rint(lattice)
        if not np.allclose(integer_lattice @ cell, candidate.cell.array, atol=1e-8, rtol=0):
            raise ValueError(
                "The cell cut is not an exact integer supercell of the oriented lattice; simulation blocked."
            )
        if not np.all(pbc) and (not np.array_equal(integer_lattice[2], [0, 0, 1]) or np.any(integer_lattice[:2, 2])):
            raise ValueError("abTEM preparation would replicate the nonperiodic vacuum direction; simulation blocked.")
        if len(candidate) != needed:
            raise ValueError("The commensurate cut changed the expected atom count; simulation blocked.")
        # Only round numerical zero terms; never scale positions.
        candidate.set_cell(diagonal, scale_atoms=False)
        candidate.set_pbc(pbc)
        method = "exact_integer_supercell"

    # Rotation leaves coordinates such as -1e-17 Å. abTEM 1.0.10 wraps those to
    # exactly the far edge, which belongs to no slice, and silently omits the atom.
    candidate.positions[np.abs(candidate.positions) < 1e-9] = 0.0

    # A focused probe needs room. Whole repeats of the box leave the crystal the same.
    repeats, unit_cell, unit_atoms = (1, 1), candidate.cell.array.copy(), len(candidate)
    if minimum_extent and not finite:
        repeats = tuple(int(np.ceil(minimum_extent / side - 1e-9)) or 1 for side in np.diag(unit_cell)[:2])
        if repeats != (1, 1):
            candidate = candidate.repeat((*repeats, 1))
    kwargs = dict(
        gpts=resolution,
        periodic=not finite,
        parametrization=options.parametrization,
        projection="infinite" if options.projection == "infinite_exact" else options.projection,
        slice_thickness=options.slice_thickness,
        plane="xy",
        origin=(0.0, 0.0, 0.0),
    )
    if options.device:
        kwargs["device"] = options.device
    if options.projection == "infinite_exact":
        from .core.placement import ExactPlacementIntegrals

        kwargs["integrator"] = ExactPlacementIntegrals(options.parametrization)
    if options.thickness_step:
        kwargs["exit_planes"] = _planes_nearest(
            abtem.Potential(atoms=candidate.copy(), **kwargs), options.thickness_step
        )
    potential = abtem.Potential(atoms=candidate.copy(), **kwargs)
    prepared = potential.get_transformed_atoms().copy()
    # Once given a positive diagonal cell, abTEM must have no reason to
    # transform it. Guard this engine boundary, including future API changes.
    if (
        not np.allclose(prepared.cell.array, candidate.cell.array, atol=1e-8, rtol=0)
        or not np.array_equal(prepared.numbers, candidate.numbers)
        or not np.allclose(prepared.positions, candidate.positions, atol=1e-8, rtol=0)
        or not np.array_equal(prepared.pbc, pbc)
    ):
        raise ValueError("abTEM preparation changed the validated specimen geometry; simulation blocked.")
    used = _count_sliced_atoms(potential, kwargs)
    if used != len(prepared):
        raise ValueError(f"abTEM preparation would use {used} of {len(prepared)} atoms; simulation blocked.")
    if options.occupancy_copies:
        from .core.specimen_tools import site_occupancies

        described = candidate.copy()
        described.info = work.info  # a supercell keeps the site numbers but not the table
        sites = site_occupancies(described)
        potential = _add_arrangements(kwargs, candidate.copy(), options, sites, keep_copies)
    elif options.phonon_configurations:
        potential = _add_vibration(kwargs, candidate.copy(), options, keep_copies)
    # Copies differ in elements and positions. Planes are measured on the undisturbed specimen.
    potential.undisturbed_heights = candidate.positions[:, 2].copy()
    changed = len(prepared) != len(work) or not np.allclose(prepared.cell.array, cell, atol=1e-8, rtol=0)
    provenance = {
        "specimen_type": kind,
        "method": method,
        "orthogonalization_occurred": bool(changed),
        "preparation_occurred": not finite,
        "exact_rigid_geometry_preserved": True,
        "oriented_cell_angstrom": cell.tolist(),
        "prepared_cell_angstrom": prepared.cell.array.tolist(),
        "prepared_atom_count": len(prepared),
        "source_oriented_atom_count": len(work),
        "pbc": pbc.tolist(),
        "potential_periodic": bool(potential.periodic),
        "probe_box_repeats_xy": list(repeats),
        "unit_box_angstrom": np.diag(unit_cell).tolist(),
        "unit_box_atom_count": unit_atoms,
        "engine_settings": {
            "parametrization": options.parametrization,
            "projection": options.projection,
            "plane": "xy",
            "origin_angstrom": [0.0, 0.0, 0.0],
            "device": str(potential.device),
        },
        "slice_thickness_angstrom": list(potential.slice_thickness),
        "real_space_grid_shape_xy": list(potential.gpts),
        "real_space_grid_sampling_angstrom": list(potential.sampling),
        # abTEM images the wave at the exit face of the box, so defocus is
        # relative to that plane. Recorded so it can be referred to the specimen.
        "specimen_centre_to_exit_face_angstrom": float(
            prepared.cell.array[2, 2] - (prepared.positions[:, 2].min() + prepared.positions[:, 2].max()) / 2
        ),
        "entrance_face_to_specimen_centre_angstrom": float(
            (prepared.positions[:, 2].min() + prepared.positions[:, 2].max()) / 2
        ),
        "filled_sites": [
            {"atoms": len(members), "occupancy": fractions}
            for members, fractions in (sites if options.occupancy_copies else [])
        ],
        "geometry_tolerance_angstrom": 1e-8,
        "commensurate_search_max_repetitions": MAX_LATTICE_INDEX if not finite else None,
    }
    return potential, provenance


def _grid_metadata(measurement, img, crop_origin, requested_sampling, reciprocal=False):
    spacing = [float(v) for v in measurement.sampling]
    raw_shape = [int(v) for v in measurement.array.shape]
    # Raw crop dimensions remain x,y even for the subsequent screen transpose.
    crop_shape = [min(raw_shape[i] - crop_origin[i], img.shape[i]) for i in range(2)]
    result = {
        "requested_sampling_angstrom": float(requested_sampling),
        "sampling_semantics": "legacy_requested_real_space_sampling",
        "grid_control": "potential_gpts",
        "measurement_shape_xy": raw_shape,
        "crop_origin_xy_pixels": list(crop_origin),
        "crop_shape_xy": crop_shape,
        "measurement_axis_order": ["kx", "ky"] if reciprocal else ["x", "y"],
        "display_normalization": "min_max_to_0_1",
    }
    if reciprocal:
        result.update(
            reciprocal_sampling_inverse_angstrom=spacing,
            angular_sampling_mrad=[float(v) for v in measurement.angular_sampling],
            reciprocal_crop_extent_inverse_angstrom=[crop_shape[i] * spacing[i] for i in range(2)],
            reciprocal_crop_offset_inverse_angstrom=[
                float(measurement.offset[i]) + crop_origin[i] * spacing[i] for i in range(2)
            ],
        )
    else:
        result.update(
            actual_sampling_angstrom=spacing,
            pixel_area_angstrom2=float(np.prod(spacing)),
            field_of_view_angstrom=[crop_shape[i] * spacing[i] for i in range(2)],
        )
    return result


def _add_annotations(metadata, extra_metadata):
    if extra_metadata:
        annotations = dict(extra_metadata)
        metadata["user_metadata"] = annotations
        # Preserve known legacy descriptive GUI fields only. Physical PBC,
        # cell, orientation/settings remain authoritative elsewhere.
        descriptive = {
            "orientation_source",
            "zone_axis_uvw",
            "plane_hkl",
            "nearest_zone_axis",
            "structure_source",
            "structure_database_id",
            "structure_formula",
        }
        for key in descriptive & annotations.keys():
            metadata[key] = annotations[key]


def poisson_noise(measurement, dose, rng):
    """Apply physically correct Poisson shot noise to an abTEM image measurement.

    Expected electron count per pixel is ``intensity * dose * pixel_area``;
    values are clipped non-negative before ``rng.poisson`` (which rejects
    negative lambda). Returns a plain float numpy array rather than mutating in
    place, so it is safe even when the backing array is read-only.
    """
    dose = _validate_dose(dose)
    sx, sy = measurement.sampling
    pixel_area = float(sx) * float(sy)
    expected = np.asarray(measurement.array, dtype=float) * float(dose) * pixel_area
    expected = np.clip(expected, 0.0, None)
    return rng.poisson(expected).astype(float)


def safe_normalize(img):
    """Normalize to [0, 1] without dividing by zero on a flat image."""
    img = np.asarray(img, dtype=float)
    mn = float(img.min())
    mx = float(img.max())
    if mx > mn:
        return (img - mn) / (mx - mn)
    return np.zeros_like(img)


def save_gray_png(img01, path):
    """Save a [0, 1] float image as 8-bit grayscale PNG (matplotlib, else PIL).

    Uses matplotlib's non-interactive Agg ``imsave`` (no pyplot windowing, so
    it never touches any GUI event loop). Falls back to Pillow.
    """
    try:
        import matplotlib
        from matplotlib import image as mpimg
        from matplotlib import cm

        # imsave via matplotlib.image avoids pyplot entirely
        mpimg.imsave(path, img01, cmap="gray", vmin=0.0, vmax=1.0)
        return "matplotlib"
    except Exception:
        pass
    try:
        from PIL import Image

        arr8 = np.clip(np.asarray(img01) * 255.0, 0, 255).astype(np.uint8)
        Image.fromarray(arr8, mode="L").save(path)
        return "PIL"
    except Exception as e:
        raise RuntimeError(f"Could not save PNG: neither matplotlib nor Pillow is available ({e}).")


# ---------------------------------------------------------------------------
# main entry points
# ---------------------------------------------------------------------------
def resolve_rotate_cell(atoms, rotate_cell):
    """Resolve the rotate_cell policy (single source of truth).

    ``None`` -> Auto: rotate the cell only for periodic structures. A finite
    particle / cluster / nanoparticle (no PBC) keeps its vacuum box fixed so
    abTEM does not tile skewed periodic copies. Explicit True/False overrides.
    Returns a plain ``bool``.
    """
    if rotate_cell is None:
        return bool(np.any(atoms.pbc))
    return bool(rotate_cell)


def rotation_mode_name(rotate_cell_bool):
    return "periodic_crystal" if rotate_cell_bool else "finite_particle"


def _validated_view_axes(view_axes):
    """Return ``view_axes`` as a validated proper 3x3 rotation matrix.

    ASE GUI stores its current camera/view orientation in ``gui.axes`` and
    projects Cartesian row-vectors with ``positions @ gui.axes``.  The GUI
    matrix should therefore be orthonormal with determinant +1.  Rejecting a
    malformed matrix here is substantially safer than silently feeding a
    shear/reflection into the simulation geometry.
    """
    axes = np.asarray(view_axes, dtype=float)
    if axes.shape != (3, 3):
        raise ValueError("ASE view matrix must have shape (3, 3).")
    if not np.all(np.isfinite(axes)):
        raise ValueError("ASE view matrix contains non-finite values.")
    if not np.allclose(axes.T @ axes, np.eye(3), atol=1e-6, rtol=0.0):
        raise ValueError("ASE view matrix is not orthonormal.")
    det = float(np.linalg.det(axes))
    if not np.isclose(det, 1.0, atol=1e-6, rtol=0.0):
        raise ValueError("ASE view matrix must be a right-handed rotation (determinant +1).")
    return axes.copy()


def apply_view_rotation(atoms, view_axes, recenter=True, rotate_cell=None):
    """Orient a copied structure using ASE GUI's *exact* current view matrix.

    This is the canonical ASE -> abTEM adapter.  ASE draws/project coordinates
    using ``positions @ gui.axes``.  abTEM propagates along +z, so applying the
    very same matrix to the copied atom coordinates makes the simulation x/y
    projection equal to ASE's current x/y projection, without reconstructing
    the orientation through Euler angles.

    The chemistry/species does not matter; this transform is universal.  The
    only policy branch concerns the simulation cell:

    * finite particle (``rotate_cell=False``): transform atoms only, preserve
      the original vacuum box/PBC, then recenter and reject insufficient boxes;
    * periodic crystal/slab (``rotate_cell=True``): transform both atoms and
      lattice vectors by the same matrix.

    The input ``atoms`` is never mutated.
    """
    axes = _validated_view_axes(view_axes)
    work = atoms.copy()
    rotate_cell = resolve_rotate_cell(work, rotate_cell)

    original_cell = work.cell.copy()
    original_pbc = work.pbc.copy()

    # ASE uses row-vector coordinates and displays X @ axes.  Keep exactly
    # that convention here so the transformed structure is the ASE view made
    # physical under abTEM's fixed +z beam.
    # Constraints (fixed atoms) are for relaxation and must not stop the rotation.
    work.set_positions(np.asarray(work.get_positions(), dtype=float) @ axes, apply_constraint=False)

    if rotate_cell:
        work.set_cell(np.asarray(original_cell.array, dtype=float) @ axes, scale_atoms=False)
    else:
        # Finite-particle anti-tiling rule: the vacuum box is not a specimen
        # orientation and must remain fixed/orthogonal.
        work.set_cell(original_cell, scale_atoms=False)
        work.set_pbc(original_pbc)

    if recenter:
        work.center()
        if not rotate_cell and not np.any(work.pbc):
            _check_finite_box(work)
    return work


def abtem_array_to_ase_screen(array):
    """Convert an abTEM x-first array to a normal image matching ASE GUI.

    abTEM stores 2D arrays as ``array[x, y]`` and its documented projection
    convention differs from ASE's viewer.  A standard image array is
    ``image[row=y_from_top, col=x]``.  Transpose x/y and flip the vertical
    direction so saving/displaying with ordinary top-left image conventions
    preserves the same left/right and up/down orientation the user saw in
    ASE.

    This is a *presentation* transform only; it never changes the physics or
    the structure sent to abTEM.
    """
    arr = np.asarray(array)
    if arr.ndim != 2:
        raise ValueError("Expected a 2D abTEM array.")
    return np.flipud(arr.T).copy()


def apply_xyz_rotation(atoms, x_deg, y_deg, z_deg, recenter=True, rotate_cell=None):
    """Legacy helper: rotate a copied structure in fixed X -> Y -> Z order.

    ``rotate_cell`` policy (single source of truth via :func:`resolve_rotate_cell`):
      * None  -> Auto: rotate the cell for periodic crystals, keep the vacuum
                 box fixed for finite particles.
      * True  -> rotate atoms and cell together (periodic crystal).
      * False -> rotate atoms only; the original orthogonal vacuum/simulation
                 box and PBC are restored so a finite particle stays a single
                 particle in one fixed box (fixes the tiled-copies bug).

    New ASE-GUI runs use :func:`apply_view_rotation` with the exact ``gui.axes``
    matrix instead; this function remains for backwards-compatible scripts and
    explicit Euler workflows. The input ``atoms`` is never mutated.
    """
    work = atoms.copy()
    rotate_cell = resolve_rotate_cell(work, rotate_cell)

    original_cell = work.cell.copy()
    original_pbc = work.pbc.copy()

    work.rotate(float(x_deg), "x", rotate_cell=rotate_cell)
    work.rotate(float(y_deg), "y", rotate_cell=rotate_cell)
    work.rotate(float(z_deg), "z", rotate_cell=rotate_cell)

    # For particles, keep the original orthogonal vacuum/simulation box.
    if not rotate_cell:
        work.set_cell(original_cell, scale_atoms=False)
        work.set_pbc(original_pbc)

    if recenter:
        work.center()
        if not rotate_cell and not np.any(work.pbc):
            _check_finite_box(work)
    return work


def _plane_wave(voltage, sampling, options):
    kwargs = {"device": options.device} if options.device else {}
    if any(options.beam_tilt):
        kwargs["tilt"] = tuple(float(angle) for angle in options.beam_tilt)
    return abtem.PlaneWave(energy=float(voltage), sampling=float(sampling), **kwargs)


def _thickness_planes(potential, options):
    """``[(index, thickness in Å), ...]`` of a thickness series, else ``[(None, None)]``.

    The entrance face, which abTEM also returns, holds no specimen and is left out.
    """
    if not options.thickness_step:
        return [(None, None)]
    return [(index, float(depth)) for index, depth in enumerate(potential.exit_thicknesses) if depth > 0]


def _centre_to_plane(potential, depth):
    """Distance from the middle of the atoms above ``depth`` to that plane."""
    heights = potential.undisturbed_heights
    above = heights[heights <= depth]
    return float(depth - (above.min() + above.max()) / 2) if len(above) else 0.0


def _at_plane(measurement, index, options):
    if index is None:
        return measurement
    return measurement[(slice(None), index)] if options.copies else measurement[index]


def focal_distribution(focal_spread, samples):
    """Focus offsets [Å] and weights of the Gaussian that ``focal_spread`` describes.

    ``focal_spread`` is the 1/e half-width, as in the envelope of the contrast
    transfer function, so the standard deviation is ``focal_spread / sqrt(2)``.
    """
    sigma = float(focal_spread) / np.sqrt(2)
    offsets = np.linspace(-3 * sigma, 3 * sigma, int(samples))
    weights = np.exp(-(offsets**2) / (2 * sigma**2)) if sigma > 0 else np.ones(len(offsets))
    return offsets, weights / weights.sum()


def _mean_over_ensemble(measurement):
    """Average over vibrating copies: their images add as intensities."""
    return measurement.reduce_ensemble() if len(measurement.ensemble_shape) else measurement


def _image_intensity(exit_wave, energy, ctf_kwargs, focal_samples=0):
    """Image intensity, computed. ``focal_samples`` > 1 averages images over focus
    instead of damping the wave with an envelope (the quasi-coherent approximation)."""
    if focal_samples and ctf_kwargs.get("focal_spread"):
        ctf_kwargs = dict(ctf_kwargs)
        offsets, weights = focal_distribution(ctf_kwargs.pop("focal_spread"), focal_samples)
        total = None
        for offset, weight in zip(offsets, weights):
            shifted = {**ctf_kwargs, "defocus": ctf_kwargs.get("defocus", 0.0) + offset}
            image = _image_intensity(exit_wave, energy, shifted)
            total = image * weight if total is None else total + image * weight
        return total
    intensity = exit_wave.apply_ctf(abtem.CTF(energy=energy, **ctf_kwargs)).intensity()
    intensity = _mean_over_ensemble(intensity)
    return intensity.compute() if hasattr(intensity, "compute") else intensity


def simulate_tem_from_atoms(
    atoms,
    output_file=None,
    rotation_angle=0.0,
    rotation_axis="z",
    pre_rotation=None,
    rotate_cell=None,
    view_axes=None,
    voltage=80e3,
    defocus=-3.0,
    sampling=0.05,
    dose=5e4,
    image_size=512,
    wave_resolution=512,
    Cs=0.0,
    C5=0.0,
    astigmatism=0.5,
    astigmatism_angle=0.0,
    coma=5.0,
    coma_angle=0.0,
    focal_spread=8.0,
    angular_spread=1.2e-3,
    gaussian_spread=None,
    rng_seed=12345,
    extra_metadata=None,
    defocus_reference="exit_face",
    options=DEFAULT_OPTIONS,
    collect=None,
):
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
    resolved_rotate_cell = resolve_rotate_cell(atoms, rotate_cell)
    rotation_mode = rotation_mode_name(resolved_rotate_cell)
    rotation_applied = False
    xyz_rotation = None
    ase_view_axes = None
    orientation_transform = "none"
    use_xyz = pre_rotation is not None and any(float(a) != 0.0 for a in pre_rotation)
    if view_axes is not None:
        axes = _validated_view_axes(view_axes)
        work = apply_view_rotation(atoms, axes, recenter=True, rotate_cell=resolved_rotate_cell)
        ase_view_axes = axes.tolist()
        rotation_applied = not np.allclose(axes, np.eye(3), atol=1e-12)
        orientation_transform = "ase_view_matrix"
    elif use_xyz:
        x, y, z = (float(a) for a in pre_rotation)
        work = apply_xyz_rotation(atoms, x, y, z, recenter=True, rotate_cell=resolved_rotate_cell)
        xyz_rotation = [x, y, z]
        rotation_applied = True
        orientation_transform = "legacy_xyz"
    elif rotation_angle and float(rotation_angle) != 0.0:
        work = atoms.copy()
        original_cell = work.cell.copy()
        original_pbc = work.pbc.copy()
        work.rotate(float(rotation_angle), rotation_axis, rotate_cell=resolved_rotate_cell)
        if not resolved_rotate_cell:
            work.set_cell(original_cell, scale_atoms=False)
            work.set_pbc(original_pbc)
        try:
            work.center()
        except Exception:
            pass
        rotation_applied = True
        orientation_transform = "legacy_axis_angle"
    else:
        work = atoms.copy()

    if np.any(atoms.pbc) and rotation_applied and not resolved_rotate_cell:
        raise ValueError("Periodic specimen rotations must rotate the lattice with the atoms; use rotate_cell=True.")

    # 3) PlaneWave (sampling only -> avoids overspecified-grid warning).
    wave = _plane_wave(voltage, sampling, options)
    potential, preparation = _prepare_potential(work, wave_resolution, options)
    orthogonalized = preparation["orthogonalization_occurred"]
    exit_wave = wave.multislice(potential)

    # 6) CTF -- pass only keys the installed abTEM actually supports.
    supported = _abtem_ctf_supported_keys()
    # The exit wave must be refocused by the extra distance it travelled.
    engine_defocus = float(defocus)
    if defocus_reference == "specimen_centre":
        engine_defocus += preparation["specimen_centre_to_exit_face_angstrom"]
    requested_ctf = {
        "defocus": engine_defocus,
        "Cs": Cs,
        "C5": C5,
        "astigmatism": astigmatism,
        "astigmatism_angle": astigmatism_angle,
        "coma": coma,
        "coma_angle": coma_angle,
        "focal_spread": focal_spread,
        "angular_spread": angular_spread,
    }
    if gaussian_spread is not None:
        requested_ctf["gaussian_spread"] = gaussian_spread

    ctf_kwargs, unsupported_ctf = {}, {}
    for k, v in requested_ctf.items():
        if v is None:
            continue
        (ctf_kwargs if k in supported else unsupported_ctf)[k] = v
    # abTEM takes milliradians here; everything else shares our units.
    if "angular_spread" in ctf_kwargs:
        ctf_kwargs["angular_spread"] = angular_spread_to_engine(ctf_kwargs["angular_spread"])

    ctf_kwargs.update(options.aberrations)
    if options.aperture is not None:
        ctf_kwargs["semiangle_cutoff"] = float(options.aperture)

    # 7) Intensity (compute the lazy measurement into real numpy).
    planes = _thickness_planes(potential, options)
    if len(planes) > 1 or options.focal_samples:
        exit_wave = exit_wave.compute()
    rng = np.random.default_rng(rng_seed)
    series = []
    for index, thickness in planes:
        plane_defocus = engine_defocus
        if index is not None and defocus_reference == "specimen_centre":
            plane_defocus = float(defocus) + _centre_to_plane(potential, thickness)
        intensity = _image_intensity(
            _at_plane(exit_wave, index, options),
            float(voltage),
            {**ctf_kwargs, "defocus": plane_defocus},
            options.focal_samples,
        )
        # 8) Poisson noise from electron dose + pixel area.
        noisy_arr = poisson_noise(intensity, dose, rng)
        series.append(
            {
                "thickness_angstrom": thickness,
                "engine_defocus_angstrom": plane_defocus,
                "intensity": np.asarray(intensity.array),
                "counts": noisy_arr,
            }
        )
    engine_defocus = plane_defocus
    if collect is not None:
        collect.update(
            series=series,
            intensity=series[-1]["intensity"],
            counts=series[-1]["counts"],
            exit_wave=exit_wave,
            potential=potential,
        )
    noise_applied = True  # zero dose intentionally yields zero electron counts

    # 9) Crop to image_size.
    n = int(image_size)
    img = noisy_arr[:n, :n]

    # 10) Safe normalization.
    img = safe_normalize(img)

    grid_metadata = _grid_metadata(intensity, img, (0, 0), sampling)

    # abTEM's array is x-first, while ordinary image files/matplotlib are
    # row(y)-first.  For exact ASE-GUI driven runs, return/save a standard
    # image array whose visual orientation matches the ASE canvas.  Keep the
    # legacy array behavior for legacy angle-only callers.
    image_presentation = "abtem_raw_array"
    if view_axes is not None:
        img = abtem_array_to_ase_screen(img)
        image_presentation = "ase_gui_screen"

    # metadata
    metadata = {
        "input_file": None,
        "output_image": os.path.basename(output_file) if output_file else None,
        "rotation_angle": float(rotation_angle),
        "rotation_axis": str(rotation_axis),
        "xyz_rotation": xyz_rotation,
        "ase_view_axes": ase_view_axes,
        "orientation_transform": orientation_transform,
        "rotate_cell": bool(resolved_rotate_cell),
        "rotation_mode": rotation_mode,
        "rotation_applied": rotation_applied,
        "orthogonalized": orthogonalized,
        "preparation": preparation,
        "structure_pbc": atoms.pbc.tolist(),
        "source_cell_angstrom": atoms.cell.array.tolist(),
        "accelerating_voltage": float(voltage),
        "defocus": float(defocus),
        "engine_options": _options_record(options),
        "defocus_reference": defocus_reference,
        "engine_defocus_angstrom": engine_defocus,
        "sampling": float(sampling),
        "electron_dose": float(dose),
        "electron_dose_units": "electrons/angstrom^2",
        "image_size": int(image_size),
        "wave_resolution": int(wave_resolution),
        "ctf_parameters": {
            "Cs": float(Cs),
            "C5": float(C5),
            "astigmatism": float(astigmatism),
            "astigmatism_angle": float(astigmatism_angle),
            "coma": float(coma),
            "coma_angle": float(coma_angle),
            "focal_spread": float(focal_spread),
            "angular_spread": float(angular_spread),
            "angular_spread_units": "rad",
            "engine_angular_spread_mrad": ctf_kwargs.get("angular_spread"),
            "gaussian_spread": (None if gaussian_spread is None else float(gaussian_spread)),
        },
        "ctf_unsupported_ignored": {k: float(v) for k, v in unsupported_ctf.items()},
        "noise_applied": bool(noise_applied),
        "image_presentation": image_presentation,
        "rng_seed": int(rng_seed),
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "abtem_version": ABTEM_VERSION,
        "ase_version": ASE_VERSION,
    }

    metadata.update(grid_metadata)
    metadata["returned_array_shape"] = list(img.shape)
    metadata["returned_axis_order"] = ["y_down", "x"] if view_axes is not None else ["x", "y"]
    _add_annotations(metadata, extra_metadata)

    # 11) Save PNG + JSON sidecar if an output path was given.
    if output_file:
        save_gray_png(img, output_file)
        stem, _ext = os.path.splitext(output_file)
        meta_path = stem + ".json"
        with open(meta_path, "w") as fh:
            json.dump(metadata, fh, indent=2)
        metadata["metadata_file"] = os.path.basename(meta_path)

    return img, metadata


def _center_crop(arr, n):
    """Center-crop a 2D array to n×n (return as-is if already smaller)."""
    h, w = arr.shape
    if n >= h and n >= w:
        return arr
    y0 = max(0, (h - n) // 2)
    x0 = max(0, (w - n) // 2)
    return arr[y0 : y0 + n, x0 : x0 + n]


def simulate_diffraction_from_atoms(
    atoms,
    output_file=None,
    rotation_angle=0.0,
    rotation_axis="z",
    pre_rotation=None,
    rotate_cell=None,
    view_axes=None,
    voltage=80e3,
    sampling=0.05,
    wave_resolution=512,
    image_size=512,
    max_angle=None,
    block_direct=False,
    log_scale=True,
    extra_metadata=None,
    options=DEFAULT_OPTIONS,
    collect=None,
):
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

    # Orient a copy (identical policy to the imaging path).
    resolved_rotate_cell = resolve_rotate_cell(atoms, rotate_cell)
    rotation_mode = rotation_mode_name(resolved_rotate_cell)
    rotation_applied = False
    xyz_rotation = None
    ase_view_axes = None
    orientation_transform = "none"
    if view_axes is not None:
        axes = _validated_view_axes(view_axes)
        work = apply_view_rotation(atoms, axes, recenter=True, rotate_cell=resolved_rotate_cell)
        ase_view_axes = axes.tolist()
        rotation_applied = not np.allclose(axes, np.eye(3), atol=1e-12)
        orientation_transform = "ase_view_matrix"
    elif pre_rotation is not None and any(float(a) != 0.0 for a in pre_rotation):
        x, y, z = (float(a) for a in pre_rotation)
        work = apply_xyz_rotation(atoms, x, y, z, recenter=True, rotate_cell=resolved_rotate_cell)
        xyz_rotation = [x, y, z]
        rotation_applied = True
        orientation_transform = "legacy_xyz"
    elif rotation_angle and float(rotation_angle) != 0.0:
        work = atoms.copy()
        oc, op = work.cell.copy(), work.pbc.copy()
        work.rotate(float(rotation_angle), rotation_axis, rotate_cell=resolved_rotate_cell)
        if not resolved_rotate_cell:
            work.set_cell(oc, scale_atoms=False)
            work.set_pbc(op)
        try:
            work.center()
        except Exception:
            pass
        rotation_applied = True
        orientation_transform = "legacy_axis_angle"
    else:
        work = atoms.copy()

    if np.any(atoms.pbc) and rotation_applied and not resolved_rotate_cell:
        raise ValueError("Periodic specimen rotations must rotate the lattice with the atoms; use rotate_cell=True.")

    wave = _plane_wave(voltage, sampling, options)
    potential, preparation = _prepare_potential(work, wave_resolution, options)
    orthogonalized = preparation["orthogonalization_occurred"]
    exit_wave = wave.multislice(potential)

    ma = "cutoff" if max_angle is None else float(max_angle)  # abTEM: mrad
    planes = _thickness_planes(potential, options)
    if len(planes) > 1:
        exit_wave = exit_wave.compute()
    final = _at_plane(exit_wave, planes[-1][0], options)
    # Vibrating copies add as intensities; this produces thermal diffuse scattering.
    dp = _mean_over_ensemble(final.diffraction_patterns(max_angle=ma, block_direct=bool(block_direct)))
    if hasattr(dp, "compute"):
        dp = dp.compute()
    if collect is not None:
        series = []
        for index, thickness in planes:
            full = _mean_over_ensemble(
                _at_plane(exit_wave, index, options).diffraction_patterns(max_angle=ma, block_direct=False)
            )
            series.append({"thickness_angstrom": thickness, "intensity": np.asarray(full.compute().array)})
        collect.update(series=series, exit_wave=exit_wave, potential=potential)
    arr = np.asarray(dp.array, dtype=float)
    if log_scale:
        arr = np.log1p(np.clip(arr, 0.0, None))

    crop_origin = tuple(max(0, (size - image_size) // 2) for size in arr.shape)
    img = _center_crop(arr, int(image_size))
    grid_metadata = _grid_metadata(dp, img, crop_origin, sampling, reciprocal=True)
    grid_metadata["actual_real_space_sampling_angstrom"] = [float(v) for v in potential.sampling]
    img = safe_normalize(img)
    image_presentation = "abtem_raw_array"
    if view_axes is not None:
        img = abtem_array_to_ase_screen(img)
        image_presentation = "ase_gui_screen"

    metadata = {
        "mode": "diffraction",
        "input_file": None,
        "output_image": os.path.basename(output_file) if output_file else None,
        "rotation_angle": float(rotation_angle),
        "rotation_axis": str(rotation_axis),
        "xyz_rotation": xyz_rotation,
        "ase_view_axes": ase_view_axes,
        "orientation_transform": orientation_transform,
        "rotate_cell": bool(resolved_rotate_cell),
        "rotation_mode": rotation_mode,
        "rotation_applied": rotation_applied,
        "orthogonalized": orthogonalized,
        "preparation": preparation,
        "structure_pbc": atoms.pbc.tolist(),
        "source_cell_angstrom": atoms.cell.array.tolist(),
        "accelerating_voltage": float(voltage),
        "sampling": float(sampling),
        "wave_resolution": int(wave_resolution),
        "image_size": int(image_size),
        "max_angle_mrad": (None if max_angle is None else float(max_angle)),
        "engine_options": _options_record(options),
        "block_direct": bool(block_direct),
        "log_scale": bool(log_scale),
        "image_presentation": image_presentation,
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "abtem_version": ABTEM_VERSION,
        "ase_version": ASE_VERSION,
    }
    metadata.update(grid_metadata)
    metadata["returned_array_shape"] = list(img.shape)
    metadata["returned_axis_order"] = ["ky_down", "kx"] if view_axes is not None else ["kx", "ky"]
    _add_annotations(metadata, extra_metadata)

    if output_file:
        save_gray_png(img, output_file)
        stem, _ext = os.path.splitext(output_file)
        meta_path = stem + ".json"
        with open(meta_path, "w") as fh:
            json.dump(metadata, fh, indent=2)
        metadata["metadata_file"] = os.path.basename(meta_path)

    return img, metadata


def simulate_tem_from_file(
    input_file,
    output_file,
    rotation_angle=0.0,
    rotation_axis="z",
    pre_rotation=None,
    rotate_cell=None,
    view_axes=None,
    voltage=80e3,
    defocus=-3.0,
    sampling=0.05,
    dose=5e4,
    image_size=512,
    wave_resolution=512,
    Cs=0.0,
    C5=0.0,
    astigmatism=0.5,
    astigmatism_angle=0.0,
    coma=5.0,
    coma_angle=0.0,
    focal_spread=8.0,
    angular_spread=1.2e-3,
    gaussian_spread=None,
    rng_seed=12345,
    extra_metadata=None,
):
    """Load a structure from ``input_file`` (any ASE-readable format, including
    VASP POSCAR) and run :func:`simulate_tem_from_atoms`."""
    atoms = _ase_read(input_file)
    img, metadata = simulate_tem_from_atoms(
        atoms,
        output_file=output_file,
        rotation_angle=rotation_angle,
        rotation_axis=rotation_axis,
        pre_rotation=pre_rotation,
        view_axes=view_axes,
        rotate_cell=rotate_cell,
        voltage=voltage,
        defocus=defocus,
        sampling=sampling,
        dose=dose,
        image_size=image_size,
        wave_resolution=wave_resolution,
        Cs=Cs,
        C5=C5,
        astigmatism=astigmatism,
        astigmatism_angle=astigmatism_angle,
        coma=coma,
        coma_angle=coma_angle,
        focal_spread=focal_spread,
        angular_spread=angular_spread,
        gaussian_spread=gaussian_spread,
        rng_seed=rng_seed,
        extra_metadata=extra_metadata,
    )
    metadata["input_file"] = os.path.basename(input_file)
    if output_file:
        stem, _ext = os.path.splitext(output_file)
        with open(stem + ".json", "w") as fh:
            json.dump(metadata, fh, indent=2)
    return img, metadata
