"""From oriented atoms to abTEM's potential, checked on both sides of the engine.

Every mode uses :func:`prepare_potential`, so every mode sees the same atoms. It
finds an exact box, builds the potential and compares the geometry that abTEM
reports with the one that was asked for. Any difference stops the run.
"""

from dataclasses import asdict, dataclass, field, replace
from typing import Any

import numpy as np
from ase import Atoms

from .cells import MAX_LATTICE_INDEX, check_finite_box, rectangular_repeat
from .occupancy import occupied_copies, site_occupancies


@dataclass(frozen=True)
class EngineOptions:
    """Engine settings beyond the original interface. The defaults reproduce it.

    ``beam_tilt``, ``aperture`` are in mrad and lengths in Å, as in abTEM.
    ``phonon_sigmas`` is the root mean square displacement along *one* axis in Å,
    one number or ``{element: number}``. ``aberrations`` uses abTEM's polar names
    (``C12``, ``phi12``, ...) with angles in radians.

    ``projection`` is ``"infinite"`` or ``"finite"`` as in abTEM, or ``"infinite_exact"``:
    infinite projection with atoms placed exactly (see ``placement.py``).
    ``occupancy_copies`` random arrangements fill partly occupied sites; 0 keeps the
    element that ASE loaded.
    """

    slice_thickness: float = 1.0
    parametrization: str = "lobato"
    projection: str = "infinite"
    phonon_configurations: int = 0
    phonon_sigmas: float | dict | None = None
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
    def copies(self) -> int:
        """Number of specimens that are averaged; 0 for one specimen at rest."""
        return max(self.phonon_configurations, self.occupancy_copies)


DEFAULT_OPTIONS = EngineOptions()


def options_record(options: EngineOptions) -> dict:
    """JSON-safe copy of the options for a result's record."""
    record = asdict(options)
    record["beam_tilt"] = [float(angle) for angle in options.beam_tilt]
    return record


def _count_sliced_atoms(potential, kwargs):
    """Atoms that abTEM puts into slices, each counted once."""
    import abtem

    if kwargs["projection"] != "infinite":  # there an atom belongs to every slice it reaches
        potential = abtem.Potential(atoms=potential.get_transformed_atoms(), **{**kwargs, "projection": "infinite"})
    slices = potential.get_sliced_atoms()
    return sum(len(slices.get_atoms_in_slices(index)) for index in range(len(potential)))


def _add_arrangements(potential_kwargs, atoms, options, sites, keep_copies=False):
    """Potential of copies in which partly occupied sites are filled at random.

    With vibration, every copy has its own arrangement and its own displacements.
    """
    import abtem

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
    import abtem

    used = _count_sliced_atoms(abtem.Potential(atoms=copy, **potential_kwargs), potential_kwargs)
    if used != len(copy):
        raise ValueError(
            f"Vibration moved atoms out of the box in copy {number + 1}: {used} of {len(copy)} "
            "remain. Add vacuum; simulation blocked."
        )


def _phonons(atoms, options, seed, keep_copies=False):
    """abTEM's displaced copies of ``atoms``."""
    import abtem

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
    import abtem

    phonons = _phonons(atoms, options, options.phonon_seed, keep_copies)
    for number, displaced in enumerate(phonons.to_atoms_ensemble().trajectory):
        _check_all_sliced(displaced, potential_kwargs, number)
    return abtem.Potential(atoms=phonons, **potential_kwargs)


def _planes_nearest(potential, step):
    """Slice boundaries nearest to every multiple of ``step``, and the exit face.

    abTEM counts whole slices and may make them thinner than requested, so a fixed
    number of slices would give a shorter step. -1 is the entrance face.
    """
    depths = np.cumsum(potential.slice_thickness)
    wanted = np.arange(1, int(np.ceil(depths[-1] / step - 1e-6))) * step
    planes = {int(np.argmin(np.abs(depths - depth))) for depth in wanted}
    return (-1, *sorted(planes | {len(depths) - 1}))


def thickness_planes(potential: Any, options: EngineOptions) -> list[tuple[int | None, float | None]]:
    """``[(index, thickness in Å), ...]`` of a thickness series, else ``[(None, None)]``.

    The entrance face, which abTEM also returns, holds no specimen and is left out.
    """
    if not options.thickness_step:
        return [(None, None)]
    return [(index, float(depth)) for index, depth in enumerate(potential.exit_thicknesses) if depth > 0]


def _exact_box(work):
    """``work`` in a box that abTEM takes as it is: ``(atoms, name of the method)``."""
    cell = np.asarray(work.cell)
    if not np.all(np.isfinite(cell)) or not np.all(np.isfinite(work.positions)) or abs(np.linalg.det(cell)) < 1e-12:
        raise ValueError("Specimen requires finite positions and a nonzero calculation cell.")
    if np.any(work.pbc):
        out, method = rectangular_repeat(work), "exact_integer_supercell"
    else:
        check_finite_box(work)
        out, method = work.copy(), "finite_axis_aligned_box"
    # Rotation leaves coordinates such as -1e-17 Å. abTEM 1.0.10 wraps those to
    # exactly the far edge, which belongs to no slice, and silently omits the atom.
    out.positions[np.abs(out.positions) < 1e-9] = 0.0
    return out, method


def _checked_potential(box, options, grid, info, keep_copies=False):
    """``(potential, atoms, filled sites)``. The atoms that abTEM made of ``box`` must be the same."""
    import abtem

    kwargs: dict[str, Any] = dict(
        gpts=grid,
        periodic=bool(np.any(box.pbc)),
        parametrization=options.parametrization,
        projection="infinite" if options.projection == "infinite_exact" else options.projection,
        slice_thickness=options.slice_thickness,
        plane="xy",
        origin=(0.0, 0.0, 0.0),
    )
    if options.device:
        kwargs["device"] = options.device
    if options.projection == "infinite_exact":
        from .placement import ExactPlacementIntegrals

        kwargs["integrator"] = ExactPlacementIntegrals(options.parametrization)
    if options.thickness_step:
        kwargs["exit_planes"] = _planes_nearest(abtem.Potential(atoms=box.copy(), **kwargs), options.thickness_step)
    potential: Any = abtem.Potential(atoms=box.copy(), **kwargs)
    prepared = potential.get_transformed_atoms().copy()
    # Once given a positive diagonal cell, abTEM must have no reason to
    # transform it. Guard this engine boundary, including future API changes.
    if (
        not np.allclose(prepared.cell.array, box.cell.array, atol=1e-8, rtol=0)
        or not np.array_equal(prepared.numbers, box.numbers)
        or not np.allclose(prepared.positions, box.positions, atol=1e-8, rtol=0)
        or not np.array_equal(prepared.pbc, box.pbc)
    ):
        raise ValueError("abTEM preparation changed the validated specimen geometry; simulation blocked.")
    used = _count_sliced_atoms(potential, kwargs)
    if used != len(prepared):
        raise ValueError(f"abTEM preparation would use {used} of {len(prepared)} atoms; simulation blocked.")
    sites = []
    if options.occupancy_copies:
        described = box.copy()
        described.info = info  # a supercell keeps the site numbers but not the table
        sites = site_occupancies(described)
        potential = _add_arrangements(kwargs, box.copy(), options, sites, keep_copies)
    elif options.phonon_configurations:
        potential = _add_vibration(kwargs, box.copy(), options, keep_copies)
    # Copies differ in elements and positions. Planes are measured on the undisturbed specimen.
    potential.undisturbed_heights = box.positions[:, 2].copy()
    return potential, prepared, sites


def prepare_potential(
    work: Atoms,
    resolution: int,
    options: EngineOptions = DEFAULT_OPTIONS,
    minimum_extent: float | None = None,
    keep_copies: bool = False,
) -> tuple[Any, dict]:
    """Exact box for abTEM: lattice repeats only, never an affine deformation.

    Exact here means Cartesian equality within 1e-8 Å numerical tolerance. The
    search is bounded, so an orientation that needs a very long repeat is refused
    although it is commensurate. No approximate orientation is accepted.

    ``work`` is already oriented, with the beam along +z. ``resolution`` is the
    number of grid points along x and along y. ``minimum_extent`` [Å] repeats a
    crystal's box until it is at least that wide. ``keep_copies`` makes abTEM return
    a result for every random copy instead of the average. Returns abTEM's potential and a
    JSON-safe record of what was done. ``work`` is not changed.
    """
    finite = not np.any(work.pbc)
    box, method = _exact_box(work)
    # A focused probe needs room. Whole repeats of the box leave the crystal the same.
    repeats, unit_sides, unit_atoms = (1, 1), np.diag(box.cell.array).copy(), len(box)
    if minimum_extent and not finite:
        repeats = tuple(int(np.ceil(minimum_extent / side - 1e-9)) or 1 for side in unit_sides[:2])
        if repeats != (1, 1):
            box = box.repeat((*repeats, 1))
    potential, prepared, sites = _checked_potential(box, options, resolution, work.info, keep_copies)

    cell, heights = np.asarray(work.cell), prepared.positions[:, 2]
    changed = len(prepared) != len(work) or not np.allclose(prepared.cell.array, cell, atol=1e-8, rtol=0)
    centre = (heights.min() + heights.max()) / 2
    record = {
        "specimen_type": "finite" if finite else ("3d_periodic" if np.all(work.pbc) else "2d_periodic"),
        "method": method,
        "orthogonalization_occurred": bool(changed),
        "preparation_occurred": not finite,
        "exact_rigid_geometry_preserved": True,
        "oriented_cell_angstrom": cell.tolist(),
        "prepared_cell_angstrom": prepared.cell.array.tolist(),
        "prepared_atom_count": len(prepared),
        "source_oriented_atom_count": len(work),
        "pbc": work.pbc.tolist(),
        "potential_periodic": bool(potential.periodic),
        "probe_box_repeats_xy": list(repeats),
        "unit_box_angstrom": unit_sides.tolist(),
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
        "specimen_centre_to_exit_face_angstrom": float(prepared.cell.array[2, 2] - centre),
        "entrance_face_to_specimen_centre_angstrom": float(centre),
        "filled_sites": [{"atoms": len(members), "occupancy": fractions} for members, fractions in sites],
        "geometry_tolerance_angstrom": 1e-8,
        "commensurate_search_max_repetitions": MAX_LATTICE_INDEX if not finite else None,
    }
    return potential, record
