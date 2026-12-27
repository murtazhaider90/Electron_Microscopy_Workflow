"""Reading and writing structure files through ASE, with what each step may lose."""

import os

import numpy as np
from ase import io as ase_io
from ase.io.formats import UnknownFileTypeError, filetype

from ..core.errors import WorkbenchError
from ..core.models import SpecimenSnapshot, stored_results
from ..core.specimen_tools import fit_tilt_safe_box, fixed_mask, occupancy_problem
from ..particle import isolated_copy
from .boundary import attempt, explained_as

VIEW_KEY = "specimen_view_axes"  # info entry used by Specimen.save
OPEN_FILTER = (
    "Structure files (*.cif *.xyz *.extxyz *.vasp *.poscar *.pdb *.cfg *.gen *.xsf *.cube *.traj *.json "
    "*.res *.lmp *.data *.in POSCAR* CONTCAR*);;All files (*)"
)
SAVE_FILTERS = {
    "Extended XYZ, keeps cell, boundaries and view (*.extxyz)": ".extxyz",
    "CIF (*.cif)": ".cif",
    "XYZ, atoms only (*.xyz)": ".xyz",
    "VASP POSCAR (*.vasp)": ".vasp",
    "PDB (*.pdb)": ".pdb",
}
MAX_READBACK_ATOMS = 20_000  # a saved file is read back up to this size, to see what the format kept
IMAGE_SUFFIXES = {".png", ".jpg", ".jpeg", ".tif", ".tiff", ".bmp", ".gif", ".dm3", ".dm4"}
ADVICE = "Choose a structure file such as CIF, XYZ or POSCAR."


def read_structures(path):
    """Every structure with atoms in a file. Raises :class:`WorkbenchError` with the reason."""
    path = os.fspath(path)
    name = os.path.basename(path)
    if os.path.splitext(name)[1].lower() in IMAGE_SUFFIXES:
        raise WorkbenchError(
            "is_image",
            f"“{name}” is an image, not an atomic structure.",
            "Import it as an experimental image instead.",
        )
    if not os.path.isfile(path):
        raise WorkbenchError("not_found", f"“{name}” could not be found.", "Check that the file still exists.")
    with explained_as(
        "open_failed",
        f"“{name}” could not be read as an atomic structure.",
        f"The file may be incomplete or damaged. {ADVICE}",
    ):
        try:
            frames = ase_io.read(path, index=":")
        except (UnknownFileTypeError, UnicodeDecodeError):
            raise WorkbenchError("unknown_format", f"The format of “{name}” was not recognised.", ADVICE) from None
        except PermissionError:
            raise WorkbenchError(
                "no_permission", f"“{name}” cannot be read.", "Check that you have permission to open it."
            ) from None
    frames = [f for f in (frames if isinstance(frames, list) else [frames]) if len(f)]
    if not frames:
        raise WorkbenchError("no_atoms", f"“{name}” contains no atoms.", ADVICE)
    return frames


def prepared(atoms):
    """``(atoms, notes)``: what a file means, as far as the atoms themselves tell."""
    notes = []
    problem = occupancy_problem(atoms)
    if problem:
        notes.append(problem)
    particle = isolated_copy(atoms)
    if particle is not None:
        atoms = fit_tilt_safe_box(particle)
        notes.append(
            "This is a single particle in an empty box. The file format marks it as repeating, so that "
            "was switched off and it can be tilted to any angle. If it really repeats, change it in "
            "“Cell and boundaries”."
        )
    return atoms, notes


def lost_on_saving(atoms, saved):
    """Plain names of what ``saved``, read back from a file, no longer has."""
    lost = []
    if atoms.pbc.tolist() != saved.pbc.tolist():
        lost.append("which directions repeat")
    if atoms.cell.rank and not np.allclose(atoms.cell.cellpar(), saved.cell.cellpar(), atol=1e-2):
        lost.append("the cell")
    if fixed_mask(atoms).any() and (len(saved) != len(atoms) or fixed_mask(saved).sum() != fixed_mask(atoms).sum()):
        lost.append("fixed atoms")
    names = {
        "tags": "tags",
        "initial_magmoms": "magnetic moments",
        "initial_charges": "charges",
        "momenta": "velocities",
        "masses": "masses set by hand",
    }
    for key, values in atoms.arrays.items():
        if key not in ("numbers", "positions", "spacegroup_kinds") and np.any(values) and key not in saved.arrays:
            lost.append(names.get(key, f"“{key}”"))
    if stored_results(atoms) and not stored_results(saved):
        lost.append("stored energies and forces")
    return lost


def save_atoms(atoms, view_axes, path, default_suffix=".extxyz"):
    """Save through a temporary file, so a failure never damages an old one.

    ``atoms`` is a copy that may be changed. Returns ``(file name, [what the format lost])``.
    """
    folder, name = os.path.split(os.path.abspath(os.fspath(path)))
    if not os.path.splitext(name)[1] and not name.upper().startswith(("POSCAR", "CONTCAR")):
        name += default_suffix
    temporary = os.path.join(folder, f".{os.getpid()}-saving-{name}")
    try:
        with explained_as(
            "save_failed",
            "This specimen could not be saved in that format.",
            "Extended XYZ (.extxyz) works for every specimen.",
        ):
            try:
                kind = filetype(name, read=False)
                # Only plain data survives in files; other readers' objects do not.
                atoms.info = SpecimenSnapshot.from_atoms(atoms).info
                if kind == "extxyz" and name.lower().endswith(".extxyz"):
                    atoms.info[VIEW_KEY] = view_axes.tolist()
                elif kind == "extxyz":
                    kind = "xyz"
                ase_io.write(temporary, atoms, format=kind)
                lost = []
                if len(atoms) <= MAX_READBACK_ATOMS:
                    lost, error = attempt(lambda: lost_on_saving(atoms, ase_io.read(temporary, format=kind)))
                    if error is not None:
                        lost = ["everything: the file could not be read back"]
                os.replace(temporary, os.path.join(folder, name))
            except UnknownFileTypeError as exc:
                raise WorkbenchError(
                    "unknown_format",
                    "This file type is not supported for saving.",
                    "Use a name ending in .extxyz, .cif, .xyz, .vasp or .pdb.",
                ) from exc
            except OSError as exc:
                raise WorkbenchError(
                    "save_failed",
                    f"“{name}” could not be saved there.",
                    "Choose another folder. Your specimen is still open.",
                ) from exc
    finally:
        if os.path.exists(temporary):
            os.remove(temporary)
    return name, lost
