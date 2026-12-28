"""Text of a Python script that repeats a TEM image of the ASE window's plugin.

No Tk: the plugin collects the parameters. Results of the Qt window are written by
``application/export.py``, whose replay folder also holds the exact input.
"""

from typing import Any

SCRIPT_TEMPLATE = '''"""Reproduce the current Workbench TEM image with abTEM + ASE.
Load your structure into `atoms` (e.g. ase.io.read(...)).
"""
from abtem_tem_backend import simulate_tem_from_atoms
# atoms = ase.io.read("your_structure.cif")
{preparation}
img, meta = simulate_tem_from_atoms(
    atoms,
    output_file="reproduced.png",
    rotate_cell={rc},
    pre_rotation={rot},  # legacy fallback; ignored when view_axes is not None
    view_axes={view_axes},
    voltage={volt},
    defocus={defocus},
    defocus_reference={defocus_reference!r},
    sampling={sampling},
    dose={dose},
    image_size={isize},
    wave_resolution={wres},
    Cs={cs}, C5={c5},
    astigmatism={ast}, astigmatism_angle={asta},
    coma={coma}, coma_angle={comaa},
    focal_spread={fs}, angular_spread={angs},
    rng_seed={rng_seed}, gaussian_spread={gaussian_spread},
    rotation_angle={rotation_angle}, rotation_axis={rotation_axis!r},
)
'''


def build_repro_script(params: dict | None) -> str:
    """Return a standalone Python script string for the given ``params`` dict.

    Expected keys match the GUI field names: view_axes, rot, rc, repeat, volt, defocus, sampling,
    dose, isize, wres, cs, c5, ast, asta, coma, comaa, fs, angs; also rng_seed,
    gaussian_spread and legacy rotation_angle/rotation_axis. Missing keys
    default to zero/sensible values so a partial dict still produces a valid
    file (the user then edits before running it).
    """
    defaults: dict[str, Any] = dict(
        view_axes=None,
        treat=None,
        repeat=(1, 1, 1),
        defocus_reference="exit_face",
        rot=(0.0, 0.0, 0.0),
        rc=None,
        volt=80000.0,
        defocus=-3.0,
        sampling=0.05,
        dose=50000.0,
        isize=512,
        wres=512,
        cs=0.0,
        c5=0.0,
        ast=0.5,
        asta=0.0,
        coma=5.0,
        comaa=0.0,
        fs=8.0,
        angs=1.2e-3,
        rng_seed=12345,
        gaussian_spread=None,
        rotation_angle=0.0,
        rotation_axis="z",
    )
    defaults.update(params or {})
    repeat = "" if tuple(defaults["repeat"]) == (1, 1, 1) else f"atoms = atoms.repeat({defaults['repeat']})\n"
    # The GUI names how it treated the specimen; repeat exactly that step.
    defaults["preparation"] = repeat + (
        ""
        if defaults["treat"] is None
        else (
            "from abtem_ase_workbench.particle import as_viewed\n"
            "atoms, treatment = as_viewed(atoms, {view_axes}, {treat!r})\n".format(**defaults)
        )
    )
    return SCRIPT_TEMPLATE.format(**defaults)


__all__ = ["SCRIPT_TEMPLATE", "build_repro_script"]
