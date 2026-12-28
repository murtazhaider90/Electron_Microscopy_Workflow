"""ASE Electron Microscopy Workbench.

A plugin for ASE GUI that drives abTEM TEM-image and diffraction simulations
with crystallographic orientation controls, a 2D-materials database importer,
and a reproducible-script exporter.

Public API (small on purpose):

    from abtem_ase_workbench import simulate_tem_from_atoms, apply_view_rotation
    from abtem_ase_workbench.backend import simulate_diffraction_from_atoms
    from abtem_ase_workbench.orientation import (
        set_view_axes, nearest_zone_axis,
    )
    from abtem_ase_workbench import database_2d  # 2DMatPedia / C2DB / local
    from abtem_ase_workbench.launcher import main, register_tool

The ``ABTEMSimulation`` GUI class lives in ``abtem_ase_workbench.gui`` and
needs Tkinter; the other submodules do not.
"""

from .backend import (
    ABTEM_VERSION,
    ASE_VERSION,
    HAVE_ABTEM,
    abtem_array_to_ase_screen,
    apply_view_rotation,
    apply_xyz_rotation,
    resolve_rotate_cell,
    rotation_mode_name,
    simulate_diffraction_from_atoms,
    simulate_tem_from_atoms,
)

__version__ = "2.2.0"

__all__ = [
    "ABTEM_VERSION",
    "ASE_VERSION",
    "HAVE_ABTEM",
    "__version__",
    "abtem_array_to_ase_screen",
    "apply_view_rotation",
    "apply_xyz_rotation",
    "resolve_rotate_cell",
    "rotation_mode_name",
    "simulate_diffraction_from_atoms",
    "simulate_tem_from_atoms",
]
