"""Every command of the specimen view, as a ``QAction`` for menus, toolbars and shortcuts."""

import functools

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QActionGroup, QKeySequence

from ..core.specimen_tools import fixed_mask, lammps_types
from .icons import set_icon
from .specimen_dialogs import miller

QUICK_ZONES = ((0, 0, 1), (1, 1, 0), (1, 1, 1))
MODE_HINTS = {
    "orient": "Drag: turn the specimen. Right-drag: move. Wheel: zoom. The view you see is simulated.",
    "select": "Click: select an atom. Drag: select a rectangle. Ctrl: add to the selection.",
    "pan": "Drag: move the picture. Wheel: zoom. The orientation does not change.",
}


def zone_key(uvw):
    return "zone_" + "".join(str(i) for i in uvw)


def make_actions(view):
    """``{key: QAction}`` for a :class:`~.specimen_view.SpecimenView`."""
    actions = {}

    def add(key, text, slot, icon=None, shortcut=None, in_picture=False, tip="", checked=None):
        action = QAction(text, view)
        action.setToolTip(tip or text.replace("…", ""))
        action.setStatusTip(tip)
        if checked is None:
            action.triggered.connect(lambda *_: slot())
        else:
            action.setCheckable(True)
            action.setChecked(checked)
            action.toggled.connect(slot)
        if icon:
            set_icon(action, icon)
        if shortcut:
            action.setShortcut(QKeySequence(shortcut))
        if in_picture:  # plain keys must not interfere with typing elsewhere
            action.setShortcutContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
            view.canvas.addAction(action)
        else:
            view.addAction(action)
        actions[key] = action
        return action

    # files and undo
    add("open", "Open specimen…", view.choose_file, "open")
    add("save_as", "Save specimen as…", view.save_as)
    add("build", "Build specimen…", view.build, "build", "Ctrl+B")
    add("import_2d", "Import 2D material…", view.import_database)
    add("undo", "Undo", view.undo, "undo", "Ctrl+Z")
    add("redo", "Redo", view.redo, "redo", "Ctrl+Shift+Z")
    # selection and atoms
    add("select_all", "Select all atoms", view.select_all, None, "Ctrl+A", True)
    add("select_element", "Select by element…", view.select_element)
    add("select_invert", "Invert selection", view.select_invert, tip="Select every atom that is not selected.")
    add("select_fixed", "Select fixed atoms", view.select_fixed)
    add("add_atom", "Add atom…", view.add_atom, "add")
    add("edit_atoms", "Edit atoms…", view.edit_atoms, "edit")
    add("types", "Elements of atom types…", view.assign_types, tip="For files that number their atom types, as LAMMPS")
    add("delete", "Delete selected atoms", view.delete_selected, "remove", "Delete", True)
    add("rotate_atoms", "Rotate selected atoms…", view.rotate_atoms)
    add(
        "fix_atoms",
        "Fix selected atoms",
        lambda: view.set_fixed(True),
        tip="Hold these atoms in place when a script relaxes the structure. Marked with a cross. "
        "Images are not affected.",
    )
    add("release_atoms", "Release selected atoms", lambda: view.set_fixed(False))
    # cell
    add("cell", "Cell and boundaries…", view.edit_cell)
    add("repeat", "Repeat cell…", view.repeat)
    add("supercell", "Supercell…", view.supercell)
    add("vacuum", "Centre and vacuum…", view.center_vacuum)
    add("wrap", "Wrap into cell", view.wrap)
    add("fit_box", "Fit box for any tilt…", view.fit_box)
    add("cut", "Cut finite specimen…", view.cut_finite)
    # orientation
    add("zone_axis", "Zone axis…", view.zone_axis_dialog, "zone_axis")
    add("plane_normal", "Plane normal…", view.plane_normal_dialog)
    add("matrix", "Exact view matrix…", view.matrix_dialog)
    add(
        "reset_orientation",
        "Reset orientation",
        view.reset_orientation,
        "reset_view",
        tip="Return to the view along the z axis.",
    )
    for uvw in QUICK_ZONES:
        name = miller(uvw).replace(" ", "")
        add(zone_key(uvw), name, functools.partial(view.align, uvw), tip=f"View along the {miller(uvw)} zone axis")
    for key, name, icon in (
        ("left", "Tilt left", "tilt_left"),
        ("right", "Tilt right", "tilt_right"),
        ("up", "Tilt up", "tilt_up"),
        ("down", "Tilt down", "tilt_down"),
        ("anticlockwise", "Roll anticlockwise", "roll_left"),
        ("clockwise", "Roll clockwise", "roll_right"),
    ):
        tip = (
            f"{name} by the step"
            if "Roll" in name
            else f"{name} by the step: the side facing you moves {key}. Arrow keys do the same in the picture."
        )
        add(f"tilt_{key}", name, functools.partial(view.tilt, key), icon, tip=tip)
    # display
    modes = QActionGroup(view)
    for mode, name, tip in (
        ("orient", "Turn specimen", MODE_HINTS["orient"]),
        ("select", "Select atoms", MODE_HINTS["select"]),
        ("pan", "Move picture", MODE_HINTS["pan"]),
    ):
        action = add(mode, name, lambda on, m=mode: on and view.set_mode(m), mode, tip=tip, checked=mode == "orient")
        modes.addAction(action)
    add(
        "fit",
        "Fit specimen to view",
        view.fit,
        "fit",
        "F",
        True,
        "Show the whole specimen. The orientation does not change.",
    )
    add(
        "show_bonds",
        "Bonds",
        lambda on: view._display_option("show_bonds", on),
        "bonds",
        tip="Lines between neighbouring atoms, judged by distance. Off at first for metals, where they hide the atoms.",
        checked=True,
    )
    add(
        "show_cell",
        "Cell outline",
        lambda on: view._display_option("show_cell", on),
        "cell",
        tip="Edges of the cell or box.",
        checked=True,
    )
    return actions


def enabled_actions(model):
    """``{key: possible now}`` for the actions that depend on the specimen."""
    a = model.structure
    some, periodic, cell = len(a) > 0, bool(a.pbc.any()), a.cell.rank == 3
    chosen = bool(model.selection)
    along_axis = some and model.crystal_cell() is not None
    out = dict(
        undo=model.undo_label is not None,
        redo=model.redo_label is not None,
        select_fixed=bool(a.constraints) and bool(fixed_mask(a).any()),
        rotate_atoms=len(model.selection) > 1,
        fix_atoms=chosen,
        release_atoms=chosen and bool(a.constraints),
        delete=chosen,
        fit_box=some and not periodic,
        types=bool(lammps_types(a)),
        cut=some and periodic and cell,
    )
    out |= dict.fromkeys(("repeat", "supercell", "wrap"), periodic and cell)
    out |= dict.fromkeys(("zone_axis", "plane_normal", *(zone_key(uvw) for uvw in QUICK_ZONES)), along_axis)
    whole = ("save_as", "select_all", "select_element", "select_invert", "edit_atoms", "cell", "vacuum", "matrix")
    out |= dict.fromkeys((*whole, "fit", "reset_orientation"), some)
    turns = ("left", "right", "up", "down", "anticlockwise", "clockwise")
    return out | dict.fromkeys((f"tilt_{key}" for key in turns), some)
