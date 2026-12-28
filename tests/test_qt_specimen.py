"""SpecimenView and its dialogs: orientation, editing, building, import, errors."""

from types import SimpleNamespace as Event

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, make_supercell
from ase.io import read, write

pytest.importorskip("PySide6")
pytest.importorskip("vispy")
pytestmark = pytest.mark.gui

from PySide6.QtCore import QEvent, QPointF, QRectF, Qt  # noqa: E402
from PySide6.QtGui import QKeyEvent  # noqa: E402
from PySide6.QtWidgets import QAbstractSpinBox, QApplication, QFileDialog  # noqa: E402

from abtem_ase_workbench.backend import apply_view_rotation  # noqa: E402
from abtem_ase_workbench.core import WorkbenchError  # noqa: E402
from abtem_ase_workbench.gui_qt import specimen_dialogs as dialogs  # noqa: E402
from abtem_ase_workbench.gui_qt.specimen_view import SpecimenView  # noqa: E402
from abtem_ase_workbench.gui_qt.theme import COLORS  # noqa: E402
from abtem_ase_workbench.specimen import model as recipes  # noqa: E402
from abtem_ase_workbench.specimen.widget import length_text, nice_length  # noqa: E402


def chiral_crystal():
    """Triclinic, periodic and without any symmetry."""
    return Atoms(
        "CHON",
        positions=[[0.2, 0.4, 1.1], [2.3, 0.8, 0.7], [1.2, 2.1, 0.3], [0.9, 1.3, 2.7]],
        cell=[[6, 0, 0], [1.1, 7, 0], [0.8, 1.2, 8]],
        pbc=True,
    )


def chiral_cluster():
    atoms = Atoms(
        "CHONF", positions=[[0, 0, 0], [3.1, 0.4, 0.8], [-1.2, 3.6, -0.3], [0.6, -2.3, 4.7], [-3.5, -1.1, 1.9]]
    )
    return atoms


def same(a, b):
    return a == b and np.array_equal(a.positions, b.positions)


@pytest.fixture
def view(qtbot):
    widget = SpecimenView()
    qtbot.addWidget(widget)
    widget.resize(700, 620)
    widget.show()
    qtbot.waitExposed(widget)
    QApplication.processEvents()
    yield widget
    if widget.error_box is not None:
        try:
            widget.error_box.close()
        except RuntimeError:
            pass  # already deleted by Qt
    widget.close()
    QApplication.processEvents()


@pytest.fixture
def crystal(view):
    view.set_specimen(chiral_crystal(), "chiral")
    return view


@pytest.fixture
def cluster(view):
    view.set_specimen(chiral_cluster(), "cluster")
    return view


def drag(canvas, start, end, steps=3, button=1, modifiers=(), release=True):
    start, end = np.array(start, float), np.array(end, float)
    canvas._mouse_press(Event(pos=start, button=button))
    for t in np.linspace(0, 1, steps + 1)[1:]:
        canvas._mouse_move(
            Event(pos=start + t * (end - start), is_dragging=True, buttons=[button], modifiers=list(modifiers))
        )
    if release:
        canvas._mouse_release(Event(pos=end, button=button, modifiers=list(modifiers)))


def key(view, code, repeat=False, modifiers=Qt.KeyboardModifier.NoModifier):
    QApplication.sendEvent(view.canvas.canvas.native, QKeyEvent(QEvent.Type.KeyPress, code, modifiers, "", repeat))


def error_text(view):
    return view.error_box.text()


# -- orientation -------------------------------------------------------------
def test_view_matrix_is_what_the_backend_simulates(cluster):
    """Several gestures and tilts; projection must equal the simulated x, y."""
    view = cluster
    drag(view.canvas, (200, 200), (263, 171))
    view.tilt("up")
    view.tilt("clockwise")
    drag(view.canvas, (200, 200), (150, 290))
    view.canvas._wheel(Event(delta=(0, 2), pos=(120, 340)))
    drag(view.canvas, (200, 200), (230, 250), button=2)
    axes = view.view_axes()
    atoms = view.model.atoms
    oriented = apply_view_rotation(atoms, axes, recenter=False)
    v = view.model.view
    expected = (
        (oriented.positions - v.pivot @ axes)[:, :2] * [v.scale, -v.scale]
        + np.array(view.canvas.canvas.size) / 2
        + v.pan
    )
    np.testing.assert_allclose(view.canvas.displayed_coordinates()[0], expected, atol=1e-9)
    assert np.linalg.det(axes) == pytest.approx(1)
    axes[:] = 0  # a copy: the caller cannot disturb the view
    assert np.linalg.det(view.view_axes()) == pytest.approx(1)


@pytest.mark.parametrize(
    "direction,axis,angle",
    [
        ("right", "y", 12),
        ("left", "y", -12),
        ("up", "x", -12),
        ("down", "x", 12),
        ("anticlockwise", "z", 12),
        ("clockwise", "z", -12),
    ],
)
def test_tilt_buttons_match_ase_rotation(cluster, direction, axis, angle):
    """Buttons turn the specimen about fixed screen axes, like Atoms.rotate."""
    view = cluster
    drag(view.canvas, (200, 200), (263, 171))  # start from an oblique view
    expected = apply_view_rotation(view.model.atoms, view.view_axes(), recenter=False)
    expected.rotate(angle, axis)
    view.step.setValue(12)
    view.orientation_bar.widgetForAction(view.actions[f"tilt_{direction}"]).click()
    result = apply_view_rotation(view.model.atoms, view.view_axes(), recenter=False)
    np.testing.assert_allclose(result.positions, expected.positions, atol=1e-10)
    assert view.orientation_source == {"orientation_source": "tilt_step"}


def test_dragged_side_is_the_one_facing_the_observer(view):
    """The atom drawn in front must follow the pointer, not move against it."""
    view.set_specimen(Atoms("CO", positions=[[0, 0, 0], [0, 0, 4]]), "pair")
    front = view.canvas.atom_at(view.canvas.displayed_coordinates()[0][1])
    assert front == 1
    before = view.canvas.displayed_coordinates()[0]
    drag(view.canvas, (200, 200), (240, 215))
    moved = view.canvas.displayed_coordinates()[0] - before
    relative = moved[1] - moved[0]
    assert relative[0] > 0 and relative[1] > 0  # right and down, as dragged


def test_zone_axis_and_plane_normal_against_lattice_math(crystal):
    view, cell = crystal, chiral_crystal().cell
    view.align((1, 2, -1))
    direction = np.array([1, 2, -1]) @ cell.array
    np.testing.assert_allclose(direction @ view.view_axes(), [0, 0, np.linalg.norm(direction)], atol=1e-9)
    assert view.orientation_source == {"orientation_source": "zone_axis", "zone_axis_uvw": [1, 2, -1]}
    zone = view.view_axes()
    view.align((1, 2, -1), plane=True)
    normal = np.array([1, 2, -1]) @ cell.reciprocal().array
    np.testing.assert_allclose(normal @ view.view_axes(), [0, 0, np.linalg.norm(normal)], atol=1e-9)
    assert not np.allclose(zone, view.view_axes(), atol=1e-2)  # they differ in a triclinic cell
    assert view.orientation_source["plane_hkl"] == [1, 2, -1]
    # A lattice row of the plane is horizontal: [u v w] with hu + kv + lw = 0.
    rows = [
        np.array(t) @ cell.array
        for t in np.ndindex(9, 9, 9)
        for t in [np.array(t) - 4]
        if t.any() and t @ [1, 2, -1] == 0
    ]
    assert any(np.allclose(r @ view.view_axes(), [np.linalg.norm(r), 0, 0], atol=1e-8) for r in rows)
    view.undo()
    np.testing.assert_array_equal(view.view_axes(), zone)
    assert view.orientation_source["zone_axis_uvw"] == [1, 2, -1]


def test_nearest_zone_readout(crystal):
    view = crystal
    view.align((1, 1, 0))
    assert view.zone_text() == "Zone axis [1 1 0]"
    view.step.setValue(0.5)
    view.tilt("right")
    assert view.zone_text() == "Near [1 1 0], 0.50° off"
    assert view.zone_label.text() == view.zone_text()


def test_finite_particles_have_no_zone_axis(cluster):
    view = cluster
    assert view.facts()[1] == "Finite particle" and view.zone_text() == ""
    assert not view.actions["zone_axis"].isEnabled()
    assert not view.actions["zone_110"].isEnabled()
    assert "lattice" in view.actions["zone_110"].toolTip()
    before = view.view_axes()
    view.align((1, 1, 0))
    assert "repeating crystal" in error_text(view)
    np.testing.assert_array_equal(view.view_axes(), before)


# -- undo, gestures and signals ------------------------------------------------
def test_one_gesture_is_one_undo_step_and_one_signal(crystal, qtbot):
    view = crystal
    seen = []
    view.physics_changed.connect(lambda: seen.append(view.view_axes()))
    start = view.view_axes()
    drag(view.canvas, (200, 200), (300, 260), steps=15)
    turned = view.view_axes()
    assert len(seen) == 1 and len(view.model._undo) == 1
    assert view.orientation_source == {"orientation_source": "mouse"}
    view.undo()
    np.testing.assert_array_equal(view.view_axes(), start)
    view.redo()
    np.testing.assert_array_equal(view.view_axes(), turned)
    assert len(seen) == 3
    # Display changes and selections are neither physics nor undo steps.
    drag(view.canvas, (200, 200), (240, 260), button=2)
    drag(view.canvas, (200, 200), (240, 260), modifiers=["Shift"])
    view.canvas._wheel(Event(delta=(0, 1), pos=(50, 50)))
    view.fit()
    view.select_all()
    view.actions["show_bonds"].trigger()
    assert len(seen) == 3 and len(view.model._undo) == 1


def test_click_without_drag_never_turns_or_selects_in_orient_mode(crystal):
    view = crystal
    start, pixel = view.view_axes(), view.canvas.displayed_coordinates()[0][0]
    drag(view.canvas, pixel, pixel + [2, 1])
    np.testing.assert_array_equal(view.view_axes(), start)
    assert not view.model.selection and not view.model._undo


def test_arrow_keys_and_held_key_is_one_step(crystal):
    view = crystal
    view.step.setValue(3)
    key(view, Qt.Key.Key_Right)
    for _ in range(4):
        key(view, Qt.Key.Key_Right, repeat=True)
    assert len(view.model._undo) == 1
    expected = chiral_crystal()
    expected.rotate(15, "y")
    np.testing.assert_allclose(chiral_crystal().positions @ view.view_axes(), expected.positions, atol=1e-10)
    key(view, Qt.Key.Key_Right)
    assert len(view.model._undo) == 2
    key(view, Qt.Key.Key_Right, modifiers=Qt.KeyboardModifier.AltModifier)
    assert len(view.model._undo) == 2
    scale = view.model.view.scale
    key(view, Qt.Key.Key_Minus)
    assert view.model.view.scale < scale


def test_escape_and_undo_during_a_drag_are_safe(crystal):
    view = crystal
    start = view.view_axes()
    drag(view.canvas, (200, 200), (300, 260), release=False)
    assert not np.allclose(start, view.view_axes())
    key(view, Qt.Key.Key_Escape)
    np.testing.assert_array_equal(view.view_axes(), start)
    view.canvas._mouse_release(Event(pos=(300, 260), modifiers=[]))
    assert not view.model._undo


def test_wheel_zooms_about_the_pointer(crystal):
    view = crystal
    xy = view.canvas.displayed_coordinates()[0]
    view.canvas._wheel(Event(delta=(0, -3), pos=xy[2]))
    after = view.canvas.displayed_coordinates()[0]
    np.testing.assert_allclose(after[2], xy[2], atol=1e-9)
    np.testing.assert_allclose(after - after[2], (xy - xy[2]) * 1.15**-3, atol=1e-9)


# -- selection -----------------------------------------------------------------
def test_rubber_band_matches_projected_coordinates(view):
    rng = np.random.default_rng(4)
    view.set_specimen(Atoms("C40", positions=rng.uniform(0, 20, (40, 3))), "random")
    drag(view.canvas, (200, 200), (270, 140))
    view.toolbar.widgetForAction(view.actions["select"]).click()
    xy = view.canvas.displayed_coordinates()[0]
    low, high = np.percentile(xy, 30, axis=0), np.percentile(xy, 75, axis=0)
    expected = set(np.flatnonzero(((xy >= low) & (xy <= high)).all(axis=1)).tolist())
    assert 2 < len(expected) < 38
    axes = view.view_axes()
    drag(view.canvas, (high[0], low[1]), (low[0], high[1]))  # right to left
    assert view.model.selection == expected
    np.testing.assert_array_equal(view.view_axes(), axes)
    other = next(i for i in range(40) if i not in expected)
    drag(view.canvas, xy[other] - 5, xy[other] + 5, modifiers=["Control"])
    assert expected | {other} <= view.model.selection
    assert "selected" in view.beam_label.text()
    drag(view.canvas, (1, 1), (1, 1))
    assert not view.model.selection


def test_picking_uses_sphere_size_and_depth(view):
    # A large atom in front of a small one, offset sideways.
    view.set_specimen(Atoms("CsC", positions=[[0, 0, 0], [0.5, 0, -5]]), "overlap")
    view.actions["show_bonds"].setChecked(True)
    view.set_mode("select")
    xy, radii = view.canvas.displayed_coordinates()[0], view.canvas.pixel_radii()
    drag(view.canvas, xy[1], xy[1])
    assert view.model.selection == {0}  # the small atom is hidden behind
    drag(view.canvas, xy[0] - [radii[0] * 0.95, 0], xy[0] - [radii[0] * 0.95, 0])
    assert view.model.selection == {0}
    drag(view.canvas, xy[0] - [radii[0] * 1.2, 0], xy[0] - [radii[0] * 1.2, 0])
    assert not view.model.selection


def test_rendered_front_atom_is_the_picked_one(view):
    view.set_specimen(Atoms("OC", positions=[[0, 0, 3], [0, 0, 0]]), "depth")
    for expected in (0, 1):
        pixel = view.canvas.displayed_coordinates()[0][0]
        assert view.canvas.atom_at(pixel) == expected
        image = view.canvas.canvas.render()
        x, y = np.rint(pixel * np.array(image.shape[1::-1]) / view.canvas.canvas.size).astype(int)
        red, green = image[y, x, 0].astype(int), image[y, x, 1].astype(int)
        assert (red - green > 60) == (expected == 0)  # oxygen is red, carbon grey
        view.step.setValue(180)
        view.tilt("right")


# -- editing ---------------------------------------------------------------------
def test_documents_are_isolated_from_the_caller(view):
    atoms = chiral_crystal()
    atoms.info["note"] = {"a": [1, 2]}
    reference = atoms.copy()
    view.set_specimen(atoms, "mine")
    view.select({1, 2})
    view.commit("Move", lambda a: a.translate(1))
    view.delete_selected()
    view.model.structure.info["note"]["a"].append(3)
    assert same(atoms, reference) and atoms.info["note"] == {"a": [1, 2]}
    source, revision = view.source, view.model.revision
    assert source == "mine" and "edited: move, delete atoms" in view.snapshot().source
    assert view.snapshot().revision == revision
    view.set_specimen(reference, "second")
    assert not view.actions["undo"].isEnabled() and view.model.revision > revision
    view.undo()
    assert same(view.model.atoms, reference) and view.snapshot().source == "second"


def test_finite_cluster_gets_a_box_and_says_so(view):
    atoms = chiral_cluster()
    view.set_specimen(atoms, "cluster")
    assert view.notice_text and "does not make the specimen repeat" in view.notice_text
    result = view.model.atoms
    assert not result.pbc.any() and not atoms.cell.any()
    np.testing.assert_allclose(result.get_all_distances(), atoms.get_all_distances(), atol=1e-12)
    for _ in range(5):
        drag(view.canvas, (200, 200), (277, 243))
        apply_view_rotation(view.model.atoms, view.view_axes())  # raises if outside the box
    view.set_specimen(chiral_crystal(), "crystal")
    assert not view.notice_text


def test_invalid_input_keeps_the_present_specimen(crystal):
    before, revision = crystal.model.atoms, crystal.model.revision
    bad = chiral_crystal()
    bad.positions[0, 0] = np.nan
    with pytest.raises(WorkbenchError):
        crystal.set_specimen(bad, "bad")
    with pytest.raises(ValueError):
        crystal.set_specimen(chiral_crystal(), "bad axes", np.diag([1, 1, -1]))
    assert crystal.source == "chiral" and crystal.model.revision == revision
    assert same(crystal.model.atoms, before)


def test_edit_atoms_table(crystal):
    view = crystal
    view.select({1, 3})
    dialog = dialogs.AtomsDialog(view)
    table = dialog.table
    assert table.rowCount() == 2
    assert table.setData(table.index(0, 1), "si")
    assert table.setData(table.index(1, 2), "5.25")
    assert not table.setData(table.index(0, 1), "Xx") and not table.setData(table.index(0, 2), "nan")
    dialog.shift[2].setValue(-1.5)
    dialog.accept()
    expected = chiral_crystal()
    expected.numbers[1] = 14
    expected.positions[3, 0] = 5.25
    expected.positions[[1, 3], 2] -= 1.5
    assert view.model.atoms == expected
    assert len(view.model._undo) == 1
    view.undo()
    assert same(view.model.atoms, chiral_crystal())


def test_untouched_dialogs_change_nothing(view):
    """Rounded numbers on screen must never leak into the structure."""
    atoms = chiral_crystal()
    atoms.positions += 0.123456789
    atoms.set_cell(atoms.cell.array * 1.0000123456)
    view.set_specimen(atoms, "precise")
    drag(view.canvas, (200, 200), (263, 171))
    axes, steps = view.view_axes(), len(view.model._undo)
    for kind in (dialogs.AtomsDialog, dialogs.CellDialog, dialogs.MatrixDialog):
        dialog = kind(view)
        if kind is dialogs.CellDialog:
            dialog.mode.setCurrentIndex(1)
            dialog.mode.setCurrentIndex(0)
        dialog.accept()
        assert dialog.result() == 1
    assert same(view.model.atoms, atoms) and len(view.model._undo) == steps
    np.testing.assert_array_equal(view.view_axes(), axes)


def test_add_delete_and_select(crystal):
    view = crystal
    dialog = dialogs.AddAtomDialog(view)
    for field, value in zip(dialog.position, (0.2, 0.4, 1.2)):
        field.setValue(value)
    dialog.accept()
    assert "already an atom" in dialog.message.text() and len(view.model) == 4
    dialog.position[0].setValue(4)
    dialog.accept()
    assert len(view.model) == 5 and view.model.atoms.get_chemical_symbols()[-1] == "C"
    dialog = dialogs.SelectElementDialog(view)
    dialog.element.setCurrentIndex(dialog.element.findData("C"))
    dialog.accept()
    assert view.model.selection == {0, 4}
    view.actions["delete"].trigger()
    assert view.model.atoms.get_chemical_symbols() == ["H", "O", "N"] and not view.model.selection
    assert not view.actions["delete"].isEnabled()
    view.actions["undo"].trigger()
    assert view.model.selection == {0, 4} and len(view.model) == 5


def test_cell_lengths_keep_lattice_and_atoms_aligned(view):
    """A primitive fcc cell is not in ASE's standard setting."""
    atoms = bulk("Si", a=5.43)
    view.set_specimen(atoms, "Si")
    dialog = dialogs.CellDialog(view)
    assert not dialog.warning.isVisibleTo(dialog)
    for field in dialog.parameters[:3]:
        field.setValue(field.value() * 1.1)
    dialog.fractional.setChecked(True)
    dialog.accept()
    result = view.model.atoms
    ratio = result.cell.lengths()[0] / atoms.cell.lengths()[0]
    np.testing.assert_allclose(result.cell.array, atoms.cell.array * ratio, atol=1e-9)
    np.testing.assert_allclose(result.positions, atoms.positions * ratio, atol=1e-9)


def test_boundaries_change_only_when_ticked(cluster):
    view = cluster
    dialog = dialogs.CellDialog(view)
    dialog.parameters[0].setValue(30)
    dialog.accept()
    assert not view.model.atoms.pbc.any()
    dialog = dialogs.CellDialog(view)
    dialog.pbc[1].setChecked(True)
    assert "finite specimen into a repeating one" in dialog.warning.text()
    assert dialog.warning.isVisibleTo(dialog)
    dialog.accept()
    assert view.model.atoms.pbc.tolist() == [False, True, False]
    dialog = dialogs.CellDialog(view)
    dialog.mode.setCurrentIndex(1)
    for field in dialog.vectors[:3]:
        field.setValue(0)
    dialog.accept()
    assert dialog.result() == 0 and "no volume" in dialog.message.text()


def test_repeat_supercell_and_size_limit(crystal):
    view = crystal
    dialog = dialogs.RepeatDialog(view)
    assert "32 atoms" in dialog.preview.text()
    for field, value in zip(dialog.counts, (3, 1, 2)):
        field.setValue(value)
    dialog.accept()
    assert view.model.atoms == chiral_crystal().repeat((3, 1, 2))
    view.undo()
    dialog = dialogs.RepeatDialog(view)
    for field in dialog.counts:
        field.setValue(99)
    assert not dialog.ok_button.isEnabled() and "limit" in dialog.preview.text()
    dialog.accept()
    assert dialog.result() == 0 and len(view.model) == 4
    dialog = dialogs.SupercellDialog(view)
    matrix = [[2, 1, 0], [0, 1, 0], [0, 0, 1]]
    for field, value in zip(dialog.entries, np.ravel(matrix)):
        field.setValue(value)
    assert "8 atoms" in dialog.preview.text()
    dialog.accept()
    np.testing.assert_allclose(view.model.atoms.positions, make_supercell(chiral_crystal(), matrix).positions)
    dialog = dialogs.SupercellDialog(view)
    dialog.entries[0].setValue(0)
    assert not dialog.ok_button.isEnabled()


def test_vacuum_wrap_and_fit_box(crystal):
    view = crystal
    dialog = dialogs.VacuumDialog(view)
    assert not dialog.ok_button.isEnabled()  # no direction without repetition
    dialog.axes[2].setChecked(True)
    assert "repeats along c" in dialog.warning.text()
    dialog.vacuum.setValue(6)
    dialog.accept()
    expected = chiral_crystal()
    expected.center(vacuum=6, axis=2)
    np.testing.assert_allclose(view.model.atoms.positions, expected.positions)
    assert view.model.atoms.pbc.all()
    view.commit("Shift", lambda a: a.translate([9, 0, 0]))
    moved = view.model.atoms
    moved.wrap()
    view.wrap()
    np.testing.assert_allclose(view.model.atoms.positions, moved.positions)
    steps = len(view.model._undo)
    view.wrap()
    assert len(view.model._undo) == steps  # nothing left to wrap
    assert not view.actions["fit_box"].isEnabled()
    view.set_specimen(chiral_cluster(), "cluster")
    dialog = dialogs.FitBoxDialog(view)
    dialog.vacuum.setValue(9)
    side = float(dialog.preview.text().split()[2])
    dialog.accept()
    np.testing.assert_allclose(view.model.atoms.cell.lengths(), side, atol=0.06)
    assert not view.model.atoms.pbc.any()


@pytest.mark.parametrize("shape", ["block", "disc", "sphere"])
def test_cut_follows_the_view(crystal, shape):
    view = crystal
    view.align((1, 2, 1))
    view.tilt("up")
    axes = view.view_axes()
    dialog = dialogs.CutDialog(view)
    dialog.shape.setCurrentIndex(dialog.shape.findData(shape))
    dialog.width_field.setValue(30)
    dialog.height_field.setValue(18)
    dialog.thickness.setValue(12)
    dialog.diameter.setValue(24)
    dialog.refresh()
    count = dialog.preview.text().split(" atoms")[0]
    dialog.accept()
    atoms = view.model.atoms
    assert not atoms.pbc.any() and count == str(len(atoms))
    np.testing.assert_array_equal(view.view_axes(), axes)
    extent = np.ptp(atoms.positions @ axes, axis=0)
    limit = {"block": [30, 18, 12], "disc": [24, 24, 12], "sphere": [24, 24, 24]}[shape]
    assert np.all(extent <= np.array(limit) + 1e-6) and np.all(extent > np.array(limit) * 0.6)
    # The piece still knows its crystal, so zone axes keep their meaning.
    assert view.actions["zone_axis"].isEnabled() and not view.actions["cut"].isEnabled()
    view.align((1, 2, 1))
    direction = np.array([1, 2, 1]) @ chiral_crystal().cell.array
    np.testing.assert_allclose(direction @ view.view_axes(), [0, 0, np.linalg.norm(direction)], atol=1e-9)
    view.undo()
    view.undo()
    assert view.model.atoms.pbc.all()


def test_recorded_indices_are_dropped_when_the_cell_changes(crystal):
    view = crystal
    view.align((1, 1, 0))
    view.commit("Repeat", lambda a: a.repeat((2, 2, 2)))
    assert view.orientation_source["zone_axis_uvw"] == [1, 1, 0]
    view.commit("Repeat", lambda a: a.repeat((1, 3, 1)))  # [1 1 0] now points elsewhere
    assert view.orientation_source["orientation_source"] == "kept_after_cell_change"
    assert "zone_axis_uvw" not in view.orientation_source
    view.undo()
    assert view.orientation_source["zone_axis_uvw"] == [1, 1, 0]


def test_matrix_and_direction_dialogs(crystal):
    view = crystal
    dialog = dialogs.DirectionDialog(view)
    for field, value in zip(dialog.indices, (0, 0, 0)):
        field.setValue(value)
    assert not dialog.ok_button.isEnabled()
    for field, value in zip(dialog.indices, (-1, 0, 2)):
        field.setValue(value)
    dialog.accept()
    assert view.orientation_source["zone_axis_uvw"] == [-1, 0, 2]
    target = recipes.View()
    target.rotate(0.3, -0.7)
    dialog = dialogs.MatrixDialog(view)
    for column, row in enumerate(dialog.fields):
        for i, field in enumerate(row):
            field.setValue(round(target.axes[i, column], 4))
    dialog.accept()
    np.testing.assert_allclose(view.view_axes(), target.axes, atol=1e-4)
    np.testing.assert_allclose(view.view_axes().T @ view.view_axes(), np.eye(3), atol=1e-12)
    before = view.view_axes()
    dialog = dialogs.MatrixDialog(view)
    for field in dialog.fields[2]:
        field.setValue(-field.value())  # left-handed
    dialog.accept()
    assert "not a rotation" in dialog.message.text()
    np.testing.assert_array_equal(view.view_axes(), before)


# -- build -------------------------------------------------------------------------
def build(view, category, setup=lambda page: None):
    dialog = dialogs.BuildDialog(view, category)
    page = dialog.pages[category]
    setup(page)
    text = dialog.preview.text()
    dialog.accept()
    assert dialog.result() == 1, dialog.message.text()
    return view.model.atoms, text


def test_crystal_builder(view):
    atoms, text = build(view, "Crystal")
    assert len(atoms) == 108 and text.startswith("108 atoms") and atoms.pbc.all()
    np.testing.assert_allclose(atoms.cell.array, np.eye(3) * 3 * 4.08)
    assert view.source.startswith("Built: Au fcc")

    def iron(page):
        page.material.element.setCurrentIndex(page.material.element.findData("Fe"))
        assert page.material.kind == "bcc" and page.material.a.value() == pytest.approx(2.87)
        page.material.a.setValue(2.9)
        assert "entered by you" in page.material.source.text()

    assert build(view, "Crystal", iron)[0].cell.lengths()[0] == pytest.approx(8.7)

    def titanium(page):
        page.material.element.setCurrentIndex(page.material.element.findData("Ti"))
        assert not page.material.c.isHidden()

    atoms, text = build(view, "Crystal", titanium)
    np.testing.assert_allclose(atoms.cell.angles(), 90)
    assert text.startswith(f"{len(atoms)} atoms")


@pytest.mark.parametrize("name", list(recipes.COMPOUNDS))
def test_compound_crystals(name):
    formula, structure, a = recipes.COMPOUNDS[name]
    unit = recipes.crystal_unit(formula, structure, a)
    assert unit.pbc.all() and np.allclose(unit.cell.array, np.eye(3) * a)
    assert unit.get_chemical_formula(empirical=True) == Atoms(formula).get_chemical_formula(empirical=True)
    distances = unit.get_all_distances(mic=True)[np.triu_indices(len(unit), 1)]
    nearest = {"diamond": a * 3**0.5 / 4, "zincblende": a * 3**0.5 / 4, "rocksalt": a / 2, "perovskite": a / 2}
    assert distances.min() == pytest.approx(nearest[structure])


def test_surface_builder(view):
    def setup(page):
        for field, value in zip(page.indices, (2, 1, 1)):
            field.setValue(value)
        page.vacuum.setValue(7)

    atoms, text = build(view, "Surface", setup)
    assert text.startswith(f"{len(atoms)} atoms") and atoms.pbc.tolist() == [True, True, False]
    np.testing.assert_allclose(atoms.cell.array[2, :2], 0, atol=1e-9)
    np.testing.assert_allclose(atoms.cell.array[:2, 2], 0, atol=1e-9)
    z = atoms.positions[:, 2]
    assert z.min() == pytest.approx(7) and atoms.cell[2, 2] - z.max() == pytest.approx(7)


def test_particle_counts_are_exact_before_building():
    from ase.cluster import Decahedron, Icosahedron, Octahedron

    for n in range(1, 6):
        assert recipes.particle_count("icosahedron", n) == len(Icosahedron("Au", n))
    for length, cut in [(2, 0), (4, 1), (5, 2), (7, 2), (7, 3), (8, 0)]:
        assert recipes.particle_count("octahedron", length, cut) == len(Octahedron("Au", length, cut))
    for size in [(1, 1, 0), (3, 2, 0), (5, 3, 0), (2, 3, 1), (3, 2, 2), (4, 1, 3), (2, 5, 2)]:
        assert recipes.particle_count("decahedron", *size) == len(Decahedron("Au", *size))


@pytest.mark.parametrize("shape", [key for _, key in dialogs.ParticlePage.SHAPES])
def test_particles_are_finite_and_survive_any_tilt(view, shape):
    atoms, text = build(view, "Nanoparticle", lambda page: page.shape.setCurrentIndex(page.shape.findData(shape)))
    assert not atoms.pbc.any() and (not view.notice_text)
    count = int(text.removeprefix("About ").split()[0].replace(",", ""))
    assert abs(count - len(atoms)) <= (0.1 * count if shape == "sphere" else 0)
    for dx, dy in [(0.7, 0.3), (-1.1, 0.8), (2.1, -0.4)]:
        turned = recipes.View()
        turned.rotate(dx, dy)
        oriented = apply_view_rotation(atoms, turned.axes)
        assert oriented.positions.min() > 4.9
    if shape in ("octahedron", "cuboctahedron", "sphere"):
        # The recorded lattice is real: shifting by it maps the core onto itself.
        shift = np.array([1, 1, 0]) @ np.array(atoms.info[recipes.CRYSTAL_CELL_KEY])
        centre = atoms.positions.mean(axis=0)
        core = atoms.positions[np.linalg.norm(atoms.positions - centre, axis=1) < 4]
        gaps = np.linalg.norm(atoms.positions[None] - (core + shift)[:, None], axis=2).min(axis=1)
        assert gaps.max() < 1e-6


@pytest.mark.parametrize("name", list(recipes.SHEETS))
def test_sheets_repeat_in_plane_only(view, name):
    atoms, text = build(view, "2D material", lambda page: page.material.setCurrentText(name))
    assert atoms.pbc.tolist() == [True, True, False] and atoms.cell.rank == 3
    assert text.startswith(f"{len(atoms)} atoms")
    np.testing.assert_allclose(atoms.cell.array[2, :2], 0, atol=1e-9)
    thickness = recipes.SHEETS[name][2]
    assert atoms.cell[2, 2] == pytest.approx(16 + thickness) and np.ptp(atoms.positions[:, 2]) == pytest.approx(
        thickness
    )


def test_nanotube(view):
    atoms, text = build(view, "Nanotube")
    assert text.startswith(f"{len(atoms)} atoms") and not atoms.pbc.any()
    atoms, text = build(view, "Nanotube", lambda page: page.periodic.setChecked(True))
    assert atoms.pbc.tolist() == [False, False, True] and atoms.cell.rank == 3 and "1D" in text
    for n, m in [(4, 2), (5, 0), (6, 3)]:
        assert recipes.nanotube_count(n, m, 2) == len(recipes.make_nanotube(n, m, 2, 1.42, 5))
    dialog = dialogs.BuildDialog(view, "Nanotube")
    dialog.pages["Nanotube"].chiral[0].setValue(2)
    assert not dialog.ok_button.isEnabled() and "cannot be larger" in dialog.preview.text()


def test_absurd_sizes_are_refused_before_building(view, monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("must not build")

    dialog = dialogs.BuildDialog(view, "Nanoparticle")
    monkeypatch.setattr(recipes, "Icosahedron", forbidden)
    monkeypatch.setattr(Atoms, "repeat", forbidden)
    dialog.pages["Nanoparticle"].shells.setValue(60)
    assert not dialog.ok_button.isEnabled() and "200,000" in dialog.preview.text()
    dialog.accept()
    assert dialog.result() == 0 and "Choose a smaller size" in dialog.message.text()
    dialog.tabs.setCurrentWidget(dialog.pages["Crystal"])
    for field in dialog.pages["Crystal"].repeats:
        field.setValue(100)
    dialog.accept()
    assert dialog.result() == 0 and len(view.model) == 0


# -- files and databases --------------------------------------------------------------
def test_file_round_trip_keeps_view_cell_and_boundaries(crystal, tmp_path):
    view = crystal
    drag(view.canvas, (200, 200), (263, 171))
    atoms, axes = view.model.atoms, view.view_axes()
    view.save_path(tmp_path / "mine")
    path = tmp_path / "mine.extxyz"
    view.set_specimen(Atoms(), "")
    view.open_path(path)
    assert view.source == str(path) and view.orientation_source == {"orientation_source": "file"}
    np.testing.assert_allclose(view.model.atoms.positions, atoms.positions, atol=1e-7)
    np.testing.assert_allclose(view.model.atoms.cell.array, atoms.cell.array, atol=1e-7)
    assert view.model.atoms.pbc.all() and not view.actions["undo"].isEnabled()
    np.testing.assert_allclose(view.view_axes(), axes, atol=1e-12)
    assert "specimen_view_axes" not in view.snapshot().info
    for name in ("out.cif", "out.xyz", "out.vasp"):
        view.save_path(tmp_path / name)
        assert len(read(tmp_path / name)) == 4
    assert not list(tmp_path.glob(".*"))


def test_cut_piece_and_database_records_survive_saving(crystal, tmp_path):
    view = crystal
    dialogs.CutDialog(view).accept()
    view.model.structure.info["database"] = {"name": "2DMatPedia", "id": "2dm-1"}
    view.save_path(tmp_path / "piece.extxyz")
    view.open_path(tmp_path / "piece.extxyz")
    np.testing.assert_allclose(view.model.crystal_cell().array, chiral_crystal().cell.array)
    assert view.model.structure.info["database"]["id"] == "2dm-1"


def test_failed_save_keeps_the_old_file(crystal, tmp_path, monkeypatch):
    path = tmp_path / "old.extxyz"
    path.write_text("precious")

    def failing(name, *args, **kwargs):
        open(name, "w").close()
        raise RuntimeError("disk")

    monkeypatch.setattr("abtem_ase_workbench.gui_qt.specimen_files.ase_io.write", failing)
    with pytest.raises(WorkbenchError):
        crystal.save_path(path)
    assert path.read_text() == "precious" and list(tmp_path.iterdir()) == [path]


def test_multi_frame_file_asks_for_a_frame(view, tmp_path, monkeypatch):
    frames = [chiral_crystal() for _ in range(3)]
    for i, frame in enumerate(frames):
        frame.positions[0, 0] = i
    path = tmp_path / "movie.extxyz"
    write(path, frames)

    def choose(dialog):
        dialog.field.setValue(2)
        dialog.accept()
        return dialog.result()

    monkeypatch.setattr(dialogs.FrameDialog, "exec", choose)
    view.open_path(path)
    assert view.model.atoms.positions[0, 0] == 1 and view.source.endswith("(frame 2 of 3)")
    revision = view.model.revision
    monkeypatch.setattr(dialogs.FrameDialog, "exec", lambda dialog: 0)
    view.open_path(path)
    assert view.model.revision == revision


@pytest.mark.parametrize(
    "name,content",
    [
        ("broken.cif", "data_x\n_cell_length_a nonsense\nloop_\n"),
        ("notes.abc", "hello"),
        ("empty.xyz", ""),
        ("short.xyz", "5\n\nC 0 0 0\n"),
        ("image.png", "x"),
        ("missing.cif", None),
    ],
)
def test_open_errors_are_friendly(crystal, tmp_path, name, content):
    path = tmp_path / name
    if content is not None:
        path.write_text(content)
    with pytest.raises(WorkbenchError) as caught:
        crystal.open_path(path)
    assert name in caught.value.summary and "Traceback" not in caught.value.action
    assert crystal.source == "chiral" and len(crystal.model) == 4


def test_slots_report_instead_of_raising(crystal, tmp_path, monkeypatch):
    path = tmp_path / "notes.abc"
    path.write_text("hello")
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a, **k: (str(path), ""))
    crystal.actions["open"].trigger()
    assert "notes.abc" in error_text(crystal)
    crystal.error_box.close()
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(tmp_path / "no" / "x.cif"), ""))
    crystal.actions["save_as"].trigger()
    assert "could not be saved" in error_text(crystal)


def test_every_dialog_action_opens_and_cancels(crystal, monkeypatch):
    opened = []
    monkeypatch.setattr(dialogs.SpecimenDialog, "exec", lambda self: opened.append(type(self).__name__) or 0)
    view, revision = crystal, crystal.model.revision
    for name in (
        "build",
        "import_2d",
        "edit_atoms",
        "add_atom",
        "cell",
        "repeat",
        "supercell",
        "vacuum",
        "cut",
        "zone_axis",
        "plane_normal",
        "matrix",
        "select_element",
    ):
        view.actions[name].trigger()
    assert len(opened) == 13 and view.model.revision == revision
    view.fit_box()  # only for finite specimens
    assert "not possible" in error_text(view) and len(opened) == 13


def load_database(qtbot, view, path):
    dialog = dialogs.DatabaseDialog(view)
    qtbot.addWidget(dialog)
    dialog.load(path)
    qtbot.waitUntil(lambda: dialog.file_button.isEnabled(), timeout=10000)
    return dialog


def test_database_import(view, qtbot, pytestconfig):
    path = pytestconfig.rootpath / "examples" / "sample_2dmatpedia.jsonl"
    dialog = load_database(qtbot, view, path)
    assert dialog.list.count() == 2 and "Band gap" in dialog.status.text()
    dialog.search.setText("no such thing")
    assert dialog.list.count() == 0 and not dialog.ok_button.isEnabled()
    dialog.search.setText("wse")
    assert dialog.isolate.isChecked()
    dialog.accept()
    atoms = view.model.atoms
    assert atoms.pbc.tolist() == [True, True, False]
    assert "2dm-2" in view.source and view.snapshot().info["database"]["id"] == "2dm-2"
    z = atoms.positions[:, 2]
    assert z.min() == pytest.approx(8) and atoms.cell[2, 2] - z.max() == pytest.approx(8)
    dialog = load_database(qtbot, view, path)
    dialog.isolate.setChecked(False)
    dialog.accept()
    assert view.model.atoms.pbc.all()


def test_c2db_folder_and_bad_database(view, qtbot, tmp_path):
    folder = tmp_path / "c2db"
    folder.mkdir()
    sheet = recipes.make_sheet("MoS2", 3.16, 3.17, (1, 1), 6)
    write(folder / "MoS2.cif", sheet)
    dialog = load_database(qtbot, view, folder)
    assert dialog.list.count() == 1
    dialog.accept()
    assert view.source.startswith("C2DB folder") and view.model.atoms.pbc.tolist() == [True, True, False]
    bad = tmp_path / "bad.json"
    for content in (b"{}", b"\xff\xfe\x00bad", b"[1, 2]"):
        bad.write_bytes(content)
        dialog = load_database(qtbot, view, bad)
        assert dialog.message.isVisibleTo(dialog) and "Traceback" not in dialog.message.text()
        assert not dialog.ok_button.isEnabled()


def test_isolating_a_layer_split_across_the_boundary():
    layer = recipes.make_sheet("MoS2", 3.16, 3.17, (2, 1), 8)
    split = layer.copy()
    split.set_pbc(True)
    split.translate([0, 0, -layer.positions[:, 2].mean()])
    split.wrap()
    before = split.copy()
    assert np.ptp(split.positions[:, 2]) > 10
    result = recipes.isolate_layer(split, 8)
    assert same(split, before) and result.pbc.tolist() == [True, True, False]
    assert np.ptp(result.positions[:, 2]) == pytest.approx(3.17)
    np.testing.assert_allclose(result.get_all_distances(mic=True), layer.get_all_distances(mic=True), atol=1e-7)


# -- display ----------------------------------------------------------------------------
def test_bonds_default_off_for_metals_until_the_next_specimen(view):
    metal = recipes.make_particle("decahedron", "Au", 4.08, (3, 2, 0), 5)
    view.set_specimen(metal, "Au")
    assert not view.canvas.show_bonds and not view.actions["show_bonds"].isChecked()
    assert not view.canvas.bonds.visible
    view.actions["show_bonds"].trigger()
    view.tilt("up")
    assert view.canvas.show_bonds and view.canvas.bonds.visible
    view.set_specimen(metal, "Au again")
    assert not view.canvas.show_bonds
    view.set_specimen(recipes.make_sheet("MoS2", 3.16, 3.17, (2, 2), 8), "MoS2")
    assert view.canvas.show_bonds and view.actions["show_bonds"].isChecked()


def test_bonds_are_skipped_for_large_specimens(view, monkeypatch):
    monkeypatch.setattr("abtem_ase_workbench.specimen.widget.MAX_BOND_ATOMS", 100)
    view.set_specimen(bulk("Si", cubic=True).repeat(3), "large")
    assert not view.canvas.bonds.visible and "Bonds hidden" in view.beam_label.text()
    view.actions["show_bonds"].trigger()
    assert "Bonds hidden" not in view.beam_label.text()


def test_scale_bar_and_triad(crystal):
    view, overlay = crystal, crystal.canvas.overlay
    assert [nice_length(v) for v in (1, 4.9, 7, 23)] == [1, 2, 5, 20]
    assert length_text(5) == "5 Å" and length_text(20) == "2 nm"
    length, pixels = overlay.scale_bar()
    xy = view.model.view.project(np.array([[0, 0, 0], length * view.view_axes()[:, 0]]), view.canvas.canvas.size)[0]
    assert np.linalg.norm(xy[1] - xy[0]) == pytest.approx(pixels)
    names, vectors = overlay.axis_vectors()
    assert names == "abc"
    np.testing.assert_allclose(vectors[2], np.array([0.8, 1.2, 8]) / np.linalg.norm([0.8, 1.2, 8]))
    view.set_specimen(chiral_cluster(), "cluster")
    assert overlay.axis_vectors()[0] == "xyz"


def test_fit_shows_everything_and_resizing_keeps_it(crystal):
    view = crystal
    view.commit("Repeat", lambda a: a.repeat((4, 1, 1)), refit=True)
    for size in ((700, 620), (430, 700), (900, 500)):
        view.resize(*size)
        QApplication.processEvents()
        xy = view.canvas.displayed_coordinates()[0]
        w, h = view.canvas.canvas.size
        assert QRectF(0, 0, w, h).contains(QPointF(*xy.min(axis=0))) and QRectF(0, 0, w, h).contains(
            QPointF(*xy.max(axis=0))
        )


def test_narrow_layout_themes_and_text_summary(crystal):
    view = crystal
    assert view.minimumSizeHint().width() <= 420
    for theme in ("light", "dark", "unknown"):
        view.set_theme(theme)
    assert view.canvas.canvas.bgcolor.hex == COLORS["light"]["viewer"]
    assert "4 atoms" in view.summary() and "3D periodic crystal" in view.summary()
    assert "4 atoms" in view.canvas.accessibleDescription()
    view.set_specimen(Atoms(), "")
    assert view.summary() == "No specimen"
    for name in ("undo", "redo", "save_as", "delete", "cell", "repeat", "zone_axis", "cut", "fit", "matrix"):
        assert not view.actions[name].isEnabled()
    assert view.actions["open"].isEnabled() and view.actions["build"].isEnabled()


def test_every_number_field_has_an_accessible_name(crystal):
    for kind in (dialogs.BuildDialog, dialogs.CellDialog, dialogs.CutDialog, dialogs.DatabaseDialog):
        dialog = kind(crystal)
        for field in dialog.findChildren(QAbstractSpinBox):
            assert field.accessibleName()
        dialog.reject()
