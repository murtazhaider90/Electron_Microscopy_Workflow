"""Window side of the ASE audit: what the user is told, and features of ``ase.gui``."""

import ase.io
import numpy as np
import pytest
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.constraints import FixAtoms

pytest.importorskip("PySide6")
pytest.importorskip("vispy")
from abtem_ase_workbench.core.specimen_tools import fixed_mask  # noqa: E402
from abtem_ase_workbench.gui_qt import specimen_dialogs as dialogs  # noqa: E402
from abtem_ase_workbench.gui_qt.specimen_view import SpecimenView  # noqa: E402

pytestmark = pytest.mark.gui


@pytest.fixture
def view(qtbot, monkeypatch):
    widget = SpecimenView()
    qtbot.addWidget(widget)
    widget.resize(640, 600)
    widget.show()
    monkeypatch.setattr(dialogs.FrameDialog, "exec", lambda self: True)
    yield widget
    assert widget.error_box is None


def molecule():
    atoms = Atoms("OCSN", positions=[[0, 0, 0], [1.2, 0.1, 0], [1.9, 1.4, 0.3], [3.0, 1.2, 1.5]])
    atoms.set_constraint(FixAtoms([1]))
    return atoms


@pytest.fixture
def trajectory(tmp_path):
    frames = []
    for step in range(4):
        atoms = molecule()
        atoms.set_constraint()
        atoms.positions[3, 0] += step
        frames.append(atoms)
    ase.io.write(tmp_path / "run.traj", frames)
    return tmp_path / "run.traj"


def notice(view):
    return "" if view.notice.isHidden() else view.notice_label.text()


def test_opening_keeps_constraints_and_results(view, tmp_path):
    atoms = molecule()
    atoms.set_cell([4, 5, 6])
    atoms.pbc = True
    atoms.calc = SinglePointCalculator(atoms, energy=-7.5, forces=np.zeros((4, 3)))
    ase.io.write(tmp_path / "a.traj", atoms)
    view.open_path(tmp_path / "a.traj")
    assert np.flatnonzero(fixed_mask(view.model.structure)).tolist() == [1]
    assert "-7.5000 eV" in view.summary()
    assert view.snapshot().to_atoms().get_potential_energy() == -7.5


def test_frames_can_be_stepped_edited_and_played(view, trajectory, qtbot):
    view.open_path(trajectory)
    assert not view.frame_bar.isHidden() and view.frame_label.text() == "Frame 4 of 4"  # the last, as in ASE
    view.tilt("left")
    axes, document, scale = view.view_axes(), view.document_id, view.canvas.model.view.scale
    view.model.select([0])
    view.model.move([0, 0, 1])
    view.previous_frame.click()
    assert view.frame_index == 2 and "(frame 3 of 4)" in view.source
    span = view.model.structure.get_distance(1, 3)
    assert span == pytest.approx(ase.io.read(trajectory, index=2).get_distance(1, 3))
    assert np.array_equal(view.view_axes(), axes) and view.document_id == document
    assert view.model.view.scale == scale
    view.next_frame.click()
    assert view.model.structure.get_distance(0, 1) != pytest.approx(molecule().get_distance(0, 1))  # the edit is kept
    view.play_timer.setInterval(1)
    seen = []
    view.model.observers.append(lambda: seen.append(view.source[-8:]))
    view.play_button.click()
    qtbot.waitUntil(lambda: view.frame_index == 3 and not view.play_timer.isActive(), timeout=5000)
    assert len(set(seen)) == 4 and view.play_button.text() == "Play"
    view.frame_slider.setValue(1)
    assert view.frame_index == 1
    view.set_specimen(molecule(), "another")
    assert view.frame_bar.isHidden() and not view.frames


def test_single_structures_have_no_frame_bar(view, tmp_path):
    ase.io.write(tmp_path / "a.xyz", molecule())
    view.open_path(tmp_path / "a.xyz")
    assert view.frame_bar.isHidden()


def test_fix_release_and_selection_actions(view):
    view.set_specimen(molecule(), "test")
    act = view.actions
    assert view.canvas.fixed_marks.visible and not act["fix_atoms"].isEnabled()
    act["select_fixed"].trigger()
    assert view.model.selection == {1}
    act["select_invert"].trigger()
    assert view.model.selection == {0, 2, 3}
    act["fix_atoms"].trigger()
    assert fixed_mask(view.model.structure).all()
    view.select([1])
    act["release_atoms"].trigger()
    assert np.flatnonzero(~fixed_mask(view.model.structure)).tolist() == [1]
    view.undo(), view.undo()
    assert np.flatnonzero(fixed_mask(view.model.structure)).tolist() == [1]
    view.select(range(4))
    act["release_atoms"].trigger()
    assert not view.canvas.fixed_marks.visible and not act["select_fixed"].isEnabled()


def test_readout_measures_the_selected_atoms(view):
    view.set_specimen(molecule(), "test")
    a = view.model.structure
    for chosen, value in (
        ([0], "O1 at ("),
        ([0, 1], f"{a.get_distance(0, 1):.3f} Å"),
        ([0, 1, 2], "at C2"),
        ([0, 1, 2, 3], f"{a.get_dihedral(0, 1, 2, 3):.1f}°"),
    ):
        view.model.select(chosen)
        assert value in view.beam_label.full_text()
    assert "Dihedral O1–C2–S3–N4" in view.beam_label.full_text()


def test_rotate_dialog_turns_only_the_selection(view, qtbot):
    view.set_specimen(molecule(), "test")
    before = view.model.atoms.positions
    view.model.select([2, 3])
    dialog = dialogs.RotateAtomsDialog(view)
    qtbot.addWidget(dialog)
    dialog.axis.setCurrentText("z")
    dialog.angle.setValue(90)
    dialog.apply()
    after = view.model.atoms.positions
    assert np.array_equal(after[:2], before[:2])
    d0, d1 = before[3] - before[2], after[3] - after[2]
    np.testing.assert_allclose(d1, [-d0[1], d0[0], d0[2]], atol=1e-9)


def test_partial_occupancy_and_type_numbers_are_announced(view, tmp_path):
    from test_audit_ase_layer import PARTIAL

    path = tmp_path / "alloy.cif"
    path.write_text(PARTIAL + "Fe1 Fe 0 0 0 0.6\nCo1 Co 0 0 0 0.4\nO1 O 0.5 0.5 0.5 1.0\n")
    view.open_path(path)
    assert "shared by Co/Fe" in notice(view)
    path = tmp_path / "types.lammps-data"
    path.write_text(
        "x\n\n2 atoms\n2 atom types\n0 5 xlo xhi\n0 5 ylo yhi\n0 5 zlo zhi\n\nAtoms # atomic\n\n1 1 0 0 0\n2 2 1 1 1\n"
    )
    view.open_path(path)
    assert "names no elements" in notice(view)


def test_saving_says_what_the_format_cannot_store(view, tmp_path):
    atoms = molecule()
    atoms.set_tags([1, 2, 3, 4])
    view.set_specimen(atoms, "test")
    view.save_path(tmp_path / "a.xyz")
    assert all(word in notice(view) for word in ("fixed atoms", "tags", "the cell"))
    view.show_notice("")
    view.save_path(tmp_path / "a.cif")
    assert "which directions repeat" in notice(view)
    view.show_notice("")
    view.save_path(tmp_path / "a.extxyz")
    assert notice(view) == ""


def test_other_constraints_are_announced_when_a_cut_drops_them(view, qtbot):
    from ase.build import bulk
    from ase.constraints import FixCom

    crystal = bulk("NaCl", "rocksalt", 5.64, cubic=True)
    crystal.set_constraint([FixAtoms([0]), FixCom()])
    view.set_specimen(crystal, "test")
    dialog = dialogs.SupercellDialog(view)
    qtbot.addWidget(dialog)
    dialog.apply()
    assert "FixCom" in notice(view) and fixed_mask(view.model.structure).sum() == 4


def test_toolbar_still_fits(view):
    assert view.minimumSizeHint().width() <= 420


def test_an_atom_in_front_hides_the_mark_of_a_fixed_atom_behind(view, qtbot):
    """Seen along a column, a mark must not suggest that the top atom is fixed."""

    def middle(fixed):
        atoms = Atoms("Au2", positions=[[0, 0, 0], [0, 0, 3]])  # the second is nearer to the observer
        atoms.set_constraint(FixAtoms(fixed))
        view.set_specimen(atoms, "column")
        picture = view.canvas.canvas.render(alpha=False).astype(int)
        h, w = picture.shape[:2]
        return picture[h // 2 - 3 : h // 2 + 3, w // 2 - 3 : w // 2 + 3]

    plain = middle([])
    assert np.abs(middle([0]) - plain).max() <= 2
    assert np.abs(middle([1]) - plain).max() > 60
