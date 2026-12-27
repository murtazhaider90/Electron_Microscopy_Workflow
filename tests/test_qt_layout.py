"""The interface as a whole: layout, readability, keyboard and accessibility."""

import json
import re
from itertools import pairwise
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pytestqt")
from ase.build import bulk
from PySide6.QtCore import QPoint, QRect, QSize, Qt
from PySide6.QtGui import QAction, QFont, QFontDatabase, QKeySequence, QShortcut
from PySide6.QtWidgets import (
    QAbstractButton,
    QAbstractItemView,
    QAbstractSlider,
    QAbstractSpinBox,
    QApplication,
    QComboBox,
    QDockWidget,
    QLabel,
    QLineEdit,
    QMainWindow,
    QScrollArea,
    QScrollBar,
    QTabBar,
    QToolBar,
    QWidget,
    QWidgetAction,
)
from test_qt_main import finish, make_window, settings, window  # noqa: F401
from test_qt_new_modes import several
from test_qt_results import make

from abtem_ase_workbench.gui_qt import specimen_dialogs as dialogs
from abtem_ase_workbench.gui_qt.annotations import ValueScale, color_ticks, tick_texts, ticks
from abtem_ase_workbench.gui_qt.compare_view import CompareView
from abtem_ase_workbench.gui_qt.export_dialog import ExportDialog
from abtem_ase_workbench.gui_qt.help import HelpPopup, help_key
from abtem_ase_workbench.gui_qt.help_texts import HELP
from abtem_ase_workbench.gui_qt.script_window import ScriptWindow
from abtem_ase_workbench.gui_qt.sweep_dialog import SweepDialog
from abtem_ase_workbench.gui_qt.theme import (
    COLORS,
    OUTLINE_PAIRS,
    RESOURCES,
    TEXT_PAIRS,
    contrast_ratio,
    resolve_theme,
)
from abtem_ase_workbench.gui_qt.widgets import ElidedLabel

pytestmark = pytest.mark.gui
CONTROLS = (QAbstractButton, QAbstractSpinBox, QComboBox, QLineEdit, QAbstractSlider, QAbstractItemView)
# Logical sizes: 1280 x 720 and so on, and what remains of 1920 x 1080 at 150 and 200 %.
SIZES = [(960, 540), (1280, 720), (1366, 768), (1920, 1080), (2560, 1440)]


# ------------------------------------------------------- the generic checker
def behind_a_tab(widget):
    """In a dock whose tab is not the chosen one: Qt keeps it "visible" outside the window."""
    while widget is not None and not isinstance(widget, QDockWidget):
        widget = widget.parentWidget()
    return (
        widget is not None
        and isinstance(widget.parentWidget(), QMainWindow)
        and bool(widget.parentWidget().tabifiedDockWidgets(widget))
        and widget.visibleRegion().isEmpty()
    )


def visible(root):
    found = (w for w in root.findChildren(QWidget) if w.isVisible() and w.window() is root.window())
    return [w for w in found if not behind_a_tab(w)]


def scrolled(widget, root):
    """Inside something that scrolls, where being cut off is normal."""
    while widget is not None and widget is not root:
        widget = widget.parentWidget()
        if isinstance(widget, (QScrollArea, QAbstractItemView, QComboBox, QAbstractSpinBox)):
            return True
    return False


def rect_in(widget, root):
    return QRect(widget.mapTo(root, QPoint(0, 0)), widget.size())


def clipped_text(root):
    """Widgets that have less room than their text needs. Labels that shorten themselves show … on purpose."""
    found = []
    for w in visible(root):
        metrics, text = w.fontMetrics(), w.text() if isinstance(w, (QLabel, QAbstractButton)) else ""
        if isinstance(w, ElidedLabel):
            if w.height() < metrics.height():
                found.append((w, "height"))
        elif isinstance(w, QLabel) and text:
            room = w.contentsRect()
            if w.wordWrap():
                need = metrics.boundingRect(QRect(0, 0, room.width(), 10000), int(Qt.TextFlag.TextWordWrap), text)
                if need.height() > w.height() + 2 or need.width() > room.width() + 1:
                    found.append((w, text))
            elif metrics.horizontalAdvance(re.sub("<.*?>", "", text)) > room.width() + 1:
                found.append((w, text))
        elif isinstance(w, QAbstractButton) and text and (w.icon().isNull() or w.sizeHint().width() > 60):
            if w.width() < min(w.sizeHint().width(), w.minimumSizeHint().width() or 10000) - 1:
                found.append((w, text))
        elif isinstance(w, QAbstractSpinBox):
            if metrics.horizontalAdvance(w.text()) > w.lineEdit().width() or w.height() < metrics.height() + 2:
                found.append((w, w.text()))
        elif isinstance(w, QComboBox):  # noqa: SIM102
            if metrics.horizontalAdvance(w.currentText()) + 22 > w.width() or w.height() < metrics.height() + 2:
                found.append((w, w.currentText()))
    return found


def misplaced(root):
    """Siblings that lie on each other, and controls outside their window."""
    found, frame = [], root.rect()
    parents = {}
    for w in visible(root):
        if isinstance(w, (*CONTROLS, QLabel)) and not isinstance(w, (QScrollBar,)) and w.width() and w.height():
            if not scrolled(w, root) and not frame.contains(rect_in(w, root)):
                found.append((w, "outside"))
            parents.setdefault(w.parentWidget(), []).append(w)
    for parent, children in parents.items():
        if parent is None or isinstance(parent, (QAbstractSpinBox, QComboBox, QDockWidget, QTabBar, QAbstractItemView)):
            continue
        for i, a in enumerate(children):
            for b in children[i + 1 :]:
                both = a.geometry().intersected(b.geometry())
                if both.width() > 1 and both.height() > 1:
                    found.append((a, b))
    return found


def overflowing(root):
    """Toolbars that hide a command behind their >> button."""
    out = []
    for bar in root.findChildren(QToolBar):
        if bar.isVisible():
            out += [
                (bar.windowTitle(), a.text())
                for a in bar.actions()
                if a.text() and a.isVisible() and not bar.widgetForAction(a).isVisible()
            ]
    return out


def assert_readable(root):
    assert not clipped_text(root)
    assert not misplaced(root)
    assert not overflowing(root)


@pytest.fixture
def wide_font(qapp):
    """The usual font of Linux systems without a desktop is a sixth wider than others."""
    if "DejaVu Sans" not in QFontDatabase.families():
        pytest.skip("DejaVu Sans is not installed")
    old = qapp.font()
    qapp.setFont(QFont("DejaVu Sans", old.pointSize()))
    yield
    qapp.setFont(old)


@pytest.fixture
def large_font(qapp):
    """13 pt, for everything that is made while the fixture is in use."""
    before = QFont(qapp.font())
    font = QFont(before)
    font.setPointSize(13)
    qapp.setFont(font)
    yield
    qapp.setFont(before)


def fill(window):  # noqa: F811
    window.view.set_specimen(bulk("GaAs", "zincblende", a=5.653, cubic=True), "GaAs", np.eye(3))
    window.panel.mode.setCurrentIndex(window.panel.mode.findData("stem"))
    window.panel.scan.detectors  # noqa: B018  the list of rings is the longest text of the panel
    for result in (several(), make("diffraction"), make()):
        window.take_result(result)


def walk_through(window, qtbot, size):  # noqa: F811
    window.resize(*size)
    window.workspace.reset()
    qtbot.wait(60)
    assert window.size() == QSize(*size)
    assert_readable(window)
    fill(window)
    for row in range(3):
        window.results.history.setCurrentRow(row)
        for picture in ("specimen", "image", "both"):
            window.workspace.arrange(picture)
            qtbot.wait(30)
            assert_readable(window)
            shown = [w for w in (window.view, window.results) if w.isVisible()]
            assert shown and all(w.width() >= 330 and w.canvas.height() >= 140 for w in shown)
    window.panel.set_expanded_sections(list(window.panel.sections))
    for index in reversed(range(window.panel.mode.count())):
        window.panel.mode.setCurrentIndex(index)
        qtbot.wait(20)
        assert_readable(window)
        for section in window.panel.sections.values():  # rows stay together when others go away
            assert section.isHidden() or section.height() <= section.heightForWidth(section.width()) + 1


@pytest.mark.parametrize("size", SIZES)
def test_nothing_is_clipped_or_overlaps(make_window, qtbot, size):  # noqa: F811
    walk_through(make_window(), qtbot, size)


@pytest.mark.parametrize("size", [(1280, 720), (1920, 1080)])
def test_nothing_is_clipped_or_overlaps_in_13_pt(large_font, make_window, qtbot, size):  # noqa: F811
    walk_through(make_window(), qtbot, size)


@pytest.mark.parametrize("size", [(1280, 720), (1920, 1080)])
def test_nothing_is_clipped_or_overlaps_in_a_wide_font(wide_font, make_window, qtbot, size):  # noqa: F811
    walk_through(make_window(), qtbot, size)


def test_dialogs_are_readable_and_named_in_a_wide_font(wide_font, window, qtbot):  # noqa: F811
    check_dialogs(window, qtbot)


def test_rows_close_up_when_others_go_away(make_window, qtbot):  # noqa: F811
    window = make_window()  # noqa: F811
    window.resize(1366, 768)
    panel, section = window.panel, window.panel.sections["simulation"]
    window.view.set_specimen(bulk("Si", cubic=True).repeat((4, 4, 4)), "silicon", np.eye(3))
    qtbot.wait(150)
    for mode in ("stem", "tem", "stem", "diffraction"):
        panel.mode.setCurrentIndex(panel.mode.findData(mode))
        qtbot.wait(150)
        assert section.height() <= section.heightForWidth(section.width()) + 1, mode


def every_dialog(window):  # noqa: F811
    view = window.view
    for name in ("Crystal", "Surface", "Nanoparticle", "2D material", "Nanotube"):
        yield dialogs.BuildDialog(view, name)
    view.set_specimen(bulk("GaAs", "zincblende", a=5.653, cubic=True), "GaAs", np.eye(3))
    view.select({0, 1})
    for kind in (
        dialogs.AtomsDialog,
        dialogs.AddAtomDialog,
        dialogs.RotateAtomsDialog,
        dialogs.SelectElementDialog,
        dialogs.CellDialog,
        dialogs.RepeatDialog,
        dialogs.SupercellDialog,
        dialogs.VacuumDialog,
        dialogs.CutDialog,
        dialogs.DirectionDialog,
        dialogs.MatrixDialog,
        dialogs.DatabaseDialog,
    ):
        yield kind(view)
    window.take_result(several())
    yield ExportDialog(window.results.shown, window.results.canvas, window)
    yield SweepDialog(window.current_request("tem"), window)
    yield ScriptWindow(window.current_request, window.child_command, window)
    from abtem_ase_workbench.core.models import DEFAULT_DETECTORS
    from abtem_ase_workbench.gui_qt.setting_dialogs import AberrationsDialog, DetectorsDialog

    yield DetectorsDialog(DEFAULT_DETECTORS, window)
    yield AberrationsDialog({}, window)
    for picture in ("HAADF", "Average pattern"):
        yield CompareView(several().showing(picture), window)


def check_dialogs(window, qtbot):  # noqa: F811
    for dialog in every_dialog(window):
        dialog.show()
        qtbot.wait(30)
        assert dialog.windowTitle()
        assert_readable(dialog)
        check_names(dialog)
        if isinstance(dialog, CompareView):  # takes what the screen offers
            dialog.resize(1000, 640)
            qtbot.wait(30)
            assert_readable(dialog)
        assert dialog.height() <= 720 and dialog.width() <= 1280, dialog
        dialog.close()
        dialog.deleteLater()


def test_dialogs_are_readable_and_named(window, qtbot):  # noqa: F811
    check_dialogs(window, qtbot)


def test_dialogs_are_readable_and_named_in_13_pt(large_font, window, qtbot):  # noqa: F811
    check_dialogs(window, qtbot)


# ------------------------------------------------------------- arrangement
def test_layout_is_saved_restored_and_reset(make_window, qtbot):  # noqa: F811
    first = make_window()
    first.resize(1500, 900)
    qtbot.wait(60)
    docks = first.workspace.docks
    assert all(dock.isVisible() for dock in docks.values())
    docks["details"].close()
    first.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, docks["simulation"])
    first.panel.set_expanded_sections(["simulation", "lens"])
    first.workspace.arrange("image")
    first._dirty = False
    first.close()

    second = make_window()
    qtbot.wait(60)
    workspace = second.workspace
    assert not workspace.docks["details"].isVisible()
    assert second.dockWidgetArea(workspace.docks["simulation"]) == Qt.DockWidgetArea.RightDockWidgetArea
    assert second.panel.expanded_sections() == ["simulation", "lens"] and workspace.wish == "image"
    workspace.reset()
    qtbot.wait(60)
    assert all(dock.isVisible() for dock in workspace.docks.values())
    assert second.dockWidgetArea(workspace.docks["simulation"]) == Qt.DockWidgetArea.LeftDockWidgetArea
    assert second.panel.expanded_sections() == ["simulation", "microscope"] and workspace.wish == "both"
    tops = [workspace.docks[key].mapTo(second, QPoint(0, 0)).y() for key in ("results", "display", "details")]
    assert tops == sorted(tops) and len(set(tops)) == 3


def test_a_damaged_layout_falls_back_to_the_first_one(make_window, settings):  # noqa: F811
    from PySide6.QtCore import QByteArray

    settings.setValue("layout/state", QByteArray(b"rubbish"))
    settings.setValue("layout/geometry", QByteArray(b"rubbish"))
    settings.setValue("layout/pictures", "nonsense")
    settings.setValue("recent", "{not json")
    window = make_window()  # noqa: F811
    assert all(dock.isVisible() for dock in window.workspace.docks.values()) and window.recent_files() == []


def test_the_image_takes_no_room_before_there_is_one(window, qtbot):  # noqa: F811
    window.resize(1500, 900)
    assert window.view.isVisible() and not window.results.isVisible()
    window.workspace.arrange("specimen")
    window.simulate()
    finish(window, qtbot)
    assert window.view.isVisible() and window.results.isVisible()  # a new result is never hidden
    window.results.actions["remove"].trigger()
    assert window.view.isVisible() and not window.results.isVisible()


def test_recent_files(window, tmp_path):  # noqa: F811
    for name in ("one.emw", "two.emw", "one.emw"):
        assert window._save_to(tmp_path / name)
    assert [Path(p).name for p in window.recent_files()] == ["one.emw", "two.emw"]
    assert [a.text() for a in window.menus.recent.actions()] == ["one.emw", "two.emw"]
    window.settings.setValue("recent", json.dumps([3, None]))
    assert window.recent_files() == []


# ---------------------------------------------------------------- messages
def test_messages_replace_each_other_and_stay_dismissed(window):  # noqa: F811
    area = window.message_area
    area.set_state("setup", "first")
    area.set_state("setup", "first")
    assert len(area.messages("setup")) == 1
    area.set_state("setup", "second", "error")
    (message,) = area.messages("setup")
    assert message.text() == "second" and message.level == "error"
    message.close()
    area.set_state("setup", "second", "error")
    assert not area.messages("setup")  # dismissed, and nothing changed since
    area.set_state("setup", "third")
    assert area.messages("setup")
    area.set_state("setup", "")
    assert not area.messages("setup")
    for number in range(9):
        area.post(f"message {number}")
    assert len(area.messages()) == area.LIMIT and area.messages()[-1].text() == "message 8"


# ------------------------------------------------- actions, keys and focus
def test_every_action_has_text_and_a_tip_and_toolbars_have_icons(window):  # noqa: F811
    roots = [window, CompareView(several().showing("HAADF"), window)]
    for root in roots:
        for action in root.findChildren(QAction):
            if action.isSeparator() or action.menu() or isinstance(action, QWidgetAction):
                continue
            if type(action.parent()).__name__ in ("QLineEdit", "QTextBrowser"):
                continue
            assert action.text() or not action.icon().isNull(), action.parent()
        for bar in root.findChildren(QToolBar):
            for action in bar.actions():
                if not action.text():
                    continue
                button = bar.widgetForAction(action)
                assert action.toolTip() and button.accessibleName()
                assert not action.icon().isNull() or action.text().startswith("["), action.text()


def test_every_command_is_in_a_menu(window):  # noqa: F811
    listed = set()

    def collect(menu):
        for action in menu.actions():
            listed.add(action)
            if action.menu():
                collect(action.menu())

    collect(window.menuBar())
    known = {*window.view.actions.values(), *window.results.actions.values(), *window.workspace.actions.values()}
    known.discard(window.view.actions["open"])  # the window's own Open also reads projects
    for bar in window.main_toolbars:
        known |= {a for a in bar.actions() if a.text()}
    assert not {a.text() for a in known - listed}


def test_shortcuts_are_unique(window):  # noqa: F811
    for root in (window, CompareView(several().showing("HAADF"), window)):
        keys = {}
        for kind in (QAction, QShortcut):
            for item in root.findChildren(kind):
                owner = item.parent()
                if isinstance(owner, QWidget) and owner.window() is not root:
                    continue
                for key in item.shortcuts() if kind is QAction else [item.key()]:
                    if not key.isEmpty():
                        keys.setdefault(key.toString(QKeySequence.SequenceFormat.PortableText), []).append(item)
        assert not {key: [i.parent() for i in items] for key, items in keys.items() if len(items) > 1}
        if root is window:
            expected = {"Ctrl+O", "Ctrl+S", "Ctrl+Shift+S", "Ctrl+Z", "Ctrl+Shift+Z", "Ctrl+E", "Ctrl+Return", "F1"}
            assert expected | {"Ctrl+1", "Ctrl+2", "Ctrl+3", "F6", "Shift+F6", "F", "Del"} <= set(keys)


def test_tab_goes_down_the_form(window, qtbot):  # noqa: F811
    window.activateWindow()
    qtbot.waitUntil(window.isActiveWindow)
    panel = window.panel
    panel.set_expanded_sections(list(panel.sections))
    panel.mode.setFocus()
    seen, places = set(), []
    while panel.isAncestorOf(QApplication.focusWidget()) and QApplication.focusWidget() not in seen:
        focus = QApplication.focusWidget()
        seen.add(focus)
        places.append(focus.mapTo(panel._body, QPoint(0, focus.height() // 2)).y())
        qtbot.keyClick(focus, Qt.Key.Key_Tab)
    assert len(places) > 25
    assert all(b >= a - 4 for a, b in pairwise(places)), places


def test_f6_visits_every_part_and_comes_back(window, qtbot):  # noqa: F811
    window.resize(1500, 900)
    window.simulate()
    finish(window, qtbot)
    window.activateWindow()
    qtbot.waitUntil(window.isActiveWindow)
    window.panel.mode.setFocus()
    regions = [window.panel, window.centre, window.results, window.results.explorer, window.results.display]
    visited = []
    for _ in range(len(regions)):
        window.workspace.next_region(1)
        focus = QApplication.focusWidget()
        visited.append(next(i for i, r in enumerate(regions) if r.isAncestorOf(focus)))
    assert visited == [1, 2, 3, 4, 0]
    window.workspace.next_region(-1)
    assert regions[4].isAncestorOf(QApplication.focusWidget())


# ----------------------------------------------------------- accessibility
def check_names(root):
    for widget in root.findChildren(QWidget):
        if not isinstance(widget, CONTROLS) or isinstance(widget, QScrollBar) or widget.window() is not root:
            continue
        owner = widget.parentWidget()
        if isinstance(owner, (QAbstractSpinBox, QComboBox, QDockWidget, QTabBar, QAbstractItemView, QToolBar)):  # noqa: SIM102
            if not isinstance(owner, QToolBar):
                continue  # parts that Qt makes, described by their owner
        if widget.objectName().startswith("qt_"):
            continue
        text = widget.text() if isinstance(widget, QAbstractButton) else ""
        assert widget.accessibleName() or text or type(widget).__name__ == "QTableCornerButton", (widget, owner)


def test_every_control_of_the_window_has_a_name(window):  # noqa: F811
    window.take_result(several())
    check_names(window)


@pytest.mark.parametrize("theme", list(COLORS))
def test_theme_contrast_meets_wcag_aa(theme):
    colors = COLORS[theme]
    text = {pair: contrast_ratio(*(colors[name] for name in pair)) for pair in TEXT_PAIRS}
    outline = {pair: contrast_ratio(*(colors[name] for name in pair)) for pair in OUTLINE_PAIRS}
    assert not {pair: value for pair, value in text.items() if value < 4.5}
    assert not {pair: value for pair, value in outline.items() if value < 3.0}
    assert contrast_ratio("#000000", "#ffffff") == pytest.approx(21)
    assert contrast_ratio("#777777", "#ffffff") == pytest.approx(4.48, abs=0.01)  # published example


def test_themes_switch_colours_icons_and_preference(window, qapp):  # noqa: F811
    def ink(theme):
        window.set_theme(theme)
        image = window.menus.open.icon().pixmap(20, 20).toImage()
        pixels = [image.pixelColor(x, y) for x in range(20) for y in range(20)]
        solid = [p.lightness() for p in pixels if p.alpha() > 200]
        return sum(solid) / len(solid)

    assert ink("light") < 60 and ink("dark") > 180
    window.set_theme("system")
    assert window.settings.value("theme") == "system" and qapp.property("emwTheme") == resolve_theme(qapp, "system")


def test_icons_share_one_drawing_style():
    files = [p for p in RESOURCES.glob("*.svg") if not p.name.startswith(("dock_", "check_"))]
    assert len(files) > 40
    for path in files:
        text = path.read_text(encoding="utf-8")
        assert 'viewBox="0 0 20 20"' in text and 'stroke-width="1.4"' in text and 'fill="none"' in text, path.name
        assert set(re.findall("#[0-9a-fA-F]+", text)) == {"#000"}, path.name


def test_help_by_hover_focus_click_and_key(window, qtbot):  # noqa: F811
    window.activateWindow()
    qtbot.waitUntil(window.isActiveWindow)
    panel, pane = window.panel, window.panel.help_pane
    panel.set_expanded_sections(list(panel.sections))
    for name, (_section, grid, row, _modes) in panel.rows.items():
        if name in ("detector list", "pixel size", "modified", "centre"):
            continue  # texts and one plain button
        widget = grid.itemAtPosition(row, 1).widget()
        key = help_key(widget) or next(help_key(child) for child in widget.findChildren(QWidget) if help_key(child))
        assert key in HELP, name
    field = panel.fields["defocus_angstrom"]
    field.setFocus()
    assert "Positive is underfocus" in pane.toPlainText()  # focus
    label = next(w for w in panel.findChildren(QLabel) if w.text() == "Voltage")
    QApplication.sendEvent(label, _enter())
    assert "wavelength" in pane.toPlainText() and "wavelength" in label.toolTip()  # hover
    qtbot.mouseClick(label, Qt.MouseButton.LeftButton)  # click
    popup = window.findChild(HelpPopup)
    assert popup is not None and popup.isVisible()
    popup.close()
    QApplication.processEvents()
    window.explain_focus()  # F1
    assert any(p.isVisible() for p in window.findChildren(HelpPopup))
    for popup in window.findChildren(HelpPopup):
        popup.close()


def _enter():
    from PySide6.QtCore import QPointF
    from PySide6.QtGui import QEnterEvent

    return QEnterEvent(QPointF(1, 1), QPointF(1, 1), QPointF(1, 1))


# ------------------------------------------------------- axes and colour bar
def test_ticks_are_round_and_inside():
    assert ticks(0, 0.78, 4) == [0, 0.2, 0.4, 0.6] and tick_texts([0, 0.2]) == ["0.0", "0.2"]
    assert ticks(10.9, -10.9, 5) == [-10, -5, 0, 5, 10] and tick_texts([-5.0, 0.0]) == ["−5", "0"]
    assert ticks(1, 1) == []


def test_colour_bar_shows_the_values_behind_the_display():
    """A level on the bar must stand for the value that the display turned into that level."""
    from abtem_ase_workbench.application.experiment import compress_brightness

    raw = np.linspace(2e-4, 9e-4, 7)
    shown = (raw - raw.min()) / np.ptp(raw)
    scale = ValueScale(raw.min(), raw.max())
    np.testing.assert_allclose([scale.value(level) for level in shown], raw)
    marks, power = color_ticks(scale, (0.0, 1.0))
    for level, text in marks:
        assert np.interp(level, shown, raw) == pytest.approx(float(text) * 10.0**power)
    fractions = np.array([1.0, 0.1, 0.02, 0.001])
    scale = ValueScale(0.0, 5.0, 4.0)
    np.testing.assert_allclose([scale.value(v) for v in compress_brightness(fractions, 4.0)], fractions * 5)
    marks, power = color_ticks(ValueScale(0, 1, 4.0), (0.0, 1.0))
    assert [text for _, text in marks] == ["10⁰", "10⁻¹", "10⁻²", "10⁻³", "10⁻⁴"] and power == 0
    np.testing.assert_allclose([level for level, _ in marks], [1, 0.75, 0.5, 0.25, 0])


def test_axes_and_profile_agree_with_the_readout(window, tmp_path):  # noqa: F811
    window.take_result(several())
    view = window.results
    rows, columns = view.canvas._data.shape
    x, y, unit = view.canvas.axis_ends(0, 0, columns, rows)
    assert unit == "nm" and x == pytest.approx((0, 18 * 0.02)) and y == pytest.approx((0, 12 * 0.03))
    view.show_channel("Average pattern")
    x, y, unit = view.canvas.axis_ends(8.5 + 1, 4.5 + 1, 13.5 + 1, 8.5 + 1)  # edges that lie on pixel centres
    centre = view.canvas.calibration.centre
    assert (
        unit == "Å⁻¹" and x[0] == pytest.approx((9 - centre[0]) * 0.1) and y[0] == pytest.approx((centre[1] - 5) * 0.1)
    )
    assert x[1] > x[0] and y[1] < y[0]  # g points right and up
    view.show_channel("HAADF")
    view.actions["profile"].setChecked(True)
    view.canvas.set_line(((2, 3), (12, 3)))
    distance, unit, values = view.profile()
    assert unit == "nm" and distance[-1] == pytest.approx(10 * 0.02) and view.plot.isVisibleTo(view)
    np.testing.assert_allclose(values, view.current.named("HAADF").array[3, 2:13])  # real values, not levels
    view.write_profile(tmp_path / "p.csv")
    table = np.loadtxt(tmp_path / "p.csv", delimiter=",", skiprows=1)
    np.testing.assert_allclose(table, np.column_stack([distance, values]))
    assert "fraction of the beam" in (tmp_path / "p.csv").read_text(encoding="utf-8").splitlines()[0]


def test_comparison_offers_both_images_in_their_own_values(qtbot, tmp_path):
    """The hook for calculations: one grid, no contrast, NaN outside the experiment."""
    from PIL import Image

    result = several().showing("HAADF")
    view = CompareView(result)
    qtbot.addWidget(view)
    assert view.aligned_pair() is None
    experiment = np.arange(36 * 18, dtype=np.uint16).reshape(36, 18) * 7  # 0.2 x 0.1 Å? square 0.2 Å pixels
    Image.fromarray(experiment).save(tmp_path / "e.tif")
    seen = []
    view.refreshed.connect(lambda: seen.append(1))
    view.open_experiment(tmp_path / "e.tif")
    view.pixel_field.setValue(0.02)
    view.experiment_contrast.set_limits(100, 200)
    simulation, aligned, pixel, unit = view.aligned_pair()
    np.testing.assert_array_equal(simulation, result.named("HAADF").array)
    assert aligned.shape == simulation.shape and pixel == (0.2, 0.3) and unit == "Å" and seen
    assert np.nanmax(aligned) > 200  # not limited by the contrast
    middle = aligned[6, 1:-1]
    np.testing.assert_allclose(np.diff(middle), 7, atol=1e-6)  # columns keep their step
    page, content = QLabel("page"), QLabel("content")
    view.add_analysis("Numbers", page)
    view.add_section("registration", "Registration", content, True)
    assert view.analysis.isVisibleTo(view) and view.analysis.indexOf(page) >= 0
    assert content.isVisibleTo(view)
