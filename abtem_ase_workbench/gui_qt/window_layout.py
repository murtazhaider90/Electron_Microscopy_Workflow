"""Where everything is: docks, the two central pictures, and what is remembered of it."""

from PySide6.QtCore import QByteArray, QObject, QSize, Qt, QTimer
from PySide6.QtGui import QAction, QActionGroup, QKeySequence
from PySide6.QtWidgets import QApplication, QDockWidget, QSplitter, QStackedWidget, QVBoxLayout, QWidget

from .icons import set_icon
from .messages import MessageArea
from .widgets import EDGE

LAYOUT_VERSION = 22  # raise when docks are added or renamed; an older layout is then ignored
MIN_PANE = 345  # px; two pictures side by side need twice this
SHORT = 700  # px; in a lower window, Display and Details share one place


class Workspace(QObject):
    """Docks around a splitter with the specimen on the left and the image on the right.

    ``wish`` is what the person asked for: ``"both"``, ``"specimen"`` or ``"image"``. The
    image has no place before there is a result, and in a window too narrow for two
    pictures one of them is shown at a time.
    """

    def __init__(self, window, start_page, view, results, panel):
        super().__init__(window)
        self.window, self.start, self.view, self.results, self.panel = window, start_page, view, results, panel
        self.wish, self._narrow_choice, self._restored = "both", "specimen", False
        self.messages = MessageArea()
        self.stack = QStackedWidget()
        self.stack.addWidget(start_page)
        self.stack.addWidget(view)
        self.splitter = QSplitter(Qt.Orientation.Horizontal)
        self.splitter.setChildrenCollapsible(False)
        self.splitter.addWidget(self.stack)
        self.splitter.addWidget(results)
        for index in (0, 1):
            self.splitter.setStretchFactor(index, 1)
        self.centre = _Centre(self.fit_panes)
        column = QVBoxLayout(self.centre)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(0)
        column.addWidget(self.messages)
        column.addWidget(self.splitter, 1)
        window.setCentralWidget(self.centre)
        self.docks = {}
        left, right = Qt.DockWidgetArea.LeftDockWidgetArea, Qt.DockWidgetArea.RightDockWidgetArea
        self._dock("simulation", "Simulation", panel, left)
        self._dock("results", "Results", results.explorer, right)
        self._dock("display", "Display", results.display, right)
        self._dock("details", "Details", results.table, right)
        window.setCorner(Qt.Corner.BottomLeftCorner, left)
        window.setCorner(Qt.Corner.BottomRightCorner, right)
        self._make_actions()
        results.current_changed.connect(self.fit_panes)
        self._show()

    def _dock(self, key, title, content, area):
        dock = QDockWidget(title, self.window)
        dock.setObjectName(key)
        dock.setWidget(content)
        self.window.addDockWidget(area, dock)
        self.docks[key] = dock

    def _make_actions(self):
        self.actions, group = {}, QActionGroup(self)
        for key, text, icon, shortcut in (
            ("both", "Specimen and image", "view_both", "Ctrl+1"),
            ("specimen", "Specimen only", "view_specimen", "Ctrl+2"),
            ("image", "Image only", "view_image", "Ctrl+3"),
        ):
            action = QAction(text, self.window)
            action.setCheckable(True)
            action.setShortcut(QKeySequence(shortcut))
            action.setToolTip(text)
            set_icon(action, icon)
            action.triggered.connect(lambda _checked=False, k=key: self.arrange(k))
            group.addAction(action)
            self.actions[key] = action

    # -- the two pictures -----------------------------------------------------
    @property
    def narrow(self):
        return self.centre.width() < 2 * MIN_PANE

    def shown(self):
        """Which pictures are on screen now: ``"both"``, ``"specimen"`` or ``"image"``."""
        if self.results.current is None:
            return "image" if self.wish == "image" else "specimen"
        if self.wish == "both" and self.narrow:
            return self._narrow_choice
        return self.wish

    def arrange(self, wish):
        self.wish = wish
        self.fit_panes()

    def result_arrived(self):
        """A new result is never hidden: it appears beside the specimen, or instead of it."""
        self._narrow_choice = "image"
        if self.wish == "specimen":
            self.wish = "both"
        self.fit_panes()

    def specimen_replaced(self):
        self._narrow_choice = "specimen"
        if self.wish == "image":
            self.wish = "both"
        self.fit_panes()

    def fit_panes(self):
        before = (self.stack.isHidden(), self.results.isHidden())
        self._show()
        if (self.stack.isHidden(), self.results.isHidden()) != before:
            half = max(self.splitter.width() // 2, 1)
            self.splitter.setSizes([half, half])  # a picture that was hidden comes back with no width

    def _show(self):
        shown = self.shown()
        self.stack.setVisible(shown != "image")
        self.results.setVisible(shown != "specimen")
        self.actions[shown].setChecked(True)
        room = self.results.current is not None and not self.narrow
        self.actions["both"].setEnabled(room)
        self.actions["both"].setToolTip(
            "Specimen and image"
            if room or self.results.current is None
            else "Specimen and image side by side need a wider window, or fewer panels"
        )
        self.actions["image"].setEnabled(self.results.current is not None)

    # -- docks ------------------------------------------------------------------
    def reset(self):
        """The arrangement of a new installation."""
        window, docks = self.window, self.docks
        left, right = Qt.DockWidgetArea.LeftDockWidgetArea, Qt.DockWidgetArea.RightDockWidgetArea
        for dock in docks.values():
            dock.setFloating(False)
            window.removeDockWidget(dock)
        for key, dock in docks.items():
            window.addDockWidget(left if key == "simulation" else right, dock)
            dock.show()
        window.splitDockWidget(docks["results"], docks["display"], Qt.Orientation.Vertical)
        if window.height() < SHORT:
            window.tabifyDockWidget(docks["display"], docks["details"])
            docks["display"].raise_()
        else:
            window.splitDockWidget(docks["display"], docks["details"], Qt.Orientation.Vertical)
        for bar in window.main_toolbars:
            window.addToolBar(Qt.ToolBarArea.TopToolBarArea, bar)
            bar.show()
        unit = window.fontMetrics().averageCharWidth()
        window.resizeDocks([docks["simulation"], docks["results"]], [40 * unit, 32 * unit], Qt.Orientation.Horizontal)
        display = docks["display"].sizeHint().height()
        spare = max(200, window.height() - display - 160)
        window.resizeDocks(
            [docks["results"], docks["display"], docks["details"]],
            [round(spare * 0.45), display, round(spare * 0.55)],
            Qt.Orientation.Vertical,
        )
        self.panel.reset_layout()
        lines = self.panel.help_pane.sizeHint().height()
        self.panel.splitter.setSizes([10000, lines])
        self.wish = "both"
        self.fit_panes()

    def restore(self, settings):
        """Bring back the last arrangement, or start with the default one."""
        geometry, state = settings.value("layout/geometry"), settings.value("layout/state")
        if not (isinstance(geometry, QByteArray) and self.window.restoreGeometry(geometry)):
            area = self.window.screen().availableGeometry()
            self.window.resize(min(1500, area.width()), min(940, area.height()))
        if isinstance(state, QByteArray) and self.window.restoreState(state, LAYOUT_VERSION):
            for value, splitter in (("splitter", self.splitter), ("form", self.panel.splitter)):
                saved = settings.value(f"layout/{value}")
                if isinstance(saved, QByteArray):
                    splitter.restoreState(saved)
            sections = settings.value("layout/sections", "", str)
            self.panel.set_expanded_sections(sections.split(","))
            self.wish = settings.value("layout/pictures", "both", str)
            self.wish = self.wish if self.wish in self.actions else "both"
            self._restored = True
            self.fit_panes()

    def first_show(self):
        """Sizes of docks are only honoured once the window is on screen."""
        if not self._restored:
            self._restored = True
            self.reset()
            QTimer.singleShot(0, self.reset)

    def save(self, settings):
        settings.setValue("layout/geometry", self.window.saveGeometry())
        settings.setValue("layout/state", self.window.saveState(LAYOUT_VERSION))
        settings.setValue("layout/splitter", self.splitter.saveState())
        settings.setValue("layout/form", self.panel.splitter.saveState())
        settings.setValue("layout/sections", ",".join(self.panel.expanded_sections()))
        settings.setValue("layout/pictures", self.wish)

    # -- keyboard ---------------------------------------------------------------
    def next_region(self, step):
        """F6: put the focus into the next visible part of the window."""
        regions = [self.panel, self.stack, self.results, self.results.explorer, self.results.display]
        regions = [r for r in regions if r.isVisible() and not r.visibleRegion().isEmpty()]
        focus = QApplication.focusWidget()
        inside = (i for i, r in enumerate(regions) if focus is not None and (r is focus or r.isAncestorOf(focus)))
        index = next(inside, -1 if step > 0 else 0)
        for offset in range(1, len(regions) + 1):
            region = regions[(index + step * offset) % len(regions)]
            for widget in region.findChildren(QWidget):
                if widget.isVisible() and widget.isEnabled() and widget.focusPolicy() & Qt.FocusPolicy.TabFocus:
                    widget.setFocus(Qt.FocusReason.ShortcutFocusReason)
                    return


class _Centre(QWidget):
    """Central widget that reports its changes of width."""

    def __init__(self, resized):
        super().__init__()
        self._resized = resized

    def minimumSizeHint(self):
        return QSize(MIN_PANE, 200 + EDGE)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if event.size().width() != event.oldSize().width():
            self._resized()
