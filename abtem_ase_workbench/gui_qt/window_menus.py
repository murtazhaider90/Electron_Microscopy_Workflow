"""Menu bar and main toolbar. Every command of the application is reachable from a menu."""

from pathlib import Path

from PySide6.QtCore import QSize, Qt
from PySide6.QtGui import QAction, QActionGroup, QKeySequence
from PySide6.QtWidgets import QSizePolicy, QToolBar, QWidget

from .examples import EXAMPLES
from .icons import set_icon
from .theme import THEMES


def add_shortcuts_to_tips(window):
    """Toolbar tips name the key, which Qt leaves out."""
    for action in window.findChildren(QAction):
        key = action.shortcut().toString(QKeySequence.SequenceFormat.NativeText)
        if key and not action.toolTip().endswith(f"({key})"):
            action.setToolTip(f"{action.toolTip()} ({key})")


class Menus:
    """Builds the menus of a window and keeps the actions that change state."""

    def __init__(self, window):
        self.window = window
        bar = window.menuBar()
        specimen, image = window.view.actions, window.results.actions
        self._file(bar.addMenu("&File"), specimen, image)
        self._edit(bar.addMenu("&Edit"), specimen)
        self._specimen(bar.addMenu("&Specimen"), specimen)
        self.view_menu = bar.addMenu("&View")
        self._simulate(bar.addMenu("S&imulate"))
        self._results(bar.addMenu("&Results"), image)
        self._tools(bar.addMenu("&Tools"))
        self._help(bar.addMenu("&Help"))
        window.main_toolbars = [self._toolbar(specimen, image)]
        self._view(self.view_menu, specimen, image)
        add_shortcuts_to_tips(window)

    def action(self, menu, text, slot, shortcut=None, icon=None, tip=""):
        action = QAction(text, self.window)
        action.setToolTip(tip or text.replace("…", ""))
        action.setStatusTip(tip)
        if shortcut:
            action.setShortcut(QKeySequence(shortcut))
        if icon:
            set_icon(action, icon)
        action.triggered.connect(lambda _checked=False: slot())
        menu.addAction(action)
        return action

    @staticmethod
    def add_groups(menu, actions, *groups):
        for number, keys in enumerate(groups):
            if number:
                menu.addSeparator()
            for key in keys:
                menu.addAction(actions[key])

    def _file(self, menu, specimen, image):
        w = self.window
        self.open = self.action(menu, "Open…", w.open_dialog, "Ctrl+O", "open", "Open a structure file or a project")
        self.recent = menu.addMenu("Open recent")
        examples = menu.addMenu("Examples")
        for name, description, factory in EXAMPLES:
            self.action(examples, name, lambda n=name, f=factory: w.open_example(n, f), tip=description)
        menu.addSeparator()
        self.save = self.action(menu, "Save project", w.save, "Ctrl+S", "save")
        self.action(menu, "Save project as…", w.save_as, "Ctrl+Shift+S")
        menu.addAction(specimen["save_as"])
        menu.addAction(image["export"])
        menu.addSeparator()
        self.action(menu, "Quit", w.close, "Ctrl+Q")

    def show_recent(self, paths):
        self.recent.clear()
        self.recent.setEnabled(bool(paths))
        for path in paths:
            self.action(self.recent, Path(path).name, lambda p=path: self.window.open_document(p), tip=str(path))

    def _edit(self, menu, specimen):
        self.add_groups(
            menu,
            specimen,
            ("undo", "redo"),
            ("select_all", "select_element", "select_invert", "select_fixed"),
            ("add_atom", "edit_atoms", "rotate_atoms", "delete"),
            ("fix_atoms", "release_atoms"),
        )

    def _specimen(self, menu, specimen):
        self.add_groups(
            menu,
            specimen,
            ("build", "import_2d"),
            ("cell", "repeat", "supercell", "wrap"),
            ("vacuum", "fit_box", "cut"),
            ("zone_axis", "plane_normal", "matrix", "reset_orientation"),
        )
        tilt = menu.addMenu("Turn by one step")
        turns = ("left", "right", "up", "down", "anticlockwise", "clockwise")
        self.add_groups(tilt, specimen, [f"tilt_{key}" for key in turns])
        quick = menu.addMenu("Common zone axes")
        self.add_groups(quick, specimen, ("zone_001", "zone_110", "zone_111"))

    def _simulate(self, menu):
        w = self.window
        self.simulate = self.action(menu, "Simulate", w.simulate, icon="simulate")
        self.simulate.setProperty("emwIcon", "simulate:accent")
        set_icon(self.simulate, "simulate", "accent")
        self.simulate.setShortcuts([QKeySequence("Ctrl+Return"), QKeySequence("Ctrl+Enter")])  # both Enter keys
        self.sweep = self.action(
            menu, "Parameter sweep…", w.sweep, icon="sweep", tip="Simulate a series of settings, such as defocus"
        )
        self.cancel = self.action(menu, "Cancel", w.cancel, icon="stop", tip="Stop the running simulations")

    def _results(self, menu, image):
        self.add_groups(menu, image, ("compare", "use", "copy", "remove"), ("measure", "profile", "save_profile"))

    def _tools(self, menu):
        w = self.window
        self.script = self.action(menu, "Run a Python script…", w.open_script_window)
        self.ase = self.action(menu, "Open specimen in the ASE window…", w.open_ase_window)

    def _help(self, menu):
        w = self.window
        self.action(menu, "Quick start", w.show_quick_start)
        self.action(menu, "Explain the selected setting", w.explain_focus, "F1")
        if w.log_folder:
            self.action(menu, "Open diagnostic logs", w.open_logs)
        menu.addSeparator()
        self.action(menu, "About", w.show_about)

    def _toolbar(self, specimen, image):
        w = self.window
        bar = QToolBar("Main toolbar", w)
        bar.setObjectName("main")
        bar.setIconSize(QSize(20, 20))
        bar.setMovable(False)
        w.addToolBar(bar)
        for action in (
            self.open,
            self.save,
            None,
            specimen["undo"],
            specimen["redo"],
            None,
            specimen["build"],
            specimen["edit_atoms"],
            None,
            self.simulate,
            self.sweep,
            None,
            image["compare"],
            image["export"],
        ):
            bar.addSeparator() if action is None else bar.addAction(action)
        space = QWidget()
        space.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        bar.addWidget(space)
        for key in ("specimen", "both", "image"):
            bar.addAction(w.workspace.actions[key])
        bar.widgetForAction(self.simulate).setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        for action in bar.actions():
            button = bar.widgetForAction(action)
            if action.text():
                button.setAccessibleName(action.text().replace("…", ""))
                button.setFocusPolicy(Qt.FocusPolicy.TabFocus)
        return bar

    def _view(self, menu, specimen, image):
        w = self.window
        for action in w.workspace.actions.values():
            menu.addAction(action)
        menu.addSeparator()
        self.add_groups(
            menu.addMenu("Specimen picture"),
            specimen,
            ("orient", "select", "pan"),
            ("fit",),
            ("show_bonds", "show_cell"),
        )
        self.add_groups(
            menu.addMenu("Image"),
            image,
            ("pan", "fit", "actual_size", "zoom_in", "zoom_out"),
            ("axes", "scale_bar", "color_bar"),
        )
        panels = menu.addMenu("Panels")
        for dock in w.workspace.docks.values():
            panels.addAction(dock.toggleViewAction())
        panels.addSeparator()
        for bar in w.main_toolbars:
            panels.addAction(bar.toggleViewAction())
        self.descriptions = QAction("Descriptions of settings", w)
        self.descriptions.setCheckable(True)
        self.descriptions.setChecked(True)
        self.descriptions.toggled.connect(w.panel.help_pane.setVisible)
        panels.addAction(self.descriptions)
        themes, self.themes = menu.addMenu("Theme"), QActionGroup(w)
        for theme, text in zip(THEMES, ("Same as the system", "Light", "Dark")):
            action = self.action(themes, text, lambda t=theme: w.set_theme(t))
            action.setCheckable(True)
            action.setData(theme)
            self.themes.addAction(action)
        menu.addSeparator()
        self.action(menu, "Reset layout", w.workspace.reset, tip="Put every panel back in its first place")
