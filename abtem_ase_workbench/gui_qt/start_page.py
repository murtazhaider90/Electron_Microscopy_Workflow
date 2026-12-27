"""What the centre of the window shows while there is no specimen."""

from pathlib import Path

from PySide6.QtCore import QSize, Qt
from PySide6.QtWidgets import QSizePolicy, QToolButton, QVBoxLayout, QWidget

from .examples import EXAMPLES
from .icons import set_icon
from .widgets import EDGE, GAP, GROUP, role_label


class StartPage(QWidget):
    """Plain lists of ways to begin: open, build, recent files, examples."""

    def __init__(self, open_file, build, open_example, open_recent):
        super().__init__()
        self._open_recent = open_recent
        column = QVBoxLayout(self)
        column.setContentsMargins(2 * EDGE, 2 * EDGE, EDGE, EDGE)
        column.setSpacing(GAP)
        column.addWidget(role_label("Specimen", "heading"))
        self.open_button = self._command("Open a structure file or project…", open_file, icon="open")
        self.build_button = self._command("Build a crystal, surface, particle, sheet or tube…", build, icon="build")
        column.addWidget(self.open_button)
        column.addWidget(self.build_button)
        column.addWidget(role_label("Or drop a file onto the window."))
        column.addSpacing(GROUP)
        column.addWidget(role_label("Examples", "heading"))
        self.example_buttons = []
        for name, description, factory in EXAMPLES:
            button = self._command(name, lambda n=name, f=factory: open_example(n, f), description)
            column.addWidget(button)
            self.example_buttons.append(button)
        column.addSpacing(GROUP)
        self._recent_title = role_label("Recent files", "heading")
        column.addWidget(self._recent_title)
        self._recent = QVBoxLayout()
        self._recent.setSpacing(GAP)
        column.addLayout(self._recent)
        column.addStretch(1)
        self.show_recent([])

    def _command(self, text, slot, tip="", icon=None):
        button = QToolButton()
        button.setText(f" {text}" if icon else text)
        button.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        button.setSizePolicy(QSizePolicy.Policy.Maximum, QSizePolicy.Policy.Fixed)
        button.setToolTip(tip)
        button.setAccessibleDescription(tip)
        if icon:
            button.setIconSize(QSize(18, 18))
            button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
            set_icon(button, icon)
        button.clicked.connect(lambda _checked=False: slot())
        return button

    def show_recent(self, paths):
        while self._recent.count():
            self._recent.takeAt(0).widget().deleteLater()
        self._recent_title.setVisible(bool(paths))
        for path in paths[:5]:
            self._recent.addWidget(self._command(Path(path).name, lambda p=path: self._open_recent(p), str(path)))
