"""Shared building blocks: number fields, labelled rows, sections and dialogs.

Spacing follows a 4 px grid: 4 between related controls, 8 between groups, 12 at the
edge of a dialog.
"""

import re

from PySide6.QtCore import QLocale, QSize, Qt, QTimer, Signal
from PySide6.QtGui import QPainter, QValidator
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QGridLayout,
    QLabel,
    QPushButton,
    QSizePolicy,
    QSpinBox,
    QStyleOption,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .boundary import attempt
from .help import FieldLabel, HelpPane, add_help_shortcut, attach_help

GAP, GROUP, EDGE = 4, 8, 12


# -- fields -------------------------------------------------------------------
class NumberField(QDoubleSpinBox):
    """Spin box that ignores the wheel unless focused, so scrolling never edits a value."""

    def __init__(self, value=0.0, low=-1e9, high=1e9, decimals=2, step=1.0, unit="", parent=None):
        super().__init__(parent)
        self.setDecimals(decimals)
        self.setRange(low, high)
        self.setSingleStep(step)
        self.setValue(value)
        self.setKeyboardTracking(False)
        # Plain digits with a point everywhere; a typed comma becomes a point.
        # Accepting "5,5" as 55 would silently change a setting tenfold.
        locale = QLocale.c()
        locale.setNumberOptions(QLocale.NumberOption.OmitGroupSeparator | QLocale.NumberOption.RejectGroupSeparator)
        self.setLocale(locale)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        if unit:
            self.setSuffix(f" {unit}")

    def _room(self, base):
        """Wide enough for ordinary values, not for the widest that the range allows."""
        room = self.fontMetrics().horizontalAdvance("0" * max(7, self.decimals() + 3) + self.suffix()) + 30
        return QSize(min(room, base.width()) if base.width() else room, base.height())

    def sizeHint(self):
        return self._room(super().sizeHint())

    def minimumSizeHint(self):
        return self._room(super().minimumSizeHint())

    def validate(self, text, position):
        if re.search(r",\d{3}(?!\d)", text):  # pasted "50,000" is ambiguous
            return QValidator.State.Invalid, text, position
        return super().validate(text.replace(",", "."), position)

    def wheelEvent(self, event):
        if self.hasFocus():
            super().wheelEvent(event)
        else:
            event.ignore()


class IntField(QSpinBox):
    """Whole-number field that ignores the wheel unless focused."""

    def __init__(self, value=1, low=1, high=999, unit=""):
        super().__init__()
        self.setRange(low, high)
        self.setValue(value)
        self.setKeyboardTracking(False)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        if unit:
            self.setSuffix(f" {unit}")

    def wheelEvent(self, event):
        if self.hasFocus():
            super().wheelEvent(event)
        else:
            event.ignore()


def commit_fields(parent):
    """Take over text that is still being typed, as if the person had left the field."""
    for field in parent.findChildren(QAbstractSpinBox):
        field.interpretText()


# -- labels -------------------------------------------------------------------
class WrappedLabel(QLabel):
    """Text over several lines that always gets its height, also when it changes in a nested layout."""

    def __init__(self, text=""):
        super().__init__(text)
        self.setWordWrap(True)

    def _fit(self):
        needed = max(0, self.heightForWidth(self.width()))
        if needed != self.minimumHeight():
            self.setMinimumHeight(needed)

    def setText(self, text):
        super().setText(text)
        if self.isVisible():  # before that, the width is not the final one
            self._fit()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._fit()


def role_label(text="", role="muted"):
    """Word-wrapped label with a role of the style sheet: muted, warning, error or heading."""
    label = WrappedLabel(text)
    label.setObjectName(role)
    return label


def set_role(label, role):
    """Change the role of a label that is already on screen."""
    if label.objectName() != role:
        label.setObjectName(role)
        label.style().unpolish(label)
        label.style().polish(label)


class ElidedLabel(QLabel):
    """One line that is shortened with … on screen. ``text()`` and the tooltip stay complete."""

    def __init__(self, text="", role="", parent=None, stretch=True):
        super().__init__(text, parent)
        self.setObjectName(role)
        self.setSizePolicy(
            QSizePolicy.Policy.Ignored if stretch else QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed
        )

    def setText(self, text):
        super().setText(text)
        self.setToolTip(text)

    def minimumSizeHint(self):
        return QSize(self.fontMetrics().averageCharWidth() * 6, super().minimumSizeHint().height())

    def paintEvent(self, event):
        painter = QPainter(self)
        option = QStyleOption()
        option.initFrom(self)
        area = self.contentsRect()
        text = self.fontMetrics().elidedText(self.text(), Qt.TextElideMode.ElideRight, area.width())
        self.style().drawItemText(
            painter, area, int(self.alignment()), option.palette, self.isEnabled(), text, self.foregroundRole()
        )
        painter.end()

    @property
    def elided(self):
        return self.fontMetrics().horizontalAdvance(self.text()) > self.contentsRect().width()


# -- rows and sections --------------------------------------------------------
def form_grid(parent=None):
    """Two aligned columns: names on the left, fields on the right."""
    grid = QGridLayout(parent) if parent is not None else QGridLayout()
    grid.setContentsMargins(0, 0, 0, 0)
    grid.setHorizontalSpacing(GROUP)
    grid.setVerticalSpacing(GAP)
    grid.setColumnStretch(0, 5)
    grid.setColumnStretch(1, 6)
    return grid


def labelled_row(grid, label, widget, help_key=None):
    """Add a named field to a two-column grid. Returns the row number for :func:`show_row`."""
    row = grid.rowCount()
    grid.addWidget(FieldLabel(label, widget, help_key), row, 0)
    grid.addWidget(widget, row, 1)
    widget.setAccessibleName(label.replace("&", ""))
    if help_key:
        attach_help(widget, help_key)
    return row


def show_row(grid, row, visible):
    for column in range(grid.columnCount()):
        item = grid.itemAtPosition(row, column)
        if item is not None and item.widget() is not None:
            item.widget().setVisible(visible)


class Section(QWidget):
    """Titled group of settings that opens and closes."""

    toggled = Signal(bool)

    def __init__(self, title, expanded=False, parent=None):
        super().__init__(parent)
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)  # rows never spread out
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(GAP)
        self.button = QToolButton()
        self.button.setObjectName("section")
        self.button.setText(title)
        self.button.setCheckable(True)
        self.button.setChecked(expanded)
        self.button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.button.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.button.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.content = QWidget()
        self.body = QVBoxLayout(self.content)
        self.body.setContentsMargins(GROUP, 0, GAP, GROUP)
        self.body.setSpacing(GAP)
        layout.addWidget(self.button)
        layout.addWidget(self.content)
        self.button.toggled.connect(self._toggle)
        self._toggle(expanded)

    def _toggle(self, expanded):
        self.button.setArrowType(Qt.ArrowType.DownArrow if expanded else Qt.ArrowType.RightArrow)
        self.content.setVisible(expanded)
        self.toggled.emit(expanded)

    @property
    def expanded(self):
        return self.button.isChecked()

    def set_expanded(self, expanded):
        self.button.setChecked(bool(expanded))


def settle(sections, body):
    """Qt keeps the old height of a section whose rows or wrapped texts changed; measure them again."""
    for section in sections:
        section.content.layout().invalidate()
        section.content.updateGeometry()
        section.layout().invalidate()
        section.updateGeometry()
    body.layout().invalidate()
    body.layout().activate()


def name_buttons(toolbar):
    """Give each icon of a toolbar the name of its command, for screen readers, and a place in the tab order."""
    for action in toolbar.actions():
        if action.text():
            button = toolbar.widgetForAction(action)
            button.setAccessibleName(action.text().replace("…", ""))
            button.setFocusPolicy(Qt.FocusPolicy.TabFocus)


def push_button(text, slot, tip="", name=None):
    out = QPushButton(text)
    out.setAutoDefault(False)
    if tip:
        out.setToolTip(tip)
        out.setAccessibleDescription(tip)
    if name:
        out.setAccessibleName(name)
    out.clicked.connect(lambda _checked=False: slot())
    return out


# -- dialogs ------------------------------------------------------------------
class FormDialog(QDialog):
    """OK/Cancel dialog that stays open and explains itself when applying fails.

    Put inputs in ``self.body`` and override :meth:`apply`; raise ``ValueError`` or
    ``WorkbenchError`` there to show a message beside the buttons. Descriptions of the
    settings appear at the bottom as soon as one of them has help.
    """

    def __init__(self, title, parent=None, ok_text="OK"):
        super().__init__(parent)
        self.setWindowTitle(title)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(EDGE, EDGE, EDGE, EDGE)
        outer.setSpacing(GROUP)
        self.body = QVBoxLayout()
        self.body.setSpacing(GROUP)
        outer.addLayout(self.body, 1)
        self.help_pane = None
        self.message = role_label(role="error")
        self.message.hide()
        outer.addWidget(self.message)
        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        self.ok_button = self.buttons.button(QDialogButtonBox.StandardButton.Ok)
        self.ok_button.setText(ok_text)
        for button in self.buttons.buttons():
            button.setIcon(type(button.icon())())  # text only, on every desktop
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        outer.addWidget(self.buttons)
        add_help_shortcut(self)

    def showEvent(self, event):
        if self.help_pane is None and any(w.property("emwHelp") for w in self.findChildren(QWidget)):
            self.help_pane = HelpPane(self)
            self.help_pane.setFixedHeight(round(4.2 * self.fontMetrics().lineSpacing()) + GROUP)
            self.layout().insertWidget(1, self.help_pane)
        for widget in self.findChildren(QWidget):
            widget.ensurePolished()  # sizes are only right once the style sheet is applied
        self._grow()
        super().showEvent(event)
        QTimer.singleShot(0, self, self._grow)  # wrapped text knows its height only now

    def apply(self):
        """Perform the action. Runs before the dialog closes."""

    def accept(self):
        commit_fields(self)
        _, error = attempt(self.apply)
        if error is not None:
            self.explain(error)
            return
        super().accept()

    def explain(self, error):
        self.message.setText(f"{error.summary} {error.action}".strip())
        self.message.show()
        self._grow()

    def _grow(self):
        """At least as large as the contents need, wrapped text included."""
        layout = self.layout()
        layout.invalidate()
        layout.activate()
        size = self.size().expandedTo(self.sizeHint())
        if layout.hasHeightForWidth():
            size.setHeight(max(size.height(), layout.heightForWidth(size.width())))
        self.resize(size)
