"""Shared building blocks: contextual help, labelled fields and messages."""

import re

from PySide6.QtCore import QEvent, QLocale, Qt
from PySide6.QtGui import QKeySequence, QShortcut, QValidator
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFrame,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QSizePolicy,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..core.errors import WorkbenchError, translate_exception
from .help_texts import HELP


class HelpPopup(QFrame):
    """Persistent help opened by click, Enter/Space or F1. Escape closes it."""

    def __init__(self, button, title, text):
        super().__init__(button.window(), Qt.WindowType.Popup)
        self.setObjectName("panel")
        layout = QVBoxLayout(self)
        heading = QLabel(title)
        heading.setObjectName("sectionTitle")
        body = QLabel(text)
        body.setWordWrap(True)
        body.setFixedWidth(340)
        body.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(heading)
        layout.addWidget(body)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)


class HelpButton(QToolButton):
    """``?`` button. The same text is the tooltip, accessible description and popup."""

    def __init__(self, key, parent=None):
        super().__init__(parent)
        self.key = key
        self.title, self.text_body = HELP[key]
        self.setText("?")
        self.setObjectName("help")
        self.setAccessibleName(f"Help: {self.title}")
        self.setAccessibleDescription(self.text_body)
        self.setToolTip(f"<b>{self.title}</b><br>{self.text_body}")
        self.popup = None
        self.clicked.connect(self.show_help)

    def show_help(self):
        self.popup = HelpPopup(self, self.title, self.text_body)
        self.popup.destroyed.connect(self._forget)
        self.popup.adjustSize()
        point = self.mapToGlobal(self.rect().bottomLeft())
        area = self.screen().availableGeometry()
        point.setX(max(area.left(), min(point.x(), area.right() - self.popup.width())))
        if point.y() + self.popup.height() > area.bottom():
            point.setY(self.mapToGlobal(self.rect().topLeft()).y() - self.popup.height())
        self.popup.move(point)
        self.popup.show()

    def _forget(self):
        self.popup = None


def attach_help(widget, key, button=None):
    """Give an input the same hover/focus/F1 help as its ``?`` button."""
    title, text = HELP[key]
    widget.setToolTip(f"<b>{title}</b><br>{text}")
    widget.setAccessibleDescription(text)
    if button is not None:
        shortcut = QShortcut(QKeySequence(Qt.Key.Key_F1), widget)
        shortcut.setContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
        shortcut.activated.connect(button.show_help)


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
        self.setMinimumWidth(96)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        if unit:
            self.setSuffix(f" {unit}")

    def validate(self, text, position):
        if re.search(r",\d{3}(?!\d)", text):  # pasted "50,000" is ambiguous
            return QValidator.State.Invalid, text, position
        return super().validate(text.replace(",", "."), position)

    def wheelEvent(self, event):
        if self.hasFocus():
            super().wheelEvent(event)
        else:
            event.ignore()


def commit_fields(parent):
    """Take over text that is still being typed, as if the user had left the field."""
    for field in parent.findChildren(QAbstractSpinBox):
        field.interpretText()


def labelled_row(layout, label, widget, help_key=None):
    """Add ``label  [widget]  ?`` to a QGridLayout as its next row. Returns the row number."""
    row = layout.rowCount()
    text = QLabel(label)
    text.setWordWrap(True)
    text.setBuddy(widget)
    layout.addWidget(text, row, 0)
    layout.addWidget(widget, row, 1)
    widget.setAccessibleName(label.replace("&", ""))
    if help_key:
        button = HelpButton(help_key)
        layout.addWidget(button, row, 2)
        attach_help(widget, help_key, button)
    return row


def section_title(text, help_key=None):
    """Heading row with an optional help button."""
    holder = QWidget()
    layout = QHBoxLayout(holder)
    layout.setContentsMargins(0, 0, 0, 0)
    label = QLabel(text)
    label.setObjectName("sectionTitle")
    layout.addWidget(label)
    layout.addStretch(1)
    if help_key:
        layout.addWidget(HelpButton(help_key))
    return holder


def role_label(text="", role="muted"):
    """Word-wrapped label with a theme role: muted, badge, warning, error, sectionTitle."""
    label = QLabel(text)
    label.setObjectName(role)
    label.setWordWrap(role != "badge")
    return label


def show_error(parent, error, title="Electron Microscopy Workbench"):
    """Non-blocking friendly message for any exception. Never shows a traceback."""
    error = error if isinstance(error, WorkbenchError) else translate_exception(error)
    box = QMessageBox(QMessageBox.Icon.Warning, title, error.summary, QMessageBox.StandardButton.Ok, parent)
    box.setTextFormat(Qt.TextFormat.PlainText)
    box.setInformativeText(error.action)
    box.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
    box.open()
    return box


class FormDialog(QDialog):
    """OK/Cancel dialog that stays open and explains itself when applying fails.

    Put inputs in ``self.body`` and override :meth:`apply`; raise ``ValueError`` or
    ``WorkbenchError`` there to show a message inline.
    """

    def __init__(self, title, parent=None, ok_text="OK"):
        super().__init__(parent)
        self.setWindowTitle(title)
        outer = QVBoxLayout(self)
        self.body = QVBoxLayout()
        outer.addLayout(self.body)
        self.message = role_label(role="error")
        self.message.hide()
        outer.addWidget(self.message)
        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        self.ok_button = self.buttons.button(QDialogButtonBox.StandardButton.Ok)
        self.ok_button.setText(ok_text)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        outer.addWidget(self.buttons)

    def apply(self):
        """Perform the action. Runs before the dialog closes."""

    def accept(self):
        try:
            self.apply()
        except Exception as exc:
            error = translate_exception(exc)
            self.message.setText(f"{error.summary} {error.action}".strip())
            self.message.show()
            self.layout().activate()
            self.resize(self.size().expandedTo(self.sizeHint()))  # do not squash the fields
            return
        super().accept()

    def changeEvent(self, event):
        super().changeEvent(event)
        if event.type() == QEvent.Type.StyleChange:
            self.adjustSize()
