"""Warnings and errors, in one place that never blocks the window.

A window that has a ``message_area`` shows every message there, with buttons for the
fixes that apply. Dialogs explain a failed OK beside their buttons. A message box is the
fallback for a dialog that has neither.
"""

from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QAccessible, QAccessibleEvent
from PySide6.QtWidgets import QFrame, QHBoxLayout, QLabel, QMessageBox, QPushButton, QToolButton, QVBoxLayout, QWidget

from ..core.errors import WorkbenchError, translate_exception
from .icons import set_icon

APP_NAME = "Electron Microscopy Workbench"


class Message(QFrame):
    """One line: icon, text, buttons for fixes, and a button that dismisses it."""

    def __init__(self, area, text, detail, level):
        super().__init__(area)
        self.setObjectName("message")
        self.setProperty("level", level)
        self.level, self._text, self._detail = level, text, detail
        row = QHBoxLayout(self)
        row.setContentsMargins(8, 4, 4, 4)
        row.setSpacing(8)
        sign = QLabel()
        role = level if level != "info" else "text"
        set_icon(sign, level, role)
        sign.setAccessibleName({"error": "Error", "warning": "Warning", "info": "Note"}[level])
        row.addWidget(sign, 0, Qt.AlignmentFlag.AlignTop)
        self.label = QLabel(f"{text} {detail}".strip())
        self.label.setTextFormat(Qt.TextFormat.PlainText)
        self.label.setWordWrap(True)
        self.label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        row.addWidget(self.label, 1)
        self._buttons, self._row = [], row
        close = QToolButton()
        set_icon(close, "close")
        close.setAccessibleName("Dismiss this message")
        close.setToolTip("Dismiss")
        close.clicked.connect(self.close)
        row.addWidget(close, 0, Qt.AlignmentFlag.AlignTop)

    def text(self):
        return self._text

    def informativeText(self):
        return self._detail

    def buttons(self):
        return list(self._buttons)

    def add_button(self, text, slot):
        """A fix. The message closes first, because the fix may well produce the next one."""
        button = QPushButton(text)
        button.setAutoDefault(False)
        button.clicked.connect(lambda _checked=False: (self.close(), QTimer.singleShot(0, slot)))
        self._row.insertWidget(self._row.count() - 1, button, 0, Qt.AlignmentFlag.AlignTop)
        self._buttons.append(button)
        return button

    def closeEvent(self, event):
        super().closeEvent(event)
        self.parent().forget(self)


class MessageArea(QWidget):
    """The messages of one window, newest last. A message with a ``key`` replaces the last one of that key."""

    LIMIT = 4

    def __init__(self, parent=None):
        super().__init__(parent)
        self._layout = QVBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(0)
        self._messages, self._dismissed = [], {}
        self.hide()

    def messages(self, key=None):
        """Visible messages, or those of one key."""
        return [m for m in self._messages if key is None or m.key == key]

    def post(self, text, detail="", level="error", key=None):
        message = Message(self, text, detail, level)
        message.key = key
        for old in self.messages(key) if key else []:
            self._drop(old)
        while len(self._messages) >= self.LIMIT:
            self._drop(self._messages[0])
        self._messages.append(message)
        self._layout.addWidget(message)
        message.show()
        self.show()
        QAccessible.updateAccessibility(QAccessibleEvent(message, QAccessible.Event.Alert))
        return message

    def set_state(self, key, text, level="warning"):
        """Show a lasting condition while ``text`` is not empty. Once dismissed it stays away until it changes."""
        if self._dismissed.get(key) == (text, level):
            return
        self._dismissed.pop(key, None)
        present = self.messages(key)
        if present and (present[0].text(), present[0].level) == (text, level):
            return
        if text:
            self.post(text, level=level, key=key)
        else:
            self.clear(key)

    def clear(self, key=None):
        for message in self.messages(key):
            self._drop(message)

    def forget(self, message):
        """Called by a message that the person dismissed."""
        if message.key:
            self._dismissed[message.key] = (message.text(), message.level)
        self._drop(message)

    def _drop(self, message):
        if message in self._messages:
            self._messages.remove(message)
            self._layout.removeWidget(message)
            message.hide()
            message.deleteLater()
        self.setVisible(bool(self._messages))


def show_error(parent, error, title=APP_NAME):
    """Explain any exception without blocking and without a traceback. Returns the message or box."""
    error = error if isinstance(error, WorkbenchError) else translate_exception(error)
    area = getattr(parent.window(), "message_area", None) if parent is not None else None
    if area is not None:
        return area.post(error.summary, error.action)
    box = QMessageBox(QMessageBox.Icon.Warning, title, error.summary, QMessageBox.StandardButton.Ok, parent)
    box.setTextFormat(Qt.TextFormat.PlainText)
    box.setInformativeText(error.action)
    box.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
    box.open()
    return box
