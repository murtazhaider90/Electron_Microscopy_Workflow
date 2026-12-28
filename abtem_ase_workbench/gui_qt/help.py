"""Contextual help: the same text by hover, keyboard focus, click and F1.

A setting with help has a dotted underline below its label. Pointing at the label or the
field, or moving the focus to the field, shows the text in the :class:`HelpPane` of its
dock or dialog. Clicking the label, or F1 in the field, opens it as a popup that stays.
"""

from html import escape

from PySide6.QtCore import QEvent, Qt
from PySide6.QtGui import QColor, QKeySequence, QPainter, QPen, QShortcut
from PySide6.QtWidgets import QApplication, QFrame, QLabel, QTextBrowser, QToolButton, QVBoxLayout, QWidget

from .help_texts import HELP
from .icons import set_icon
from .theme import current_colors

PROPERTY = "emwHelp"
HINT = "Point at a setting, or select it, to read what it does."


class HelpPopup(QFrame):
    """Help that stays until Escape or a click elsewhere."""

    def __init__(self, anchor, title, text):
        super().__init__(anchor.window(), Qt.WindowType.Popup)
        self.setFrameShape(QFrame.Shape.Box)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 8, 12, 12)
        heading = QLabel(title)
        heading.setObjectName("heading")
        body = QLabel(text)
        body.setWordWrap(True)
        body.setFixedWidth(26 * self.fontMetrics().averageCharWidth() * 2)
        body.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(heading)
        layout.addWidget(body)
        self.adjustSize()
        point = anchor.mapToGlobal(anchor.rect().bottomLeft())
        area = anchor.screen().availableGeometry()
        point.setX(max(area.left(), min(point.x(), area.right() - self.width())))
        if point.y() + self.height() > area.bottom():
            point.setY(anchor.mapToGlobal(anchor.rect().topLeft()).y() - self.height())
        self.move(point)
        self.show()


def help_key(widget):
    """Help of a widget or of the nearest widget around it, or None."""
    while widget is not None:
        key = widget.property(PROPERTY)
        if key:
            return key
        widget = widget.parentWidget()
    return None


def show_help(widget):
    """Open the popup for ``widget``. False if nothing there has help."""
    key = help_key(widget)
    if key is None:
        return False
    HelpPopup(widget, *HELP[key])
    return True


def attach_help(widget, key):
    title, text = HELP[key]
    widget.setProperty(PROPERTY, key)
    widget.setToolTip(f"<b>{escape(title)}</b><br>{escape(text)}")
    widget.setAccessibleDescription(text)
    return widget


class FieldLabel(QLabel):
    """Label of a setting. With a help key it opens the help when clicked."""

    def __init__(self, text, buddy=None, key=None):
        super().__init__(text)
        self.setWordWrap(True)
        if buddy is not None:
            self.setBuddy(buddy)
        if key:
            attach_help(self, key)
            self.setCursor(Qt.CursorShape.WhatsThisCursor)

    def mouseReleaseEvent(self, event):
        super().mouseReleaseEvent(event)
        if event.button() == Qt.MouseButton.LeftButton and self.rect().contains(event.position().toPoint()):
            show_help(self)

    def paintEvent(self, event):
        super().paintEvent(event)
        if not self.property(PROPERTY):
            return
        metrics = self.fontMetrics()
        flags = Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft | Qt.TextFlag.TextWordWrap
        box = metrics.boundingRect(self.contentsRect(), int(flags), self.text())
        painter = QPainter(self)
        color = QColor(current_colors(QApplication.instance())["disabled"])
        painter.setPen(QPen(color, 1, Qt.PenStyle.DotLine))
        bottom = min(box.bottom() + 1, self.height() - 1)
        lines = max(1, round(box.height() / metrics.lineSpacing()))
        if lines == 1:
            painter.drawLine(box.left(), bottom, box.left() + metrics.horizontalAdvance(self.text()), bottom)
        painter.end()


class HelpButton(QToolButton):
    """Small question mark for help about a whole toolbar or panel."""

    def __init__(self, key, parent=None):
        super().__init__(parent)
        attach_help(self, key)
        set_icon(self, "help")
        self.setAccessibleName(f"Help: {HELP[key][0]}")
        self.setFocusPolicy(Qt.FocusPolicy.TabFocus)
        self.clicked.connect(lambda _checked=False: show_help(self))


class HelpPane(QTextBrowser):
    """Describes the setting under the pointer, or else the one with the focus."""

    LINES = 6

    def __init__(self, scope, parent=None):
        super().__init__(parent)
        self.scope, self.key = scope, None
        self.setFrameShape(QFrame.Shape.NoFrame)
        self.setObjectName("helpPane")
        self.setAccessibleName("Description of the setting")
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.setMinimumHeight(round(3.5 * self.fontMetrics().lineSpacing()))
        self.document().setDocumentMargin(6)
        self.show_key(None)
        self.watch(scope)
        QApplication.instance().focusChanged.connect(self._focus_moved)

    def sizeHint(self):
        size = super().sizeHint()
        size.setHeight(round(self.LINES * self.fontMetrics().lineSpacing()) + 12)
        return size

    def watch(self, scope):
        """Follow the pointer over every setting inside ``scope``."""
        for widget in scope.findChildren(QWidget):
            if widget.property(PROPERTY):
                widget.installEventFilter(self)

    def show_key(self, key):
        self.key = key
        if key is None:
            self.setPlainText(HINT)
        else:
            title, text = HELP[key]
            self.setHtml(f"<b>{escape(title)}</b><br>{escape(text)}")

    def _focused_key(self):
        focus = QApplication.focusWidget()
        inside = focus is not None and (focus is self.scope or self.scope.isAncestorOf(focus))
        return help_key(focus) if inside else None

    def _focus_moved(self, _old, new):
        if new is not None and self.scope.isAncestorOf(new):
            self.show_key(help_key(new))

    def eventFilter(self, watched, event):
        if event.type() == QEvent.Type.Enter:
            self.show_key(help_key(watched))
        elif event.type() == QEvent.Type.Leave:
            self.show_key(self._focused_key())
        return False


def add_help_shortcut(window, fallback=lambda: None):
    """F1 explains the focused control of ``window``."""
    shortcut = QShortcut(QKeySequence(Qt.Key.Key_F1), window)
    shortcut.activated.connect(lambda: show_help(QApplication.focusWidget()) or fallback())
    return shortcut
