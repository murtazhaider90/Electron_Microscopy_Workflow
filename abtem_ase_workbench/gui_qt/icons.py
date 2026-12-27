"""Line icons, coloured by the theme.

The SVG files in ``resources`` were drawn for this program on a 20 × 20 grid with one
stroke width. Black stands for the text colour and is replaced when an icon is made, so
both themes and the disabled state share one file. :func:`set_icon` remembers the name
on the action or button, and :func:`refresh_icons` redraws all of them after a change of
theme.
"""

import functools

from PySide6.QtCore import QByteArray, QRectF, Qt
from PySide6.QtGui import QAction, QIcon, QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import QAbstractButton, QApplication, QLabel

from .theme import COLORS, RESOURCES

SIZES = (16, 20, 24, 32, 40, 48, 64)  # up to 32 px at 200 %
PROPERTY = "emwIcon"


@functools.lru_cache(maxsize=512)
def _pixmap(name, color, size):
    svg = (RESOURCES / f"{name}.svg").read_text(encoding="utf-8").replace("#000", color)
    out = QPixmap(size, size)
    out.fill(Qt.GlobalColor.transparent)
    painter = QPainter(out)
    QSvgRenderer(QByteArray(svg.encode())).render(painter, QRectF(0, 0, size, size))
    painter.end()
    return out


def icon(name, role="text"):
    """The icon in the colours of the present theme."""
    colors = COLORS[QApplication.instance().property("emwTheme") or "light"]
    out = QIcon()
    for size in SIZES:
        out.addPixmap(_pixmap(name, colors[role], size), QIcon.Mode.Normal)
        out.addPixmap(_pixmap(name, colors["disabled"], size), QIcon.Mode.Disabled)
    return out


def set_icon(target, name, role="text"):
    """Give an action, button or label an icon that follows the theme."""
    target.setProperty(PROPERTY, f"{name}:{role}")
    if isinstance(target, QLabel):
        target.setPixmap(icon(name, role).pixmap(16, 16))
    else:
        target.setIcon(icon(name, role))
    return target


def refresh_icons(app):
    for root in app.topLevelWidgets():
        for kind in (QAction, QAbstractButton, QLabel):
            for target in root.findChildren(kind):
                stored = target.property(PROPERTY)
                if stored:
                    set_icon(target, *stored.split(":"))
