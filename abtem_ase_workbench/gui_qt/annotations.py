"""Axes, scale bar and colour bar, painted the same way on screen and in saved figures."""

from dataclasses import dataclass
import math

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFontMetricsF, QImage, QPen

from ..application.experiment import nice_length
from .image_render import color_table

SUPERSCRIPTS = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


@dataclass(frozen=True)
class ValueScale:
    """Which value a display level between 0 and 1 stands for.

    Display values run from 0 at ``low`` to 1 at ``high``. With ``decades`` the display is
    logarithmic below ``high``, as :func:`~abtem_ase_workbench.application.experiment.compress_brightness`
    makes it.
    """

    low: float = 0.0
    high: float = 1.0
    decades: float | None = None

    def value(self, level):
        fraction = level if self.decades is None else 10.0 ** ((level - 1.0) * self.decades)
        return self.low + fraction * (self.high - self.low)

    def level(self, value):
        fraction = (value - self.low) / ((self.high - self.low) or 1.0)
        if self.decades is None:
            return fraction
        return 1.0 + math.log10(fraction) / self.decades if fraction > 0 else -math.inf


def ticks(start, stop, wanted=5):
    """Round values between two ends, about ``wanted`` of them, in ascending order."""
    low, high = sorted((start, stop))
    if not high > low:
        return []
    step = nice_length((high - low) / max(wanted, 1) * 1.5)
    first = math.ceil(low / step - 0.02)  # rounding to whole pixels may clip the edge
    return [float(f"{k * step:.12g}") for k in range(first, math.floor(high / step + 0.02) + 1)]


def tick_texts(values):
    """Labels with the same number of decimals."""
    if len(values) < 2:
        return [f"{v:g}" for v in values]
    decimals = max(0, -math.floor(math.log10(min(np.diff(values))) + 1e-9))
    return [f"{v:.{decimals}f}".replace("-", "−") for v in values]


def color_ticks(scale, limits, wanted=5):
    """``([(level, text)], power)`` for the colour bar; the values are ``text × 10**power``."""
    low, high = scale.value(limits[0]), scale.value(limits[1])
    if not high > low:
        return [], 0
    if scale.decades is not None:
        top = math.floor(math.log10(high) + 1e-9) if high > 0 else 0
        out = []
        for power in range(top, top - math.ceil(scale.decades) - 2, -1):
            level = scale.level(10.0**power)
            if limits[0] - 1e-9 <= level <= limits[1] + 1e-9:
                out.append((level, "10" + str(power).translate(SUPERSCRIPTS)))
        if len(out) >= 2:
            return out, 0
    values = ticks(low, high, wanted)
    largest = max(abs(low), abs(high))
    power = math.floor(math.log10(largest)) if largest > 0 else 0
    power = power if power <= -3 or power >= 5 else 0
    texts = tick_texts([v / 10.0**power for v in values])
    return [(scale.level(v), text) for v, text in zip(values, texts) if math.isfinite(scale.level(v))], power


def margins(metrics, axes, color_bar):
    """Space (left, top, right, bottom) that the decorations need around the image."""
    line = metrics.height()
    digits = metrics.horizontalAdvance("−0.00")
    return (
        digits + 12 if axes else 0,
        line / 2 + 2 if axes or color_bar else 0,
        digits + 2.2 * line + 14 if color_bar else (line if axes else 0),
        line + 10 if axes else (line / 2 + 2 if color_bar else 0),
    )


def draw_axes(painter, image, x_ends, y_ends, unit, color):
    """Ticks outside the left and lower edge of ``image``. The ends are values at its edges."""
    metrics = QFontMetricsF(painter.font())
    line = metrics.height()
    painter.setPen(QPen(QColor(color), 1))
    painter.drawRect(image)
    for ends, length, horizontal in ((x_ends, image.width(), True), (y_ends, image.height(), False)):
        room = metrics.horizontalAdvance("−0.00") * 1.6 if horizontal else line * 2.5
        values = ticks(*ends, wanted=max(1, min(8, int(length / room))))
        for value, text in zip(values, tick_texts(values)):
            place = min(max((value - ends[0]) / (ends[1] - ends[0]), 0.0), 1.0) * length
            width = metrics.horizontalAdvance(text)
            if horizontal:
                x = image.left() + place
                painter.drawLine(QPointF(x, image.bottom()), QPointF(x, image.bottom() + 4))
                box = QRectF(x - width / 2 - 2, image.bottom() + 5, width + 4, line)
            else:
                y = image.top() + place
                painter.drawLine(QPointF(image.left() - 4, y), QPointF(image.left(), y))
                box = QRectF(image.left() - width - 9, y - line / 2, width + 2, line)
            painter.drawText(box, Qt.AlignmentFlag.AlignCenter, text)
    corner = metrics.horizontalAdvance(unit) + 4
    painter.drawText(
        QRectF(image.left() - corner - metrics.horizontalAdvance("0.0") / 2 - 6, image.bottom() + 5, corner, line),
        Qt.AlignmentFlag.AlignCenter,
        unit,
    )


def draw_color_bar(painter, image, scale, limits, colormap, quantity, color):
    """Colour bar right of ``image`` with real values, and what they are along its side."""
    metrics = QFontMetricsF(painter.font())
    line = metrics.height()
    bar = QRectF(image.right() + 10, image.top(), max(10.0, line * 0.7), image.height())
    table = color_table(colormap)[::-1]
    pixels = np.full((256, 1, 4), 255, np.uint8)
    pixels[:, 0, :3] = table[:, ::-1]
    picture = QImage(pixels.tobytes(), 1, 256, 4, QImage.Format.Format_RGB32).copy()
    painter.drawImage(bar, picture, QRectF(0, 0, 1, 256))
    painter.setPen(QPen(QColor(color), 1))
    painter.setBrush(Qt.BrushStyle.NoBrush)
    painter.drawRect(bar)
    marks, power = color_ticks(scale, limits, max(1, min(6, int(bar.height() / (2.5 * line)))))
    widest = 0.0
    for level, text in marks:
        y = bar.bottom() - (level - limits[0]) / (limits[1] - limits[0]) * bar.height()
        painter.drawLine(QPointF(bar.right(), y), QPointF(bar.right() + 4, y))
        width = metrics.horizontalAdvance(text)
        widest = max(widest, width)
        painter.drawText(QRectF(bar.right() + 6, y - line / 2, width + 2, line), Qt.AlignmentFlag.AlignVCenter, text)
    title = quantity + (f" (×10{str(power).translate(SUPERSCRIPTS)})" if power else "")
    painter.save()
    painter.translate(bar.right() + 8 + widest + line / 2, bar.center().y())
    painter.rotate(-90)
    room = image.height() + line
    title = metrics.elidedText(title, Qt.TextElideMode.ElideRight, room)
    painter.drawText(QRectF(-room / 2, -line / 2, room, line), Qt.AlignmentFlag.AlignCenter, title)
    painter.restore()


def draw_plate(painter, rect, text, colors):
    """Text on a dark plate, readable over any image."""
    back = QColor(colors["viewer"])
    back.setAlpha(205)
    painter.fillRect(rect, back)
    painter.setPen(QColor(colors["viewer_text"]))
    painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, text)


def draw_scale_bar(painter, area, colors, bar):
    """``bar`` is (length, pixels, label), or None if the image has no scale."""
    metrics = QFontMetricsF(painter.font())
    unit = metrics.height()
    text = bar[2] if bar else "Uncalibrated, no scale"
    length = bar[1] if bar else 0.0
    width = max(length, metrics.horizontalAdvance(text)) + unit
    height = unit * (2.0 if bar else 1.4)
    box = QRectF(area.left() + unit * 0.6, area.bottom() - height - unit * 0.6, width, height)
    draw_plate(painter, box, "", colors)
    painter.drawText(QRectF(box.left(), box.top(), width, unit * 1.4), Qt.AlignmentFlag.AlignCenter, text)
    if bar:
        painter.fillRect(
            QRectF(box.center().x() - length / 2, box.top() + unit * 1.45, length, max(3.0, unit / 5)),
            QColor(colors["viewer_text"]),
        )
