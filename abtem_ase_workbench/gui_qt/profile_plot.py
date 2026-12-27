"""Plot of values along a line drawn on an image."""

import math

import numpy as np
from PySide6.QtCore import QPointF, QRectF, QSize, Qt
from PySide6.QtGui import QColor, QFontMetricsF, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import QApplication, QWidget

from .annotations import SUPERSCRIPTS, tick_texts, ticks
from .theme import current_colors


class ProfilePlot(QWidget):
    """One or two profiles over the same distance; the first solid, the second dashed."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setAccessibleName("Line profile")
        self.distance, self.curves, self.unit = np.zeros(0), [], ""
        self.quantity, self.range = "", None

    def minimumSizeHint(self):
        return QSize(160, round(7 * self.fontMetrics().height()))

    def sizeHint(self):
        return QSize(400, round(9 * self.fontMetrics().height()))

    def set_profiles(self, distance, curves, unit, quantity="Normalised display intensity", limits=(0.0, 1.0)):
        """``curves`` is ``[(name, values)]``. ``limits=None`` fits the vertical axis to the values."""
        self.distance, self.curves, self.unit = np.asarray(distance), list(curves), unit
        self.quantity, self.range = quantity, limits
        names = " and ".join(name for name, _ in self.curves)
        self.setAccessibleDescription(
            f"{quantity} of {names} along {self.distance[-1]:.4g} {unit}." if len(self.distance) else ""
        )
        self.update()

    def _limits(self):
        if self.range is not None:
            return self.range
        values = np.concatenate([values for _, values in self.curves])
        values = values[np.isfinite(values)]
        low, high = (float(values.min()), float(values.max())) if values.size else (0.0, 1.0)
        return (low, high) if high > low else (low - 0.5, low + 0.5)

    def paintEvent(self, event):
        painter = QPainter(self)
        self.draw(painter, QRectF(self.rect()), current_colors(QApplication.instance()))
        painter.end()

    def draw(self, painter, area, colors):
        """Paint into any rectangle, so that the saved figure matches the screen."""
        painter.fillRect(area, QColor(colors["field"]))
        metrics = QFontMetricsF(painter.font())
        line = metrics.height()
        painter.setPen(QColor(colors["muted"]))
        if not len(self.distance) or self.distance[-1] <= 0:
            painter.drawText(area, Qt.AlignmentFlag.AlignCenter, "Draw a line on the image to see its profile.")
            return
        low, high = self._limits()
        largest = max(abs(low), abs(high))
        power = math.floor(math.log10(largest)) if largest > 0 else 0
        power = power if power <= -3 or power >= 5 else 0
        marks = ticks(low, high, max(1, min(5, int(area.height() / line / 3))))
        texts = tick_texts([v / 10.0**power for v in marks])
        unit = self.unit if len(self.unit) < 6 else "px"
        widths = [metrics.horizontalAdvance(t) for t in (*texts, unit + "0.0")]
        left = max(widths) + 12
        plot = area.adjusted(left, line * 1.5, -line, -line * 1.4)
        total = float(self.distance[-1])
        for value, text in zip(marks, texts):
            y = plot.bottom() - (value - low) / (high - low) * plot.height()
            painter.setPen(QPen(QColor(colors["border"]), 1))
            painter.drawLine(QPointF(plot.left(), y), QPointF(plot.right(), y))
            painter.setPen(QColor(colors["muted"]))
            painter.drawText(
                QRectF(area.left(), y - line / 2, left - 5, line),
                Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                text,
            )
        along = ticks(0.0, total, max(1, int(plot.width() / (5 * line))))
        for value, text in zip(along, tick_texts(along)):
            x = plot.left() + value / total * plot.width()
            painter.drawLine(QPointF(x, plot.bottom()), QPointF(x, plot.bottom() + 3))
            painter.drawText(QRectF(x - 40, plot.bottom() + 3, 80, line), Qt.AlignmentFlag.AlignCenter, text)
        painter.drawText(QRectF(area.left() + 6, plot.bottom() + 3, left, line), Qt.AlignmentFlag.AlignVCenter, unit)
        title = self.quantity + (f" (×10{str(power).translate(SUPERSCRIPTS)})" if power else "")
        names = sum(metrics.horizontalAdvance(name) + 44 for name, _ in self.curves) if len(self.curves) > 1 else 0
        painter.drawText(
            QRectF(area.left() + 6, area.top() + 2, area.width() - names - 12, line),
            Qt.AlignmentFlag.AlignLeft,
            metrics.elidedText(title, Qt.TextElideMode.ElideRight, area.width() - names - 12),
        )
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        right = area.right() - 8
        for index, (name, values) in reversed(list(enumerate(self.curves))):
            pen = QPen(
                QColor(colors["accent" if index == 0 else "text"]),
                1.6,
                Qt.PenStyle.SolidLine if index == 0 else Qt.PenStyle.DashLine,
            )
            if len(self.curves) > 1:
                right -= metrics.horizontalAdvance(name)
                painter.setPen(QColor(colors["text"]))
                painter.drawText(QPointF(right, area.top() + 2 + metrics.ascent()), name)
                painter.setPen(pen)
                painter.drawLine(
                    QPointF(right - 30, area.top() + 2 + line / 2), QPointF(right - 6, area.top() + 2 + line / 2)
                )
                right -= 44
            painter.setPen(pen)
            run = QPolygonF()
            for d, value in zip(self.distance, values):
                if math.isfinite(value):
                    y = plot.bottom() - (value - low) / (high - low) * plot.height()
                    run.append(QPointF(plot.left() + d / total * plot.width(), y))
                elif run.size():
                    painter.drawPolyline(run)
                    run = QPolygonF()
            painter.drawPolyline(run)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, False)
