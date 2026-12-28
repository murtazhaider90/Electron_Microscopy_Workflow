"""The image display: pixel-exact, calibrated, and never flipped or rotated.

Points are ``(column, row)`` at pixel centres; "edge" coordinates are half a pixel
larger, so pixel 0 covers 0 to 1.
"""

import math

import numpy as np
from PySide6.QtCore import QPointF, QRect, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QColor, QFontMetricsF, QImage, QPainter, QPen
from PySide6.QtWidgets import QApplication, QSizePolicy, QWidget

from ..application.experiment import format_length, nice_length
from .annotations import ValueScale, draw_axes, draw_color_bar, draw_plate, draw_scale_bar, margins
from .boundary import attempt
from .image_render import COLORMAPS, aspect, levels_to_image, scaled_image, to_levels
from .theme import COLORS


class ImageCanvas(QWidget):
    """One image with zoom, pan, a pixel cursor, a scale bar and a distance tool."""

    cursor_changed = Signal()
    view_changed = Signal()
    line_changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setMouseTracking(True)
        self.setMinimumSize(160, 160)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.setAccessibleName("Image")
        self.placeholder = ""
        self._theme = None
        self._data = self._shown = self._levels = None
        self._limits, self._colormap = (0.0, 1.0), "gray"
        self._tool, self._drag, self._drawing = "pan", None, False
        self.show_axes, self.show_scale_bar, self.show_color_bar = False, True, False
        self._clear_geometry()

    def _clear_geometry(self):
        self.pixel_size, self.unit, self.calibrated = None, "Å", False
        self.calibration, self.origin, self.peaks = None, (0.0, 0.0), False
        self._zoom, self._centre, self._fitted = 1.0, (0.0, 0.0), True
        self.cursor_pixel, self.line, self._cache = None, None, {}
        self.quantity, self.scale = "", ValueScale()

    def sizeHint(self):
        return QSize(380, 240)

    # -- content -----------------------------------------------------------
    def clear(self):
        self._data = self._shown = self._levels = None
        self._clear_geometry()
        self.update()

    def set_image(
        self,
        data,
        pixel_size=None,
        unit="Å",
        *,
        display=None,
        calibration=None,
        calibrated=True,
        origin=(0.0, 0.0),
        peaks=False,
        keep_view=False,
        quantity="",
        scale=None,
    ):
        """Show ``data``. ``display`` holds optional display values of the same shape.

        ``pixel_size`` always sets the aspect ratio; ``calibrated=False`` says that
        its length is arbitrary, which hides the scale bar and all distances.
        ``origin`` is the point shared with a linked canvas. ``quantity`` names the values
        and ``scale`` relates display values to them, for the colour bar.
        """
        data = np.asarray(data, float)
        if data.ndim != 2 or 0 in data.shape:
            raise ValueError("The image must be two-dimensional.")
        pixel_size = tuple(float(v) for v in pixel_size) if pixel_size else None
        same = (
            self._data is not None
            and self._data.shape == data.shape
            and self.pixel_size == pixel_size
            and self.unit == unit
        )
        self._data, self._shown = data, data if display is None else np.asarray(display, float)
        self.pixel_size, self.unit, self.calibration = pixel_size, unit, calibration
        self.calibrated = bool(calibrated and pixel_size)
        self.origin, self.peaks = origin, peaks
        self.quantity, self.scale = quantity, scale or ValueScale()
        self._rebuild()
        if not (same and keep_view):
            self.cursor_pixel = self.line = None
            self.fit()
            self.cursor_changed.emit()
            self.line_changed.emit()

    def set_limits(self, low, high):
        self._limits = (float(low), float(high))
        self._rebuild()

    @property
    def limits(self):
        """Display levels drawn as black and white."""
        return self._limits

    @property
    def colormap(self):
        return self._colormap

    def set_colormap(self, name):
        self._colormap = name if name in dict(COLORMAPS) else "gray"
        self._cache = {}
        self.update()

    def set_annotations(self, axes=None, scale_bar=None, color_bar=None):
        """Switch axes, scale bar or colour bar; ``None`` leaves one as it is."""
        for name, value in (("show_axes", axes), ("show_scale_bar", scale_bar), ("show_color_bar", color_bar)):
            if value is not None:
                setattr(self, name, bool(value))
        if self.has_image and self._fitted:
            self.fit()
        self.update()

    def set_theme(self, theme):
        self._theme = theme if theme in COLORS else "light"
        self._cache = {}
        self.update()

    def _rebuild(self):
        self._levels = None if self._shown is None else to_levels(self._shown, *self._limits)
        self._cache = {}
        self.update()

    @property
    def has_image(self):
        return self._data is not None

    @property
    def colors(self):
        return COLORS[self._theme or QApplication.instance().property("emwTheme") or "light"]

    # -- geometry ----------------------------------------------------------
    def area(self):
        """Where the image may be drawn: the widget without room for axes and colour bar."""
        left, top, right, bottom = margins(QFontMetricsF(self.font()), self.show_axes, self.show_color_bar)
        out = QRectF(self.rect()).adjusted(left, top, -right, -bottom)
        return out if out.width() >= 40 and out.height() >= 40 else QRectF(self.rect())

    def _scale(self):
        ax, ay = aspect(self.pixel_size)
        return self._zoom * ax, self._zoom * ay

    @property
    def zoom(self):
        """Screen pixels per image pixel, along its shorter side."""
        return self._zoom

    @property
    def fitted(self):
        """True while the whole image is kept in view."""
        return self._fitted

    def _corner(self):
        """Widget position of the image's top-left corner, on a whole device pixel."""
        sx, sy = self._scale()
        ratio = self.devicePixelRatioF()
        middle = self.area().center()
        return (
            round((middle.x() - self._centre[0] * sx) * ratio) / ratio,
            round((middle.y() - self._centre[1] * sy) * ratio) / ratio,
        )

    def image_rect(self):
        sx, sy = self._scale()
        return QRectF(*self._corner(), self._data.shape[1] * sx, self._data.shape[0] * sy)

    def pixel_rect(self, column, row):
        sx, sy = self._scale()
        x, y = self._corner()
        return QRectF(x + column * sx, y + row * sy, sx, sy)

    def to_widget(self, point):
        """Widget position of a ``(column, row)`` pixel-centre point."""
        sx, sy = self._scale()
        x, y = self._corner()
        return QPointF(x + (point[0] + 0.5) * sx, y + (point[1] + 0.5) * sy)

    def to_image(self, position):
        """``(column, row)`` pixel-centre point under a widget position."""
        sx, sy = self._scale()
        x, y = self._corner()
        return (position.x() - x) / sx - 0.5, (position.y() - y) / sy - 0.5

    def _fit_zoom(self):
        ax, ay = aspect(self.pixel_size)
        rows, columns = self._data.shape
        area = self.area()
        return max(1e-6, min(area.width() / (columns * ax), area.height() / (rows * ay)))

    def fit(self):
        """Show the whole image, and keep doing so when the widget is resized."""
        if not self.has_image:
            return
        self._fitted = True
        self._zoom = self._fit_zoom()
        self._centre = (self._data.shape[1] / 2, self._data.shape[0] / 2)
        self._view_moved()

    def actual_size(self):
        """One image pixel per screen pixel, along the shorter pixel side."""
        self.zoom_to(1.0 / self.devicePixelRatioF())

    def zoom_to(self, zoom, about=None):
        """Change zoom keeping the widget position ``about`` fixed on the image."""
        if not self.has_image:
            return
        middle = self.area().center()
        about = middle if about is None else about
        fixed = self.to_image(about)
        self._zoom = min(max(zoom, 0.25 * self._fit_zoom()), 80.0)
        sx, sy = self._scale()
        self._centre = (
            fixed[0] + 0.5 + (middle.x() - about.x()) / sx,
            fixed[1] + 0.5 + (middle.y() - about.y()) / sy,
        )
        self._fitted = False
        self._view_moved()

    def zoom_by(self, factor, about=None):
        self.zoom_to(self._zoom * factor, about)

    def pan_by(self, dx, dy):
        """Move the image by widget pixels."""
        if not self.has_image:
            return
        sx, sy = self._scale()
        self._centre = (self._centre[0] - dx / sx, self._centre[1] - dy / sy)
        self._fitted = False
        self._view_moved()

    def _view_moved(self):
        rows, columns = self._data.shape
        self._centre = (min(max(self._centre[0], 0.0), columns), min(max(self._centre[1], 0.0), rows))
        self.update()
        self.view_changed.emit()

    def physical(self, point):
        """(right, up) distance of a point from ``origin``, in units of ``pixel_size``."""
        width, height = self.pixel_size or (1.0, 1.0)
        return (point[0] - self.origin[0]) * width, (self.origin[1] - point[1]) * height

    def from_physical(self, position):
        width, height = self.pixel_size or (1.0, 1.0)
        return self.origin[0] + position[0] / width, self.origin[1] - position[1] / height

    def view(self):
        """Centre (right, up from ``origin``) and screen pixels per unit, for linking canvases."""
        centre = self.physical((self._centre[0] - 0.5, self._centre[1] - 0.5))
        return centre, self._zoom / min(self.pixel_size or (1.0, 1.0))

    def set_view(self, centre, scale):
        """Adopt another canvas's :meth:`view` without emitting ``view_changed``."""
        if not self.has_image:
            return
        self._zoom = min(max(scale * min(self.pixel_size or (1.0, 1.0)), 1e-6), 200.0)
        column, row = self.from_physical(centre)
        self._centre = (column + 0.5, row + 0.5)  # not limited: the other image may extend further
        self._fitted = False
        self.update()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if self.has_image and self._fitted:
            self.fit()

    # -- cursor and measurement --------------------------------------------
    def set_tool(self, tool):
        """``"pan"`` or ``"measure"``."""
        self._tool = tool
        self.setCursor(Qt.CursorShape.CrossCursor if tool == "measure" else Qt.CursorShape.ArrowCursor)

    def set_cursor(self, column, row):
        if not self.has_image:
            return
        rows, columns = self._data.shape
        self.cursor_pixel = (min(max(int(column), 0), columns - 1), min(max(int(row), 0), rows - 1))
        self.setAccessibleDescription(self.readout())
        self.update()
        self.cursor_changed.emit()

    def set_line(self, line):
        """Measurement line as two ``(column, row)`` points, or ``None``."""
        self.line = None if line is None else tuple((float(x), float(y)) for x, y in line)
        self.update()
        self.line_changed.emit()

    def line_length(self):
        if self.line is None:
            return None
        (x0, y0), (x1, y1) = self.line
        width, height = self.pixel_size or (1.0, 1.0)
        return math.hypot((x1 - x0) * width, (y1 - y0) * height)

    def value_at(self, pixel):
        return float(self._data[pixel[1], pixel[0]])

    def position_text(self, pixel):
        """Where a pixel is, in the most useful units available."""
        column, row = pixel
        if self.calibration is not None:
            _gx, _gy, g, d, mrad = self.calibration.at(column, row)
            if math.isinf(d):
                return "Central beam, |g| = 0"
            angle = "" if mrad is None else f"   {mrad:.4g} mrad"
            return f"|g| = {g:.4f} Å⁻¹   d = {d:.4g} Å{angle}"
        if self.calibrated and self.unit == "Å":
            width, height = self.pixel_size
            return f"{(column + 0.5) * width / 10:.3f} nm from left   {(row + 0.5) * height / 10:.3f} nm from top"
        return f"Pixel {column}, {row} from top left (uncalibrated)"

    def readout(self):
        """One line for the pixel under the cross."""
        if not self.has_image or self.cursor_pixel is None:
            return ""
        value = self.value_at(self.cursor_pixel)
        shown = f"value {value:.4g}" if math.isfinite(value) else "no data here"
        return f"{self.position_text(self.cursor_pixel)}   {shown}"

    def line_text(self):
        if self.line is None:
            return ""
        length = self.line_length()
        if not self.calibrated:
            (x0, y0), (x1, y1) = self.line
            return f"{math.hypot(x1 - x0, y1 - y0):.1f} px (uncalibrated)"
        if self.unit == "Å":
            return format_length(length, digits=4)
        return format_length(length, self.unit, 4) + (f" (d = {1 / length:.4g} Å)" if length > 1e-9 else "")

    # -- input -------------------------------------------------------------
    def wheelEvent(self, event):
        steps = event.angleDelta().y() or event.pixelDelta().y()
        if self.has_image and steps:
            self.zoom_by(1.0015**steps, event.position())
            event.accept()
        else:
            event.ignore()

    def mousePressEvent(self, event):
        self.setFocus(Qt.FocusReason.MouseFocusReason)
        if not self.has_image:
            return
        if self._tool == "measure" and event.button() == Qt.MouseButton.LeftButton:
            point = self.to_image(event.position())
            self._drawing = True
            self.set_line((point, point))
        elif event.button() in (Qt.MouseButton.LeftButton, Qt.MouseButton.MiddleButton):
            self._drag = event.position()

    def mouseMoveEvent(self, event):
        if not self.has_image:
            return
        if self._drawing:
            self.set_line((self.line[0], self.to_image(event.position())))
        elif self._drag is not None:
            step = event.position() - self._drag
            self._drag = event.position()
            self.pan_by(step.x(), step.y())
        else:
            column, row = (math.floor(v + 0.5) for v in self.to_image(event.position()))
            if 0 <= row < self._data.shape[0] and 0 <= column < self._data.shape[1]:
                self.set_cursor(column, row)

    def mouseReleaseEvent(self, event):
        if self._drawing and self.line is not None:
            a, b = (self.to_widget(p) for p in self.line)
            if math.hypot(b.x() - a.x(), b.y() - a.y()) < 3:
                self.set_line(None)  # a click, not a line
        self._drag, self._drawing = None, False

    def keyPressEvent(self, event):
        key, control = event.key(), event.modifiers() & Qt.KeyboardModifier.ControlModifier
        arrows = {Qt.Key.Key_Left: (-1, 0), Qt.Key.Key_Right: (1, 0), Qt.Key.Key_Up: (0, -1), Qt.Key.Key_Down: (0, 1)}
        if not self.has_image:
            super().keyPressEvent(event)
        elif key in arrows and control:
            self.pan_by(-40 * arrows[key][0], -40 * arrows[key][1])
        elif key in arrows:
            step = 10 if event.modifiers() & Qt.KeyboardModifier.ShiftModifier else 1
            rows, columns = self._data.shape
            column, row = self.cursor_pixel or (columns // 2, rows // 2)
            self.set_cursor(column + step * arrows[key][0], row + step * arrows[key][1])
            self._reveal_cursor()
        elif key in (Qt.Key.Key_Plus, Qt.Key.Key_Equal):
            self.zoom_by(1.25)
        elif key == Qt.Key.Key_Minus:
            self.zoom_by(0.8)
        elif key == Qt.Key.Key_Space and self._tool == "measure" and self.cursor_pixel is not None:
            open_line = self.line is not None and self.line[0] == self.line[1]
            self.set_line((self.line[0] if open_line else self.cursor_pixel, self.cursor_pixel))
        else:
            super().keyPressEvent(event)

    def _reveal_cursor(self):
        spot, area = self.to_widget(self.cursor_pixel), self.area()
        dx = min(max(spot.x(), area.left() + 10), area.right() - 10) - spot.x()
        dy = min(max(spot.y(), area.top() + 10), area.bottom() - 10) - spot.y()
        if dx or dy:
            self.pan_by(dx, dy)

    # -- drawing -----------------------------------------------------------
    def scale_bar(self, available=None, zoom=None):
        """``(length, screen_pixels, label)`` of the bar, or ``None`` without calibration."""
        if not self.has_image or not self.calibrated:
            return None
        per_unit = (self._zoom if zoom is None else zoom) / min(self.pixel_size)
        length = nice_length((available or self.area().width()) * 0.3 / per_unit)
        return length, length * per_unit, format_length(length, self.unit)

    def axis_ends(self, left, top, right, bottom):
        """``((x0, x1), (y0, y1), unit)`` at the edges of a block of pixels, given in edge coordinates.

        Positions count from the left and top edge, like the readout. In a diffraction
        pattern they are g to the right and up, from the central beam.
        """
        if self.calibration is not None:
            (x0, y0), (x1, y1) = (
                self.physical_from(self.calibration.centre, (column - 0.5, row - 0.5))
                for column, row in ((left, top), (right, bottom))
            )
            return (x0, x1), (y0, y1), "Å⁻¹"
        width, height = self.pixel_size if self.calibrated else (1.0, 1.0)
        factor = 0.1 if self.calibrated and self.unit == "Å" else 1.0
        unit = "px" if not self.calibrated else "nm" if self.unit == "Å" else "Å⁻¹"
        return (left * width * factor, right * width * factor), (top * height * factor, bottom * height * factor), unit

    def physical_from(self, origin, point):
        width, height = self.pixel_size or (1.0, 1.0)
        return (point[0] - origin[0]) * width, (origin[1] - point[1]) * height

    def paintEvent(self, event):
        painter = QPainter(self)
        try:
            # A message here would repeat on every repaint, so a failure goes to the log only.
            attempt(self._paint, painter)
        finally:
            painter.end()

    def _paint(self, painter):
        colors, area = self.colors, self.area()
        painter.fillRect(self.rect(), QColor(colors["viewer"]))
        if self.has_image:
            painter.setClipRect(area)
            self._paint_image(painter, colors)
            self._draw_marks(painter, colors)
            shown = self.image_rect().intersected(area)
            if self.show_scale_bar:
                draw_scale_bar(painter, shown if self.show_axes else area, colors, self.scale_bar())
            painter.setClipping(False)
            if self.show_axes and not shown.isEmpty():
                (left, top), (right, bottom) = (self.to_image(p) for p in (shown.topLeft(), shown.bottomRight()))
                ends = self.axis_ends(left + 0.5, top + 0.5, right + 0.5, bottom + 0.5)
                draw_axes(painter, shown, *ends, colors["viewer_text"])
            if self.show_color_bar and not shown.isEmpty():
                draw_color_bar(
                    painter, shown, self.scale, self._limits, self._colormap, self.quantity, colors["viewer_text"]
                )
        elif self.placeholder:
            painter.setPen(QColor(colors["viewer_text"]))
            painter.drawText(
                self.rect().adjusted(24, 24, -24, -24),
                Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap,
                self.placeholder,
            )
        if self.hasFocus():
            painter.setPen(QPen(QColor(colors["viewer_text"]), 1, Qt.PenStyle.DotLine))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawRect(self.rect().adjusted(1, 1, -2, -2))

    def _paint_image(self, painter, colors):
        sx, sy = self._scale()
        ratio = self.devicePixelRatioF()
        rows, columns = self._levels.shape
        empty = QColor(colors["viewer"])
        if min(sx, sy) * ratio < 1:
            size = max(1, round(columns * sx * ratio)), max(1, round(rows * sy * ratio))
            if self._cache.get("size") != size:
                self._cache = {
                    "size": size,
                    "image": scaled_image(self._levels, *size, self.peaks, self._colormap, empty),
                }
            image = self._cache["image"]
            image.setDevicePixelRatio(ratio)
            painter.drawImage(QPointF(*self._corner()), image)
        else:
            if self._cache.get("size") != "full":
                self._cache = {"size": "full", "image": levels_to_image(self._levels, self._colormap, empty)}
            painter.drawImage(self.image_rect(), self._cache["image"], QRectF(0, 0, columns, rows))

    def _outlined(self, painter, colors, draw):
        """Dark line under a light one, visible on any image."""
        for width, name in ((4, "viewer"), (1.6, "viewer_text")):
            painter.setPen(QPen(QColor(colors[name]), width))
            draw()

    def _draw_marks(self, painter, colors):
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        if self.cursor_pixel is not None:
            spot = self.to_widget(self.cursor_pixel)
            gap = max(4.0, max(self._scale()) * 0.5 + 2)

            def cross():
                for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    painter.drawLine(spot + QPointF(dx * gap, dy * gap), spot + QPointF(dx * (gap + 8), dy * (gap + 8)))

            self._outlined(painter, colors, cross)
        if self.line is not None:
            a, b = (self.to_widget(p) for p in self.line)

            def line():
                painter.drawLine(a, b)
                for end in (a, b):
                    painter.drawEllipse(end, 3.0, 3.0)

            self._outlined(painter, colors, line)
            text = self.line_text()
            metrics = QFontMetricsF(painter.font())
            size = QRectF(0, 0, metrics.horizontalAdvance(text) + 12, metrics.height() + 4)
            # Beside the line, just far enough along its upward normal to clear it.
            run = b - a
            length = math.hypot(run.x(), run.y())
            normal = QPointF(run.y(), -run.x()) / length if length > 1e-6 else QPointF(0, -1)
            normal = normal if normal.y() <= 0 else -normal
            clear = (abs(normal.x()) * size.width() + abs(normal.y()) * size.height()) / 2 + 7
            size.moveCenter((a + b) / 2 + normal * clear)
            size.moveLeft(min(max(size.left(), 4), max(4, self.width() - size.width() - 4)))
            size.moveTop(min(max(size.top(), 4), max(4, self.height() - size.height() - 4)))
            draw_plate(painter, size, text, colors)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, False)

    def visible_pixels(self):
        """QRect of the image pixels at least partly on screen."""
        rows, columns = self._data.shape
        left, top = (math.floor(v + 0.5 + 1e-6) for v in self.to_image(self.area().topLeft()))
        right, bottom = (math.ceil(v + 0.5 - 1e-6) for v in self.to_image(self.area().bottomRight()))
        left, top = min(max(left, 0), columns - 1), min(max(top, 0), rows - 1)
        return QRect(left, top, max(1, min(right, columns) - left), max(1, min(bottom, rows) - top))

    def render_figure(self, side=1200, visible_only=False, decorated=False):
        """QImage for papers and slides: present contrast, colours and scale bar, no cursor.

        ``decorated`` adds axes and colour bar on a white margin.
        """
        rows, columns = self._data.shape
        part = self.visible_pixels() if visible_only else QRect(0, 0, columns, rows)
        ax, ay = aspect(self.pixel_size)
        zoom = side / max(part.width() * ax, part.height() * ay)
        width, height = max(1, round(part.width() * ax * zoom)), max(1, round(part.height() * ay * zoom))
        levels = self._levels[part.top() : part.top() + part.height(), part.left() : part.left() + part.width()]
        colors = self.colors
        font = self.font()
        font.setPixelSize(max(14, round(side / 40)))
        image = scaled_image(levels, width, height, self.peaks, self._colormap, QColor(colors["viewer"]))
        room = [math.ceil(v) for v in margins(QFontMetricsF(font), True, True)] if decorated else (0, 0, 0, 0)
        out = QImage(width + room[0] + room[2], height + room[1] + room[3], QImage.Format.Format_RGB32)
        out.fill(QColor("#ffffff"))
        shown = QRectF(room[0], room[1], width, height)
        painter = QPainter(out)
        try:
            painter.drawImage(shown.topLeft(), image)
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            painter.setFont(font)
            if self.show_scale_bar or not decorated:
                draw_scale_bar(painter, shown, colors, self.scale_bar(width, zoom))
            if decorated:
                ends = self.axis_ends(part.left(), part.top(), part.left() + part.width(), part.top() + part.height())
                draw_axes(painter, shown, *ends, "#000000")
                draw_color_bar(painter, shown, self.scale, self._limits, self._colormap, self.quantity, "#000000")
        finally:
            painter.end()
        return out
