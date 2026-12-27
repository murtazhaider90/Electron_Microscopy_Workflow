"""Scientific image display: pixel-exact, calibrated, and never flipped or rotated.

Row 0 of an array is drawn at the top. Points are ``(column, row)`` at pixel
centres; "edge" coordinates are half a pixel larger, so pixel 0 covers 0 to 1.
"""

import functools
import inspect
import logging
import math

import numpy as np
from PySide6.QtCore import QPoint, QPointF, QRect, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QColor, QFontMetricsF, QImage, QPainter, QPen
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QLayout,
    QPushButton,
    QSizePolicy,
    QSlider,
    QWidget,
)

from ..application.experiment import (
    apply_limits,
    auto_limits,
    compress_brightness,
    format_length,
    nice_length,
    reduce_keeping_peaks,
)
from ..core.errors import WorkbenchError, translate_exception
from .help_texts import HELP
from .theme import COLORS
from .widgets import HelpButton, NumberField, attach_help, show_error

log = logging.getLogger(__name__)

RESULT_HELP = {
    "compress": (
        "Compress brightness",
        "Shows weak and strong spots together. Each step down in brightness then "
        "means a tenfold drop, over the number of steps (decades) you choose. Only the display changes; "
        "the pixel values shown below the image and the saved result stay linear.",
    ),
    "central_beam_hidden": (
        "Central beam hidden",
        "The unscattered beam was left out of this calculation. Its "
        "intensity is not kept, so it cannot be shown without simulating again.",
    ),
    "log_scaled": (
        "Log-scaled result",
        "This result was stored on a logarithmic scale. Its values are not proportional to intensity.",
    ),
    "measure": (
        "Measure distance",
        "Drag a line on the image. With the keyboard, move the cross with the arrow "
        "keys and press Space at each end of the line.",
    ),
    "alignment": (
        "Alignment",
        "Moves and turns a copy of your image over the simulation. Positive shifts go right "
        "and up; positive angles turn counter-clockwise. Your file and the simulated specimen do not change.",
    ),
    "mirror": (
        "Mirror left-right",
        "Flips your image. This changes its handedness: a left-handed structure looks "
        "right-handed. Use it only if you know that your microscope or camera mirrors images.",
    ),
    "beam_centre": (
        "Beam centre",
        "Pixel of your pattern where the unscattered beam lies, counted from the top "
        "left. It is placed on the centre of the simulated pattern, and the pattern turns about it.",
    ),
    "opacity": ("Experiment opacity", "0 % shows only the simulation, 100 % only the experiment."),
    "profile": (
        "Line profile",
        "Brightness along a line, after the contrast settings. Equal heights do not mean "
        "equal scattering, because both images are scaled separately.",
    ),
    "figure_contents": (
        "Figure and result",
        "The figure is what you see: contrast, colours, compressed brightness "
        "and scale bar. The result image keeps the linear values from 0 to 1. Neither "
        "contains detector counts.",
    ),
}
for _key, _value in RESULT_HELP.items():
    HELP.setdefault(_key, _value)  # lets HelpButton and labelled_row use them

COLORMAPS = (("gray", "Gray"), ("gray_inverted", "Inverted gray"), ("viridis", "Viridis (colour)"))


# ------------------------------------------------------------------- safety
def friendly_error(exc):
    """Explain a failed display or file action. The result is never affected by one."""
    if isinstance(exc, (WorkbenchError, MemoryError, ValueError)):
        return translate_exception(exc)
    if isinstance(exc, OSError):
        return WorkbenchError(
            "file_access",
            "The file could not be read or written.",
            "Check that the folder exists, has free space and allows changes.",
        )
    return WorkbenchError("display", "This action could not be completed.", "Your results are kept. Try again.")


def guarded(method):
    """Slot wrapper: log any exception and show a plain message instead of raising into Qt.

    Surplus signal arguments, such as ``clicked(bool)``, are dropped.
    """
    parameters = list(inspect.signature(method).parameters.values())[1:]
    accepted = len([p for p in parameters if p.kind == p.POSITIONAL_OR_KEYWORD])

    @functools.wraps(method)
    def wrapper(self, *args, **kwargs):
        try:
            return method(self, *args[:accepted], **kwargs)
        except Exception as exc:
            log.exception("%s failed", method.__name__)
            show_error(self, friendly_error(exc))
            return None

    return wrapper


# ------------------------------------------------------------------- pixels
@functools.lru_cache(maxsize=8)
def _color_table(name):
    """256 × 3 colour table."""
    ramp = np.arange(256, dtype=np.uint8)
    if name == "viridis":
        from matplotlib import colormaps

        return np.round(colormaps["viridis"](ramp)[:, :3] * 255).astype(np.uint8)
    return np.repeat((255 - ramp if name == "gray_inverted" else ramp)[:, None], 3, axis=1)


def to_levels(array, low, high):
    """Display levels 0-255, with -1 where there is no data."""
    scaled = apply_limits(array, low, high)
    return np.where(np.isfinite(scaled), np.round(np.nan_to_num(scaled) * 255), -1).astype(np.int16)


def levels_to_image(levels, colormap="gray", empty=QColor(0, 0, 0)):
    """QImage with the same rows and columns as ``levels``."""
    table = np.vstack([_color_table(colormap), [[empty.red(), empty.green(), empty.blue()]]]).astype(np.uint8)
    pixels = np.full((*levels.shape, 4), 255, np.uint8)
    pixels[..., :3] = table[levels][..., ::-1]  # -1 picks the last row; Qt stores BGRA
    height, width = levels.shape
    return QImage(pixels.tobytes(), width, height, 4 * width, QImage.Format.Format_RGB32).copy()


def scaled_image(levels, width, height, peaks, colormap="gray", empty=QColor(0, 0, 0)):
    """Image resized to exactly ``width`` × ``height``.

    ``peaks`` keeps the brightest value where pixels merge, so that isolated
    diffraction spots never vanish. Enlarged pixels stay square-edged.
    """
    width, height = max(1, int(width)), max(1, int(height))
    if not peaks and (width < levels.shape[1] or height < levels.shape[0]):
        return levels_to_image(levels, colormap, empty).scaled(
            width, height, Qt.AspectRatioMode.IgnoreAspectRatio, Qt.TransformationMode.SmoothTransformation
        )
    levels = reduce_keeping_peaks(levels, (height, width))
    rows = (np.arange(height) * 2 + 1) * levels.shape[0] // (2 * height)
    columns = (np.arange(width) * 2 + 1) * levels.shape[1] // (2 * width)
    return levels_to_image(levels[rows][:, columns], colormap, empty)


def aspect(pixel_size):
    """Relative (width, height) of one pixel; the smaller is 1."""
    if not pixel_size:
        return 1.0, 1.0
    smallest = min(pixel_size)
    return pixel_size[0] / smallest, pixel_size[1] / smallest


def thumbnail(array, pixel_size, side=72, peaks=False):
    """Small preview with the physical aspect ratio."""
    ax, ay = aspect(pixel_size)
    height, width = array.shape[0] * ay, array.shape[1] * ax
    scale = side / max(height, width)
    return scaled_image(to_levels(array, 0.0, 1.0), round(width * scale), round(height * scale), peaks)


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
        self._clear_geometry()

    def _clear_geometry(self):
        self.pixel_size, self.unit, self.calibrated = None, "Å", False
        self.calibration, self.origin, self.peaks = None, (0.0, 0.0), False
        self._zoom, self._centre, self._fitted = 1.0, (0.0, 0.0), True
        self.cursor_pixel, self.line, self._cache = None, None, {}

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
    ):
        """Show ``data``. ``display`` holds optional display values of the same shape.

        ``pixel_size`` always sets the aspect ratio; ``calibrated=False`` says that
        its length is arbitrary, which hides the scale bar and all distances.
        ``origin`` is the point shared with a linked canvas.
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
        self._rebuild()
        if not (same and keep_view):
            self.cursor_pixel = self.line = None
            self.fit()
            self.cursor_changed.emit()
            self.line_changed.emit()

    def set_limits(self, low, high):
        self._limits = (float(low), float(high))
        self._rebuild()

    def set_colormap(self, name):
        self._colormap = name if name in dict(COLORMAPS) else "gray"
        self._cache = {}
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
        return (
            round((self.width() / 2 - self._centre[0] * sx) * ratio) / ratio,
            round((self.height() / 2 - self._centre[1] * sy) * ratio) / ratio,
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
        return max(1e-6, min(self.width() / (columns * ax), self.height() / (rows * ay)))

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
        about = QPointF(self.width() / 2, self.height() / 2) if about is None else about
        fixed = self.to_image(about)
        self._zoom = min(max(zoom, 0.25 * self._fit_zoom()), 80.0)
        sx, sy = self._scale()
        self._centre = (
            fixed[0] + 0.5 + (self.width() / 2 - about.x()) / sx,
            fixed[1] + 0.5 + (self.height() / 2 - about.y()) / sy,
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
        spot = self.to_widget(self.cursor_pixel)
        dx = min(max(spot.x(), 10), self.width() - 10) - spot.x()
        dy = min(max(spot.y(), 10), self.height() - 10) - spot.y()
        if dx or dy:
            self.pan_by(dx, dy)

    # -- drawing -----------------------------------------------------------
    def scale_bar(self, available=None, zoom=None):
        """``(length, screen_pixels, label)`` of the bar, or ``None`` without calibration."""
        if not self.has_image or not self.calibrated:
            return None
        per_unit = (self._zoom if zoom is None else zoom) / min(self.pixel_size)
        length = nice_length((available or self.width()) * 0.3 / per_unit)
        return length, length * per_unit, format_length(length, self.unit)

    def paintEvent(self, event):
        painter = QPainter(self)
        try:
            self._paint(painter)
        except Exception:
            log.exception("drawing the image failed")  # a message box here would repeat on every repaint
        finally:
            painter.end()

    def _paint(self, painter):
        colors = self.colors
        painter.fillRect(self.rect(), QColor(colors["viewer"]))
        if self.has_image:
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
            self._draw_marks(painter, colors)
            self._draw_scale_bar(painter, QRectF(self.rect()), colors, self.scale_bar())
        elif self.placeholder:
            painter.setPen(QColor(colors["viewer_text"]))
            painter.drawText(
                self.rect().adjusted(24, 24, -24, -24),
                Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap,
                self.placeholder,
            )
        if self.hasFocus():
            painter.setPen(QPen(QColor(colors["accent"]), 2))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawRect(self.rect().adjusted(1, 1, -1, -1))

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
            self._label(painter, size, text, colors)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, False)

    @staticmethod
    def _label(painter, rect, text, colors):
        back = QColor(colors["viewer"])
        back.setAlpha(205)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(back)
        painter.drawRoundedRect(rect, 3, 3)
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.setPen(QColor(colors["viewer_text"]))
        painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, text)

    def _draw_scale_bar(self, painter, area, colors, bar):
        metrics = QFontMetricsF(painter.font())
        unit = metrics.height()
        text = bar[2] if bar else "Uncalibrated, no scale"
        length = bar[1] if bar else 0.0
        width = max(length, metrics.horizontalAdvance(text)) + unit
        height = unit * (2.0 if bar else 1.4)
        box = QRectF(area.left() + unit * 0.6, area.bottom() - height - unit * 0.6, width, height)
        self._label(painter, box if not bar else QRectF(box), "", colors)
        painter.drawText(QRectF(box.left(), box.top(), width, unit * 1.4), Qt.AlignmentFlag.AlignCenter, text)
        if bar:
            painter.fillRect(
                QRectF(box.center().x() - length / 2, box.top() + unit * 1.45, length, max(3.0, unit / 5)),
                QColor(colors["viewer_text"]),
            )

    def visible_pixels(self):
        """QRect of the image pixels at least partly on screen."""
        rows, columns = self._data.shape
        left, top = (math.floor(v + 0.5 + 1e-6) for v in self.to_image(QPointF(0, 0)))
        right, bottom = (math.ceil(v + 0.5 - 1e-6) for v in self.to_image(QPointF(self.width(), self.height())))
        left, top = min(max(left, 0), columns - 1), min(max(top, 0), rows - 1)
        return QRect(left, top, max(1, min(right, columns) - left), max(1, min(bottom, rows) - top))

    def render_figure(self, side=1200, visible_only=False):
        """Publication-style QImage: current contrast, colours and scale bar, no cursor."""
        rows, columns = self._data.shape
        part = self.visible_pixels() if visible_only else QRect(0, 0, columns, rows)
        ax, ay = aspect(self.pixel_size)
        zoom = side / max(part.width() * ax, part.height() * ay)
        width, height = max(1, round(part.width() * ax * zoom)), max(1, round(part.height() * ay * zoom))
        levels = self._levels[part.top() : part.top() + part.height(), part.left() : part.left() + part.width()]
        colors = self.colors
        image = scaled_image(levels, width, height, self.peaks, self._colormap, QColor(colors["viewer"]))
        painter = QPainter(image)
        try:
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            font = painter.font()
            font.setPixelSize(max(14, round(side / 40)))
            painter.setFont(font)
            self._draw_scale_bar(painter, QRectF(0, 0, width, height), colors, self.scale_bar(width, zoom))
        finally:
            painter.end()
        return image


# ----------------------------------------------------------------- controls
class FlowLayout(QLayout):
    """Left-to-right layout that wraps, so controls never clip in a narrow panel."""

    def __init__(self, parent=None, spacing=6):
        super().__init__(parent)
        self._items = []
        self.setContentsMargins(0, 0, 0, 0)
        self.setSpacing(spacing)

    def addItem(self, item):
        self._items.append(item)

    def count(self):
        return len(self._items)

    def itemAt(self, index):
        return self._items[index] if 0 <= index < len(self._items) else None

    def takeAt(self, index):
        return self._items.pop(index) if 0 <= index < len(self._items) else None

    def expandingDirections(self):
        return Qt.Orientation(0)

    def hasHeightForWidth(self):
        return True

    def heightForWidth(self, width):
        return self._arrange(QRect(0, 0, width, 0), move=False)

    def setGeometry(self, rect):
        super().setGeometry(rect)
        self._arrange(rect, move=True)

    def sizeHint(self):
        return self.minimumSize()

    def minimumSize(self):
        size = QSize()
        for item in self._items:
            if not item.isEmpty():
                size = size.expandedTo(item.minimumSize())
        return size

    def _arrange(self, rect, move):
        x, y, line = rect.x(), rect.y(), []
        tallest, gap = 0, self.spacing()

        def place():
            for item, left, size in line:
                item.setGeometry(QRect(QPoint(left, y + (tallest - size.height()) // 2), size))

        for item in self._items:
            if item.isEmpty():
                continue
            size = item.sizeHint()
            size.setWidth(min(size.width(), max(rect.width(), 1)))
            if line and x + size.width() > rect.right() + 1:
                if move:
                    place()
                x, y, tallest, line = rect.x(), y + tallest + gap, 0, []
            line.append((item, x, size))
            x += size.width() + gap
            tallest = max(tallest, size.height())
        if move:
            place()
        return y + tallest - rect.y()


def button(text, slot, tip="", checkable=False, name=None):
    """Push button whose accessible description matches its tooltip."""
    out = QPushButton(text)
    out.setCheckable(checkable)
    out.setAutoDefault(False)
    out.setToolTip(tip)
    out.setAccessibleDescription(tip)
    if name:
        out.setAccessibleName(name)
    (out.toggled if checkable else out.clicked).connect(slot)
    return out


class ContrastControls(QWidget):
    """Low and high display limits, as sliders with matching number fields."""

    changed = Signal(float, float)
    STEPS = 1000

    def __init__(self, what="", parent=None):
        super().__init__(parent)
        self._range, self._auto, self._busy = (0.0, 1.0), (0.0, 1.0), False
        grid = QGridLayout(self)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setColumnStretch(1, 1)
        self.sliders, self.fields = [], []
        for row, (label, name) in enumerate((("Darkest", "darkest level"), ("Brightest", "brightest level"))):
            slider = QSlider(Qt.Orientation.Horizontal)
            slider.setRange(0, self.STEPS)
            slider.setMinimumWidth(70)
            field = NumberField(row, 0, 1, 3, 0.01)
            field.setFixedWidth(104)
            for widget, kind in ((slider, "slider"), (field, "value")):
                widget.setAccessibleName(f"{what} {name}, {kind}".strip())
                attach_help(widget, "contrast")
            text = QLabel(label)
            text.setBuddy(field)
            for column, widget in enumerate((text, slider, field)):
                grid.addWidget(widget, row, column)
            slider.valueChanged.connect(functools.partial(self._slider_moved, row))
            field.valueChanged.connect(functools.partial(self._field_changed, row))
            self.sliders.append(slider)
            self.fields.append(field)
        buttons = QHBoxLayout()
        self.auto_button = button(
            "Auto contrast",
            self.auto,
            "Set the limits once from this image, ignoring the few most extreme pixels.",
            name=f"{what} auto contrast".strip().capitalize(),
        )
        self.reset_button = button(
            "Reset", self.reset, "Show the full range of values.", name=f"Reset {what} contrast".replace("  ", " ")
        )
        buttons.addWidget(self.auto_button)
        buttons.addWidget(self.reset_button)
        buttons.addStretch(1)
        buttons.addWidget(HelpButton("contrast"))
        grid.addLayout(buttons, 2, 0, 1, 3)

    @property
    def limits(self):
        return self.fields[0].value(), self.fields[1].value()

    @property
    def full_range(self):
        return self._range

    def set_data(self, array, mode="tem", limits=None, full_range=None):
        """Adapt to new display values; ``limits`` default to the full range."""
        finite = array[np.isfinite(array)]
        low, high = full_range or ((float(finite.min()), float(finite.max())) if finite.size else (0.0, 1.0))
        if not high > low:
            high = low + 1.0
        self._range, self._auto = (low, high), auto_limits(array, mode)
        decimals = min(6, max(0, 3 - math.floor(math.log10(high - low))))
        self._busy = True
        for field in self.fields:
            field.setDecimals(decimals)
            field.setRange(low, high)
            field.setSingleStep((high - low) / 100)
            field.setGroupSeparatorShown(high > 9999)
        self._busy = False
        self.set_limits(*(limits or self._range))

    def set_limits(self, low, high):
        """Apply limits, keeping them in range and in order, and announce them."""
        bottom, top = self._range
        gap = (top - bottom) / self.STEPS
        low = min(max(low, bottom), top - gap)
        high = max(min(high, top), low + gap)
        self._busy = True
        try:
            for slider, field, value in zip(self.sliders, self.fields, (low, high)):
                field.setValue(value)
                slider.setValue(round((value - bottom) / (top - bottom) * self.STEPS))
        finally:
            self._busy = False
        self.changed.emit(low, high)

    @guarded
    def auto(self):
        self.set_limits(*self._auto)

    @guarded
    def reset(self):
        self.set_limits(*self._range)

    def _slider_moved(self, index, position):
        bottom, top = self._range
        self._one_changed(index, bottom + position / self.STEPS * (top - bottom))

    def _field_changed(self, index, value):
        self._one_changed(index, value)

    def _one_changed(self, index, value):
        if self._busy:
            return
        low, high = self.limits
        gap = (self._range[1] - self._range[0]) / self.STEPS
        if index == 0:
            self.set_limits(value, max(high, value + gap))
        else:
            self.set_limits(min(low, value - gap), value)


class BrightnessControls(QWidget):
    """Display-only logarithmic brightness for diffraction patterns."""

    changed = Signal(bool, float)

    def __init__(self, what="", on=True, parent=None):
        super().__init__(parent)
        row = FlowLayout(self)
        self.box = QCheckBox("Compress brightness")
        self.box.setChecked(on)
        self.box.setAccessibleName(f"Compress {what} brightness".replace("  ", " "))
        self.decades = NumberField(4, 1, 12, 1, 0.5, "decades")
        self.decades.setAccessibleName(f"Brightness range {what}".strip())
        self.decades.setEnabled(on)
        helper = HelpButton("compress")
        attach_help(self.box, "compress", helper)
        attach_help(self.decades, "compress", helper)
        label = QLabel("over")
        label.setBuddy(self.decades)
        for widget in (self.box, label, self.decades, helper):
            row.addWidget(widget)
        self.box.toggled.connect(self._emit)
        self.decades.valueChanged.connect(self._emit)

    @property
    def state(self):
        return self.box.isChecked(), self.decades.value()

    def set_state(self, on, decades):
        """Change both values silently."""
        for widget, setter, value in (
            (self.box, self.box.setChecked, bool(on)),
            (self.decades, self.decades.setValue, float(decades)),
        ):
            blocked = widget.blockSignals(True)
            setter(value)
            widget.blockSignals(blocked)
        self.decades.setEnabled(bool(on))

    def apply(self, array):
        on, decades = self.state
        return compress_brightness(array, decades) if on else array

    @guarded
    def _emit(self):
        self.decades.setEnabled(self.box.isChecked())
        self.changed.emit(*self.state)
