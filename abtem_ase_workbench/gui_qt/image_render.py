"""From numbers to screen pixels: contrast levels, colour tables and resizing. No widgets.

Row 0 of an array is drawn at the top. Nothing here flips or rotates an image.
"""

import functools

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QImage

from ..application.experiment import apply_limits, reduce_keeping_peaks

COLORMAPS = (("gray", "Grey"), ("gray_inverted", "Inverted grey"), ("viridis", "Viridis"))


@functools.lru_cache(maxsize=8)
def color_table(name):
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
    table = np.vstack([color_table(colormap), [[empty.red(), empty.green(), empty.blue()]]]).astype(np.uint8)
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
