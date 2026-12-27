"""The figure that a comparison saves: one overlay, or both images beside each other."""

from pathlib import Path

from PySide6.QtCore import QRect, QRectF, Qt
from PySide6.QtGui import QColor, QFontMetricsF, QImage, QPainter

from ..application.experiment import apply_limits, blend
from .image_canvas import ImageCanvas
from .profile_plot import ProfilePlot
from .theme import COLORS


def comparison_figure(view, side=900):
    """Figure in the simulation's field of view: one overlay, or both images beside each other."""
    colors, name = COLORS["light"], Path(view.experiment.path).name or "experiment"
    simulation = apply_limits(view._simulation_display(), *view.simulation_contrast.limits)
    experiment = apply_limits(view._aligned, *view.experiment_contrast.limits)
    pictures = [(f"Experiment, aligned: {name}", experiment), ("Simulation", simulation)]
    if view._view == "overlay":
        opacity = view.opacity.value()
        pictures = [(f"Overlay, {opacity:.0f} % experiment ({name})", blend(simulation, experiment, opacity / 100))]
    canvas = ImageCanvas()
    panels = []
    for title, array in pictures:
        known = view.calibrated or (title == "Simulation" and view.result_data.pixel_size is not None)
        canvas.set_image(array, view._pixel, view.result_data.unit, calibrated=known, peaks=view.diffraction)
        panels.append((title, canvas.render_figure(side)))
    canvas.deleteLater()
    margin, text = 24, 46
    width = sum(image.width() for _, image in panels) + margin * (len(panels) + 1)
    tallest = max(image.height() for _, image in panels)
    plot = 260 if view.actions["profile"].isChecked() and view.simulation_canvas.line is not None else 0
    out = QImage(width, tallest + text * 2 + margin + (plot + margin if plot else 0), QImage.Format.Format_RGB32)
    out.fill(QColor(colors["panel"]))
    painter = QPainter(out)
    try:
        font = painter.font()
        font.setPixelSize(20)
        painter.setFont(font)
        metrics = QFontMetricsF(font)
        x = margin
        for title, image in panels:
            painter.setPen(QColor(colors["text"]))
            painter.drawText(
                QRect(x, 0, image.width(), text),
                Qt.AlignmentFlag.AlignVCenter,
                metrics.elidedText(title, Qt.TextElideMode.ElideMiddle, image.width()),
            )
            painter.drawImage(x, text, image)
            x += image.width() + margin
        y = text + tallest
        if plot:
            distance, unit, curves = view.profiles()
            figure = ProfilePlot()
            figure.set_profiles(distance, curves, unit)
            figure.draw(painter, QRectF(margin, y + margin, width - 2 * margin, plot), colors)
            figure.deleteLater()
            y += plot + margin
        painter.setPen(QColor(colors["muted"]))
        font.setPixelSize(16)
        painter.setFont(font)
        note = "" if view.calibrated else "Uncalibrated: sizes are not comparable. "
        note += "Mirrored experiment. " if view.alignment.mirror else ""
        painter.drawText(
            QRect(margin, y, width - 2 * margin, text + margin),
            Qt.AlignmentFlag.AlignVCenter | Qt.TextFlag.TextWordWrap,
            f"{note}Separate contrast. Visual comparison, not a fit.",
        )
    finally:
        painter.end()
    return out
