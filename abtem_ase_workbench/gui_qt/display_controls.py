"""Contrast and brightness of a displayed image. They never change the result."""

import functools
import math

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QCheckBox, QGridLayout, QHBoxLayout, QSizePolicy, QSlider, QWidget

from ..application.experiment import auto_limits, compress_brightness
from .boundary import guarded
from .help import FieldLabel, attach_help
from .widgets import GAP, GROUP, NumberField, push_button


class ContrastControls(QWidget):
    """Low and high display limits, as sliders with matching number fields."""

    changed = Signal(float, float)
    STEPS = 1000

    def __init__(self, what="", parent=None):
        super().__init__(parent)
        self._range, self._auto, self._busy = (0.0, 1.0), (0.0, 1.0), False
        grid = QGridLayout(self)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setHorizontalSpacing(GROUP)
        grid.setVerticalSpacing(GAP)
        grid.setColumnStretch(1, 1)
        self.sliders, self.fields = [], []
        for row, (label, name) in enumerate((("Darkest", "darkest level"), ("Brightest", "brightest level"))):
            slider = QSlider(Qt.Orientation.Horizontal)
            slider.setRange(0, self.STEPS)
            slider.setMinimumWidth(40)
            field = NumberField(row, 0, 1, 3, 0.01)
            field.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
            for widget, kind in ((slider, "slider"), (field, "value")):
                widget.setAccessibleName(f"{what} {name}, {kind}".strip())
                attach_help(widget, "contrast")
            text = FieldLabel(label, field, "contrast")
            text.setWordWrap(False)
            for column, widget in enumerate((text, slider, field)):
                grid.addWidget(widget, row, column)
            slider.valueChanged.connect(functools.partial(self._slider_moved, row))
            field.valueChanged.connect(functools.partial(self._field_changed, row))
            self.sliders.append(slider)
            self.fields.append(field)
        buttons = QHBoxLayout()
        buttons.setSpacing(GAP)
        self.auto_button = push_button(
            "Auto",
            self.auto,
            "Set the limits once from this image, ignoring the few most extreme pixels.",
            f"{what} auto contrast".strip().capitalize(),
        )
        self.reset_button = push_button(
            "Full range",
            self.reset,
            "Show everything between the lowest and the highest value.",
            f"Full range of {what} contrast".replace("  ", " "),
        )
        buttons.addWidget(self.auto_button)
        buttons.addWidget(self.reset_button)
        buttons.addStretch(1)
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
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(GROUP)
        self.box = QCheckBox("Compress")
        self.box.setChecked(on)
        self.box.setAccessibleName(f"Compress {what} brightness".replace("  ", " "))
        self.decades = NumberField(4, 1, 12, 1, 0.5, "decades")
        self.decades.setAccessibleName(f"Brightness range {what}".strip())
        self.decades.setEnabled(on)
        attach_help(self.box, "compress")
        attach_help(self.decades, "compress")
        row.addWidget(self.box)
        row.addWidget(self.decades, 1)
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
