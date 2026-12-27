"""Building blocks shared by the dialogs that build, edit and orient a specimen.

Each dialog receives the :class:`~.specimen_view.SpecimenView` and applies its change
through ``view.commit`` (one undo step) or ``view.set_specimen`` (a new document), so
failures are explained inside the open dialog and nothing is half applied.
"""

import numpy as np
from ase.data import atomic_names, atomic_numbers
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QWidget

from .boundary import attempt
from .widgets import FormDialog, NumberField, form_grid, labelled_row, role_label, set_role

FINITE_EXPLANATION = "Finite particle: it does not repeat, and its box allows any tilt."


def constraint_notice(names):
    """What to tell the user when an operation cannot keep some ASE constraints."""
    return (
        ""
        if not names
        else (
            f"Constraints of type {', '.join(names)} could not be kept. Fixed atoms were kept. "
            "Constraints never affect a simulated image."
        )
    )


class ExactField(NumberField):
    """Shows a rounded number but returns the original one until it is edited."""

    def set_exact(self, value):
        self._exact = float(value)
        self.setValue(self._exact)
        self._shown = self.value()

    def exact(self):
        return self._exact if self.value() == self._shown else self.value()

    @classmethod
    def create(cls, value, **options):
        field = cls(**options)
        field.set_exact(value)
        return field


def field_group(fields, names, label=""):
    """Put small captioned fields side by side in one widget."""
    holder = QWidget()
    layout = QHBoxLayout(holder)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(5)
    for name, field in zip(names, fields):
        if name:
            caption = QLabel(name)
            caption.setBuddy(field)
            layout.addWidget(caption)
        layout.addWidget(field, 1)
        field.setAccessibleName(f"{label} {name}".strip())
    holder.setFocusProxy(fields[0])
    return holder


def add_group(grid, label, fields, names, help_key=None):
    return labelled_row(grid, label, field_group(fields, names, label), help_key)


def element_combo(symbols, current=None):
    combo = QComboBox()
    combo.setMaxVisibleItems(16)
    for symbol in symbols:
        combo.addItem(f"{symbol}  {atomic_names[atomic_numbers[symbol]]}", symbol)
    if current is not None:
        combo.setCurrentIndex(max(0, combo.findData(current)))
    return combo


def miller(indices, brackets="[]"):
    return brackets[0] + " ".join(str(int(i)) for i in indices) + brackets[1]


def plural(count, noun="atom"):
    return f"{count:,} {noun}" + ("" if count == 1 else "s")


def cell_text(cell):
    lengths, angles = cell.lengths(), cell.angles()
    text = " × ".join(f"{v:.2f}" for v in lengths) + " Å"
    if cell.rank == 3 and not np.allclose(angles, 90, atol=0.005):
        text += ", angles " + ", ".join(f"{v:.1f}" for v in angles) + "°"
    return text


class SpecimenDialog(FormDialog):
    def __init__(self, title, view, ok_text="OK", intro=""):
        super().__init__(title, view, ok_text)
        self.view = view
        self.setMinimumWidth(42 * self.fontMetrics().averageCharWidth())
        if intro:
            self.body.addWidget(role_label(intro))
        self.grid = form_grid()
        self.body.addLayout(self.grid)

    def preview_label(self):
        label = role_label("", "muted")
        label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.body.addWidget(label)
        return label

    def report(self, label, function):
        """Show ``function()`` in ``label``, or why it is not possible; enable OK to match."""
        text, error = attempt(function)
        if error is not None:
            text = f"{error.summary} {error.action}".strip()
        set_role(label, "muted" if error is None else "error")
        label.setText(text)
        self.ok_button.setEnabled(error is None)
