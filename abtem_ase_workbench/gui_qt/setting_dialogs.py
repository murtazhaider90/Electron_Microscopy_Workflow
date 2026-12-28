"""Editors for settings that are lists: detectors, higher aberrations, vibration amplitudes."""

from ase.data import atomic_numbers
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QHeaderView,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
)

from ..core.models import DEFAULT_DETECTORS, HIGHER_ABERRATIONS, Detector
from .help import attach_help
from .widgets import GAP, FormDialog, NumberField, form_grid, labelled_row, role_label

DETECTOR_KINDS = [("annular", "Ring"), ("quadrant", "Four quadrants (DPC)")]
ABERRATION_LABELS = {
    "C23": "Three-fold astigmatism",
    "C32": "Axial star",
    "C34": "Four-fold astigmatism",
    "C41": "Fourth-order coma",
    "C43": "Three-lobe aberration",
    "C45": "Five-fold astigmatism",
    "C52": "Fifth-order two-fold",
    "C54": "Fifth-order four-fold",
    "C56": "Six-fold astigmatism",
}


def format_amplitudes(value):
    """Text for one amplitude or one per element."""
    if isinstance(value, dict):
        return ", ".join(f"{element} {number:.6g}" for element, number in value.items())
    return f"{value:.6g}"


def parse_amplitudes(text):
    """Read ``0.08`` or ``Si 0.076, O 0.1``. Unreadable text gives NaN, which validation explains."""
    try:
        return float(text)
    except ValueError:
        pass
    out = {}
    for part in text.replace(";", ",").split(","):
        words = part.replace("=", " ").replace(":", " ").split()
        try:
            element, number = words
            if element not in atomic_numbers or element == "X" or element in out:
                raise ValueError
            out[element] = float(number)
        except ValueError:
            return float("nan")
    return out


def detector_text(detectors):
    parts = []
    for d in detectors:
        outer = "edge" if d.outer_mrad is None else f"{d.outer_mrad:g}"
        parts.append(f"{d.name} {d.inner_mrad:g} to {outer} mrad")
    return ", ".join(parts)


class DetectorsDialog(FormDialog):
    """``dialog.detectors`` holds the new tuple once accepted."""

    def __init__(self, detectors, parent=None):
        super().__init__("STEM detectors", parent)
        self.detectors = tuple(detectors)
        self.setMinimumWidth(64 * self.fontMetrics().averageCharWidth())
        self.body.addWidget(
            role_label(
                "Angles are half-angles from the beam, in mrad. All detectors record the same "
                "scan. 0 as the outer angle means the largest angle calculated."
            )
        )
        self.table = QTableWidget(0, 4)
        self.table.setAccessibleName("Detectors")
        attach_help(self.table, "detectors")
        self.table.setHorizontalHeaderLabels(["Name", "Type", "Inner", "Outer"])
        self.table.verticalHeader().hide()
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        self.body.addWidget(self.table)
        row = QHBoxLayout()
        row.setSpacing(GAP)
        for text, slot in (("Add", self.add), ("Remove", self.remove), ("Use standard set", self.standard)):
            button = QPushButton(text)
            button.setAutoDefault(False)
            button.clicked.connect(lambda _checked=False, s=slot: s())
            row.addWidget(button)
        row.addStretch(1)
        self.body.addLayout(row)
        self._fill(self.detectors)

    def _fill(self, detectors):
        self.table.setRowCount(0)
        for detector in detectors:
            self.add(detector)

    def standard(self):
        self._fill(DEFAULT_DETECTORS)

    def add(self, detector=None):
        number = self.table.rowCount()
        detector = detector or Detector(f"Detector {number + 1}", 10.0, 30.0)
        self.table.insertRow(number)
        self.table.setItem(number, 0, QTableWidgetItem(detector.name))
        kind = QComboBox()
        for value, label in DETECTOR_KINDS:
            kind.addItem(label, value)
        kind.setCurrentIndex(kind.findData(detector.kind))
        kind.setAccessibleName(f"Type of detector {number + 1}")
        self.table.setCellWidget(number, 1, kind)
        for column, value, word in ((2, detector.inner_mrad, "Inner"), (3, detector.outer_mrad or 0.0, "Outer")):
            field = NumberField(value, 0, 2000, 2, 5, "mrad")
            field.setAccessibleName(f"{word} angle of detector {number + 1}")
            self.table.setCellWidget(number, column, field)

    def remove(self):
        row = self.table.currentRow()
        self.table.removeRow(row if row >= 0 else self.table.rowCount() - 1)

    def apply(self):
        found = []
        for row in range(self.table.rowCount()):
            inner, outer = (self.table.cellWidget(row, column) for column in (2, 3))
            inner.interpretText(), outer.interpretText()
            found.append(
                Detector(
                    self.table.item(row, 0).text().strip(),
                    inner.value(),
                    outer.value() or None,
                    self.table.cellWidget(row, 1).currentData(),
                )
            )
        names = [d.name for d in found]
        if not found or not all(names) or len(set(names)) != len(names):
            raise ValueError("Every detector needs its own name, and there must be at least one.")
        for d in found:
            if d.outer_mrad is not None and d.outer_mrad <= d.inner_mrad:
                raise ValueError(f"“{d.name}”: the outer angle must be larger than the inner one.")
        self.detectors = tuple(found)


class AberrationsDialog(FormDialog):
    """``dialog.aberrations`` holds the non-zero values once accepted."""

    def __init__(self, aberrations, parent=None):
        super().__init__("Higher aberrations", parent)
        self.setMinimumWidth(76 * self.fontMetrics().averageCharWidth())
        self.aberrations = dict(aberrations)
        self.body.addWidget(
            role_label("Names follow abTEM: Cnm has order n and m-fold symmetry. Leave at zero if unknown.")
        )
        grid = form_grid()
        grid.setColumnStretch(2, 5)
        self.fields = {}
        for name in (n for n in HIGHER_ABERRATIONS if n.startswith("C")):
            size = NumberField(aberrations.get(name, 0.0) * 1e-4, 0, 1e6, 5, 0.1, "µm")
            row = labelled_row(grid, f"{ABERRATION_LABELS[name]} ({name})", size, "higher_aberrations")
            angle = NumberField(aberrations.get("phi" + name[1:], 0.0), -180, 180, 2, 5, "°")
            angle.setAccessibleName(f"{ABERRATION_LABELS[name]} direction")
            grid.addWidget(angle, row, 2)
            self.fields[name] = (size, angle)
        self.body.addLayout(grid)

    def apply(self):
        out = {}
        for name, (size, angle) in self.fields.items():
            size.interpretText(), angle.interpretText()
            if size.value():
                old = self.aberrations.get(name)
                # An untouched value keeps all its digits.
                same = old is not None and round(old * 1e-4, 5) == size.value()
                out[name] = old if same else float(f"{size.value() / 1e-4:.12g}")
                if angle.value():
                    out["phi" + name[1:]] = angle.value()
        self.aberrations = out
