"""Parameter sweep dialog: ranges in, a validated SweepPlan out."""

from pathlib import Path

import numpy as np
from PySide6.QtWidgets import QCheckBox, QFileDialog, QGridLayout, QHBoxLayout, QLabel, QLineEdit

from ..application.sweeps import SWEEP_FIELDS, SweepPlan, swept_value, sweep_fields
from ..core.api import MAX_GRID
from ..core.errors import WorkbenchError
from .boundary import guarded
from .help import attach_help
from .setting_fields import EXTRA_FIELDS, MICROSCOPE_FIELDS, MODES
from .widgets import GAP, GROUP, FormDialog, IntField, NumberField, push_button, role_label


class SweepDialog(FormDialog):
    """``dialog.plan`` and ``dialog.folder`` (Path or None) are set when accepted."""

    def __init__(self, base_request, parent=None):
        super().__init__("Parameter sweep", parent, "Run sweep")
        self.base, self.plan, self.folder = base_request, None, None
        self.body.addWidget(
            role_label(f"Choose what to vary. Simulation type of every run: {dict(MODES)[base_request.mode]}.")
        )
        grid = QGridLayout()
        grid.setHorizontalSpacing(GROUP)
        grid.setVerticalSpacing(GAP)
        for column, text in enumerate(("Setting", "From", "To", "Values"), 0):
            grid.addWidget(role_label(text), 0, column)
        self.rows = {}
        for name in sweep_fields(base_request.mode):
            label, unit = SWEEP_FIELDS[name]
            if name in MICROSCOPE_FIELDS:
                label, _, unit, factor, low, high, decimals, step = MICROSCOPE_FIELDS[name]
            elif name in EXTRA_FIELDS:
                factor, low, high, decimals, step = EXTRA_FIELDS[name][3:8]
            else:  # grid points
                factor, low, high, decimals, step = 1, 16, MAX_GRID, 0, 128
            value = swept_value(base_request, name) * factor
            use = QCheckBox(label)
            attach_help(use, "sweep")
            start = NumberField(value, low, high, decimals, step, unit)
            stop = NumberField(value + 4 * step, low, high, decimals, step, unit)
            count = IntField(5, 1, 100)
            for column, widget in enumerate((use, start, stop, count)):
                grid.addWidget(widget, grid.rowCount() if column == 0 else grid.rowCount() - 1, column)
            for widget, word in ((start, "from"), (stop, "to"), (count, "number of values")):
                widget.setAccessibleName(f"{label} {word}")
                widget.setEnabled(False)
                use.toggled.connect(widget.setEnabled)
                widget.valueChanged.connect(self._update)
            use.toggled.connect(self._update)
            self.rows[name] = (use, start, stop, count, factor)
        self.body.addLayout(grid)
        self.total = QLabel()
        self.body.addWidget(self.total)
        self.body.addWidget(
            role_label(
                "Every run uses the current specimen, orientation and noise seed. Results appear in the list of results."
            )
        )
        row = QHBoxLayout()
        self.path = QLineEdit()
        self.path.setPlaceholderText("Optional: also save images and an index to a folder")
        self.path.setAccessibleName("Folder for saved images")
        browse = push_button("Browse…", self._browse)
        row.addWidget(self.path, 1)
        row.addWidget(browse)
        self.body.addLayout(row)
        next(iter(self.rows.values()))[0].setChecked(True)
        self._update()

    @guarded
    def _browse(self):
        folder = QFileDialog.getExistingDirectory(self, "Choose a folder for the sweep")
        if folder:
            self.path.setText(folder)

    def values(self):
        out = {}
        for name, (use, start, stop, count, factor) in self.rows.items():
            if use.isChecked():
                out[name] = [
                    float(f"{v / factor:.12g}") for v in np.linspace(start.value(), stop.value(), count.value())
                ]
        return out

    def _update(self, *_):
        total = int(np.prod([len(v) for v in self.values().values()])) if self.values() else 0
        self.total.setText(f"{total} simulation{'' if total == 1 else 's'}")
        self.ok_button.setEnabled(total > 0)

    def apply(self):
        self.plan = SweepPlan(self.base, self.values())
        folder = self.path.text().strip()
        self.folder = Path(folder) if folder else None
        if self.folder:
            self.folder.mkdir(parents=True, exist_ok=True)
            if any(self.folder.iterdir()):
                raise WorkbenchError(
                    "folder_not_empty",
                    "That folder already contains files.",
                    "Choose an empty folder so nothing is overwritten.",
                )
