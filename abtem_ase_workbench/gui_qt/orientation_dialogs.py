"""Dialogs that point a direction, a plane or an exact matrix along the beam."""

import numpy as np

from ..core.errors import WorkbenchError
from ..core.specimen_tools import zone_axis_view
from ..specimen import model as recipes
from .dialog_parts import ExactField, SpecimenDialog, add_group
from .widgets import IntField, role_label


class DirectionDialog(SpecimenDialog):
    """Zone axis [u v w], or plane normal (h k l) when ``plane`` is true."""

    def __init__(self, view, plane=False):
        super().__init__("Plane normal" if plane else "Zone axis", view, "Set view")
        self.plane = plane
        self.lattice = view.model.crystal_cell()
        self.indices = [IntField(value, -20, 20) for value in (1, 1, 0)]
        add_group(
            self.grid,
            "Plane (h k l)" if plane else "Direction [u v w]",
            self.indices,
            "hkl" if plane else "uvw",
            "plane_normal" if plane else "zone_axis",
        )
        notes = []
        if not view.model.structure.pbc.any():
            notes.append("The indices refer to the crystal that this piece was cut from.")
        if self.lattice is not None and not np.allclose(self.lattice.angles(), 90, atol=0.01):
            notes.append(
                "The cell is not rectangular (angles "
                + ", ".join(f"{v:.0f}" for v in self.lattice.angles())
                + "°). The indices refer to this cell, not to a conventional cubic one."
            )
        if notes:
            self.body.addWidget(role_label(" ".join(notes)))
        self.preview = self.preview_label()
        for field in self.indices:
            field.valueChanged.connect(self.refresh)
        self.refresh()

    def values(self):
        return [f.value() for f in self.indices]

    def axes(self):
        if self.lattice is None:
            raise WorkbenchError("no_lattice", "Zone axes and planes need a repeating crystal.")
        if not any(self.values()):
            raise WorkbenchError("bad_direction", "At least one index must be different from zero.")
        if self.plane:
            return recipes.plane_normal_view(self.values(), self.lattice)
        return zone_axis_view(self.values(), self.lattice)

    def refresh(self, *_):
        def text():
            beam = self.axes()[:, 2]
            now = self.view.model.view.axes[:, 2]
            angle = np.degrees(np.arctan2(np.linalg.norm(np.cross(beam, now)), beam @ now))
            return f"Beam direction turns by {angle:.1f}° from the present view."

        self.report(self.preview, text)

    def apply(self):
        self.view.align(self.values(), self.plane)


class MatrixDialog(SpecimenDialog):
    """Nine direction cosines. Untouched values keep their full precision."""

    def __init__(self, view):
        super().__init__(
            "Exact view matrix", view, "Set view", "Directions of the screen and the beam in specimen coordinates."
        )
        axes = view.model.view.axes
        self.fields = []
        for column, name in enumerate(("Screen right", "Screen up", "Beam")):
            row = [ExactField.create(axes[i, column], low=-1, high=1, decimals=10, step=0.01) for i in range(3)]
            for field in row:
                field.setMinimumWidth(128)
            self.fields.append(row)
            add_group(self.grid, name, row, "xyz", "matrix" if column == 0 else None)

    def matrix(self):
        entered = np.array([[f.exact() for f in row] for row in self.fields]).T
        if np.linalg.det(entered) > 0:
            try:
                return recipes.validated_axes(entered)
            except ValueError:
                u, _, vt = np.linalg.svd(entered)
                nearest = u @ vt
                if np.abs(nearest - entered).max() < 0.005:
                    return nearest
        raise WorkbenchError(
            "bad_matrix",
            "These directions are not a rotation.",
            "They must be at right angles to each other, have length 1, and beam must equal right × up.",
        )

    def apply(self):
        self.view.set_orientation(self.matrix(), {"orientation_source": "matrix"}, "View matrix set")
