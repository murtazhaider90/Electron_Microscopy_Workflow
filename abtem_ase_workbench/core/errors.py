"""Frontend-neutral errors. The GUI shows ``summary`` and ``action`` only."""


class WorkbenchError(Exception):
    """An expected failure that can be explained to a microscopist.

    ``code``    stable identifier, usable by a GUI to offer a specific fix
    ``summary`` plain-language statement of what went wrong
    ``action``  what the user can do next
    """

    def __init__(self, code: str, summary: str, action: str = "") -> None:
        super().__init__(summary)
        self.code, self.summary, self.action = code, summary, action

    def __reduce__(self):  # keep every field when crossing a process boundary
        return (type(self), (self.code, self.summary, self.action))

    def to_dict(self) -> dict[str, str]:
        return {"code": self.code, "summary": self.summary, "action": self.action}


# (fragment of a backend message, code, summary, action). The backend raises
# ValueError with explanatory text; translate it once, here.
_TRANSLATIONS = (
    (
        "bounded search",
        "orientation_not_periodic",
        "This crystal cannot be simulated exactly at this angle.",
        "A repeating crystal needs an orientation whose cell lines up with the beam. "
        "Choose a zone axis, or cut a finite specimen, which can be tilted freely.",
    ),
    (
        "slab orientation is not exactly",
        "slab_tilt_unsupported",
        "A repeating 2D sheet cannot be tilted out of plane.",
        "Return to the plan view (zone axis 0 0 1), or cut a finite specimen, which can be tilted freely.",
    ),
    (
        "thicker than its vacuum",
        "slab_box_too_thin",
        "This sheet is thicker than its cell, so it would overlap itself.",
        "Add vacuum along the c axis.",
    ),
    (
        "exceeds its calculation box",
        "box_too_small",
        "The specimen sticks out of its calculation box at this angle.",
        "Use “Fit box for any tilt” to enlarge the box.",
    ),
    (
        "axis-aligned calculation box",
        "box_skewed",
        "A finite specimen needs a rectangular calculation box.",
        "Use “Fit box for any tilt” to create one.",
    ),
    (
        "nonzero calculation cell",
        "no_cell",
        "The specimen has no usable calculation box.",
        "Use “Fit box for any tilt” for a particle, or set the cell for a crystal.",
    ),
    (
        "simulation blocked",
        "geometry_changed",
        "The simulation engine would have altered this specimen, so the run was stopped.",
        "Choose a zone axis, or cut a finite specimen.",
    ),
)


def translate_exception(exc: BaseException) -> WorkbenchError:
    """Map any exception to a :class:`WorkbenchError` without leaking a traceback."""
    if isinstance(exc, WorkbenchError):
        return exc
    text = str(exc)
    for fragment, code, summary, action in _TRANSLATIONS:
        if fragment in text:
            return WorkbenchError(code, summary, action)
    if isinstance(exc, MemoryError) or "Unable to allocate" in text:
        return WorkbenchError(
            "out_of_memory",
            "There was not enough memory for this calculation.",
            "Your specimen and settings are kept. Choose a lower calculation quality or a smaller specimen.",
        )
    if "abTEM is not installed" in text or "could not be imported" in text:
        return WorkbenchError(
            "engine_unavailable",
            "The simulation engine could not start.",
            "Reinstall Electron Microscopy Workbench, then try again.",
        )
    if isinstance(exc, ValueError) and text:
        return WorkbenchError("invalid_input", text, "Check the specimen and settings.")
    return WorkbenchError(
        "unexpected",
        "Something went wrong and this was not completed.",
        "Your specimen and settings are kept. Try again; if it happens again, send the diagnostic log.",
    )
