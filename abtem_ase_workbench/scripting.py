"""Run a user's own Python script with full access to ASE and abTEM.

A script is ordinary Python. It can import anything that is installed with the
workbench, which includes all of ``ase`` and ``abtem``. Nothing here limits or
wraps those libraries. A few names are ready to use:

``atoms``      the open specimen, a normal ``ase.Atoms`` (a copy)
``view_axes``  the 3x3 view matrix: columns are screen right, screen up and beam
``request``    the current settings, a ``SimulationRequest``
``workbench``  a :class:`Session` to hand results back

    import abtem
    run = workbench.native(request)            # native abTEM objects for these settings
    wave = run.wave.multislice(run.potential).compute()
    workbench.show("Exit wave phase", wave.phase(), quantity="rad")

A script runs only when somebody asks for it: ``emw --script FILE`` or
**Tools > Run a Python script**. Opening a specimen or project never runs one.
Scripts have the same rights as the person who starts them, so run only those
you trust.
"""

import hashlib
import json
from pathlib import Path
import runpy
import sys

import numpy as np

from .core.errors import WorkbenchError
from .core.models import SCRIPT_MODE, Channel, SimulationRequest, SimulationResult, SpecimenSnapshot


class Session:
    """Connects a running script with the window (or with a folder, without one)."""

    def __init__(self, request, folder, script=""):
        self.request, self.folder, self.script = request, Path(folder), script
        self._number = 0

    @property
    def atoms(self):
        return self.request.specimen.to_atoms()

    def native(self, request=None):
        """Native abTEM potential, wave or probe, and oriented atoms for a request."""
        from .core.engine import build_native

        return build_native(request or self.request)

    def simulate(self, request=None, **changes):
        """Run a normal simulation. ``changes`` replace fields of the request."""
        from .core.api import run_simulation

        request = request or self.request
        return run_simulation(request.with_changes(**changes) if changes else request)

    def show(self, name, data, spacing=None, unit=None, quantity="", orient=True):
        """Send a picture to the results list.

        ``data`` is an abTEM image or diffraction pattern, or a 2D array with
        ``spacing`` (pixel size) and ``unit`` (``"Å"`` or ``"1/Å"``). abTEM's arrays
        run x first; they are turned to match the specimen view. Give
        ``orient=False`` for an array whose row 0 is already the top.
        """
        from .backend import abtem_array_to_ase_screen, safe_normalize

        if hasattr(data, "compute"):
            data = data.compute()
        native = hasattr(data, "array") and hasattr(data, "sampling")
        array = np.asarray(data.array if native else data)
        if native:
            spacing = spacing or tuple(float(v) for v in data.sampling)
            unit = unit or ("1/Å" if hasattr(data, "angular_sampling") else "Å")
        if array.ndim != 2 or np.iscomplexobj(array) or not np.isfinite(array).all():
            raise ValueError(
                "show() needs one real 2D picture. Average or select from a series, and use "
                "abs, phase or intensity for a complex wave."
            )
        if spacing is None:
            raise ValueError("Give the pixel size as spacing=(right, up).")
        spacing = (float(spacing),) * 2 if np.ndim(spacing) == 0 else tuple(float(v) for v in spacing)
        array = (abtem_array_to_ase_screen(array) if native and orient else array).astype(np.float32)
        channel = Channel(str(name), array, spacing, unit or "Å", str(quantity))
        key = "reciprocal_sampling_inverse_angstrom" if channel.unit == "1/Å" else "actual_sampling_angstrom"
        source = Path(self.script)
        record = {
            "mode": SCRIPT_MODE,
            key: list(spacing),
            "script_name": source.name,
            "display_channel": channel.name,
            "script_sha256": hashlib.sha256(source.read_bytes()).hexdigest() if source.is_file() else None,
            "returned_array_shape": list(array.shape),
            **_versions(),
        }
        request = self.request.with_changes(mode=SCRIPT_MODE, label=str(name))
        self._store(SimulationResult(request, safe_normalize(array), record, channels=(channel,), channel=channel.name))

    def add(self, result):
        """Send a finished :class:`SimulationResult` to the results list."""
        self._store(result)

    def open_atoms(self, atoms, name="Structure from script"):
        """Offer a structure to the window, which asks before it replaces the specimen."""
        from .application.project_store import save_request

        snapshot = SpecimenSnapshot.from_atoms(atoms, source=name)
        save_request(self.request.with_changes(specimen=snapshot), self._next("structure", ".emwrun"))

    def _store(self, result):
        from .application.project_store import ProjectState, save_project

        save_project(ProjectState(result.request, [result]), self._next("result", ".emw"))

    def _next(self, kind, suffix):
        self._number += 1
        return self.folder / f"{kind}-{self._number:04d}{suffix}"


def returned_files(folder):
    """Completely written results and structures of a script, in order."""
    return sorted(path for kind in ("result", "structure") for path in Path(folder).glob(f"{kind}-[0-9]*.emw*"))


def _versions():
    from . import backend

    return {"abtem_version": backend.ABTEM_VERSION, "ase_version": backend.ASE_VERSION}


def run_script(script, request, folder):
    """Execute ``script`` in this process. Its own errors propagate unchanged."""
    script, folder = Path(script), Path(folder)
    if not script.is_file():
        raise WorkbenchError("missing_file", f"“{script.name}” does not exist.", "Choose another script.")
    folder.mkdir(parents=True, exist_ok=True)
    session = Session(request, folder, str(script))
    arguments, sys.argv = sys.argv, [str(script)]
    sys.path.insert(0, str(script.resolve().parent))
    try:
        runpy.run_path(
            str(script),
            run_name="__main__",
            init_globals={
                "atoms": session.atoms,
                "view_axes": np.array(request.view_axes),
                "request": request,
                "workbench": session,
            },
        )
    finally:
        sys.argv = arguments
        sys.path.pop(0)
    return session


def main(script, inputs, folder):
    """``emw --script``: ``inputs`` is a structure, a project, a saved run, or nothing."""
    from ase import Atoms
    from ase.io import read

    if inputs is None:
        request = SimulationRequest(SpecimenSnapshot.from_atoms(Atoms()), np.eye(3))
    elif Path(inputs).suffix.lower() == ".emwrun":
        from .application.project_store import load_request

        request = load_request(inputs)
    elif Path(inputs).suffix.lower() == ".emw":
        from .application.project_store import load_project

        request = load_project(inputs).setup
    else:
        request = SimulationRequest(SpecimenSnapshot.from_atoms(read(inputs), source=Path(inputs).name), np.eye(3))
    session = run_script(script, request, folder)
    made = [path.name for path in returned_files(session.folder)]
    print(json.dumps({"results": made, "folder": str(session.folder)}))
    return 0
