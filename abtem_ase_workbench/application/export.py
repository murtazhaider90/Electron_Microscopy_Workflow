"""Save finished runs and self-contained replay bundles."""
import json
from pathlib import Path

import ase.io
import numpy as np

from ..backend import apply_view_rotation, save_gray_png

REPLAY_SCRIPT = '''"""Repeat this simulation. Needs: pip install ase abtem, and abtem_ase_workbench."""
from pathlib import Path
from abtem_ase_workbench.application.project_store import load_request
from abtem_ase_workbench.application.export import save_result
from abtem_ase_workbench.core.api import run_simulation

if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    result = run_simulation(load_request(here / "request.emwrun"))
    print("Saved", save_result(result, here / "replayed.png"))
'''


def result_record(result):
    """Authoritative JSON record: the captured request plus engine metadata."""
    return {"request": result.request.to_dict(), "engine_metadata": result.metadata,
            "started_utc": result.started, "elapsed_seconds": result.elapsed_seconds}


def save_result(result, path):
    """Write the normalised grayscale PNG and its JSON record next to it."""
    path = Path(path).with_suffix(".png")
    save_gray_png(result.image, str(path))
    path.with_suffix(".json").write_text(
        json.dumps(result_record(result), indent=2, allow_nan=False), encoding="utf-8")
    return path


def save_oriented_specimen(request, path):
    """Write the specimen already rotated into the beam frame (beam along +z)."""
    atoms = apply_view_rotation(request.specimen.to_atoms(), request.view_axes)
    atoms.info["already_oriented"] = True
    atoms.info.pop("specimen_view_axes", None)
    lattice = atoms.info.get("crystal_cell_angstrom")  # kept by finite cuts; turn it too
    if lattice is not None:
        atoms.info["crystal_cell_angstrom"] = (np.asarray(lattice, float) @ request.view_axes).tolist()
    ase.io.write(str(path), atoms)
    return Path(path)


def export_replay_bundle(result, folder):
    """Folder with the image, record, exact inputs and a script that repeats the run."""
    from .project_store import save_request
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    save_result(result, folder / "result.png")
    save_request(result.request, folder / "request.emwrun")
    save_oriented_specimen(result.request, folder / "oriented_specimen.extxyz")
    (folder / "replay.py").write_text(REPLAY_SCRIPT, encoding="utf-8")
    return folder
