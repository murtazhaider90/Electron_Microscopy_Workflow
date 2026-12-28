"""Save finished runs and self-contained replay bundles."""

import json
from pathlib import Path

import ase.io
import numpy as np

from ..backend import apply_view_rotation, save_gray_png
from ..core.errors import WorkbenchError
from ..core.specimen_tools import carry_constraints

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
    record = {
        "request": result.request.to_dict(),
        "engine_metadata": result.metadata,
        "started_utc": result.started,
        "elapsed_seconds": result.elapsed_seconds,
    }
    if result.channel:
        channel = result.named(result.channel)
        record["picture"] = {
            "channel": channel.name,
            "quantity": channel.quantity,
            "black": float(np.min(channel.array)),
            "white": float(np.max(channel.array)),
            "pixel_size": list(channel.spacing),
            "unit": channel.unit,
        }
    return record


def _file_word(text):
    return "".join(c if c.isalnum() or c in "-." else "_" for c in text).strip("_") or "channel"


def save_raw(result, path):
    """Write unscaled numbers with units for analysis elsewhere.

    ``NAME.npz`` holds every channel and raw array, plus ``record``, a JSON text
    with units, calibration and all settings. Each channel is also written as a
    32-bit TIFF, ``NAME-CHANNEL.tif``, which ImageJ and DigitalMicrograph open.
    Row 0 is the top of the picture. Returns the written paths.
    """
    from PIL import Image

    if not result.channels:
        raise WorkbenchError(
            "no_raw_data",
            "This result was made by version 2.0, which kept no raw data.",
            "Run it again to get the numbers.",
        )
    path = Path(path).with_suffix(".npz")
    record = result_record(result)
    record["channels"] = [
        {"key": f"channel_{i}", "name": c.name, "quantity": c.quantity, "unit": c.unit, "pixel_size": list(c.spacing)}
        for i, c in enumerate(result.channels)
    ]
    record["arrays"] = {
        name: {"shape": list(a.shape), "axes": result.metadata.get("data_axes")} for name, a in result.arrays.items()
    }
    contents = {f"channel_{i}": c.array for i, c in enumerate(result.channels)}
    np.savez_compressed(path, record=json.dumps(record, allow_nan=False), **contents, **result.arrays)
    written = [path]
    for channel in result.channels:
        target = path.with_name(f"{path.stem}-{_file_word(channel.name)}.tif")
        # TIFF resolution is pixels per centimetre; ImageJ reads the unit from the description.
        note = f"ImageJ=1.53\nunit={'1/Angstrom' if channel.unit == '1/Å' else 'Angstrom'}\n"
        Image.fromarray(np.asarray(channel.array, np.float32)).save(
            target, description=note, x_resolution=1 / channel.spacing[0], y_resolution=1 / channel.spacing[1]
        )
        written.append(target)
    return written


def save_result(result, path):
    """Write the normalised grayscale PNG and its JSON record next to it."""
    path = Path(path).with_suffix(".png")
    save_gray_png(result.image, str(path))
    path.with_suffix(".json").write_text(json.dumps(result_record(result), indent=2, allow_nan=False), encoding="utf-8")
    return path


def save_oriented_specimen(request, path):
    """Write the specimen already rotated into the beam frame (beam along +z)."""
    source = request.specimen.to_atoms()
    atoms = carry_constraints(source, apply_view_rotation(source, request.view_axes), request.view_axes)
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
