"""Versioned ``.emw`` project and ``.emwrun`` request archives.

An archive is a ZIP of JSON plus ``.npy`` arrays loaded with pickling disabled,
so opening a file can never run code.  Arrays are stored losslessly; the exact
float64 view matrix round-trips bit for bit.  Writes go to a temporary file and
replace the destination only when complete.
"""

from dataclasses import dataclass, field
import io
import json
import os
from pathlib import Path
import tempfile
import zipfile

import numpy as np

from ..core.errors import WorkbenchError
from ..core.models import Channel, SimulationRequest, SimulationResult, SpecimenSnapshot
from ..core.specimen_tools import fixed_mask

PROJECT_SCHEMA = 2  # 2 adds raw channels and arrays; 1 is still read
MAX_TOTAL_BYTES = 16 * 1024**3
SUSPICIOUS_BYTES, SUSPICIOUS_RATIO = 256 * 1024**2, 100  # real images barely compress


@dataclass
class ProjectState:
    """What a project remembers. ``setup`` is the current editable request."""

    setup: SimulationRequest
    results: list = field(default_factory=list)
    ui: dict = field(default_factory=dict)  # presentation only; never affects physics


class _Writer:
    def __init__(self, archive):
        self.archive, self.specimens = archive, {}

    def json(self, name, value):
        self.archive.writestr(name, json.dumps(value, indent=1, allow_nan=False))

    def array(self, name, array):
        buffer = io.BytesIO()
        np.save(buffer, np.asarray(array), allow_pickle=False)
        self.archive.writestr(name, buffer.getvalue())

    def specimen(self, snapshot):
        """Store each distinct specimen once; results usually share one."""
        key = (snapshot.content_key, snapshot.source, snapshot.revision)
        if key not in self.specimens:
            folder = f"specimens/{len(self.specimens)}"
            self.specimens[key] = folder
            names = sorted(snapshot.arrays)
            self.json(
                f"{folder}/specimen.json",
                {
                    "pbc": list(snapshot.pbc),
                    "info": snapshot.info,
                    "source": snapshot.source,
                    "revision": snapshot.revision,
                    "arrays": names,
                    **({"extras": snapshot.extras} if snapshot.extras else {}),
                },
            )
            self.array(f"{folder}/cell.npy", snapshot.cell)
            for number, name in enumerate(names):
                self.array(f"{folder}/array{number}.npy", snapshot.arrays[name])
        return self.specimens[key]

    def request(self, request):
        return {"specimen": self.specimen(request.specimen), "request": request.to_dict()}


class _Reader:
    def __init__(self, archive):
        self.archive, self.specimens = archive, {}

    def read(self, name):
        return self.archive.read(name)

    def json(self, name):
        return json.loads(self.read(name))

    def array(self, name):
        return np.load(io.BytesIO(self.read(name)), allow_pickle=False)

    def specimen(self, folder):
        if folder not in self.specimens:
            header = self.json(f"{folder}/specimen.json")
            arrays = {name: self.array(f"{folder}/array{i}.npy") for i, name in enumerate(header["arrays"])}
            for value in arrays.values():
                value.setflags(write=False)
            cell = self.array(f"{folder}/cell.npy")
            cell.setflags(write=False)
            snapshot = SpecimenSnapshot(
                arrays=arrays,
                cell=cell,
                pbc=tuple(header["pbc"]),
                info=header["info"],
                source=header["source"],
                revision=header["revision"],
                extras=header.get("extras", {}),
            )
            try:  # constraints and stored results must fit the atoms
                fixed_mask(snapshot.to_atoms())
            except Exception as exc:
                raise ValueError("stored specimen data is inconsistent") from exc
            self.specimens[folder] = snapshot
        return self.specimens[folder]

    def request(self, data):
        return SimulationRequest.from_dict(data["request"], self.specimen(data["specimen"]))


def _write(path, kind, fill):
    path = Path(path)
    umask = os.umask(0)
    os.umask(umask)
    mode = path.stat().st_mode & 0o777 if path.exists() else 0o666 & ~umask
    handle, temporary = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(handle, "wb") as stream, zipfile.ZipFile(stream, "w", zipfile.ZIP_DEFLATED) as archive:
            writer = _Writer(archive)
            manifest = fill(writer)
            writer.json("manifest.json", {"format": kind, "schema": PROJECT_SCHEMA, **manifest})
        os.chmod(temporary, mode)  # mkstemp makes files private to the user
        os.replace(temporary, path)
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise
    return path


def _read(path, kind, build):
    damaged = WorkbenchError(
        "bad_file", f"“{Path(path).name}” could not be opened.", "The file may be damaged or not a Workbench file."
    )
    try:
        with zipfile.ZipFile(path) as archive:
            members = archive.infolist()
            total, packed = (sum(getattr(m, key) for m in members) for key in ("file_size", "compress_size"))
            if total > MAX_TOTAL_BYTES or (total > SUSPICIOUS_BYTES and total > SUSPICIOUS_RATIO * packed):
                raise damaged
            reader = _Reader(archive)
            manifest = reader.json("manifest.json")
            if manifest.get("format") != kind:
                raise damaged
            if manifest.get("schema", 0) > PROJECT_SCHEMA:
                raise WorkbenchError(
                    "newer_version",
                    "This file was saved by a newer version.",
                    "Update Electron Microscopy Workbench and open it again.",
                )
            return build(reader, manifest)
    except WorkbenchError:
        raise
    except FileNotFoundError as exc:
        raise WorkbenchError("missing_file", f"“{Path(path).name}” no longer exists.", "Choose another file.") from exc
    except (zipfile.BadZipFile, KeyError, ValueError, TypeError, OSError, EOFError) as exc:
        raise damaged from exc


def _write_channels(writer, stem, result):
    entries = []
    for number, channel in enumerate(result.channels):
        name = f"{stem}-channel{number}.npy"
        writer.array(name, channel.array)
        entries.append(
            {
                "name": channel.name,
                "file": name,
                "spacing": list(channel.spacing),
                "unit": channel.unit,
                "quantity": channel.quantity,
            }
        )
    return entries


def _write_arrays(writer, stem, result):
    entries = {}
    for number, (name, array) in enumerate(result.arrays.items()):
        entries[name] = f"{stem}-raw{number}.npy"
        writer.array(entries[name], array)
    return entries


def save_project(state, path):
    """Write a project atomically; an existing file survives a failed save."""

    def fill(writer):
        results = []
        for number, result in enumerate(state.results):
            writer.array(f"results/{number}.npy", result.image)
            results.append(
                {
                    **writer.request(result.request),
                    "image": f"results/{number}.npy",
                    "metadata": result.metadata,
                    "started": result.started,
                    "elapsed_seconds": result.elapsed_seconds,
                    "channel": result.channel,
                    "channels": _write_channels(writer, f"results/{number}", result),
                    "arrays": _write_arrays(writer, f"results/{number}", result),
                }
            )
        return {"setup": writer.request(state.setup), "results": results, "ui": state.ui}

    return _write(path, "emw-project", fill)


def load_project(path):
    def image(reader, item):
        out = reader.array(item["image"])
        if out.ndim != 2 or not out.size or out.dtype.kind != "f" or not np.isfinite(out).all():
            raise ValueError("stored image is not a finite 2D array")
        if not isinstance(item["metadata"], dict):
            raise ValueError("stored metadata is not a dictionary")
        return out

    def channels(reader, item):
        out = []
        for entry in item.get("channels", []):
            data = image(reader, {"image": entry["file"], "metadata": {}})
            spacing = tuple(float(v) for v in entry["spacing"])
            if len(spacing) != 2 or not all(np.isfinite(spacing)) or min(spacing) <= 0:
                raise ValueError("stored calibration is not valid")
            out.append(Channel(str(entry["name"]), data, spacing, str(entry["unit"]), str(entry["quantity"])))
        if item.get("channel") and item["channel"] not in [c.name for c in out]:
            raise ValueError("stored channel does not exist")
        return tuple(out)

    def arrays(reader, item):
        out = {str(name): reader.array(file) for name, file in item.get("arrays", {}).items()}
        if any(a.dtype.kind not in "fc" or not np.isfinite(a).all() for a in out.values()):
            raise ValueError("stored raw data is not numeric")
        return out

    def build(reader, manifest):
        ui = manifest.get("ui", {})
        if not isinstance(ui, dict) or not isinstance(ui.get("results", {}), dict):
            raise ValueError("stored display settings are not a dictionary")
        results = [
            SimulationResult(
                request=reader.request(item),
                image=image(reader, item),
                metadata=item["metadata"],
                started=item["started"],
                elapsed_seconds=item["elapsed_seconds"],
                channels=channels(reader, item),
                arrays=arrays(reader, item),
                channel=item.get("channel", ""),
            )
            for item in manifest["results"]
        ]
        return ProjectState(reader.request(manifest["setup"]), results, ui)

    return _read(path, "emw-project", build)


def save_request(request, path):
    return _write(path, "emw-request", lambda writer: {"setup": writer.request(request)})


def load_request(path):
    return _read(path, "emw-request", lambda reader, manifest: reader.request(manifest["setup"]))
