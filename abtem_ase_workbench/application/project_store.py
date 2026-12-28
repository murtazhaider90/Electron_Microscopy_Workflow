"""Versioned ``.emw`` project and ``.emwrun`` request archives.

An archive is an ordinary ZIP of JSON plus ``.npy`` arrays. Everything in it is
treated as untrusted: arrays are parsed without pickling, so opening a file can
never run code, nothing is unpacked to disk, every declared size is compared
with the bytes that are there and with the free memory before anything is
allocated, and names, types and shapes are checked before use. Any fault ends
in one readable :class:`WorkbenchError`.

Arrays are stored losslessly; the exact float64 view matrix round-trips bit for
bit. Large raw arrays are stored uncompressed, so ``load_project(lazy=True)``
can leave them in the file and read parts on demand (:class:`StoredArray`).
Writes go to a temporary file and replace the destination only when complete.
"""

import json
import logging
import math
import os
import struct
import sys
import tempfile
import threading
import time
import types
import typing
import weakref
import zipfile
import zlib
from dataclasses import MISSING, dataclass, field
from pathlib import Path
from typing import Any, ClassVar

import numpy as np

from ..core.errors import WorkbenchError
from ..core.models import (
    Channel,
    Detector,
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    OccupancySettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SimulationResult,
    SpecimenSnapshot,
    TemSettings,
    ThermalSettings,
)
from ..core.specimen_tools import fixed_mask

log = logging.getLogger(__name__)

PROJECT_SCHEMA = 2  # 2 adds raw channels and arrays; 1 is still read
MAX_MEMBERS = 100_000  # a sweep of 500 results has a few thousand
MAX_JSON_BYTES = 256 * 1024**2  # a million atoms with stored forces need about 100 MB
JSON_MEMORY_FACTOR = 10  # Python objects per byte of JSON text, a cautious estimate
SPARE_BYTES = 256 * 1024**2  # memory that is left for the program itself
SUSPICIOUS_RATIO = 100  # real pictures barely compress
LAZY_MIN_BYTES = 16 * 1024**2  # raw arrays from this size on are stored uncompressed
CHUNK_BYTES = 8 * 1024**2
MAX_ATOMIC_NUMBER = 118


@dataclass
class ProjectState:
    """What a project remembers. ``setup`` is the current editable request."""

    setup: SimulationRequest
    results: list = field(default_factory=list)
    ui: dict = field(default_factory=dict)  # presentation only; never affects physics


def available_memory():
    """Bytes that can be allocated now without swapping, or ``None`` if unknown."""
    try:
        import psutil  # comes with abTEM (dask.distributed)

        return int(psutil.virtual_memory().available)
    except Exception:  # noqa: BLE001  not installed, or an unusual system
        return None


def _size_text(count):
    return f"{count / 1024**3:.1f} GB" if count >= 0.1 * 1024**3 else f"{math.ceil(count / 1024**2)} MB"


def require_memory(count, name):
    free = available_memory()
    if free is not None and count > max(free - SPARE_BYTES, free / 2):
        raise WorkbenchError(
            "too_large",
            f"“{name}” needs about {_size_text(count)} of memory, and {_size_text(free)} is free.",
            "Close other programs or results, or open it on a computer with more memory.",
        )


def _all_finite(array):
    """``np.isfinite(array).all()`` without a mask as large as the array."""
    flat = array.ravel(order="K")
    step = max(1, CHUNK_BYTES // max(1, array.itemsize))
    return all(np.isfinite(flat[i : i + step]).all() for i in range(0, flat.size, step))


# -- arrays that stay in the file ---------------------------------------------
class _Source:
    """An open project file. Its handle is kept, so the data cannot disappear while in use."""

    known: ClassVar = weakref.WeakSet()

    def __init__(self, path):
        self.path = Path(path).resolve()
        self.stream = open(path, "rb")  # noqa: SIM115  closed by the finalizer
        self.lock = threading.Lock()
        self._finalizer = weakref.finalize(self, self.stream.close)
        self.known.add(self)

    def close(self):
        self._finalizer()

    @classmethod
    def release(cls, path):
        """Windows cannot replace a file that is open, so let go of it first."""
        for source in list(cls.known):
            if source.path == path:
                source.close()


class StoredArray:
    """A read-only array that is still in its project file.

    ``a[...]`` reads only the selected part and returns an ordinary NumPy array,
    ``np.asarray(a)`` reads everything. ``shape``, ``dtype``, ``ndim``, ``size``,
    ``nbytes`` and ``len`` cost nothing.
    """

    def __init__(self, source, offset, shape, dtype, fortran, header_bytes, crc):
        self._source, self._offset, self._fortran = source, offset, fortran
        self._header_bytes, self._crc = header_bytes, crc
        self.shape, self.dtype = shape, dtype

    ndim = property(lambda self: len(self.shape))
    size = property(lambda self: math.prod(self.shape))
    nbytes = property(lambda self: self.size * self.dtype.itemsize)

    def __len__(self):
        return self.shape[0]

    def __reduce__(self):  # another process gets the numbers, not the open file
        return np.asarray, (np.asarray(self),)

    def __repr__(self):
        return f"StoredArray(shape={self.shape}, dtype={self.dtype}, file={self._source.path.name!r})"

    def _read(self, index):
        try:
            # The map lives only for this call; a lasting one would block saving on Windows.
            with self._source.lock:
                mapped = np.memmap(
                    self._source.stream,
                    self.dtype,
                    "r",
                    self._offset + self._header_bytes,
                    self.shape,
                    "F" if self._fortran else "C",
                )
            return np.array(mapped[index])
        except (ValueError, OSError) as exc:  # closed, cut short, or on a drive that is gone
            raise WorkbenchError(
                "file_changed",
                f"The raw data in “{self._source.path.name}” can no longer be read.",
                "The project file was changed or removed. Open the project again.",
            ) from exc

    def __getitem__(self, index):
        out = self._read(index)
        if not _all_finite(out):
            raise _damaged(self._source.path, "raw data holds values that are not finite")
        return out

    def __array__(self, dtype=None, copy=None):
        if copy is False:
            raise ValueError("A stored array must be read into memory.")
        require_memory(self.nbytes, "This raw data")
        out = self[...]
        return out if dtype is None else out.astype(dtype, copy=False)

    def chunks(self):
        """The stored bytes, header included, checked against the recorded CRC at the end."""
        left, position, crc = self._header_bytes + self.nbytes, self._offset, 0
        while left:
            try:
                with self._source.lock:
                    self._source.stream.seek(position)
                    data = self._source.stream.read(min(left, CHUNK_BYTES))
            except (ValueError, OSError):
                data = b""
            if not data:
                break
            crc = zlib.crc32(data, crc)
            position, left = position + len(data), left - len(data)
            yield data
        if left or crc != self._crc:
            raise _damaged(self._source.path, "raw data does not match its checksum")


# -- writing --------------------------------------------------------------------
class _Writer:
    def __init__(self, archive):
        self.archive, self.specimens = archive, {}
        self.stored = []  # (StoredArray, member name): read from the new file after saving

    def json(self, name, value):
        self.archive.writestr(name, json.dumps(value, indent=1, allow_nan=False))

    def array(self, name, array: Any):
        lazy = isinstance(array, StoredArray)
        array = array if lazy else np.asarray(array)
        if array.dtype.hasobject:
            raise ValueError("Python objects cannot be stored in a project.")
        info = zipfile.ZipInfo(name, time.localtime()[:6])
        info.external_attr = 0o600 << 16
        # Raw simulation data hardly compresses, and only uncompressed data can be read in parts.
        info.compress_type = zipfile.ZIP_STORED if array.nbytes >= LAZY_MIN_BYTES else zipfile.ZIP_DEFLATED
        with self.archive.open(info, "w", force_zip64=array.nbytes >= 2**31 - 2**16) as stream:
            if lazy:
                for data in array.chunks():
                    stream.write(data)
                self.stored.append((array, name))
            else:
                np.lib.format.write_array(stream, array, allow_pickle=False)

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
        if sys.platform == "win32":
            _Source.release(path.resolve())
        try:
            os.replace(temporary, path)
        except OSError:
            _reopen([stored for stored, _name in writer.stored])
            raise
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise
    if writer.stored:
        _move_to(path, writer.stored)
    return path


def _reopen(arrays):
    """The old file is still in place after a failed save; read from it again."""
    for array in arrays:
        if array._source.stream.closed:
            array._source = _Source(array._source.path)


def _move_to(path, stored):
    """Let the arrays read from the file that was just written, at their new places."""
    source = _Source(path)
    with zipfile.ZipFile(source.stream) as archive:
        for array, name in stored:
            array._offset, array._source = _data_offset(source, archive.getinfo(name)), source


# -- reading --------------------------------------------------------------------
def _damaged(path, detail=""):
    return WorkbenchError(
        "bad_file",
        f"“{Path(path).name}” could not be opened.",
        "The file may be damaged or not a Workbench file." + (f" Reason: {detail}." if detail else ""),
    )


class _Invalid(ValueError):
    """What is wrong with the content, in words for :func:`_damaged`."""


def _check(condition, message):
    if not condition:
        raise _Invalid(message)


def _finite_float(text):
    value = float(text)
    _check(math.isfinite(value), "a number is too large")
    return value


def _no_constant(name):
    raise _Invalid(f"{name} is not a valid number")


def _entry(data, key, kind, where, default: Any = MISSING) -> Any:
    """``data[key]`` after a type check; ``where`` names the place in the message."""
    if key not in data:
        _check(default is not MISSING, f"{where} has no “{key}”")
        return default
    value = data[key]
    valid = isinstance(value, kind) and not (isinstance(value, bool) and kind in (int, float, (int, float)))
    _check(valid, f"“{key}” in {where} has the wrong type")
    return value


def _data_offset(source, member):
    """Where the bytes of an uncompressed member begin."""
    with source.lock:
        source.stream.seek(member.header_offset)
        header = source.stream.read(30)
        end = source.stream.seek(0, os.SEEK_END)
    _check(len(header) == 30 and header[:4] == b"PK\x03\x04", f"“{member.filename}” is not in the file")
    offset = member.header_offset + 30 + sum(struct.unpack("<HH", header[26:30]))
    _check(offset + member.file_size <= end, f"“{member.filename}” is cut short")
    return offset


class _Reader:
    def __init__(self, archive, source=None):
        self.archive, self.source, self.specimens = archive, source, {}
        self.members, self._used = {}, set()
        entries = archive.infolist()
        _check(len(entries) <= MAX_MEMBERS, "it has too many entries")
        for member in entries:
            name = member.filename
            parts = name.rstrip("/").split("/")
            _check(
                name not in self.members and not {"", ".", ".."} & set(parts) and not set(name) & set("\\:\0"),
                f"entry name “{name[:60]}” is repeated or not allowed",
            )
            _check(not member.flag_bits & 0x1, "it is encrypted")
            _check(
                member.compress_type in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED), "its compression is not supported"
            )
            _check(
                member.compress_type != zipfile.ZIP_STORED or member.file_size == member.compress_size,
                f"the size of “{name[:60]}” is contradictory",
            )
            self.members[name] = member

    def member(self, name):
        _check(isinstance(name, str) and name in self.members, f"“{str(name)[:60]}” is missing")
        # Otherwise a small file could fill the memory by naming one array many times.
        _check(name not in self._used, f"“{name[:60]}” is used twice")
        self._used.add(name)
        return self.members[name]

    def check_memory(self):
        """Refuse before the first allocation what cannot fit, and what looks made to fill the memory."""
        entries = [member for member in self.members.values() if not self._stays_in_file(member)]
        needed, packed = sum(m.file_size for m in entries), sum(m.compress_size for m in entries)
        plenty = (available_memory() or 4 * 1024**3) / 4
        _check(needed <= max(plenty, SUSPICIOUS_RATIO * packed), "its content is implausibly large for its size")
        require_memory(needed, Path(self.archive.filename or "This project").name)

    def json(self, name):
        member = self.member(name)
        _check(member.file_size <= MAX_JSON_BYTES, f"“{name}” is too large")
        require_memory(member.file_size * JSON_MEMORY_FACTOR, name)
        data = json.loads(self.archive.read(member), parse_float=_finite_float, parse_constant=_no_constant)
        _check(isinstance(data, dict), f"“{name}” is not a dictionary")
        return data

    def _stays_in_file(self, member):
        return (
            self.source is not None
            and member.compress_type == zipfile.ZIP_STORED
            and member.file_size >= LAZY_MIN_BYTES
            and "-raw" in member.filename
        )

    def _header(self, stream, member):
        """Shape, order, type and header length, compared with the size of the member."""
        version = np.lib.format.read_magic(stream)
        _check(version in ((1, 0), (2, 0)), f"“{member.filename}” has an unknown array version")
        read = np.lib.format.read_array_header_1_0 if version == (1, 0) else np.lib.format.read_array_header_2_0
        shape, fortran, dtype = read(stream)
        _check(dtype.names is None and dtype.subdtype is None and dtype.kind in "biufcSU", "an array has no plain type")
        _check(all(type(n) is int and n >= 0 for n in shape), "an array has an impossible shape")
        length = stream.tell()
        _check(
            math.prod(shape) * dtype.itemsize == member.file_size - length,
            f"“{member.filename}” does not have the size it declares",
        )
        return shape, fortran, dtype, length

    def array(self, name, lazy=False) -> Any:
        member = self.member(name)
        with self.archive.open(member) as stream:
            shape, fortran, dtype, length = self._header(stream, member)
            if lazy and self._stays_in_file(member):
                offset = _data_offset(self.source, member)
                return StoredArray(self.source, offset, shape, dtype, fortran, length, member.CRC)
            out = np.empty(shape, dtype, "F" if fortran else "C")
            if out.nbytes:
                target = memoryview(out.reshape(-1, order="A").view("u1"))
                position = 0
                while position < len(target):
                    count = stream.readinto(target[position : position + CHUNK_BYTES])
                    _check(count, f"“{name}” is cut short")
                    position += count
            stream.read(1)  # reaching the end compares the checksum
        return out

    def specimen(self, folder):
        _check(isinstance(folder, str), "a specimen reference is not text")
        if folder not in self.specimens:
            header = self.json(f"{folder}/specimen.json")
            names = _entry(header, "arrays", list, "the specimen")
            _check(
                all(isinstance(n, str) for n in names) and len(set(names)) == len(names), "array names are not valid"
            )
            _check({"numbers", "positions"} <= set(names), "the specimen has no atoms")
            arrays = {name: self.array(f"{folder}/array{i}.npy") for i, name in enumerate(names)}
            cell = self.array(f"{folder}/cell.npy")
            _check_specimen(arrays, cell)
            for value in (*arrays.values(), cell):
                value.setflags(write=False)
            pbc = _entry(header, "pbc", list, "the specimen")
            _check(len(pbc) == 3 and all(isinstance(p, (bool, int)) for p in pbc), "the boundaries are not valid")
            snapshot = SpecimenSnapshot(
                arrays=arrays,
                cell=cell,
                pbc=tuple(bool(p) for p in pbc),
                info=_entry(header, "info", dict, "the specimen"),
                source=_entry(header, "source", str, "the specimen"),
                revision=_entry(header, "revision", int, "the specimen"),
                extras=_entry(header, "extras", dict, "the specimen", {}),
            )
            try:  # constraints and stored results must fit the atoms
                fixed_mask(snapshot.to_atoms())
            except Exception as exc:
                raise _Invalid("stored specimen data is inconsistent") from exc
            self.specimens[folder] = snapshot
        return self.specimens[folder]

    def request(self, data):
        _check(isinstance(data, dict), "a simulation request is not a dictionary")
        request = _entry(data, "request", dict, "a run")
        _check_request(request)
        return SimulationRequest.from_dict(request, self.specimen(_entry(data, "specimen", str, "a run")))


def _check_specimen(arrays, cell):
    numbers, positions = arrays["numbers"], arrays["positions"]
    _check(numbers.ndim == 1 and numbers.dtype.kind in "iu", "the elements are not whole numbers")
    _check(not len(numbers) or 0 <= numbers.min() <= numbers.max() <= MAX_ATOMIC_NUMBER, "an element does not exist")
    _check(positions.shape == (len(numbers), 3) and positions.dtype.kind == "f", "the positions do not fit the atoms")
    _check(cell.shape == (3, 3) and cell.dtype.kind == "f", "the cell is not a 3×3 matrix")
    _check(_all_finite(positions) and _all_finite(cell), "the positions or the cell are not finite")
    for name, value in arrays.items():
        _check(value.ndim >= 1 and len(value) == len(numbers), f"“{name[:60]}” does not have one entry for each atom")


def _matches(value, kind):
    """Whether a JSON value fits the annotation of a settings field."""
    if kind is object or kind is typing.Any:
        return True
    if isinstance(kind, types.UnionType) or typing.get_origin(kind) is typing.Union:
        return any(_matches(value, option) for option in typing.get_args(kind))
    if kind in (int, float):
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    if kind is tuple or typing.get_origin(kind) is tuple:
        return isinstance(value, list)
    if kind is types.NoneType:
        return value is None
    if typing.get_origin(kind) is dict:
        name, content = typing.get_args(kind)
        return isinstance(value, dict) and all(_matches(k, name) and _matches(v, content) for k, v in value.items())
    return isinstance(value, typing.get_origin(kind) or kind)


def _check_settings(kind, data, where):
    _check(isinstance(data, dict), f"{where} is not a dictionary")
    known = typing.get_type_hints(kind)
    for name, value in data.items():
        _check(name in known, f"{where} has an unknown setting “{name[:60]}”")
        _check(_matches(value, known[name]), f"{where}.{name} has the wrong type")


def _numbers(value, count):
    return isinstance(value, list) and len(value) == count and all(_matches(v, float) for v in value)


def _check_request(data):
    for name, kind, required in (
        ("microscope", MicroscopeSettings, True),
        ("numerics", NumericalSettings, True),
        ("tem", TemSettings, True),
        ("diffraction", DiffractionSettings, True),
        ("thermal", ThermalSettings, False),
        ("occupancy", OccupancySettings, False),
        ("probe", ProbeSettings, False),
        ("scan", ScanSettings, False),
    ):
        if required or name in data:
            _check(name in data, f"the request has no “{name}”")
            _check_settings(kind, data[name], name)
    vibration = data.get("thermal", {}).get("rms_displacement_angstrom", 0.0)
    amounts = vibration.values() if isinstance(vibration, dict) else [vibration]
    _check(all(_matches(v, float) for v in amounts), "thermal.rms_displacement_angstrom has the wrong type")
    _check(_numbers(data.get("probe", {}).get("position_angstrom", [0, 0]), 2), "the probe position is not valid")
    scan = data.get("scan", {})
    region = scan.get("region_angstrom")
    _check(region is None or _numbers(region, 4), "the scan region is not valid")
    for detector in scan.get("detectors", []):
        _check_settings(Detector, detector, "a detector")
    axes = _entry(data, "view_axes", list, "the request")
    _check(len(axes) == 3 and all(_numbers(row, 3) for row in axes), "view_axes is not a 3×3 matrix")
    for name in ("mode", "purpose", "request_id"):
        _entry(data, name, str, "the request")
    _entry(data, "label", str, "the request", "")
    _entry(data, "provenance", dict, "the request", {})
    _entry(data, "specimen", dict, "the request", {})
    _check(_matches(data.get("thickness_step_angstrom"), float | None), "thickness_step_angstrom has the wrong type")


def _read(path, kind, build, lazy=False):
    try:
        source = _Source(path)
        try:
            with zipfile.ZipFile(source.stream) as archive:
                reader = _Reader(archive, source if lazy else None)
                manifest = reader.json("manifest.json")
                _check(manifest.get("format") == kind, "it holds something else")
                schema = _entry(manifest, "schema", int, "the manifest", 0)
                if schema > PROJECT_SCHEMA:
                    raise WorkbenchError(
                        "newer_version",
                        "This file was saved by a newer version.",
                        "Update Electron Microscopy Workbench and open it again.",
                    )
                reader.check_memory()
                return build(reader, manifest)
        finally:
            if not lazy:
                source.close()
    except WorkbenchError:
        raise
    except FileNotFoundError as exc:
        raise WorkbenchError("missing_file", f"“{Path(path).name}” no longer exists.", "Choose another file.") from exc
    except PermissionError as exc:
        raise WorkbenchError(
            "no_permission", f"“{Path(path).name}” cannot be read.", "Check that you have permission to open it."
        ) from exc
    except MemoryError as exc:
        raise WorkbenchError(
            "too_large", f"There is not enough memory to open “{Path(path).name}”.", "Close other programs or results."
        ) from exc
    except _Invalid as exc:
        raise _damaged(path, str(exc)) from exc
    except Exception as exc:
        # The parsers of ZIP, JSON and NumPy raise many types for damaged input, for example
        # zlib.error, RecursionError, struct.error and NotImplementedError. None is a program error here.
        log.info("Could not read %s", path, exc_info=True)
        raise _damaged(path) from exc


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


def _read_image(reader, name):
    out = reader.array(name)
    _check(out.ndim == 2 and out.size and out.dtype.kind == "f" and _all_finite(out), "a picture is not a 2D array")
    return out


def _read_channels(reader, item):
    out = []
    for entry in _entry(item, "channels", list, "a result", []):
        _check(isinstance(entry, dict), "a channel is not a dictionary")
        spacing = entry.get("spacing")
        _check(_numbers(spacing, 2) and min(spacing) > 0, "a stored calibration is not valid")
        text = [_entry(entry, key, str, "a channel") for key in ("name", "unit", "quantity")]
        picture = _read_image(reader, _entry(entry, "file", str, "a channel"))
        out.append(Channel(text[0], picture, tuple(float(v) for v in spacing), *text[1:]))
    return tuple(out)


def _read_raw(reader, item, lazy):
    out = {}
    for name, file in _entry(item, "arrays", dict, "a result", {}).items():
        array = reader.array(file, lazy)
        _check(array.dtype.kind in "fc", "stored raw data is not numeric")
        _check(isinstance(array, StoredArray) or _all_finite(array), "stored raw data is not finite")
        out[name] = array
    return out


def _read_result(reader, item, lazy):
    _check(isinstance(item, dict), "a result is not a dictionary")
    channels = _read_channels(reader, item)
    shown = _entry(item, "channel", str, "a result", "")
    _check(not shown or shown in [c.name for c in channels], "a stored channel does not exist")
    result = SimulationResult(
        request=reader.request(item),
        image=_read_image(reader, _entry(item, "image", str, "a result")),
        metadata=_entry(item, "metadata", dict, "a result"),
        started=_entry(item, "started", str, "a result"),
        elapsed_seconds=_entry(item, "elapsed_seconds", (int, float), "a result"),
        channels=channels,
        arrays=_read_raw(reader, item, lazy),
        channel=shown,
    )
    try:
        size = result.pixel_size
    except (TypeError, ValueError, KeyError, IndexError) as exc:
        raise _Invalid("a stored calibration is not valid") from exc
    _check(size is None or (all(map(math.isfinite, size)) and min(size) > 0), "a stored calibration is not valid")
    return result


def load_project(path, lazy=False):
    """Read a project. Raises :class:`WorkbenchError` for any file that is not a sound one.

    With ``lazy=True``, large raw arrays stay in the file as :class:`StoredArray` objects,
    so a project with gigabytes of 4D data opens at once. The file is kept open meanwhile.
    """

    def build(reader, manifest):
        ui = _entry(manifest, "ui", dict, "the manifest", {})
        _entry(ui, "results", dict, "the display settings", {})
        results = _entry(manifest, "results", list, "the manifest")
        setup = reader.request(_entry(manifest, "setup", dict, "the manifest"))
        return ProjectState(setup, [_read_result(reader, item, lazy) for item in results], ui)

    return _read(path, "emw-project", build, lazy)


def save_request(request, path):
    return _write(path, "emw-request", lambda writer: {"setup": writer.request(request)})


def load_request(path):
    return _read(
        path, "emw-request", lambda reader, manifest: reader.request(_entry(manifest, "setup", dict, "the manifest"))
    )
