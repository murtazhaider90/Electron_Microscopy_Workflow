"""Measured data: import, calibration record and an explicit processing history.

Four kinds of numbers are kept apart by type, and nothing converts between them silently:

    MeasuredData     what the file holds: raw values in their own data type
    ProcessedData    a copy after named steps; ``history()`` lists every step with its parameters
    SimulatedData    raw simulation output with its unit, never scaled
    DisplayPicture   0 to 1 for the screen, with the limits that were used

Arrays are ``[row, column]`` with row 0 at the top and are read-only. Lengths are in Å, spatial
frequencies ``|g| = 1/d`` in 1/Å. Microscope formats need RosettaSciIO (GPL-3.0), an optional package:
``pip install "abtem-ase-tem-tool[microscopy]"``. TIFF, PNG, JPEG and NPY work without it.
"""

from __future__ import annotations

import gc
import hashlib
import importlib
import json
import math
import os
import re
from collections.abc import Callable, Mapping
from contextlib import contextmanager
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np

from ..core.errors import WorkbenchError
from ..core.models import _jsonable
from .experiment import PRINT_RESOLUTION_NM, ExperimentImage

MAX_FILE_BYTES = 8 * 1024**3
MAX_IMAGE_BYTES = 1024**3  # of the one image that is loaded, not of the file
BUILT_IN = (".tif", ".tiff", ".png", ".jpg", ".jpeg", ".npy")
_ROSETTA = {
    ".dm3": "digitalmicrograph",
    ".dm4": "digitalmicrograph",
    ".mrc": "mrc",
    ".mrcs": "mrc",
    ".emd": "emd",
    ".h5": "emd",
    ".hdf5": "emd",
    ".ser": "tia",
    ".emi": "tia",
    ".hspy": "hspy",
}
READABLE_FORMATS = BUILT_IN + tuple(_ROSETTA)
_LENGTHS = {"m": 1e10, "mm": 1e7, "um": 1e4, "µm": 1e4, "μm": 1e4, "nm": 10.0, "pm": 0.01, "å": 1.0, "a": 1.0}
_LENGTHS |= {"angstrom": 1.0, "ang": 1.0, "cm": 1e8, "micron": 1e4, "inch": 2.54e8}


def _read_only(array: Any) -> np.ndarray:
    out = np.array(array, copy=True)
    out.setflags(write=False)
    return out


# ------------------------------------------------------------------ records
@dataclass(frozen=True)
class Calibration:
    """Size of one pixel, (width, height). ``unit`` is ``Å``, ``1/Å`` or ``px`` (unknown).

    ``relative_uncertainty`` is one standard deviation as a fraction, ``None`` if nobody determined it.
    """

    pixel: tuple[float, float] = (1.0, 1.0)
    unit: str = "px"
    source: str = "unknown"  # from file | entered | measured | unknown
    relative_uncertainty: float | None = None

    def __post_init__(self) -> None:
        if self.unit not in ("Å", "1/Å", "px") or self.source not in ("from file", "entered", "measured", "unknown"):
            raise ValueError("Unknown unit or source of a calibration.")
        if not all(math.isfinite(v) and v > 0 for v in self.pixel):
            raise WorkbenchError("bad_calibration", "The pixel size must be greater than zero.")

    @property
    def known(self) -> bool:
        return self.unit != "px"


@dataclass(frozen=True)
class MicroscopeInfo:
    """What the file says about the microscope. ``None`` means that it does not say."""

    voltage_kv: float | None = None
    magnification: float | None = None
    camera_length_mm: float | None = None
    convergence_mrad: float | None = None
    dose_per_angstrom2: float | None = None
    exposure_s: float | None = None
    microscope: str | None = None
    detector: str | None = None


@dataclass(frozen=True)
class ProcessingStep:
    name: str
    parameters: Mapping[str, Any] = field(default_factory=dict)

    def __str__(self) -> str:
        return f"{self.name}({', '.join(f'{k}={v}' for k, v in self.parameters.items())})"


@dataclass(frozen=True, eq=False)
class MeasuredData:
    """One image exactly as stored: ``array`` keeps the values and the data type of the file."""

    array: np.ndarray
    calibration: Calibration = Calibration()
    microscope: MicroscopeInfo = MicroscopeInfo()
    path: str = ""
    file_sha256: str = ""
    reader: str = ""
    frame: int = 0
    frames: int = 1
    notes: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if np.ndim(self.array) != 2 or min(np.shape(self.array)) < 2:
            raise WorkbenchError("bad_image", "This is not a two-dimensional image.", "Choose another file or frame.")
        object.__setattr__(self, "array", _read_only(self.array))

    def with_calibration(self, calibration: Calibration) -> MeasuredData:
        """Same values, other pixel size. The values are never resampled by this."""
        return replace(self, calibration=calibration)

    def process(self) -> ProcessedData:
        """Start a processing chain: a 64-bit copy with an empty history."""
        return ProcessedData(np.asarray(self.array, float), self.calibration, self)

    def record(self) -> dict[str, Any]:
        """JSON-safe description of where these numbers came from."""
        return {
            "kind": "raw measured data",
            "file": Path(self.path).name,
            "file_sha256": self.file_sha256,
            "values_sha256": hashlib.sha256(self.array.tobytes()).hexdigest(),
            "data_type": str(self.array.dtype),
            "shape": list(self.array.shape),
            "frame": self.frame,
            "frames": self.frames,
            "reader": self.reader,
            "calibration": _jsonable(vars(self.calibration)),
            "microscope": _jsonable(vars(self.microscope)),
            "notes": list(self.notes),
        }

    def to_experiment_image(self) -> ExperimentImage:
        """For the comparison window, which works in nm, or 1/nm for a pattern, with square pixels."""
        width, height = self.calibration.pixel
        pixel = None
        notes = self.notes
        if self.calibration.known and abs(width - height) <= 1e-3 * width:
            pixel = width * (10.0 if self.calibration.unit == "1/Å" else 0.1)
        elif self.calibration.known:
            notes += ("The pixels are not square, so their size must be entered by hand.",)
        source = {"measured": "entered"}.get(self.calibration.source, self.calibration.source) if pixel else "unknown"
        exact = np.float64 if self.array.dtype.kind in "iu" and self.array.dtype.itemsize > 2 else np.float32
        array = np.asarray(self.array, np.float64 if self.array.dtype == np.float64 else exact)
        return ExperimentImage(array, self.path, pixel, source, notes)


@dataclass(frozen=True, eq=False)
class ProcessedData:
    """Measured values after an ordered list of steps. Every step makes a new object."""

    array: np.ndarray
    calibration: Calibration
    source: MeasuredData
    steps: tuple[ProcessingStep, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "array", _read_only(np.asarray(self.array, float)))

    def apply(
        self, name: str, array: np.ndarray, calibration: Calibration | None = None, **parameters: Any
    ) -> ProcessedData:
        """The result of one step, with the step added to the history."""
        step = ProcessingStep(name, {k: _jsonable(v) for k, v in parameters.items()})
        return ProcessedData(array, calibration or self.calibration, self.source, (*self.steps, step))

    def crop(self, row: int, column: int, rows: int, columns: int) -> ProcessedData:
        """Cut out ``rows`` by ``columns`` pixels, with the first pixel at (row, column)."""
        height, width = self.array.shape
        if not (0 <= row < row + rows <= height and 0 <= column < column + columns <= width):
            raise WorkbenchError("bad_crop", "The chosen area does not lie inside the image.")
        cut = self.array[row : row + rows, column : column + columns]
        return self.apply("crop", cut, row=row, column=column, rows=rows, columns=columns)

    def bin(self, factor: int) -> ProcessedData:
        """Mean of ``factor`` by ``factor`` pixels. Incomplete blocks at the right and bottom are left out."""
        rows, columns = (n // factor if factor >= 1 else 0 for n in self.array.shape)
        if min(rows, columns) < 2:
            raise WorkbenchError("bad_binning", "Binning by this factor leaves no image.")
        blocks = self.array[: rows * factor, : columns * factor].reshape(rows, factor, columns, factor)
        width, height = self.calibration.pixel
        pixel = (width * factor, height * factor)
        return self.apply("bin", blocks.mean(axis=(1, 3)), replace(self.calibration, pixel=pixel), factor=factor)

    def history(self) -> str:
        """Every step in order, one per line, starting with the file."""
        name = Path(self.source.path).name or "array"
        lines = [f"0. {name}, frame {self.source.frame}, {self.source.array.dtype}, raw values"]
        return "\n".join(lines + [f"{i}. {step}" for i, step in enumerate(self.steps, 1)])

    def record(self) -> dict[str, Any]:
        return {
            "kind": "processed measured data",
            "source": self.source.record(),
            "steps": [{"name": s.name, "parameters": _jsonable(dict(s.parameters))} for s in self.steps],
            "calibration": _jsonable(vars(self.calibration)),
        }


@dataclass(frozen=True, eq=False)
class SimulatedData:
    """One raw channel of a simulation with its unit."""

    array: np.ndarray
    calibration: Calibration
    quantity: str
    label: str = ""
    provenance: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        object.__setattr__(self, "array", _read_only(self.array))

    @classmethod
    def from_result(cls, result: Any, channel: str | None = None) -> SimulatedData:
        """``channel`` is a name from ``result.channels``; the first one by default."""
        from .export import result_record

        if not result.channels:
            raise WorkbenchError(
                "no_raw_data", "This result was made by version 2.0, which kept no raw data.", "Run it again."
            )
        item = result.named(channel) if channel else result.channels[0]
        calibration = Calibration((float(item.spacing[0]), float(item.spacing[1])), item.unit, "from file")
        return cls(item.array, calibration, item.quantity, item.name, result_record(result))

    def record(self) -> dict[str, Any]:
        return {
            "kind": "raw simulation output",
            "channel": self.label,
            "quantity": self.quantity,
            "calibration": _jsonable(vars(self.calibration)),
            "simulation": _jsonable(dict(self.provenance)),
        }


Data = MeasuredData | ProcessedData | SimulatedData


@dataclass(frozen=True, eq=False)
class DisplayPicture:
    """Values 0 to 1 for a screen or a figure. Not for measuring: see ``record()`` for the limits used."""

    array: np.ndarray
    low: float
    high: float
    scale: str
    source: Data

    def record(self) -> dict[str, Any]:
        display = {"black": self.low, "white": self.high, "scale": self.scale}
        return {"kind": "display-normalised picture", "display": display, "source": self.source.record()}


def display_picture(data: Data, low: float, high: float, scale: str = "linear") -> DisplayPicture:
    """Map ``low..high`` to 0..1. ``scale`` is ``linear``, ``square root`` or ``logarithmic``.

    A logarithmic display needs ``low`` above zero; smaller values are drawn at ``low``.
    """
    transforms: dict[str, Callable[[Any], Any]] = {"linear": np.asarray, "square root": np.sqrt, "logarithmic": np.log}
    if scale not in transforms or not (math.isfinite(low) and math.isfinite(high) and high > low):
        raise WorkbenchError("bad_display", "The white level must be above the black level.")
    if (scale == "logarithmic" and low <= 0) or (scale == "square root" and low < 0):
        raise WorkbenchError("bad_display", "This brightness scale needs a black level above zero.")
    f = transforms[scale]
    values = f(np.clip(np.asarray(data.array, float), low, high))
    return DisplayPicture(_read_only((values - f(low)) / (f(high) - f(low))), low, high, scale, data)


# ------------------------------------------------------------------ reading
def _too_large(name: str) -> WorkbenchError:
    return WorkbenchError(
        "image_too_large", f"“{name}” is too large to open.", "Crop or bin the image first, or raise the limit."
    )


def _damaged(name: str) -> WorkbenchError:
    return WorkbenchError(
        "bad_image", f"“{name}” could not be read.", "The file may be damaged or use an unusual variant of its format."
    )


def calibration_from_unit(
    scale: Any, unit: Any, voltage_kv: float | None = None, source: str = "from file"
) -> Calibration | None:
    """Translate (height, width) scales and a unit text. ``None`` if they carry no usable size.

    Angles (mrad, rad) become 1/Å with the wavelength, which needs the voltage.
    """
    try:
        values = [abs(float(v)) for v in scale]
    except (TypeError, ValueError):
        return None
    text = str(unit or "").strip().lower().replace("_", "").replace(" ", "").replace("å", "å")
    text = re.sub(r"^\[(.*)\]$", r"\1", text)
    match = re.fullmatch(r"1/(.+)|(.+?)(?:\^?-1|⁻¹)", text)
    factor, name = None, "Å"
    if match and (match[1] or match[2]).strip("()") in _LENGTHS:
        factor, name = 1 / _LENGTHS[(match[1] or match[2]).strip("()")], "1/Å"
    elif text in _LENGTHS:
        factor = _LENGTHS[text]
        if max(values, default=0) * factor >= PRINT_RESOLUTION_NM * 10:
            return None  # a printer setting or a wrong unit, not a magnification
    elif text in ("mrad", "rad") and voltage_kv:
        from ..core.engine import electron_wavelength

        factor, name = (1e-3 if text == "mrad" else 1.0) / electron_wavelength(voltage_kv), "1/Å"
    if factor is None or len(values) != 2 or not all(math.isfinite(v) and v > 0 for v in values):
        return None
    return Calibration((values[1] * factor, values[0] * factor), name, source)


def _find(tree: Any, *endings: str) -> Any:
    """First non-empty value whose path ends with one of ``endings`` (lower case), in order of the endings."""
    found: dict[str, Any] = {}

    def walk(node: Any, path: str, depth: int) -> None:
        if depth > 12:
            return
        if isinstance(node, Mapping):
            for key, value in node.items():
                walk(value, f"{path}/{str(key).lower()}", depth + 1)
            return
        for ending in endings:
            if path.endswith("/" + ending) and ending not in found and np.size(node) == 1 and str(node).strip():
                found[ending] = node

    walk(tree, "", 0)
    return next((found[e] for e in endings if e in found), None)


def _number(value: Any, factor: float = 1.0) -> float | None:
    """A positive finite number; zero is how instruments write "not set"."""
    try:
        number = float(re.sub(r"[^0-9eE+.\-].*$", "", str(value).strip())) * factor
    except (TypeError, ValueError):
        return None
    return float(f"{number:.12g}") if math.isfinite(number) and number > 0 else None


def _microscope(metadata: Any, original: Any) -> MicroscopeInfo:
    trees = {"m": metadata, "o": original}
    volts = _find(
        trees,
        "microscope info/voltage",
        "optics/accelerationvoltage",
        "microscopeconditions/acceleratingvoltage",
        "microscope/acceleratingvoltage",
        "microscope/high tension",
        "microscope/voltage",
    )
    voltage = _number(volts, 1e-3) or _number(_find(trees, "tem/beam_energy", "high tension_kv"))
    metres = _find(
        trees, "optics/cameralength", "camera length_m", "microscope/camera length [m]", "microscope/camera length"
    )
    convergence = _find(trees, "optics/beamconvergence", "microscope/convergence angle")
    text = _find(
        trees,
        "instrument/instrumentclass",
        "microscope info/microscope",
        "experimentaldescription/microscope",
        "microscope/microscope []",
        "microscope/name",
        "tem/microscope",
        "microscope info/name",
    )
    text = text.decode("utf-8", "replace") if isinstance(text, bytes) else text
    detector = _find(
        trees, "databar/device name", "binaryresult/detector", "superscan/channelname", "temp-tags/detector"
    )
    return MicroscopeInfo(
        voltage_kv=voltage,
        magnification=_number(
            _find(
                trees,
                "microscope info/indicated magnification",
                "magnification_x",
                "microscope/magnification",
                "tem/magnification",
            )
        ),
        camera_length_mm=_number(metres, 1e3)
        or _number(_find(trees, "microscope info/stem camera length", "tem/camera_length")),
        convergence_mrad=_number(convergence, 1e3),
        exposure_s=_number(_find(trees, "databar/exposure time (s)", "camera/exposure")),
        microscope=str(text) if text is not None else None,
        detector=str(detector) if detector is not None else None,
    )


def _tiff_calibration(image: Any, tags: Mapping[int, Any]) -> tuple[Calibration | None, MicroscopeInfo, str]:
    """Pixel size from, in order, FEI/Thermo tags, ImageJ description, TIFF resolution."""
    fei = tags.get(34682) or tags.get(34680)
    if fei:
        text = fei.decode("latin-1") if isinstance(fei, bytes) else str(fei)
        values = dict(re.findall(r"^\s*([A-Za-z0-9]+)\s*=\s*([^\r\n]*)", text, re.MULTILINE))
        sizes = [_number(values.get("PixelHeight")), _number(values.get("PixelWidth"))]
        volts = _number(values.get("HV"), 1e-3)
        info = MicroscopeInfo(voltage_kv=volts, detector=values.get("Name") or None)
        return (calibration_from_unit(sizes, "m") if all(sizes) else None), info, "FEI metadata"
    try:
        resolution = [float(tags[283]), float(tags[282])]  # pixels per unit, (vertical, horizontal)
        scale = [1 / v for v in resolution]
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return None, MicroscopeInfo(), ""
    description = str(tags.get(270, ""))
    if description.startswith("ImageJ="):
        unit = re.search(r"^unit=(.*)$", description, re.MULTILINE)
        text = unit[1].strip() if unit else ""
        text = re.sub(r"\\u([0-9a-fA-F]{4})", lambda m: chr(int(m[1], 16)), text)
        return calibration_from_unit(scale, text), MicroscopeInfo(), "ImageJ metadata"
    unit = {2: "inch", 3: "cm"}.get(tags.get(296, 2))
    return calibration_from_unit(scale, unit), MicroscopeInfo(), "TIFF resolution"


def _load_pillow(path: Path, frame: int | None, limit: int):
    from PIL import Image, ImageOps, UnidentifiedImageError

    notes = []
    try:
        with Image.open(path) as image:
            frames = getattr(image, "n_frames", 1)
            if not 0 <= (frame or 0) < frames:
                raise WorkbenchError("bad_frame", f"“{path.name}” has {frames} images.", "Choose another one.")
            image.seek(frame or 0)
            if image.width * image.height * 8 > limit:
                raise _too_large(path.name)
            tags = dict(getattr(image, "tag_v2", {}))
            calibration, info, origin = _tiff_calibration(image, tags) if tags else (None, MicroscopeInfo(), "")
            image.load()
            turned = ImageOps.exif_transpose(image)
            if turned.size != image.size and calibration:
                calibration = replace(calibration, pixel=calibration.pixel[::-1])
            if image.mode in ("P", "PA", "CMYK", "YCbCr", "LAB", "HSV", "RGBA", "RGBX", "RGBa"):
                turned = turned.convert("RGB")
            elif image.mode in ("1", "LA", "La"):
                turned = turned.convert("L")
            data = np.asarray(turned)
    except (WorkbenchError, FileNotFoundError):
        raise
    except Image.DecompressionBombError as exc:
        raise _too_large(path.name) from exc
    except (UnidentifiedImageError, OSError, ValueError, SyntaxError, TypeError, KeyError, EOFError) as exc:
        raise _damaged(path.name) from exc
    # Pillow widens some integer types; give back the type of the file, without changing a value.
    bits, kind = tags.get(258, (0,)), tags.get(339, (1,))
    bits, kind = (v[0] if isinstance(v, tuple) else v for v in (bits, kind))
    if data.dtype.kind == "i" and kind == 1 and bits == 32:
        data = data.view(np.uint32)
    elif data.dtype.kind == "i" and kind == 2 and bits in (8, 16):
        data = data.astype(f"i{bits // 8}")
    if data.ndim == 3:
        data = data[..., :3] @ np.array([0.299, 0.587, 0.114])
        notes.append("Colour was converted to brightness, so these are not the values of the file.")
    if path.suffix.lower() in (".jpg", ".jpeg"):
        notes.append("JPEG changes pixel values when it compresses. Use the original file for measurements.")
    if origin and calibration:
        notes.append(f"Pixel size taken from the {origin}.")
    return data, frame or 0, frames, calibration, info, notes, "built in (Pillow)"


def _choose_frame(shape: tuple[int, ...], frame: int | None, name: str) -> tuple[int, int]:
    frames = math.prod(shape[:-2])
    if not 0 <= (frame or 0) < frames:
        raise WorkbenchError("bad_frame", f"“{name}” has {frames} images.", "Choose another one.")
    return frame or 0, frames


def _load_npy(path: Path, frame: int | None, limit: int):
    try:
        # The header is parsed and compared with the file size here; pickled objects are refused.
        stack = np.load(path, mmap_mode="r", allow_pickle=False)
    except (OSError, ValueError, EOFError, SyntaxError, TypeError, OverflowError) as exc:
        raise _damaged(path.name) from exc
    if not isinstance(stack, np.ndarray) or stack.ndim < 2 or stack.dtype.kind not in "biuf":
        raise WorkbenchError("bad_image", f"“{path.name}” does not contain an image of real numbers.")
    chosen, frames = _choose_frame(stack.shape, frame, path.name)
    if math.prod(stack.shape[-2:]) * 8 > limit:
        raise _too_large(path.name)
    data = np.array(stack[np.unravel_index(chosen, stack.shape[:-2])])
    return data, chosen, frames, None, MicroscopeInfo(), [], "built in (NumPy)"


def _rosetta(suffix: str, name: str):
    try:
        return importlib.import_module(f"rsciio.{_ROSETTA[suffix]}")
    except ImportError as exc:
        raise WorkbenchError(
            "microscopy_package_missing",
            f"Opening {suffix[1:].upper()} files needs the package RosettaSciIO, which is not installed.",
            "Install it with: pip install rosettasciio h5py. Or export a TIFF image from your microscope software.",
        ) from exc


@contextmanager
def _hdf5_closed_afterwards(path: Path):
    """RosettaSciIO keeps HDF5 files open when it reads lazily. On Windows, nobody could then move or replace them."""
    try:
        h5py = importlib.import_module("h5py")
    except ImportError:  # other formats do not need it
        yield
        return

    def opened() -> dict[int, Any]:
        found = h5py.h5f.get_obj_ids(h5py.h5f.OBJ_ALL, h5py.h5f.OBJ_FILE)
        return {item.id: item for item in found if Path(os.fsdecode(item.name)) == path}

    before = opened()
    try:
        yield
    finally:
        for number, item in opened().items():
            if number not in before:
                h5py.File(item).close()
        gc.collect()  # some readers leave the file to a cycle of references


def _load_rosetta(path: Path, frame: int | None, limit: int, dataset: int | None):
    reader = _rosetta(path.suffix.lower(), path.name)
    with _hdf5_closed_afterwards(path):
        return _read_rosetta(reader, path, frame, limit, dataset)


def _read_rosetta(reader, path: Path, frame: int | None, limit: int, dataset: int | None):
    try:
        items = reader.file_reader(str(path), lazy=True)  # headers only; sizes are known before any pixel is read
        images = [d for d in items if len(d["data"].shape) >= 2 and d["data"].dtype.kind in "biuf"]
        images = [d for d in images if sum(n > 1 for n in d["data"].shape) >= 2]
    except WorkbenchError:
        raise
    except Exception as exc:  # third-party parsers fail in many ways on a damaged file
        raise _damaged(path.name) from exc
    if not images:
        raise WorkbenchError("bad_image", f"“{path.name}” contains no image.", "It may hold spectra only.")
    if not 0 <= (dataset or 0) < len(images):
        raise WorkbenchError("bad_frame", f"“{path.name}” has {len(images)} data sets.", "Choose another one.")
    item = images[dataset or 0]
    lazy, axes = item["data"], item["axes"]
    keep = [i for i, n in enumerate(lazy.shape) if n > 1]
    lazy, axes = lazy.reshape(tuple(lazy.shape[i] for i in keep)), [axes[i] for i in keep]
    chosen, frames = _choose_frame(lazy.shape, frame, path.name)
    if math.prod(lazy.shape[-2:]) * 8 > limit:
        raise _too_large(path.name)
    try:
        data = np.asarray(lazy[tuple(int(i) for i in np.unravel_index(chosen, lazy.shape[:-2]))])
    except Exception as exc:
        raise _damaged(path.name) from exc
    metadata, original = item.get("metadata", {}), item.get("original_metadata", {})
    info = _microscope(metadata, original)
    units = [str(a.get("units")) for a in axes[-2:]]
    calibration = None
    if units[0] == units[1]:
        calibration = calibration_from_unit([a.get("scale") for a in axes[-2:]], units[0], info.voltage_kv)
    notes = []
    if calibration is None and any(u not in ("None", "", "<undefined>") for u in units):
        notes.append(f"The pixel size in the file could not be used (unit {units[1]}).")
    if len(images) > 1:
        titles = [str(d.get("metadata", {}).get("General", {}).get("title", "")) for d in images]
        notes.append(f"Data set {dataset or 0} of {len(images)} is used: {', '.join(t or 'untitled' for t in titles)}.")
    version = importlib.import_module("rsciio").__version__
    return data, chosen, frames, calibration, info, notes, f"RosettaSciIO {version} ({_ROSETTA[path.suffix.lower()]})"


def load_measured(
    path: str | Path,
    frame: int | None = None,
    dataset: int | None = None,
    max_image_bytes: int = MAX_IMAGE_BYTES,
) -> MeasuredData:
    """Read one image of a file without changing a value.

    ``frame`` counts through a stack (all leading axes, last one fastest). If it is not given, the
    first image is used and a note says so. ``dataset`` selects one of several images in a file.
    Invalid pixels (NaN) stay in the data and are mentioned in ``notes``.
    """
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix not in READABLE_FORMATS:
        raise WorkbenchError(
            "unsupported_image",
            f"“{path.name}” is not a supported image type.",
            "Open a TIFF, DM3, DM4, MRC or EMD file.",
        )
    if not path.is_file():
        raise WorkbenchError("missing_file", f"“{path.name}” does not exist.", "Choose another file.")
    if path.stat().st_size > MAX_FILE_BYTES:
        raise _too_large(path.name)
    if suffix == ".npy":
        loaded = _load_npy(path, frame, max_image_bytes)
    elif suffix in BUILT_IN:
        loaded = _load_pillow(path, frame, max_image_bytes)
    else:
        loaded = _load_rosetta(path, frame, max_image_bytes, dataset)
    data, chosen, frames, calibration, info, notes, reader = loaded
    if frames > 1 and frame is None:
        notes.append(f"Only the first of {frames} images in the file is used.")
    if data.dtype.kind == "f":
        invalid = int(np.count_nonzero(~np.isfinite(data)))
        if invalid == data.size:
            raise WorkbenchError("bad_image", f"“{path.name}” contains no valid pixel values.", "Choose another file.")
        if invalid:
            notes.append(f"{invalid} pixels have no valid value and are left out of every measurement.")
    with path.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
    return MeasuredData(
        data.astype(data.dtype.newbyteorder("=")),
        calibration or Calibration(),
        info,
        str(path),
        checksum,
        reader,
        chosen,
        frames,
        tuple(notes),
    )


def provenance_text(data: Data | DisplayPicture) -> str:
    """The complete record as JSON text, as stored in exported files."""
    return json.dumps(data.record(), ensure_ascii=False, allow_nan=False)
