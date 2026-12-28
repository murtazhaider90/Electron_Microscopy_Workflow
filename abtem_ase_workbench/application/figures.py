"""Figures for publication and lossless files of numbers, both with their complete provenance.

``save_figure``  one picture with scale bar and colour bar, in millimetres, as PNG, TIFF, PDF or SVG
``save_numbers`` the unscaled array as NPZ, 32-bit TIFF, or HyperSpy's ``.hspy`` (HDF5) and ``.zspy`` (Zarr)

Both accept every kind of data of :mod:`.measured`. A figure says in its record how brightness was
mapped; a file of numbers holds what was measured, processed or simulated, never what was displayed.
"""

from __future__ import annotations

import importlib
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from .. import __version__
from ..core.errors import WorkbenchError
from .experiment import format_length, nice_length
from .measured import Data, DisplayPicture, SimulatedData, display_picture

FIGURE_FORMATS = (".png", ".tif", ".tiff", ".pdf", ".svg")
NUMBER_FORMATS = (".npz", ".tif", ".tiff", ".hspy", ".zspy")
MM_PER_INCH = 25.4
_SCALE_FUNCTIONS = {"linear": lambda v: v, "square root": np.sqrt, "logarithmic": np.log}


@dataclass(frozen=True)
class FigureStyle:
    """``width_mm`` is the width of the whole figure: 85 mm is about one column, 170 mm a page."""

    width_mm: float = 85.0
    dpi: int = 600
    colour_map: str = "gray"
    scale_bar: bool = True
    scale_bar_length: float | None = None  # Å or 1/Å; a round length is chosen without it
    colour_bar: bool = True
    title: str = ""
    font_size_pt: float = 8.0


def _provenance(data: Data | DisplayPicture, **extra: Any) -> dict[str, Any]:
    software = {"name": "Electron Microscopy Workbench", "version": __version__}
    return {**data.record(), **extra, "software": software}


def _value_label(data: Data) -> str:
    if isinstance(data, SimulatedData):
        return data.quantity
    return "measured value" if not getattr(data, "steps", ()) else "processed measured value"


def save_figure(picture: DisplayPicture, path: str | Path, style: FigureStyle = FigureStyle()) -> Path:
    """Draw one picture. Its pixels are placed without interpolation; text stays text in PDF and SVG.

    The provenance goes into the file (all formats) and into a ``.json`` file next to it.
    """
    import matplotlib
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    path = Path(path)
    if path.suffix.lower() not in FIGURE_FORMATS:
        raise WorkbenchError(
            "bad_format", f"Figures cannot be saved as {path.suffix or 'this type'}.", "Use PDF or PNG."
        )
    if not (20 <= style.width_mm <= 1000 and 50 <= style.dpi <= 2400):
        raise WorkbenchError("bad_figure", "Use a width of 20 to 1000 mm and 50 to 2400 dots per inch.")
    calibration = picture.source.calibration
    rows, columns = picture.array.shape
    extent = (0, columns * calibration.pixel[0], 0, rows * calibration.pixel[1])
    pad, bar, title = 1.0, 15.0 if style.colour_bar else 0.0, (style.font_size_pt * 0.6 if style.title else 0.0)
    image_width = style.width_mm - 2 * pad - bar
    image_height = image_width * extent[3] / extent[1]
    height_mm = image_height + 2 * pad + title
    if not 1 <= image_height <= 2000:
        raise WorkbenchError("bad_figure", "This picture is too long and narrow for a figure.")
    settings: dict[Any, Any] = {
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "font.size": style.font_size_pt,
        "svg.hashsalt": "emw",
    }
    record = _provenance(picture, figure=vars(style) | {"height_mm": height_mm})
    text = json.dumps(record, ensure_ascii=False, allow_nan=False)
    with matplotlib.rc_context(settings):
        figure = Figure(figsize=(style.width_mm / MM_PER_INCH, height_mm / MM_PER_INCH), dpi=style.dpi)
        FigureCanvasAgg(figure)
        box = (pad / style.width_mm, pad / height_mm, image_width / style.width_mm, image_height / height_mm)
        axes = figure.add_axes(box)
        shown = axes.imshow(
            picture.array, cmap=style.colour_map, vmin=0, vmax=1, extent=extent, interpolation="none", aspect="equal"
        )
        axes.set_axis_off()
        if style.title:
            axes.set_title(style.title, fontsize=style.font_size_pt, pad=2)
        if style.scale_bar and calibration.known:
            _draw_scale_bar(axes, extent, calibration.unit, style)
        if style.colour_bar:
            place = figure.add_axes(((pad + image_width + 1.5) / style.width_mm, box[1], 2.5 / style.width_mm, box[3]))
            scale = figure.colorbar(shown, cax=place)
            f, (low, high) = _SCALE_FUNCTIONS[picture.scale], (picture.low, picture.high)
            values = np.array([low, (low + high) / 2, high])
            if picture.scale == "logarithmic":
                values[1] = math.sqrt(low * high)
            scale.set_ticks((f(values) - f(low)) / (f(high) - f(low)), labels=[f"{v:.3g}" for v in values])
            scale.ax.tick_params(labelsize=style.font_size_pt * 0.8, length=2, pad=1)
            place.set_ylabel(_value_label(picture.source), fontsize=style.font_size_pt * 0.8, labelpad=1)
        suffix = path.suffix.lower()
        options: dict[str, Any] = {}
        if suffix == ".pdf":
            options["metadata"] = {"Subject": text, "CreationDate": None}
        elif suffix == ".svg":
            options["metadata"] = {"Description": text, "Date": None}
        elif suffix == ".png":
            options["metadata"] = {"Description": text}
        else:
            # TIFF text is ASCII, so other characters are written as JSON escapes.
            options["pil_kwargs"] = {"description": json.dumps(record, allow_nan=False), "compression": "tiff_deflate"}
        figure.savefig(path, dpi=style.dpi, **options)
    path.with_name(path.name + ".json").write_text(json.dumps(record, indent=2, ensure_ascii=False), encoding="utf-8")
    return path


def _draw_scale_bar(axes, extent, unit: str, style: FigureStyle) -> None:
    from matplotlib.patches import Rectangle

    length = style.scale_bar_length or nice_length(0.3 * extent[1])
    if not 0 < length <= 0.95 * extent[1]:
        raise WorkbenchError("bad_figure", "The scale bar is longer than the picture.", "Choose a shorter one.")
    left, bottom, thick = 0.04 * extent[1], 0.04 * extent[3], 0.012 * extent[1]
    # The label gets a dark ground instead of an outline: outlined letters would be saved as shapes, not as text.
    axes.add_patch(Rectangle((left, bottom), length, thick, facecolor="white", edgecolor="black", linewidth=0.4))
    axes.text(
        left + length / 2,
        bottom + 2.2 * thick,
        format_length(length, unit),
        color="white",
        ha="center",
        va="bottom",
        fontsize=style.font_size_pt,
        bbox={"boxstyle": "square,pad=0.1", "facecolor": "black", "edgecolor": "none", "alpha": 0.6},
    )


# ------------------------------------------------------------------ numbers
def _optional(name: str, format_name: str):
    try:
        return importlib.import_module(name)
    except ImportError as exc:
        raise WorkbenchError(
            f"{name}_missing",
            f"Saving {format_name} files needs the package {name}, which is not installed.",
            f"Install it with: pip install {name}. NPZ and TIFF work without it.",
        ) from exc


def _write_hyperspy(group, array: np.ndarray, data: Data, record: dict, create) -> None:
    """HyperSpy's file layout, version 3.3: Experiments/<title> with data, axes and metadata."""
    title = getattr(data, "label", "") or Path(getattr(getattr(data, "source", data), "path", "") or "image").stem
    title = title.replace("/", "-")
    group.attrs["file_format"], group.attrs["file_format_version"] = "HyperSpy", "3.3"
    signal = group.create_group("Experiments").create_group(title)
    signal.attrs["package"], signal.attrs["package_version"] = "", ""
    create(signal, "data", array)
    calibration = data.calibration
    unit = {"Å": "Å", "1/Å": "1/Å", "px": "px"}[calibration.unit]
    for index, (name, scale) in enumerate((("y", calibration.pixel[1]), ("x", calibration.pixel[0]))):
        axis = signal.create_group(f"axis-{index}")
        about = {"_type": "UniformDataAxis", "name": name, "size": array.shape[index], "scale": float(scale)}
        for key, value in {**about, "offset": 0.0, "units": unit, "navigate": False, "is_binned": False}.items():
            axis.attrs[key] = value
    metadata = signal.create_group("metadata")
    general = metadata.create_group("General")
    general.attrs["title"], general.attrs["notes"] = title, "Written by Electron Microscopy Workbench"
    metadata.create_group("Signal").attrs["signal_type"] = ""
    signal.create_group("original_metadata").attrs["provenance_json"] = json.dumps(record, allow_nan=False)
    for name in ("learning_results", "attributes"):
        signal.create_group(name)


def save_numbers(data: Data, path: str | Path) -> Path:
    """Write the values without scaling them. 64-bit values become 32-bit in TIFF, and only there.

    NPZ holds ``data`` and ``record`` (JSON text). ``.hspy`` needs h5py, ``.zspy`` uses the Zarr package
    that abTEM brings; both open in HyperSpy and RosettaSciIO. An existing file is replaced.
    """
    if isinstance(data, DisplayPicture):
        raise WorkbenchError(
            "display_values", "A display picture holds brightness, not data.", "Save the measured or simulated data."
        )
    path, array = Path(path), np.asarray(data.array)
    suffix, record = path.suffix.lower(), _provenance(data)
    if suffix == ".npz":
        np.savez_compressed(path, data=array, record=json.dumps(record, ensure_ascii=False, allow_nan=False))
    elif suffix in (".tif", ".tiff"):
        from PIL import Image

        unit = {"Å": "Angstrom", "1/Å": "1/Angstrom", "px": "pixel"}[data.calibration.unit]
        record["stored_data_type"] = "float32"
        note = f"ImageJ=1.53\nunit={unit}\nprovenance={json.dumps(record, allow_nan=False)}\n"
        width, height = data.calibration.pixel
        Image.fromarray(array.astype(np.float32)).save(
            path, description=note, x_resolution=1 / width, y_resolution=1 / height
        )
    elif suffix == ".hspy":
        h5py = _optional("h5py", "HDF5")
        with h5py.File(path, "w") as file:
            _write_hyperspy(file, array, data, record, lambda g, n, a: g.create_dataset(n, data=a, compression="gzip"))
    elif suffix == ".zspy":
        zarr = _optional("zarr", "Zarr")
        root = zarr.open_group(str(path), mode="w", zarr_format=2)
        _write_hyperspy(root, array, data, record, lambda g, n, a: g.create_array(n, data=a))
    else:
        raise WorkbenchError(
            "bad_format", f"Numbers cannot be saved as {path.suffix or 'this type'}.", "Use NPZ, TIFF, HSPY or ZSPY."
        )
    return path


def picture_for(
    data: Data, low: float | None = None, high: float | None = None, scale: str = "linear"
) -> DisplayPicture:
    """A display picture from the smallest to the largest value, or between the given limits."""
    valid = np.asarray(data.array, float)
    valid = valid[np.isfinite(valid)]
    low = float(valid.min()) if low is None else low
    high = float(valid.max()) if high is None else high
    return display_picture(data, low, high, scale)
