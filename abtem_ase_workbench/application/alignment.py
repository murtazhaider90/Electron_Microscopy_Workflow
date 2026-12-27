"""Finding the position of an experimental image over a simulation, instead of moving it by hand."""

import math
from dataclasses import replace

import numpy as np
from scipy import ndimage

from ..core.errors import WorkbenchError
from .experiment import Alignment, image_centre, resample_to_frame
from .registration import register

MODELS = {"Shift only": "translation", "Shift and turn": "rigid", "Shift, turn and pixel size": "similarity"}


def find_alignment(
    experiment: np.ndarray,
    simulation: np.ndarray,
    start: Alignment,
    pixel_size: tuple[float, float],
    experiment_pixel: float,
    model: str = "translation",
    anchor: tuple[float, float] | None = None,
) -> tuple[Alignment, float, dict]:
    """Best :class:`Alignment` near ``start``, the experiment's pixel size, and a record of the fit.

    ``model`` is ``translation``, ``rigid`` or ``similarity``; the last also fits the pixel size, which
    makes the simulated crystal the ruler. Pixel sizes are in simulation units, as for
    :func:`~.experiment.resample_to_frame`. A crystal repeats: the nearest good match is found,
    which can be one lattice step away from the true place. A turn must be known to a few degrees, and
    the pixel size so well that the images stay within a third of a lattice step over their whole width.
    """
    if model not in MODELS.values():
        raise ValueError(f"model must be one of {', '.join(MODELS.values())}")
    anchor = image_centre(simulation.shape) if anchor is None else anchor
    if model != "translation" and pixel_size[0] != pixel_size[1]:
        simulation, pixel_size, anchor = _with_square_pixels(simulation, pixel_size, anchor)
    found, record = start, {}
    for _ in range(2):  # the second pass starts from an image that is resampled at the right place
        placed, _ = resample_to_frame(experiment, found, simulation.shape, pixel_size, experiment_pixel, anchor)
        fit = register(simulation, placed, model)
        found, scale = _moved(found, fit.matrix, pixel_size, anchor)
        experiment_pixel *= scale
        record = {k: v for k, v in fit.record().items() if k not in ("matrix", "maps")}
    return found, float(experiment_pixel), record


def _with_square_pixels(image, pixel_size, anchor):
    """The same picture with pixels as small as the shorter side: ``(image, pixel size, anchor)``."""
    side = min(pixel_size)
    ratio = np.array([side / pixel_size[1], side / pixel_size[0]])  # old rows and columns for each new one
    shape = np.floor((np.array(image.shape) - 1) / ratio + 1e-9).astype(int) + 1
    out = ndimage.affine_transform(image, ratio, output_shape=tuple(shape), order=3, mode="nearest")
    return out, (side, side), (anchor[0] / ratio[1], anchor[1] / ratio[0])


def _moved(old, matrix, pixel_size, anchor):
    """``old`` after undoing ``matrix``, and the factor for the experiment's pixel size.

    ``matrix`` takes a point of the simulation to its match in the placed image.

    Placed content lies at P = R e + t. Its match should lie at Q, where P = A Q + b, so Q = A⁻¹(R e + t - b).
    A⁻¹ is a turn times a scale, and the scale belongs to the length of e.
    """
    to_position = np.diag([pixel_size[0], -pixel_size[1]])  # (column, row) to (right, up)
    a = to_position @ matrix[:2, :2] @ np.linalg.inv(to_position)
    b = to_position @ (matrix[:2, :2] @ np.asarray(anchor) + matrix[:2, 2] - np.asarray(anchor))
    back = np.linalg.inv(a)
    right, up = back @ (np.array([old.shift_right, old.shift_up]) - b)
    turn = old.rotation_deg + math.degrees(math.atan2(back[1, 0], back[0, 0]))
    moved = replace(old, shift_right=float(right), shift_up=float(up), rotation_deg=float((turn + 180) % 360 - 180))
    return moved, math.sqrt(abs(np.linalg.det(back)))


def repeats_at_its_borders(result) -> bool:
    """Whether the picture is exactly one repeat of a crystal, or several, so that copies fit together."""
    if result.is_reciprocal or not result.pixel_size or result.request.specimen.boundary_kind == "finite":
        return False
    preparation = result.metadata.get("preparation") or {}
    size = np.array(result.image.shape[::-1]) * np.array(result.pixel_size)
    boxes = [preparation.get("unit_box_angstrom")]
    if preparation.get("prepared_cell_angstrom"):
        boxes.append(np.diag(np.asarray(preparation["prepared_cell_angstrom"], float)))
    return any(box is not None and np.allclose(size, np.asarray(box, float)[:2], rtol=1e-6) for box in boxes)


def repeated(result, across: int, up: int):
    """The same result with its pictures laid beside themselves ``across`` times ``up``.

    For looking and comparing only: nothing new is calculated, and noise repeats too. The record says so.
    """
    if (across, up) == (1, 1):
        return result
    if not repeats_at_its_borders(result):
        raise WorkbenchError("not_periodic", "This picture does not repeat at its borders, so it cannot be continued.")
    channels = tuple(replace(c, array=np.tile(c.array, (up, across))) if c.unit == "Å" else c for c in result.channels)
    metadata = {**result.metadata, "picture_repeated_across_up": [int(across), int(up)]}
    return replace(result, image=np.tile(result.image, (up, across)), channels=channels, metadata=metadata)
