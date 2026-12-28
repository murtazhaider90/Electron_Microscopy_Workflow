"""Plane wave, lens and focus: from the exit wave to an image intensity, with abTEM.

Units here are abTEM's own: electron volt, Å, and mrad for angular spread,
aperture and beam tilt. :func:`angular_spread_to_engine` converts the one value
that the public functions take in radians. abTEM's own objects have the type ``Any``:
its annotations are unions that depend on whether a result is lazy or an ensemble.
"""

import inspect
from typing import Any

import numpy as np

from .preparation import EngineOptions


def supported_lens_settings() -> set:
    """Names of the lens settings that the installed abTEM understands.

    abTEM's ``CTF`` accepts any keyword and ignores those it does not know (for
    example ``gaussian_spread`` in abTEM 1.x). Such settings are left out and
    reported in the record instead of pretending that they were applied.
    """
    import abtem
    from abtem.transfer import polar_aliases, polar_symbols

    named = set(inspect.signature(abtem.CTF.__init__).parameters) - {"self", "kwargs"}
    return named | set(polar_aliases) | set(polar_symbols)


def angular_spread_to_engine(angular_spread: float) -> float:
    """Convert the workbench angular spread [rad] to abTEM's unit [mrad].

    The public API, presets and GUI express the illumination semi-angle in
    radians.  ``abtem.CTF(angular_spread=...)`` expects milliradians (checked
    in abTEM 1.0.10 and 1.1.0: the envelope divides by 1e3).  Passing radians
    straight through made the spatial-coherence envelope ~1000x too weak.
    """
    return float(angular_spread) * 1e3


def plane_wave(voltage: float, sampling: float, options: EngineOptions) -> Any:
    """abTEM's incident plane wave. ``voltage`` in volt, ``sampling`` in Å."""
    import abtem

    kwargs: dict[str, Any] = {"device": options.device} if options.device else {}
    if any(options.beam_tilt):
        kwargs["tilt"] = tuple(float(angle) for angle in options.beam_tilt)
    return abtem.PlaneWave(energy=float(voltage), sampling=float(sampling), **kwargs)


def lens_settings(requested: dict, options: EngineOptions) -> tuple[dict, dict]:
    """``(keywords for abtem.CTF, settings that this abTEM does not know)``."""
    supported = supported_lens_settings()
    known, unknown = {}, {}
    for name, value in requested.items():
        if value is not None:
            (known if name in supported else unknown)[name] = value
    # abTEM takes milliradians here; everything else shares our units.
    if "angular_spread" in known:
        known["angular_spread"] = angular_spread_to_engine(known["angular_spread"])
    known.update(options.aberrations)
    if options.aperture is not None:
        known["semiangle_cutoff"] = float(options.aperture)
    return known, unknown


def focal_distribution(focal_spread: float, samples: int) -> tuple[np.ndarray, np.ndarray]:
    """Focus offsets [Å] and weights of the Gaussian that ``focal_spread`` describes.

    ``focal_spread`` [Å] is the 1/e half-width, as in the envelope of the contrast
    transfer function, so the standard deviation is ``focal_spread / sqrt(2)``.
    """
    sigma = float(focal_spread) / np.sqrt(2)
    offsets = np.linspace(-3 * sigma, 3 * sigma, int(samples))
    weights = np.exp(-(offsets**2) / (2 * sigma**2)) if sigma > 0 else np.ones(len(offsets))
    return offsets, weights / weights.sum()


def mean_over_ensemble(measurement: Any) -> Any:
    """Average over vibrating copies: their images add as intensities."""
    return measurement.reduce_ensemble() if len(measurement.ensemble_shape) else measurement


def image_intensity(exit_wave: Any, energy: float, ctf_kwargs: dict, focal_samples: int = 0) -> Any:
    """Image intensity, computed. ``focal_samples`` > 1 averages images over focus
    instead of damping the wave with an envelope (the quasi-coherent approximation)."""
    import abtem

    if focal_samples and ctf_kwargs.get("focal_spread"):
        ctf_kwargs = dict(ctf_kwargs)
        offsets, weights = focal_distribution(ctf_kwargs.pop("focal_spread"), focal_samples)
        total = None
        for offset, weight in zip(offsets, weights, strict=True):
            shifted = {**ctf_kwargs, "defocus": ctf_kwargs.get("defocus", 0.0) + offset}
            image = image_intensity(exit_wave, energy, shifted)
            total = image * weight if total is None else total + image * weight
        return total
    intensity = exit_wave.apply_ctf(abtem.CTF(energy=energy, **ctf_kwargs)).intensity()
    intensity = mean_over_ensemble(intensity)
    return intensity.compute() if hasattr(intensity, "compute") else intensity
