"""Deterministic expansion and saving of parameter sweeps."""

import csv
from dataclasses import dataclass, replace
from itertools import product
from pathlib import Path

from ..core.errors import WorkbenchError
from ..core.models import PROBE_MODES, SimulationRequest

# setting -> (label, unit). A plain name is a microscope setting, "section.name" any other.
SWEEP_FIELDS = {
    "defocus_angstrom": ("Defocus", "Å"),
    "focal_spread_angstrom": ("Focal spread", "Å"),
    "angular_spread_mrad": ("Beam angular spread", "mrad"),
    "voltage_kv": ("Accelerating voltage", "kV"),
    "probe.semiangle_mrad": ("Probe semi-angle", "mrad"),
    "numerics.grid_points": ("Grid", "points"),
    "numerics.slice_thickness_angstrom": ("Slice thickness", "Å"),
}
WHOLE_NUMBERS = {"numerics.grid_points"}
MAX_SWEEP = 500


def sweep_fields(mode):
    """Settings that change a result of this type."""
    if mode in ("diffraction", "exit_wave"):
        names = ["voltage_kv"]  # no lens takes part
    elif mode in PROBE_MODES:
        names = ["defocus_angstrom", "voltage_kv", "probe.semiangle_mrad"]
    else:
        names = ["defocus_angstrom", "focal_spread_angstrom", "angular_spread_mrad", "voltage_kv"]
    return [*names, "numerics.grid_points", "numerics.slice_thickness_angstrom"]


def _path(name):
    return name.split(".") if "." in name else ["microscope", name]


def swept_value(request, name):
    section, field = _path(name)
    return getattr(getattr(request, section), field)


def _with_values(request, settings):
    changes = {}
    for name, value in settings.items():
        section, field = _path(name)
        changes[section] = replace(changes.get(section, getattr(request, section)), **{field: value})
    return changes


@dataclass(frozen=True)
class SweepPlan:
    """One base request and the values to vary, in the given order."""

    base: SimulationRequest
    values: dict  # {name in SWEEP_FIELDS: [numbers]}

    def __post_init__(self):
        unknown = set(self.values) - set(SWEEP_FIELDS)
        if unknown:
            raise WorkbenchError("bad_sweep", f"These settings cannot be swept: {', '.join(sorted(unknown))}.")
        if not self.values or any(len(v) == 0 for v in self.values.values()):
            raise WorkbenchError("empty_sweep", "Enter at least one value for each setting you vary.")
        if len(self) > MAX_SWEEP:
            raise WorkbenchError(
                "sweep_too_large", f"This sweep has {len(self)} runs; the limit is {MAX_SWEEP}.", "Use fewer values."
            )

    def __len__(self):
        total = 1
        for values in self.values.values():
            total *= len(values)
        return total

    def requests(self):
        """All requests. Specimen, orientation and seed are shared by every run."""
        names = list(self.values)
        out = []
        for number, combination in enumerate(product(*self.values.values()), 1):
            settings = {
                n: round(v) if n in WHOLE_NUMBERS else float(v) for n, v in zip(names, combination, strict=True)
            }
            label = ", ".join(f"{SWEEP_FIELDS[n][0]} {v:g} {SWEEP_FIELDS[n][1]}" for n, v in settings.items())
            out.append(
                self.base.with_changes(
                    purpose="sweep",
                    label=label,
                    **_with_values(self.base, settings),
                    provenance={**self.base.provenance, "sweep_index": number, "sweep_total": len(self)},
                )
            )
        return out


def write_sweep_index(results, folder, prefix="sweep"):
    """Save each result (PNG + JSON) and a CSV index. Returns the index path."""
    from .export import save_result

    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    index = folder / f"{prefix}_index.csv"
    with index.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["file", *SWEEP_FIELDS, "dose_per_angstrom2", "seed", "request_id"])
        for number, result in enumerate(results, 1):
            path = folder / f"{prefix}_{number:03d}.png"
            save_result(result, path)
            writer.writerow(
                [
                    path.name,
                    *(swept_value(result.request, name) for name in SWEEP_FIELDS),
                    result.request.tem.dose_per_angstrom2,
                    result.request.tem.seed,
                    result.request.request_id,
                ]
            )
    return index
