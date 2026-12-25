"""Deterministic expansion and saving of parameter sweeps."""
import csv
from dataclasses import dataclass, replace
from itertools import product
from pathlib import Path

from ..core.errors import WorkbenchError

# field -> (label, unit, display value of one request)
SWEEP_FIELDS = {
    "defocus_angstrom": ("Defocus", "Å"),
    "focal_spread_angstrom": ("Focal spread", "Å"),
    "angular_spread_mrad": ("Beam angular spread", "mrad"),
    "voltage_kv": ("Accelerating voltage", "kV"),
}
MAX_SWEEP = 500


@dataclass(frozen=True)
class SweepPlan:
    """One base request and the microscope values to vary, in the given order."""
    base: object
    values: dict  # {microscope field: [numbers]}

    def __post_init__(self):
        unknown = set(self.values) - set(SWEEP_FIELDS)
        if unknown:
            raise WorkbenchError("bad_sweep", f"These settings cannot be swept: {', '.join(sorted(unknown))}.")
        if not self.values or any(len(v) == 0 for v in self.values.values()):
            raise WorkbenchError("empty_sweep", "Enter at least one value for each setting you vary.")
        if len(self) > MAX_SWEEP:
            raise WorkbenchError("sweep_too_large", f"This sweep has {len(self)} runs; the limit is {MAX_SWEEP}.",
                                 "Use fewer values.")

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
            settings = dict(zip(names, (float(v) for v in combination)))
            label = ", ".join(f"{SWEEP_FIELDS[n][0]} {v:g} {SWEEP_FIELDS[n][1]}" for n, v in settings.items())
            out.append(self.base.with_changes(
                purpose="sweep", label=label,
                microscope=replace(self.base.microscope, **settings),
                provenance={**self.base.provenance, "sweep_index": number, "sweep_total": len(self)}))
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
            m = result.request.microscope
            writer.writerow([path.name, *(getattr(m, name) for name in SWEEP_FIELDS),
                             result.request.tem.dose_per_angstrom2, result.request.tem.seed,
                             result.request.request_id])
    return index
