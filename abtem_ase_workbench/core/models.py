"""Immutable specimen, request and result records shared by every frontend.

Units are explicit in every field name.  Nothing here imports a GUI toolkit or
abTEM, so these records can be built, stored and tested anywhere.
"""
from dataclasses import asdict, dataclass, field, fields, replace
import hashlib
import json
import math
import uuid

import numpy as np
from ase import Atoms

from .errors import WorkbenchError

REQUEST_SCHEMA = 1
BOUNDARY_LABELS = {
    "finite": "Finite particle",
    "1d_periodic": "1D periodic",
    "2d_periodic": "2D periodic material",
    "3d_periodic": "3D periodic crystal",
}


def boundary_kind(pbc):
    """Classify boundaries from the three lattice flags, never from a filename."""
    return ("finite", "1d_periodic", "2d_periodic", "3d_periodic")[int(np.sum(np.asarray(pbc, bool)))]


def _frozen(array, dtype=None):
    out = np.array(array, dtype=dtype, copy=True)
    out.setflags(write=False)
    return out


def _jsonable(value):
    """Return a JSON-safe copy of ``value`` or raise TypeError."""
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, np.generic):
        return _jsonable(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None  # JSON has no NaN; databases use it for "unknown"
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise TypeError(type(value).__name__)


@dataclass(frozen=True, eq=False)
class SpecimenSnapshot:
    """Detached, read-only copy of an ASE structure at one document revision."""
    arrays: dict
    cell: np.ndarray
    pbc: tuple
    info: dict = field(default_factory=dict)
    source: str = ""
    revision: int = 0

    @classmethod
    def from_atoms(cls, atoms, source="", revision=0):
        info = {}
        for key, value in atoms.info.items():
            try:
                info[str(key)] = _jsonable(value)
            except TypeError:
                continue  # auxiliary Python objects never influence the simulation
        arrays = {name: _frozen(value) for name, value in atoms.arrays.items()
                  if value.dtype != object}
        return cls(arrays=arrays, cell=_frozen(atoms.cell.array, float),
                   pbc=tuple(bool(p) for p in atoms.pbc), info=info,
                   source=str(source), revision=int(revision))

    def to_atoms(self):
        atoms = Atoms(numbers=self.arrays["numbers"], positions=self.arrays["positions"],
                      cell=self.cell, pbc=self.pbc, info=json.loads(json.dumps(self.info)))
        for name, value in self.arrays.items():
            if name not in ("numbers", "positions"):
                atoms.set_array(name, np.array(value))
        return atoms

    def __len__(self):
        return len(self.arrays["numbers"])

    @property
    def boundary_kind(self):
        return boundary_kind(self.pbc)

    @property
    def checksum(self):
        """SHA-256 of exactly the data that determines the simulated geometry."""
        digest = hashlib.sha256()
        for array in (self.arrays["numbers"].astype("<i8"),
                      self.arrays["positions"].astype("<f8"),
                      self.cell.astype("<f8"), np.asarray(self.pbc, "u1")):
            digest.update(str(array.shape).encode())
            digest.update(array.tobytes())
        return digest.hexdigest()


@dataclass(frozen=True)
class MicroscopeSettings:
    """Electron-optical settings.

    ``defocus_angstrom`` is positive for underfocus and is measured from the
    middle of the specimen, so it does not depend on the vacuum around it.
    """
    voltage_kv: float = 200.0
    defocus_angstrom: float = 0.0
    cs_angstrom: float = 0.0
    c5_angstrom: float = 0.0
    astigmatism_angstrom: float = 0.0
    astigmatism_angle_deg: float = 0.0
    coma_angstrom: float = 0.0
    coma_angle_deg: float = 0.0
    focal_spread_angstrom: float = 0.0
    angular_spread_mrad: float = 0.0
    preset_id: str = "custom"

    def problems(self):
        out = [f"{f.name.replace('_', ' ')} must be a finite number." for f in fields(self)
               if f.name != "preset_id" and not math.isfinite(getattr(self, f.name))]
        if not out:
            if not 20 <= self.voltage_kv <= 1500:
                out.append("Accelerating voltage must be between 20 and 1500 kV.")
            if self.focal_spread_angstrom < 0 or self.angular_spread_mrad < 0:
                out.append("Focal spread and angular spread cannot be negative.")
        return out


@dataclass(frozen=True)
class NumericalSettings:
    """``grid_points`` is the wave grid along each side of the calculation box."""
    grid_points: int = 512


@dataclass(frozen=True)
class TemSettings:
    dose_per_angstrom2: float = 5e4
    seed: int = 12345


@dataclass(frozen=True)
class DiffractionSettings:
    """``log_scale`` is the backend's log1p option, kept for older runs. Intensities
    are far below 1, so it hardly compresses them; frontends compress for display."""
    max_angle_mrad: float | None = None
    block_direct_beam: bool = True
    log_scale: bool = False


def _check_numbers(data):
    """Reject a stored request whose settings have the wrong type, before use."""
    for section, text_fields in (("microscope", {"preset_id"}), ("numerics", ()), ("tem", ()),
                                 ("diffraction", {"max_angle_mrad"})):
        for name, value in data[section].items():
            if name in text_fields and (value is None or isinstance(value, str) == (name == "preset_id")):
                continue
            if not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError(f"{section}.{name} is not a number")
    if np.shape(data["view_axes"]) != (3, 3):
        raise ValueError("view_axes must be a 3x3 matrix")


@dataclass(frozen=True, eq=False)
class SimulationRequest:
    """Everything that determines one run, captured at the moment of submission."""
    specimen: SpecimenSnapshot
    view_axes: np.ndarray
    mode: str = "tem"
    microscope: MicroscopeSettings = field(default_factory=MicroscopeSettings)
    numerics: NumericalSettings = field(default_factory=NumericalSettings)
    tem: TemSettings = field(default_factory=TemSettings)
    diffraction: DiffractionSettings = field(default_factory=DiffractionSettings)
    purpose: str = "full"  # full | preview | sweep
    label: str = ""
    provenance: dict = field(default_factory=dict)
    request_id: str = field(default_factory=lambda: uuid.uuid4().hex)

    def __post_init__(self):
        if self.mode not in ("tem", "diffraction"):
            raise WorkbenchError("invalid_mode", f"Unknown simulation type “{self.mode}”.")
        if self.purpose not in ("full", "preview", "sweep"):
            raise ValueError("Unknown request purpose.")
        # Exact float64 copy. Validation happens in validate_request and again
        # in the backend; the matrix is never repaired or rebuilt from angles.
        object.__setattr__(self, "view_axes", _frozen(self.view_axes, float))

    def with_changes(self, **changes):
        """Copy with replacements and a fresh identity."""
        changes.setdefault("request_id", uuid.uuid4().hex)
        return replace(self, **changes)

    def settings_dict(self):
        return {"mode": self.mode, "microscope": asdict(self.microscope),
                "numerics": asdict(self.numerics), "tem": asdict(self.tem),
                "diffraction": asdict(self.diffraction)}

    def to_dict(self):
        """JSON-safe description; the specimen arrays are stored separately."""
        return {"schema": REQUEST_SCHEMA, "request_id": self.request_id,
                "purpose": self.purpose, "label": self.label,
                "view_axes": self.view_axes.tolist(),
                "specimen": {"checksum": self.specimen.checksum, "atoms": len(self.specimen),
                             "source": self.specimen.source, "revision": self.specimen.revision,
                             "boundary_kind": self.specimen.boundary_kind,
                             "pbc": list(self.specimen.pbc)},
                "provenance": _jsonable(self.provenance), **self.settings_dict()}

    @classmethod
    def from_dict(cls, data, specimen):
        if data.get("schema") != REQUEST_SCHEMA:
            raise WorkbenchError("newer_version", "These settings come from a different version.",
                                 "Update Electron Microscopy Workbench and open the file again.")
        expected = data.get("specimen", {}).get("checksum")
        if expected and expected != specimen.checksum:
            raise WorkbenchError("specimen_mismatch",
                                 "The stored specimen does not match its recorded checksum.",
                                 "The file may be damaged. Use another copy.")
        _check_numbers(data)
        return cls(specimen=specimen, view_axes=np.asarray(data["view_axes"], float),
                   mode=data["mode"], microscope=MicroscopeSettings(**data["microscope"]),
                   numerics=NumericalSettings(**data["numerics"]), tem=TemSettings(**data["tem"]),
                   diffraction=DiffractionSettings(**data["diffraction"]),
                   purpose=data["purpose"], label=data.get("label", ""),
                   provenance=data.get("provenance", {}), request_id=data["request_id"])

    def to_backend_kwargs(self):
        """Keyword arguments for the retained backend. The only unit conversion."""
        grid = self.numerics.grid_points
        common = dict(view_axes=np.array(self.view_axes), voltage=self.microscope.voltage_kv * 1e3,
                      wave_resolution=grid, image_size=grid)
        if self.mode == "diffraction":
            d = self.diffraction
            return {**common, "max_angle": d.max_angle_mrad,
                    "block_direct": d.block_direct_beam, "log_scale": d.log_scale}
        m = self.microscope
        return {**common, "defocus": m.defocus_angstrom, "defocus_reference": "specimen_centre",
                "Cs": m.cs_angstrom, "C5": m.c5_angstrom,
                "astigmatism": m.astigmatism_angstrom,
                "astigmatism_angle": math.radians(m.astigmatism_angle_deg),
                "coma": m.coma_angstrom, "coma_angle": math.radians(m.coma_angle_deg),
                "focal_spread": m.focal_spread_angstrom,
                "angular_spread": m.angular_spread_mrad * 1e-3,
                "dose": self.tem.dose_per_angstrom2, "rng_seed": self.tem.seed}


@dataclass(frozen=True, eq=False)
class SimulationResult:
    """A finished run: the display-oriented image plus what actually happened.

    ``image`` is the backend's min-max normalised array, row 0 at the top and
    oriented like the specimen viewer.  It is not a calibrated intensity.
    """
    request: SimulationRequest
    image: np.ndarray
    metadata: dict
    started: str = ""
    elapsed_seconds: float = 0.0

    def __post_init__(self):
        object.__setattr__(self, "image", _frozen(self.image, float))

    @property
    def pixel_size(self):
        """(width, height) of one screen pixel: Å for TEM, 1/Å for diffraction."""
        key = ("reciprocal_sampling_inverse_angstrom" if self.request.mode == "diffraction"
               else "actual_sampling_angstrom")
        spacing = self.metadata.get(key)
        return (float(spacing[0]), float(spacing[1])) if spacing else None

    @property
    def unit(self):
        return "1/Å" if self.request.mode == "diffraction" else "Å"

    @property
    def warnings(self):
        ignored = self.metadata.get("ctf_unsupported_ignored") or {}
        return [f"“{name}” is not supported by this engine version and was not applied."
                for name in ignored]
