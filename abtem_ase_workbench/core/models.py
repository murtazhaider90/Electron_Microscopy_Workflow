"""Immutable specimen, request and result records shared by every frontend.

Units are explicit in every field name.  Nothing here imports a GUI toolkit or
abTEM, so these records can be built, stored and tested anywhere.
"""

import hashlib
import json
import math
import uuid
from dataclasses import asdict, dataclass, field, fields, replace

import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.constraints import dict2constraint
from numpy.typing import ArrayLike

from .errors import WorkbenchError

# 2 adds probe, scan, thermal and thickness settings; 1 is still read. 3 is written only for
# requests that version 2.1 would misread: it does not know the settings that they use.
REQUEST_SCHEMA = 3
MODES = ("tem", "diffraction", "stem", "cbed", "4dstem", "exit_wave")
PROBE_MODES = ("stem", "cbed", "4dstem")
SCRIPT_MODE = "script"  # results that a user's own script produced; never run by the engine
PARAMETRIZATIONS = ("lobato", "kirkland", "peng")
PROJECTIONS = ("infinite", "infinite_exact", "finite")
# abTEM's polar names. Magnitudes are in Å, directions (phi) in degrees.
HIGHER_ABERRATIONS = (
    "C23",
    "phi23",
    "C32",
    "phi32",
    "C34",
    "phi34",
    "C41",
    "phi41",
    "C43",
    "phi43",
    "C45",
    "phi45",
    "C52",
    "phi52",
    "C54",
    "phi54",
    "C56",
    "phi56",
)
BOUNDARY_LABELS = {
    "finite": "Finite particle",
    "1d_periodic": "1D periodic",
    "2d_periodic": "2D periodic material",
    "3d_periodic": "3D periodic crystal",
}


def boundary_kind(pbc: ArrayLike) -> str:
    """Classify boundaries from the three lattice flags, never from a filename."""
    return ("finite", "1d_periodic", "2d_periodic", "3d_periodic")[int(np.sum(np.asarray(pbc, bool)))]


def is_number(value) -> bool:
    """A finite Python number. ``True`` and ``False`` do not count."""
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _is_finite(value):
    try:
        return math.isfinite(value)  # accepts NumPy's numbers too, which scripts use
    except TypeError:
        return False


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


def stored_results(atoms: Atoms) -> dict:
    """Energy, forces and similar numbers read with the structure, JSON-safe.

    Only results that ASE stored for exactly this structure count
    (``SinglePointCalculator``); live calculators are never run or kept.
    """
    calc = atoms.calc
    if not isinstance(calc, SinglePointCalculator) or calc.calculation_required(atoms, []):
        return {}
    out = {}
    for name, value in calc.results.items():
        array = np.asarray(value)
        if value is not None and array.dtype.kind in "fiu" and np.all(np.isfinite(array)):
            out[str(name)] = _jsonable(array)
    return out


@dataclass(frozen=True, eq=False)
class SpecimenSnapshot:
    """Detached, read-only copy of an ASE structure at one document revision."""

    arrays: dict
    cell: np.ndarray
    pbc: tuple
    info: dict = field(default_factory=dict)
    source: str = ""
    revision: int = 0
    # Data that no simulation uses, kept so that nothing is lost on the way:
    # "constraints" (ASE dictionaries), "celldisp" and "results" (stored energy, forces, …).
    extras: dict = field(default_factory=dict)

    @classmethod
    def from_atoms(cls, atoms: Atoms, source: str = "", revision: int = 0) -> "SpecimenSnapshot":
        """Copy everything that can be stored: cell, atoms, constraints, notes and stored results."""
        info = {}
        for key, value in atoms.info.items():
            try:
                info[str(key)] = _jsonable(value)
            except TypeError:
                continue  # auxiliary Python objects never influence the simulation
        arrays = {name: _frozen(value) for name, value in atoms.arrays.items() if value.dtype != object}
        extras = {}
        constraints = []
        for constraint in atoms.constraints:
            try:
                constraints.append(_jsonable(constraint.todict()))
            except (AttributeError, NotImplementedError, TypeError):
                continue  # user-defined Python constraint: not storable
        if constraints:
            extras["constraints"] = constraints
        if np.any(atoms.get_celldisp()):
            extras["celldisp"] = atoms.get_celldisp().ravel().tolist()
        results = stored_results(atoms)
        if results:
            extras["results"] = results
        return cls(
            arrays=arrays,
            cell=_frozen(atoms.cell.array, float),
            pbc=tuple(bool(p) for p in atoms.pbc),
            info=info,
            source=str(source),
            revision=int(revision),
            extras=extras,
        )

    def to_atoms(self) -> Atoms:
        """A new, independent ``ase.Atoms`` with everything that the snapshot holds."""
        atoms = Atoms(
            numbers=self.arrays["numbers"],
            positions=self.arrays["positions"],
            cell=self.cell,
            pbc=self.pbc,
            info=json.loads(json.dumps(self.info)),
        )
        for name, value in self.arrays.items():
            if name not in ("numbers", "positions"):
                atoms.set_array(name, np.array(value))
        if self.extras.get("constraints"):
            atoms.set_constraint([dict2constraint(json.loads(json.dumps(c))) for c in self.extras["constraints"]])
        if self.extras.get("celldisp"):
            atoms.set_celldisp(self.extras["celldisp"])
        if self.extras.get("results"):
            atoms.calc = SinglePointCalculator(
                atoms,
                **{
                    name: np.array(value) if isinstance(value, list) else value
                    for name, value in self.extras["results"].items()
                },
            )
        return atoms

    @property
    def content_key(self) -> str:
        """Digest of everything stored, unlike ``checksum``, which is geometry only."""
        digest = hashlib.sha256(self.checksum.encode())
        for name in sorted(self.arrays):
            digest.update(f"{name}{self.arrays[name].dtype}{self.arrays[name].shape}".encode())
            digest.update(self.arrays[name].tobytes())
        digest.update(json.dumps([self.info, self.extras], sort_keys=True).encode())
        return digest.hexdigest()

    def __len__(self) -> int:
        return len(self.arrays["numbers"])

    @property
    def boundary_kind(self) -> str:
        """``finite``, ``1d_periodic``, ``2d_periodic`` or ``3d_periodic``."""
        return boundary_kind(self.pbc)

    @property
    def checksum(self) -> str:
        """SHA-256 of exactly the data that determines the simulated geometry."""
        digest = hashlib.sha256()
        for array in (
            self.arrays["numbers"].astype("<i8"),
            self.arrays["positions"].astype("<f8"),
            self.cell.astype("<f8"),
            np.asarray(self.pbc, "u1"),
        ):
            digest.update(str(array.shape).encode())
            digest.update(array.tobytes())
        return digest.hexdigest()


@dataclass(frozen=True)
class MicroscopeSettings:
    """Electron-optical settings.

    ``defocus_angstrom`` is positive for underfocus and is measured from the
    middle of the specimen, so it does not depend on the vacuum around it. A
    probe with positive defocus comes to its focus beyond the middle.

    With a positive ``beam_tilt_right_mrad`` the electrons travel towards the right
    on their way through. That is the same as turning the specimen so that the side
    where the beam leaves it moves to the left (``up`` likewise).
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
    objective_aperture_mrad: float | None = None
    beam_tilt_right_mrad: float = 0.0
    beam_tilt_up_mrad: float = 0.0
    higher_aberrations: dict = field(default_factory=dict)

    def problems(self) -> list[str]:
        """Sentences that say what is wrong with these settings; empty if nothing is."""
        out = [
            f"{f.name.replace('_', ' ')} must be a finite number."
            for f in fields(self)
            if f.name not in ("preset_id", "higher_aberrations")
            and getattr(self, f.name) is not None
            and not _is_finite(getattr(self, f.name))
        ]
        if not isinstance(self.higher_aberrations, dict):
            return [*out, "Every aberration must be a finite number."]
        unknown = sorted(set(self.higher_aberrations) - set(HIGHER_ABERRATIONS))
        if unknown:
            out.append(f"Unknown aberration: {', '.join(unknown)}.")
        if not all(is_number(v) for v in self.higher_aberrations.values()):
            out.append("Every aberration must be a finite number.")
        if not out:
            if self.objective_aperture_mrad is not None and self.objective_aperture_mrad <= 0:
                out.append("The objective aperture must be greater than zero.")
            if math.hypot(self.beam_tilt_right_mrad, self.beam_tilt_up_mrad) > 50:
                out.append("Beam tilt is for small angles, up to 50 mrad. Tilt the specimen instead.")
            if not 20 <= self.voltage_kv <= 1500:
                out.append("Accelerating voltage must be between 20 and 1500 kV.")
            if self.focal_spread_angstrom < 0 or self.angular_spread_mrad < 0:
                out.append("Focal spread and angular spread cannot be negative.")
        return out


@dataclass(frozen=True)
class NumericalSettings:
    """``grid_points`` is the wave grid along each side of the calculation box.

    ``focal_samples`` above 1 averages complete results over the focus spread
    instead of using the damping envelope; probe modes have no envelope.

    ``projection``: ``"infinite"`` puts whole atoms into one slice and shares each between
    its four nearest grid points; ``"infinite_exact"`` puts them exactly where they are;
    ``"finite"`` cuts atoms by slices.
    """

    grid_points: int = 512
    slice_thickness_angstrom: float = 1.0
    parametrization: str = "lobato"
    projection: str = "infinite"
    focal_samples: int = 0
    device: str = "cpu"


@dataclass(frozen=True)
class ThermalSettings:
    """Frozen phonons. ``rms_displacement_angstrom`` is the root mean square
    displacement along one axis: one number, or ``{element: number}``.
    It equals sqrt(B / (8 pi^2)) for a temperature factor B."""

    configurations: int = 0
    rms_displacement_angstrom: float | dict[str, float] = 0.08
    seed: int = 1


@dataclass(frozen=True)
class OccupancySettings:
    """Partly occupied sites. 0 ``configurations`` keeps the main element on each site.
    Otherwise so many random arrangements are averaged, as with frozen phonons. If atoms
    vibrate too, every copy has its own arrangement, and the larger number of copies counts."""

    configurations: int = 0
    seed: int = 1


@dataclass(frozen=True)
class ProbeSettings:
    """A focused probe. ``position_angstrom`` is (right, up) from the middle of the
    specimen's outline as seen on screen.

    ``minimum_box_angstrom``: a crystal's box is repeated until it is at least this
    wide, so that the probe does not overlap its own periodic images.
    """

    semiangle_mrad: float = 20.0
    source_size_angstrom: float = 0.0
    position_angstrom: tuple = (0.0, 0.0)
    minimum_box_angstrom: float = 15.0


@dataclass(frozen=True)
class Detector:
    """``kind``: ``annular``, or ``quadrant`` for differential phase contrast."""

    name: str
    inner_mrad: float = 0.0
    outer_mrad: float | None = None
    kind: str = "annular"


DEFAULT_DETECTORS = (Detector("HAADF", 80.0, 150.0), Detector("ADF", 30.0, 80.0), Detector("BF", 0.0, 10.0))


@dataclass(frozen=True)
class ScanSettings:
    """``region_angstrom`` is (centre right, centre up, width, height), measured from
    the middle of the specimen's outline as seen on screen, or ``None`` for one repeat
    of a crystal or the outline of a particle."""

    step_angstrom: float | None = None
    region_angstrom: tuple | None = None
    detectors: tuple = DEFAULT_DETECTORS
    dose_per_angstrom2: float | None = None
    seed: int = 12345
    prism_interpolation: int = 0
    max_angle_mrad: float | None = None  # 4D-STEM patterns


@dataclass(frozen=True, eq=False)
class Channel:
    """One calibrated picture of a result: raw values, row 0 at the top, never scaled."""

    name: str
    array: np.ndarray
    spacing: tuple
    unit: str
    quantity: str


@dataclass(frozen=True)
class TemSettings:
    """Dose [electrons/Å²] and the random seed of its counting noise."""

    dose_per_angstrom2: float = 5e4
    seed: int = 12345


@dataclass(frozen=True)
class DiffractionSettings:
    """``max_angle_mrad`` is the largest angle kept, or ``None`` for all that the grid holds.

    ``log_scale`` is the backend's log1p option, kept for older runs. Intensities
    are far below 1, so it hardly compresses them; frontends compress for display."""

    max_angle_mrad: float | None = None
    block_direct_beam: bool = True
    log_scale: bool = False


def _numbers(*values):
    return all(isinstance(value, (int, float)) and _is_finite(value) for value in values)


def _number_or_none(value):
    return value is None or _numbers(value)


def _number_table(value):
    return isinstance(value, dict) and _numbers(*value.values())


def _number_list(value):
    return isinstance(value, (list, tuple)) and _numbers(*value)


def _text(value):
    return isinstance(value, str)


def _detector_list(value):
    return isinstance(value, (list, tuple)) and all(
        isinstance(d, dict)
        and _text(d.get("name"))
        and _text(d.get("kind", ""))
        and _numbers(d.get("inner_mrad", 0))
        and _number_or_none(d.get("outer_mrad"))
        for d in value
    )


# Stored settings that may hold something else than one number.
_STORED_TYPES = {
    "preset_id": lambda value: value is None or _text(value),
    "parametrization": _text,
    "projection": _text,
    "device": _text,
    "objective_aperture_mrad": _number_or_none,
    "max_angle_mrad": _number_or_none,
    "step_angstrom": _number_or_none,
    "dose_per_angstrom2": _number_or_none,
    "higher_aberrations": _number_table,
    "rms_displacement_angstrom": lambda value: _numbers(value) or _number_table(value),
    "position_angstrom": _number_list,
    "region_angstrom": lambda value: value is None or _number_list(value),
    "detectors": _detector_list,
}


def _check_types(data):
    """Reject a stored request whose settings have the wrong type, before use.

    Limits are the business of ``validate_request``; it relies on these types.
    """
    for section in ("microscope", "numerics", "tem", "diffraction", "thermal", "probe", "scan"):
        for name, value in data.get(section, {}).items():
            if not _STORED_TYPES.get(name, _numbers)(value):
                raise ValueError(f"{section}.{name} has the wrong type")
    if data["tem"].get("dose_per_angstrom2", 0) is None or not _number_or_none(data.get("thickness_step_angstrom")):
        raise ValueError("a dose or thickness step has the wrong type")
    if np.shape(data["view_axes"]) != (3, 3):
        raise ValueError("view_axes must be a 3x3 matrix")


def _probe_from(data):
    data = dict(data)
    if "position_angstrom" in data:
        data["position_angstrom"] = tuple(float(v) for v in data["position_angstrom"])
    return ProbeSettings(**data)


def _scan_from(data):
    data = dict(data)
    if "detectors" in data:
        data["detectors"] = tuple(Detector(**item) for item in data["detectors"])
    if data.get("region_angstrom") is not None:
        data["region_angstrom"] = tuple(float(v) for v in data["region_angstrom"])
    return ScanSettings(**data)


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
    thermal: ThermalSettings = field(default_factory=ThermalSettings)
    occupancy: OccupancySettings = field(default_factory=OccupancySettings)
    probe: ProbeSettings = field(default_factory=ProbeSettings)
    scan: ScanSettings = field(default_factory=ScanSettings)
    thickness_step_angstrom: float | None = None
    purpose: str = "full"  # full | preview | sweep
    label: str = ""
    provenance: dict = field(default_factory=dict)
    request_id: str = field(default_factory=lambda: uuid.uuid4().hex)

    def __post_init__(self):
        if self.mode not in (*MODES, SCRIPT_MODE):
            raise WorkbenchError("invalid_mode", f"Unknown simulation type “{self.mode}”.")
        if self.purpose not in ("full", "preview", "sweep"):
            raise ValueError("Unknown request purpose.")
        # Exact float64 copy. Validation happens in validate_request and again
        # in the backend; the matrix is never repaired or rebuilt from angles.
        object.__setattr__(self, "view_axes", _frozen(self.view_axes, float))

    def with_changes(self, **changes) -> "SimulationRequest":
        """Copy with replacements and a fresh identity."""
        changes.setdefault("request_id", uuid.uuid4().hex)
        return replace(self, **changes)

    def settings_dict(self) -> dict:
        """All settings except the specimen and the view, as plain values."""
        return {
            "mode": self.mode,
            "microscope": asdict(self.microscope),
            "numerics": asdict(self.numerics),
            "tem": asdict(self.tem),
            "diffraction": asdict(self.diffraction),
            "thermal": asdict(self.thermal),
            "occupancy": asdict(self.occupancy),
            "probe": asdict(self.probe),
            "scan": asdict(self.scan),
            "thickness_step_angstrom": self.thickness_step_angstrom,
        }

    def _needs_new_schema(self) -> bool:
        return bool(self.occupancy.configurations) or self.numerics.projection == "infinite_exact"

    def to_dict(self) -> dict:
        """JSON-safe description; the specimen arrays are stored separately."""
        return {
            "schema": REQUEST_SCHEMA if self._needs_new_schema() else 2,
            "request_id": self.request_id,
            "purpose": self.purpose,
            "label": self.label,
            "view_axes": self.view_axes.tolist(),
            "specimen": {
                "checksum": self.specimen.checksum,
                "atoms": len(self.specimen),
                "source": self.specimen.source,
                "revision": self.specimen.revision,
                "boundary_kind": self.specimen.boundary_kind,
                "pbc": list(self.specimen.pbc),
            },
            "provenance": _jsonable(self.provenance),
            **self.settings_dict(),
        }

    @classmethod
    def from_dict(cls, data: dict, specimen: SpecimenSnapshot) -> "SimulationRequest":
        """Rebuild a stored request. Settings of the wrong type raise ``ValueError``."""
        if data.get("schema") not in (1, 2, REQUEST_SCHEMA):
            raise WorkbenchError(
                "newer_version",
                "These settings come from a different version.",
                "Update Electron Microscopy Workbench and open the file again.",
            )
        expected = data.get("specimen", {}).get("checksum")
        if expected and expected != specimen.checksum:
            raise WorkbenchError(
                "specimen_mismatch",
                "The stored specimen does not match its recorded checksum.",
                "The file may be damaged. Use another copy.",
            )
        _check_types(data)
        return cls(
            specimen=specimen,
            view_axes=np.asarray(data["view_axes"], float),
            mode=data["mode"],
            microscope=MicroscopeSettings(**data["microscope"]),
            numerics=NumericalSettings(**data["numerics"]),
            tem=TemSettings(**data["tem"]),
            diffraction=DiffractionSettings(**data["diffraction"]),
            thermal=ThermalSettings(**data.get("thermal", {})),
            occupancy=OccupancySettings(**data.get("occupancy", {})),
            probe=_probe_from(data.get("probe", {})),
            scan=_scan_from(data.get("scan", {})),
            thickness_step_angstrom=data.get("thickness_step_angstrom"),
            purpose=data["purpose"],
            label=data.get("label", ""),
            provenance=data.get("provenance", {}),
            request_id=data["request_id"],
        )

    def to_backend_kwargs(self) -> dict:
        """Keyword arguments for the retained backend. The only unit conversion."""
        grid = self.numerics.grid_points
        common = dict(
            view_axes=np.array(self.view_axes),
            voltage=self.microscope.voltage_kv * 1e3,
            wave_resolution=grid,
            image_size=grid,
        )
        if self.mode == "diffraction":
            d = self.diffraction
            return {
                **common,
                "max_angle": d.max_angle_mrad,
                "block_direct": d.block_direct_beam,
                "log_scale": d.log_scale,
            }
        m = self.microscope
        return {
            **common,
            "defocus": m.defocus_angstrom,
            "defocus_reference": "specimen_centre",
            "Cs": m.cs_angstrom,
            "C5": m.c5_angstrom,
            "astigmatism": m.astigmatism_angstrom,
            "astigmatism_angle": math.radians(m.astigmatism_angle_deg),
            "coma": m.coma_angstrom,
            "coma_angle": math.radians(m.coma_angle_deg),
            "focal_spread": m.focal_spread_angstrom,
            "angular_spread": m.angular_spread_mrad * 1e-3,
            "dose": self.tem.dose_per_angstrom2,
            "rng_seed": self.tem.seed,
        }


@dataclass(frozen=True, eq=False)
class SimulationResult:
    """A finished run: the display-oriented image plus what actually happened.

    ``image`` is a min-max normalised array for display, row 0 at the top and
    oriented like the specimen viewer.  It is not a calibrated intensity: the
    numbers for analysis are in ``channels``, unscaled and with units, and larger
    raw data (an exit wave, 4D-STEM patterns) in ``arrays``.  Records made by
    version 2.0 have neither.
    """

    request: SimulationRequest
    image: np.ndarray
    metadata: dict
    started: str = ""
    elapsed_seconds: float = 0.0
    channels: tuple = ()
    arrays: dict = field(default_factory=dict)
    channel: str = ""  # the channel that ``image`` shows; empty for the standard picture

    def __post_init__(self):
        object.__setattr__(self, "image", _frozen(self.image, float))

    def named(self, name: str) -> Channel:
        """The channel called ``name``. ``StopIteration`` if there is none."""
        return next(item for item in self.channels if item.name == name)

    def showing(self, name: str) -> "SimulationResult":
        """The same result with another channel as its picture."""
        array = np.asarray(self.named(name).array, float)
        low, high = float(array.min()), float(array.max())
        image = (array - low) / (high - low) if high > low else np.zeros_like(array)
        return replace(self, image=image, channel=name)

    @property
    def is_reciprocal(self) -> bool:
        """Whether the picture is a diffraction pattern."""
        return self.unit == "1/Å"

    @property
    def pixel_size(self) -> tuple[float, float] | None:
        """(width, height) of one screen pixel, in :attr:`unit`."""
        if self.channel:
            width, height = self.named(self.channel).spacing
            return float(width), float(height)
        key = (
            "reciprocal_sampling_inverse_angstrom"
            if self.request.mode in ("diffraction", "cbed")
            else "actual_sampling_angstrom"
        )
        spacing = self.metadata.get(key)
        return (float(spacing[0]), float(spacing[1])) if spacing else None

    @property
    def unit(self) -> str:
        """Unit of the picture's axes: ``Å`` or ``1/Å``."""
        if self.channel:
            return self.named(self.channel).unit
        return "1/Å" if self.request.mode in ("diffraction", "cbed") else "Å"

    @property
    def warnings(self) -> list[str]:
        """Settings that the installed engine could not apply."""
        ignored = self.metadata.get("ctf_unsupported_ignored") or {}
        return [f"“{name}” is not supported by this engine version and was not applied." for name in ignored]
