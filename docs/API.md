# Python interface

What a script may rely on. Every name in the tables is used in an example on this page,
and `tests/test_api_page.py` runs the examples and checks that no name is missing. The
docstrings hold the details: `help(run_simulation)`.

**Stability.** *Stable*: changes only as [Compatibility](COMPATIBILITY.md) allows.
*Version 1*: kept for old scripts, without new features. *Internal*: names that begin
with an underscore, and modules that are not on this page. They can change in any release.

**Conventions**

- Settings carry their unit in the name: `_angstrom`, `_mrad`, `_kv`, `_deg`. The functions
  of `backend` are older and use volt, Å and radians, as listed below.
- `view_axes` is a 3×3 matrix with the columns screen right, screen up and beam direction;
  `positions @ view_axes` gives screen coordinates in Å. See
  [Mathematical foundations](MATHEMATICAL_FOUNDATIONS.md).
- Defocus is positive for underfocus.
- Pictures have row 0 at the top. abTEM's own arrays run x first, with y upwards.
- No function changes the atoms that you pass.

## Requests and results: `abtem_ase_workbench.core`

Stable. Records without calculation; importing them loads neither abTEM nor a window.

| Name | Holds or does |
| --- | --- |
| `SpecimenSnapshot` | Read-only copy of an `ase.Atoms`; `from_atoms`, `to_atoms`, `checksum` |
| `SimulationRequest` | Specimen, view and all settings of one run; `with_changes` makes a changed copy |
| `MicroscopeSettings` | Voltage [kV]; defocus, Cs, C5, astigmatism, coma and focal spread [Å]; angular spread, aperture and beam tilt [mrad]; directions [degrees] |
| `NumericalSettings` | Grid points along each side of the box, slice thickness [Å], atom model, focus steps, device |
| `TemSettings` | Dose [electrons/Å²] and noise seed of an image |
| `DiffractionSettings` | Largest angle [mrad], direct beam |
| `ThermalSettings` | Vibrating copies and rms displacement along one axis [Å] |
| `OccupancySettings` | Random arrangements of partly occupied sites, and their seed; 0 keeps the main element |
| `ProbeSettings` | Semi-angle [mrad]; source size, position and smallest box [Å] |
| `ScanSettings` | Step and region [Å], detectors, dose [electrons/Å²], PRISM |
| `Detector` | Name, inner and outer angle [mrad], ring or quadrants |
| `SimulationResult` | Picture from 0 to 1, `channels`, `arrays`, `metadata` |
| `Channel` | One unscaled picture with pixel size, unit and quantity |
| `WorkbenchError` | An explained failure: `code`, `summary`, `action` |
| `translate_exception` | Any exception as a `WorkbenchError` |
| `boundary_kind`, `BOUNDARY_LABELS` | `finite`, `2d_periodic`, ... from the periodic directions, and their names |

```python
import numpy as np
from ase.build import bulk
from abtem_ase_workbench.core import (
    BOUNDARY_LABELS,
    Channel,
    Detector,
    DiffractionSettings,
    MicroscopeSettings,
    NumericalSettings,
    ProbeSettings,
    ScanSettings,
    SimulationRequest,
    SimulationResult,
    SpecimenSnapshot,
    TemSettings,
    OccupancySettings,
    ThermalSettings,
    WorkbenchError,
    boundary_kind,
    translate_exception,
)
from abtem_ase_workbench.core.api import run_simulation

silicon = bulk("Si", cubic=True)
specimen = SpecimenSnapshot.from_atoms(silicon, source="ase.build.bulk")
assert BOUNDARY_LABELS[boundary_kind(silicon.pbc)] == "3D periodic crystal"

image = SimulationRequest(
    specimen,
    np.eye(3),  # along [001]
    microscope=MicroscopeSettings(voltage_kv=200, defocus_angstrom=50),
    numerics=NumericalSettings(grid_points=64),
    tem=TemSettings(dose_per_angstrom2=1e4, seed=1),
    thermal=ThermalSettings(configurations=0, rms_displacement_angstrom=0.08),
    occupancy=OccupancySettings(configurations=0),
)
pattern = image.with_changes(mode="diffraction", diffraction=DiffractionSettings(max_angle_mrad=60))
scan = image.with_changes(
    mode="stem",
    probe=ProbeSettings(semiangle_mrad=15, minimum_box_angstrom=10),
    scan=ScanSettings(step_angstrom=2.0, detectors=(Detector("ADF", 20, 30),)),
)

for request in (image, pattern, scan):
    result = run_simulation(request)
    assert isinstance(result, SimulationResult) and isinstance(result.channels[0], Channel)
    print(request.mode, [(c.name, c.quantity, c.spacing, c.unit) for c in result.channels])

try:
    run_simulation(image.with_changes(numerics=NumericalSettings(grid_points=8)))
except WorkbenchError as problem:
    assert problem.code == "bad_grid"
    print(problem.summary, problem.action)
assert translate_exception(MemoryError()).code == "out_of_memory"
```

## Running and checking: `abtem_ase_workbench.core.api`

Stable.

| Name | Does |
| --- | --- |
| `run_simulation` | Runs one request in this process and returns the result. Every failure is a `WorkbenchError` |
| `validate_request` | Checks a request without running it and returns a `ValidationReport` |
| `ValidationReport` | `ok`, `errors`, `warnings`, `raise_for_errors()` |
| `preset_choices`, `preset_settings`, `preset_defocus` | Bundled instruments; defocus in Å, or `None` for a corrected lens |
| `box_extent` | Side lengths of the box [Å] |
| `estimated_pixel_angstrom` | Pixel of an image [Å] |
| `probe_pixel_angstrom` | Pixel in the larger box of a probe [Å] |
| `largest_detector_angle` | Largest angle that a grid holds [mrad], before tilting |
| `gpu_available` | Whether an NVIDIA card and CuPy are usable |
| `MAX_GRID`, `MAX_RAW_BYTES`, `PENG_LIMIT` | Largest grid; largest raw data of a result; validity of the Peng atom model [1/Å] |

```python
from abtem_ase_workbench.core.api import (
    MAX_GRID,
    MAX_RAW_BYTES,
    PENG_LIMIT,
    ValidationReport,
    box_extent,
    estimated_pixel_angstrom,
    gpu_available,
    largest_detector_angle,
    preset_choices,
    preset_defocus,
    preset_settings,
    probe_pixel_angstrom,
    run_simulation,
    validate_request,
)

report = validate_request(scan)
assert isinstance(report, ValidationReport) and report.ok
report.raise_for_errors()
print(report.warnings)
result = run_simulation(scan, progress=print)  # preparing, computing, computing 50%, ...

name, label = preset_choices()[-1]
lens = preset_settings(name)  # MicroscopeSettings
assert lens.voltage_kv == 300 and preset_defocus(name) == 583.0

assert np.allclose(box_extent(specimen), 5.43)
assert np.isclose(estimated_pixel_angstrom(specimen, 64), 5.43 / 64)
assert np.isclose(probe_pixel_angstrom(scan), 2 * 5.43 / 64)  # two cells reach 10 Å
print(f"up to {largest_detector_angle(specimen, 200, 256):.0f} mrad")
device = "gpu" if gpu_available() else "cpu"
assert MAX_GRID == 4096 and MAX_RAW_BYTES == 2**30 and PENG_LIMIT == 3.5
```

## Functions on atoms: `abtem_ase_workbench.backend`

`abtem_tem_backend` is the same module under its old name. Units: `voltage` in volt; lengths,
`Cs`, `C5`, `astigmatism`, `coma` and `focal_spread` in Å; `angular_spread` and the directions in
radians; `dose` in electrons/Å²; `max_angle` in mrad.

| Name | Stability | Does |
| --- | --- | --- |
| `simulate_tem_from_atoms` | Stable | Image from 0 to 1 and its record. `defocus` counts from the exit face of the box unless `defocus_reference="specimen_centre"` |
| `simulate_diffraction_from_atoms` | Stable | Diffraction pattern and its record |
| `simulate_tem_from_file` | Version 1 | The same as the first for a structure file |
| `EngineOptions`, `DEFAULT_OPTIONS` | Stable | Slices, atom model, vibration, aperture and tilt [mrad], thickness series |
| `apply_view_rotation` | Stable | Copy of the atoms turned by a view matrix |
| `apply_xyz_rotation` | Version 1 | The same with angles about x, y, z [degrees] |
| `resolve_rotate_cell`, `rotation_mode_name` | Version 1 | Whether the cell turns with the atoms |
| `rectangular_supercell` | Stable | Integer matrix to an exact rectangular box, or `None` |
| `MAX_LATTICE_INDEX`, `MAX_PREPARED_ATOMS` | Stable, read only | Limits of that search |
| `abtem_array_to_ase_screen` | Stable | abTEM's array order to a picture |
| `poisson_noise` | Stable | Electron counts of an abTEM image |
| `focal_distribution` | Stable | Focus offsets [Å] and weights of a focal spread |
| `angular_spread_to_engine` | Stable | Radians to the milliradians of abTEM |
| `safe_normalize`, `save_gray_png` | Stable | Scale to 0 to 1; write a PNG file |
| `prism_is_reliable` | Stable | Whether this abTEM version may be used with PRISM |
| `HAVE_ABTEM`, `ABTEM_VERSION`, `ASE_VERSION`, `abtem` | Stable, read only | What is installed. `abtem` is `None` until the first simulation |

```python
from ase.io import write
from abtem_ase_workbench.backend import (
    ABTEM_VERSION,
    ASE_VERSION,
    DEFAULT_OPTIONS,
    HAVE_ABTEM,
    MAX_LATTICE_INDEX,
    MAX_PREPARED_ATOMS,
    EngineOptions,
    abtem_array_to_ase_screen,
    angular_spread_to_engine,
    apply_view_rotation,
    apply_xyz_rotation,
    focal_distribution,
    poisson_noise,
    prism_is_reliable,
    rectangular_supercell,
    resolve_rotate_cell,
    rotation_mode_name,
    safe_normalize,
    save_gray_png,
    simulate_diffraction_from_atoms,
    simulate_tem_from_atoms,
    simulate_tem_from_file,
)

assert HAVE_ABTEM
print("abTEM", ABTEM_VERSION, "ASE", ASE_VERSION, "PRISM usable:", prism_is_reliable())

quarter = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
turned = apply_view_rotation(silicon, quarter)
assert np.allclose(turned.cell.array, silicon.cell.array @ quarter)
assert np.allclose(apply_xyz_rotation(silicon, 0, 0, -90).cell.array, turned.cell.array)
assert rotation_mode_name(resolve_rotate_cell(silicon, None)) == "periodic_crystal"

hexagonal = [[3.2, 0, 0], [-1.6, 1.6 * 3**0.5, 0], [0, 0, 5.1]]
assert rectangular_supercell(hexagonal, (True, True, True)).tolist() == [[1, 0, 0], [1, 2, 0], [0, 0, 1]]
assert (MAX_LATTICE_INDEX, MAX_PREPARED_ATOMS) == (100, 500_000)

small = dict(view_axes=np.eye(3), voltage=200e3, wave_resolution=64, image_size=64)
raw = {}
picture, record = simulate_tem_from_atoms(
    silicon, defocus=50, defocus_reference="specimen_centre", options=EngineOptions(aperture=20.0), collect=raw, **small
)
assert np.allclose(picture, abtem_array_to_ase_screen(safe_normalize(raw["counts"])))
save_gray_png(picture, "silicon.png")
spots, record = simulate_diffraction_from_atoms(silicon, max_angle=40, options=DEFAULT_OPTIONS, **small)

write("silicon.cif", silicon)
simulate_tem_from_file("silicon.cif", "from_file.png", **small)  # also writes from_file.json

offsets, weights = focal_distribution(30.0, 7)
assert np.isclose(weights.sum(), 1) and angular_spread_to_engine(0.001) == 1.0

from abtem_ase_workbench.backend import abtem  # now loaded: the native library

wave = abtem.PlaneWave(energy=200e3).multislice(abtem.Potential(silicon, gpts=64))
counts = poisson_noise(wave.intensity().compute(), dose=1e4, rng=np.random.default_rng(1))
```

## Inside a script: `abtem_ase_workbench.scripting`

Stable. [Scripts](SCRIPTING.md) explains the use. A running script finds a `Session` under the
name `workbench`.

| Name | Does |
| --- | --- |
| `Session` | `atoms`, `simulate`, `native`, `show`, `add`, `open_atoms`, `folder` |
| `run_script` | Runs a script file with a request; what `emw --script` does |
| `returned_files` | Results and structures that a script handed back, in order |
| `main` | The command `emw --script` |

```python
from pathlib import Path
from abtem_ase_workbench.scripting import Session, main, returned_files, run_script

Path("my_script.py").write_text("""
run = workbench.native()                                   # abTEM's own objects for these settings
exit_wave = run.wave.multislice(run.potential).compute()
workbench.show("Exit wave phase", exit_wave.phase(), quantity="rad")
workbench.add(workbench.simulate(mode="diffraction"))
workbench.open_atoms(workbench.atoms * (2, 1, 1), "Two cells")
""")
session = run_script("my_script.py", image, "output")
assert isinstance(session, Session) and session.folder == Path("output")
assert [path.suffix for path in returned_files("output")] == [".emw", ".emw", ".emwrun"]

Path("count.py").write_text("print(len(atoms), 'atoms')")
main("count.py", "silicon.cif", "second_output")
```
