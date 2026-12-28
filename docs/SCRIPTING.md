# Scripts: all of ASE and abTEM

The window covers the established simulations. A script removes every limit: it is
ordinary Python with ASE and abTEM, started with your specimen and settings.

There are three ways to work, and you can move between them at any time:

| Way | For |
| --- | --- |
| Window, standard settings | Most images and patterns |
| Window, **Advanced settings** and **Calculation details** | Detectors, scans, vibration, aberrations, slices, atom models |
| Script | Anything else, with the native ASE and abTEM objects |

## Safety

**A script can do everything that you can do on your computer.** It can read, change
and delete files. Run only scripts that you wrote or trust.

- A script runs only when you start it, with **Run** in the script window or with
  `emw --script`. Opening a specimen, a project or a result never runs code *(tested)*.
- It runs in its own process. If it fails or hangs, the window keeps working, and
  **Stop** ends it.
- There is no sandbox. The program does not check what a script does.

## Start one

**In the window:** choose **Tools > Run a Python script**, pick the file and press
**Run**. The script gets a copy of the open specimen, the view and all settings. Its
output appears below, and its pictures in the results. If it returns a structure, the
window asks before it replaces yours.

**From a terminal:**

```text
emw --script my_script.py specimen.cif --output results
```

The specimen can also be a saved project (`.emw`) or a request (`.emwrun`), which bring
their settings with them. The output folder must be new or empty.

The Windows installer includes Python, ASE, abTEM, NumPy and SciPy for scripts. Other
packages, such as a DFT calculator, need a normal
[Python installation](USER_GUIDE.md) of the workbench.

## What a script finds

| Name | Meaning |
| --- | --- |
| `atoms` | The specimen, an ordinary `ase.Atoms`. A copy |
| `view_axes` | The view matrix. Columns: screen right, screen up, beam |
| `request` | All settings, a `SimulationRequest` |
| `workbench` | Hands results back, see below |

| Call | Does |
| --- | --- |
| `workbench.simulate(**changes)` | Runs a normal simulation, with the window's checks. `changes` replace parts of `request` |
| `workbench.add(result)` | Sends that result to the window |
| `workbench.native(request)` | Returns abTEM's own objects for these settings: `atoms` (turned), `potential`, `wave` |
| `workbench.show(name, picture)` | Sends an abTEM image or pattern to the window. For a plain array, also give `spacing` and `unit` |
| `workbench.open_atoms(atoms)` | Offers a structure to the window |
| `workbench.folder` | Where to write files of your own |

## Examples

They are in [`examples/scripts`](../examples/scripts), and automated tests run each of them.

| Script | Shows |
| --- | --- |
| `focal_series_native.py` | abTEM directly: one wave, many focus values |
| `relax_then_image.py` | ASE: relax a particle with a calculator, then image it |
| `vibration_from_dynamics.py` | Thermal scattering from molecular dynamics |
| `batch_folder.py` | The same simulation for every structure in a folder |
| `large_4dstem_to_disk.py` | A 4D data set that does not fit in memory |

A small one, complete:

```python
from abtem_ase_workbench.core import ProbeSettings

for angle in (10, 20, 30):
    workbench.add(workbench.simulate(mode="cbed", probe=ProbeSettings(semiangle_mrad=angle), label=f"{angle} mrad"))
```

## What to know

- **A script's picture is marked "From a script".** The record holds the name and the
  SHA-256 checksum of the script, not the script itself. Keep the script with your data.
  The window cannot repeat such a result.
- **Focus.** The window measures defocus from the middle of the specimen. abTEM measures
  it from the face where the beam leaves (images) or enters (probes) the box.
  `focal_series_native.py` shows the conversion.
- **Array order.** abTEM's arrays run along x first, with y upwards. `workbench.show`
  turns them to match the viewer. For your own arrays with row 0 at the top, nothing is
  turned.
- **ASE calculators.** The workbench ships those that come with ASE, such as EMT and
  Lennard-Jones. EMT suits quick tests with a few metals only. Others are separate programs
  that you install yourself.
- **Without the window.** The same functions work in any Python program:

```python
from ase.io import read
import numpy as np
from abtem_ase_workbench.core import SimulationRequest, SpecimenSnapshot
from abtem_ase_workbench.core.api import run_simulation

result = run_simulation(SimulationRequest(SpecimenSnapshot.from_atoms(read("particle.xyz")), np.eye(3)))
numbers = result.named("No noise").array      # unscaled, row 0 at the top
```
