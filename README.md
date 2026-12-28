# Electron Microscopy Workbench

[![Tests](https://github.com/murtazhaider90/Electron_Microscopy_Workflow/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/murtazhaider90/Electron_Microscopy_Workflow/actions/workflows/tests.yml)
[![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)

A desktop application that shows how a specimen may look in a transmission
electron microscope. Open or build an atomic model, turn it to the angle you want,
choose a microscope, and simulate images (TEM, STEM) or diffraction patterns (parallel
beam, CBED, 4D-STEM). The view
on screen is exactly the orientation that is simulated. You do not need to write
code. Atomic structures are handled by [ASE](https://ase-lib.org) and electron
scattering by [abTEM](https://abtem.readthedocs.io).

![The workbench window. Settings on the left, the crystal and its simulated image with axes and colour bar in the middle, the list of runs on the right.](docs/images/workbench.png)

> **Coming from version 1.x?** Earlier versions applied the beam angular spread
> about 1000 times too weakly. TEM images made with a nonzero angular spread,
> which includes every preset, should be repeated. [What changed and
> why](docs/SCIENCE_NOTES.md#corrected-in-20-beam-angular-spread).

## Install

### Windows

Download `ElectronMicroscopyWorkbench-Setup.exe` from
the [releases page](https://github.com/murtazhaider90/electron_microscopy_workflow/releases),
run it, and start **Electron Microscopy Workbench** from the Start Menu. It
installs for your user only and does not need administrator rights or Python. The
installer is not signed yet, so Windows may warn about an unknown publisher. You can
compare its checksum with `SHA256SUMS.txt` on the same page.

### From source (Windows, Linux, macOS)

You need Python 3.11, 3.12 or 3.13. The package is not on PyPI, so install it from
a copy of this repository:

```sh
git clone https://github.com/murtazhaider90/electron_microscopy_workflow
cd electron_microscopy_workflow
python -m venv .venv
. .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install ".[qt,microscopy]"   # microscopy: opens DM3, DM4, MRC, EMD and SER files
emw
```

Automated tests run on Linux. macOS has not been tested.

`emw structure.cif` opens a file directly. `emw --smoke-test report.json` checks
the installation by running a small simulation.

## First simulation

1. **Specimen.** Choose **Silicon crystal, [110]** under the examples, or open a CIF, XYZ,
   POSCAR or other structure file, or build one.
2. **Orientation.** Drag the specimen, or set a zone axis. The beam is
   perpendicular to the screen.
3. **Microscope.** Choose a preset, then set the voltage and defocus. Positive
   defocus is underfocus.
4. **Simulate.** The result appears on the right with its scale.

Point at a setting to read what it does. The [user guide](docs/USER_GUIDE.md) goes
through each step, and what to do when a simulation stops.

## What it can do

- Read and write the common structure formats that ASE supports, and import 2D
  materials from 2DMatPedia and C2DB files
- Build crystals, surfaces, nanoparticles, nanotubes and 2D sheets, then edit
  atoms, cell, repeats and vacuum, with undo
- Orient by dragging, zone axis [u v w], plane normal (h k l) or an exact matrix
- Simulate TEM images with defocus, Cs, C5, astigmatism, coma and higher aberrations,
  focus spread, angular spread, objective aperture and electron dose
- Simulate STEM images with any ring detectors (BF, ADF, HAADF) or quadrants (DPC),
  convergent-beam diffraction, 4D-STEM and exit waves
- Include thermal vibration (frozen phonons), beam tilt and thickness series
- Simulate plane-wave diffraction, similar to selected-area diffraction, and read
  d-spacings from it
- Run defocus series and other parameter sweeps
- Compare a result with your own image, also straight from DM3, DM4, MRC, EMD and SER files: align it
  automatically, measure the agreement and see the difference
- Average mixed crystals over random fillings of their shared sites
- Save everything in one project file, export images with a full record of the
  settings, unscaled numbers for analysis, and a bundle that repeats a run
- Run your own Python scripts with all of ASE and abTEM, and send the results back to
  the window

## Limits

- **Tilted crystals.** A repeating crystal can only be simulated at orientations
  where its lattice fits a rectangular box exactly, such as common zone axes. At
  other angles the workbench stops instead of distorting the crystal. Cut a finite
  specimen to tilt freely.
- **2D materials** that repeat can only be viewed face on. Cut a finite piece to
  tilt one.
- **Not modelled:** inelastic scattering, bonding, beam damage and the detector
  response. [All limitations](docs/LIMITATIONS.md).
- **Grey levels are relative.** Each picture is scaled from its own darkest to its
  own brightest pixel. The unscaled numbers assume an ideal detector.
- **Scans take time.** A STEM image needs one calculation for every probe position.
- **Presets are starting points,** not calibrations. Enter your instrument's
  values.
- A simulated image that matches yours does not prove that the model is right.

[For experimentalists](docs/EXPERIMENTALISTS.md) says which conclusions the images
support, and how to compare them with your own.

## How far it has been checked

| Compared with | Result |
| --- | --- |
| ASE's own drawing, ten specimens at many angles | Atoms within 0.08 Å |
| py4DSTEM, an independent program, seven crystals | Spot intensities within a few per cent, gold 7 % |
| py4DSTEM, every point of convergent-beam discs | Silicon: correlation 0.985 or better. Gold: within 0.02 of the beam |
| Published tilt data for two-layer graphene | Spots vanish and peak within 1° of the published angles |
| Measured spot intensities of graphene | Within about 15 %, mostly because bonding is not modelled |
| Two atomic-resolution scans, silicon and strontium titanate | Atom columns in the right places. Titanium is much brighter than simulated |
| Ring pattern of gold nanoparticles | Radii within 0.5 % after calibration, intensities 20 % off |
| An HRTEM image, a convergent-beam pattern | Not done yet |

Details, sources and the comparisons that did **not** agree are in
[Verification](docs/VERIFICATION.md) and [Validation with real images](docs/validation/README.md).

## Use it from Python

The calculations do not need the window. This script simulates silicon along
[110] and saves an image and a diffraction pattern, each with a JSON record:

```python
from ase.build import bulk

from abtem_ase_workbench.application.export import save_result
from abtem_ase_workbench.core import MicroscopeSettings, SimulationRequest, SpecimenSnapshot
from abtem_ase_workbench.core.api import run_simulation
from abtem_ase_workbench.core.specimen_tools import zone_axis_view

silicon = bulk("Si", "diamond", a=5.431, cubic=True).repeat((4, 4, 4))
view = zone_axis_view((1, 1, 0), silicon.cell)
microscope = MicroscopeSettings(voltage_kv=200, defocus_angstrom=50, focal_spread_angstrom=4)

request = SimulationRequest(SpecimenSnapshot.from_atoms(silicon), view, microscope=microscope)
image = run_simulation(request)
pattern = run_simulation(request.with_changes(mode="diffraction"))

print(image.image.shape, image.pixel_size, image.unit)
print(pattern.image.shape, pattern.pixel_size, pattern.unit)
save_result(image, "silicon_110.png")  # also writes silicon_110.json
save_result(pattern, "silicon_110_diffraction.png")
```

It prints the image size in pixels and the size of one pixel:

```text
(512, 512) (0.0424296875, 0.06000463950975218) Å
(343, 243) (0.04603203829865586, 0.03254956643281843) 1/Å
```

`SpecimenSnapshot.from_atoms` accepts any ASE `Atoms` object, for example from
`ase.io.read("structure.cif")`. Units are part of every setting's name. The
functions from 1.x (`simulate_tem_from_atoms`, `simulate_diffraction_from_atoms`)
and the old module names still work.

## Legacy ASE plugin

The earlier interface, a tool inside the ASE window, is still included. It needs
Tkinter (`sudo apt install python3-tk` on Debian and Ubuntu).

```sh
abtem-ase-gui structure.cif
```

`emw --ase-workbench structure.cif` and **Tools → Open specimen in the ASE window…** open it
too. In the ASE window, choose **Tools → Electron Microscopy Workbench**. `run_gui.py`
does the same from a source folder. `install.py` adds the tool to your ASE
installation permanently by editing ASE's own files, keeping a backup; `python
install.py --uninstall` reverses it.

## Test and develop

```sh
pip install -e ".[qt,dev]"
pytest                                    # fast tests
pytest --run-slow                         # and the physics tests
xvfb-run -a -s "-screen 0 1600x1000x24" pytest --run-slow --run-gui   # everything, on Linux
```

See [CONTRIBUTING.md](CONTRIBUTING.md) and [TESTING.md](TESTING.md). Found a problem, or a
result that disagrees with your microscope?
[Open an issue](https://github.com/murtazhaider90/Electron_Microscopy_Workflow/issues/new/choose).

## Documentation

- [User guide](docs/USER_GUIDE.md)
- [For experimentalists](docs/EXPERIMENTALISTS.md)
- [Scripts](docs/SCRIPTING.md)
- [Microscopy physics](docs/MICROSCOPY_PHYSICS.md), [mathematics of orientation](docs/MATHEMATICAL_FOUNDATIONS.md),
  [crystallography](docs/CRYSTALLOGRAPHY.md) and [numerics](docs/NUMERICS.md)
- What is available: [ASE](docs/capabilities/ASE_CAPABILITIES.md), [abTEM](docs/capabilities/ABTEM_CAPABILITIES.md)
- [Science notes](docs/SCIENCE_NOTES.md)
- [Verification against software and experiment](docs/VERIFICATION.md)
- [Validation with real images](docs/validation/README.md)
- [Python interface](docs/API.md)
- [Limitations](docs/LIMITATIONS.md)
- [Changelog](CHANGELOG.md)
- [All documents](docs/README.md)

## Cite

If results from this workbench appear in a publication, cite the two packages that
do the work:

- J. Madsen and T. Susi, "The abTEM code: transmission electron microscopy from
  first principles", *Open Research Europe* **1**, 24 (2021).
  [doi:10.12688/openreseurope.13015.2](https://doi.org/10.12688/openreseurope.13015.2)
- A. Hjorth Larsen *et al.*, "The atomic simulation environment—a Python library
  for working with atoms", *Journal of Physics: Condensed Matter* **29**, 273002
  (2017). [doi:10.1088/1361-648X/aa680e](https://doi.org/10.1088/1361-648X/aa680e)

[CITATION.cff](CITATION.cff) has the entry for the workbench itself. State its
version, and the abTEM and ASE versions from the JSON record.

## Licence

The source code is under the [MIT licence](LICENSE). The Windows installer also
contains abTEM and RosettaSciIO, which are under GPL-3.0-or-later, so the installer as a whole is
distributed under those terms. See
[Windows distribution](docs/WINDOWS_DISTRIBUTION.md#licences).
