# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and
versions follow [Semantic Versioning](https://semver.org/).

## [2.2.0] - unreleased

### Scientific changes: check dark-field scans made with 2.1

- **Atoms are placed exactly** in new sessions of the window. abTEM's own method shares each atom
  between grid points, so equal atoms could look unequal in dark-field scans: 23 % error for silicon at
  standard quality. Scripts and old projects keep abTEM's method unless they set
  `projection="infinite_exact"`.
- **Scans stand half a step further to the right and up.** Version 2.1 drew every scan half a step off.
- Detector rings that a grid cannot hold completely give a warning. They could lose up to 43 % of the signal.
- Slices thicker than 1 Å give a warning. If they do not fit the layers of a crystal, dark-field signals can be
  wrong by 16 % and more.
- Partly occupied sites can be filled at random and averaged.
- Averages over random copies report their statistical error.

### Added

- **Comparison with measurements:** DM3, DM4, MRC, EMD, SER and HyperSpy files with their calibration and
  microscope data, automatic alignment, agreement in numbers, difference and ring profiles, and export of
  the numbers. For scripts also lattice measurement, averaged unit cells, spot and ring fits, and a ranking of
  thickness and defocus.
- **Validation with real images** of silicon and strontium titanate and a ring pattern of gold,
  including what does not agree.
- Dialog for the elements of LAMMPS atom types.
- Figures for print (PDF) and HyperSpy files in the export dialog. TIFF and SVG from scripts.
- `python -m abtem_ase_workbench.application.batch` runs one request over many files or values.
- Conversion of aberrations between three notations, and a convergence helper.

### Changed

- **New window:** panels that can be moved, one toolbar, menus by topic, a list of runs, axes and colour
  bars, a message area, and a theme that follows the system. Every command of 2.1 is still there;
  [where to find it](docs/UI_REVIEW.md#where-each-command-of-21-is-now).
- The code is divided into layers, and the public Python names are [listed](docs/API.md) with a
  [promise](docs/COMPATIBILITY.md) of stability.

### Security

- Project and structure files are checked before use, and limited by free memory. A 28-byte file
  could block 2.1 for ever. See the [threat model](docs/THREAT_MODEL.md).
- Large raw data stays in the project file until it is needed.
- Calculations end when the program ends.
- Release packages are fixed by hash, and builds carry a signed statement of their origin and a list of contents.

### Removed

- `gui.py.patch` and fallbacks for old installations; see [compatibility](docs/COMPATIBILITY.md#removed-in-22).

### Project files

Version 2.2 opens projects from 2.0 and 2.1. Version 2.1 opens projects from 2.2, except those that use exact
placement or random fillings.

## [2.1.0] - unreleased

### Added

- New simulation types: STEM images with any ring detectors or quadrants (DPC),
  convergent-beam diffraction (CBED), 4D-STEM and exit waves.
- Thermal vibration (frozen phonons), thickness series, beam tilt, objective aperture,
  higher aberrations, an explicit average over focus spread, PRISM, three tables of
  scattering factors, slice thickness and finite projection.
- Results keep unscaled numbers with units. **Show** switches between the pictures of a run,
  and Export writes them as NPZ and 32-bit TIFF.
- **Tools > Run a Python script** and `emw --script` give a script the open specimen and all of
  ASE and abTEM. Five tested examples are included. Scripts never run by themselves.
- **Tools > Open specimen in the ASE window** keeps the angle.
- Specimen tools: step through and play frames, fix and release atoms, rotate selected atoms,
  invert the selection, and read distances, angles and dihedrals.
- **Centre on selected atoms** places a scan or probe.
- Sweeps over probe angle, grid and slice thickness.
- Documentation of the mathematics, crystallography, physics and numerics with tested numbers,
  capability tables for ASE and abTEM, two audits, a list of all corrections, limitations and
  a reproducibility guide.

### Scientific changes

- Repeating cells are built by exact integer arithmetic instead of abTEM's search. Atoms keep
  their distances (abTEM 1.1.0 could move them by 0.01 Å), and more zone axes work, for example
  silicon along [1 3 4]. Images of crystals can change in the last digits.
- **Zone axis** chooses the roll with the smallest exact box. The picture can be turned about the
  beam compared with version 2.0.
- Files with partly occupied sites, and LAMMPS files without element names, give a warning. They
  used to be simulated with the wrong atoms without a message.
- TEM images and diffraction patterns are otherwise calculated as in 2.0.

### Fixed

- Constraints, stored energies, cell offset and tags are kept in projects and cuts.
- Saving to a format that cannot hold all data says what is lost.
- Editing only tags or constraints is no longer ignored.

### Project files

Version 2.1 reads projects from 2.0. Version 2.0 cannot open projects from 2.1.

## [2.0.0] - 2026-12-25

### Scientific correction: repeat earlier images that used an angular spread

- **Beam angular spread was 1000 times too small.** Earlier versions passed
  radians to abTEM, which expects milliradians, so partial spatial coherence had
  almost no effect. TEM images made before 2.0 with a nonzero angular spread,
  including those made with any preset or with the default settings, differ from
  images made now. Diffraction patterns are not affected. See
  [Science notes](docs/SCIENCE_NOTES.md#corrected-in-20-beam-angular-spread).
- Result records now state the value passed to the engine
  (`engine_angular_spread_mrad`).

### Other scientific changes

- Defocus is measured from the middle of the specimen in both windows. It was
  measured from the exit face of the box, so adding vacuum shifted the focus.
- The conventional 300 kV preset has Cs = 1.2 mm and the matching 58.3 nm
  underfocus. It had 1.2 µm, a factor 1000 unit slip.
- In the ASE window, any particle can be simulated at any angle. Files without a
  cell, tight boxes, and particles that CIF or POSCAR files mark as repeating used
  to be refused or treated as crystals. Images keep their true proportions.
- Also in the ASE window: structures with fixed atoms are rotated, View > Repeat is
  simulated as shown, typed angles are used without pressing Enter, and opening the
  preview no longer changes defocus and dose.
- With abTEM 1.0.10, atoms whose coordinate was a rounding error below zero were
  silently left out, for example 4 of 12 in Fe along [111]. They are now kept, and a
  run stops if the engine would use fewer atoms than the specimen has. abTEM 1.1.0,
  which the Windows installer contains, was not affected.
- Angles were checked against ASE's own drawing, and intensities and micrographs
  against py4DSTEM. Tilt behaviour, spot intensities and potentials were compared
  with published measurements. See [Verification](docs/VERIFICATION.md).
- A repeating sheet thicker than its cell is refused. It used to overlap itself.
- The older ASE window described the defocus sign the wrong way round. Positive is
  underfocus. Results were not affected, only the label.

### Added

- A standalone desktop application, started with `emw`. Open or build a specimen,
  turn it in a 3D view, choose a microscope and simulate. Writing Python is not
  needed.
- TEM images and diffraction patterns calculated in a separate process, so that
  the window stays responsive and a running calculation can be cancelled.
- A history of results. Each keeps the exact specimen, orientation and settings
  that produced it, and is marked when the current setup has moved on.
- Parameter sweeps over defocus, focus spread, angular spread and voltage.
- Side-by-side comparison with an experimental image.
- Project files (`.emw`) that store specimen, orientation, settings and results
  without loss, and replay bundles that repeat a run from a script.
- **Cut finite specimen** and **Fit box for any tilt**, for orientations that a
  repeating crystal cannot have exactly.
- Your own microscope presets.
- `abtem_ase_workbench.core`: a typed Python interface with units in every field
  name.
- `emw --smoke-test REPORT`, which checks an installation by running the real
  product once, and `emw --software-opengl` for computers without a working
  graphics driver.
- Automated tests on Python 3.11, 3.12 and 3.13, and on the oldest supported
  versions of ASE and abTEM.
- User guide, guide for experimentalists, methods, science notes, licence file, citation file and application icon.

### Changed

- The desktop window is now the workbench itself. It used to be a launcher for the
  ASE interface, which remains available as `abtem-ase-gui` and
  `emw --ase-workbench`.
- Python 3.11 or later, ASE 3.29 or later and abTEM 1.0.10 or later are required.
  These are the oldest versions that are tested.
- The optional dependency group `desktop` is now called `qt`.
- A simulation stops with an explanation if the requested orientation cannot be
  represented exactly. It used to strain the crystal silently to fit.
- Diffraction patterns and images carry pixel sizes measured from the calculation
  instead of the requested ones.

### Fixed

- A failure while adding noise no longer returns a noiseless image.
- Extra metadata can no longer overwrite recorded settings.
- Exported scripts include the noise seed.
- Invalid doses and image sizes are rejected before a calculation starts.

### Removed

- `restore_missing_gui.py`, a one-off recovery script.
- The preview command `emw-qt`.

## [1.5.0]

- First Windows packaging recipe. Simulation takes the exact view matrix of the
  ASE window, as introduced in 1.4.
