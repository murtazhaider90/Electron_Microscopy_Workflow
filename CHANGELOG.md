# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and
versions follow [Semantic Versioning](https://semver.org/).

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
