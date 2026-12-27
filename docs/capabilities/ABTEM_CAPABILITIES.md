# What abTEM can do, and where to find it in the workbench

abTEM is installed in full. The window offers the established modes with checks and
units. Everything else is available from Python or from a script started with
**Tools > Run a Python script** or `emw --script file.py`; see
[Scripts](../SCRIPTING.md). A script is not limited in any way.

The list was made from the public classes and functions of the installed abTEM 1.1.0
and compared with 1.0.10, the oldest version supported.

**How verified** uses these words:

- **Native**: an automated test calls abTEM directly with the same settings. The
  numbers agree within 2 parts in 100 000 of the largest value
- **Physics**: a test compares with a formula or law that does not come from abTEM
- **Other software**, **Experiment**: see [Verification](../VERIFICATION.md)
- **Ran**: a test runs it, without a reference
- **Not verified here**: present in abTEM, not run

**Class** sums each line up. A feature can have several letters.

| Letter | Meaning |
|---|---|
| **G** | Available in the graphical interface |
| **S** | Available from Python |
| **T** | Independently tested here: against a formula, other software, an experiment, or the behaviour of the program itself |
| **t** | Checked here only against abTEM called directly: the program passes the setting on correctly, but the result was not compared with anything else |
| **I** | Inherited from abTEM and **not validated here**. That it can be called from Python says nothing about its results |
| **R** | Restricted: the column on limits or needs says how |

**API** means the fields of `SimulationRequest` in `abtem_ase_workbench.core`.

## Simulation types

| Mode | Window | API `mode` | abTEM objects | What is kept | Limits here | How verified | Class |
|---|---|---|---|---|---|---| --- |
| TEM image, HRTEM | Yes | `tem` | `PlaneWave`, `CTF` | Counts, the image without noise | | Native, Other software | G S T |
| Parallel-beam diffraction | Yes | `diffraction` | `PlaneWave.diffraction_patterns` | Unscaled intensities | No noise | Native, Other software, Experiment | G S T R |
| Exit wave | Yes | `exit_wave` | `Waves` | Complex wave, phase, amplitude | No vibration, because an average has no phase | Native | G S t R |
| STEM: BF, ADF, HAADF, any ring | Yes | `stem` | `Probe.scan`, `AnnularDetector` | One image per detector | | Native, Physics, Experiment | G S T |
| Differential phase contrast | Yes | `stem`, detector `quadrant` | `SegmentedDetector` | Two difference images | Four quadrants, not turned | Native, Physics | G S T R |
| CBED | Yes | `cbed` | `Probe.build` | Pattern | One probe position | Native, Physics, Other software | G S T R |
| 4D-STEM | Yes | `4dstem` | `PixelatedDetector` | All patterns, virtual images, centre of mass | 1 GB; larger from a script | Native, Physics | G S T R |
| PRISM | Yes | `scan.prism_interpolation` | `SMatrix` | As STEM and 4D-STEM | Not with beam tilt; not with abTEM below 1.1 | Native; exact at interpolation 1 | G S T R |
| Position-averaged CBED | From 4D-STEM: **Average pattern** | `4dstem` | | | | Native | G S t |
| Bloch waves | Script | | `BlochWaves`, `StructureFactor` | | | Not verified here | S I |
| Core-loss EELS and EDX maps | Script | | `transition_potential_scan` | | Needs GPAW | Not verified here | S I R |
| Phonon-loss and momentum-resolved spectra | Script | | `phonon_loss_diffraction_patterns` | | | Not verified here | S I |
| Magnetic specimens | Script | | `VectorPotentialArray`, `MagneticFieldArray` | | | Not verified here | S I |

## Specimen and scattering

| Capability | Window | API | Limits here | How verified | Class |
|---|---|---|---|---| --- |
| Scattering factors: Lobato, Kirkland, Peng | Yes | `numerics.parametrization` | | Native, Physics | G S T |
| Slice thickness | Yes | `numerics.slice_thickness_angstrom` | 0.1 to 10 Å | Native | G S t R |
| Infinite or finite projection | Yes | `numerics.projection` | | Native | G S t |
| Infinite projection with atoms placed exactly | | `numerics.projection="infinite_exact"` | Own integrator for abTEM's public `integrator` option | Physics: the transform of one atom is its scattering factor | S T |
| Grid | Yes | `numerics.grid_points` | Same number along both sides, up to 4096 | Native | G S t R |
| Frozen phonons, one or several amplitudes | Yes | `thermal` | Independent atoms, same amplitude in every direction | Native, Physics | G S T R |
| Frozen phonons with a tensor per atom, or from dynamics | Script | | | Example script ran | S I |
| Thickness series | Yes | `thickness_step_angstrom` | Images, diffraction, exit waves | Native, Physics | G S T R |
| Charge densities from DFT | Script | | Needs GPAW | Not verified here | S I R |
| Partly occupied sites as random arrangements | Warning only | `occupancy` | Independent sites, no distortions. Without it, one full atom per site is used | Physics: mean and diffuse part of a random alloy | S T R |
| Turning a cell that is not rectangular | Yes | | Exact supercells only, made by this project | Physics; see [Crystallography](../CRYSTALLOGRAPHY.md) | G S T R |
| Straining a cell to fit (`orthogonalize_cell`) | No, on purpose | | It can undo a tilt without a message | Tested | S T R |

## Lens, probe and illumination

| Capability | Window | API | Limits here | How verified | Class |
|---|---|---|---|---| --- |
| Defocus, Cs, C5, two-fold astigmatism, coma | Yes | `microscope` | | Native, Physics | G S T |
| Higher aberrations: C23, C32, C34, C41, C43, C45, C52, C54, C56 | Yes | `microscope.higher_aberrations` | abTEM's names | Native, Physics | G S T R |
| Coefficients in the notations of Krivanek, and of Uhlemann and Haider | | `core.aberrations` | Not compared with the report of a real corrector | Physics: phase functions written out in the test | S T R |
| Objective aperture | Yes | `microscope.objective_aperture_mrad` | Round, centred | Native | G S t R |
| Focus spread as a damping envelope | Yes | `microscope.focal_spread_angstrom` | Images | Native, Physics | G S T R |
| Focus spread as an average over focus | Yes | `numerics.focal_samples` | Images and probes | Physics | G S T R |
| Beam angular spread as a damping envelope | Yes | `microscope.angular_spread_mrad` | Images | Native, Physics | G S T R |
| Beam tilt | Yes | `microscope.beam_tilt_*` | Up to 50 mrad | Physics | G S T R |
| Precession: an average over tilts | Script | | | Not verified here | S I |
| Defocus series | Parameter sweep | | One run per focus | Tested | G S T R |
| Defocus series from one exit wave | Example script | | | Native | S t |
| Phase plates, Zernike, Wiener filter | Script | | | Not verified here | S I |

## Scans and detectors

| Capability | Window | API | Limits here | How verified | Class |
|---|---|---|---|---| --- |
| Grid scan of a chosen or automatic area | Yes | `scan` | Rectangular, along the screen axes | Native, Physics | G S T R |
| Line scan, free positions | Script | | | Not verified here | S I |
| Source size | Yes | `probe.source_size_angstrom` | Gaussian | Tested | G S T R |
| Dose and counting noise | Yes | `scan.dose_per_angstrom2` | Ideal detector. 4D patterns have no noise | Tested | G S T R |
| Rings with any angles, several at once | Yes | `scan.detectors` | Refused beyond the angles that the calculation holds | Native | G S t R |
| More segments, turned segments, detector sensitivity | Script | | | Not verified here | S I |
| Scan distortion, MTF, line profiles, radial averages | Script | | | Not verified here | S I |
| Centre of mass, virtual detectors | Yes | `4dstem` | | Physics | G S T |
| Integrated centre of mass (iDPC) | Script | | | Not verified here | S I |
| Ptychography | Use other software on the exported data | | | | S I |

## Running and saving

| Capability | Window | API | Limits here | How verified | Class |
|---|---|---|---|---| --- |
| Processor | Yes | `numerics.device="cpu"` | | Tested | G S T |
| Graphics card | Yes, if CuPy and an NVIDIA card are found | `"gpu"` | Not in the Windows installer | **Never run**: no card was available | G S I R |
| Progress and cancelling | Yes | `progress` | Scans report a percentage | Tested | G S T R |
| Batches | Parameter sweep; example script for folders | | | Tested | G S T |
| Error of an average over random copies | | Record: `statistical_error` | Ring detectors and CBED | Physics: scatter of independent runs | S T R |
| Convergence check of a request | | `core.convergence` | One run for each line | Tested | S T |
| Raw numbers | Export: NPZ and 32-bit TIFF | `SimulationResult.channels`, `.arrays` | | Tested | G S T |
| Files larger than memory (Zarr) | Example script | | | Ran | S I |
| HyperSpy, xarray, quantEM objects | Script | | Those packages | Not verified here | S I R |
