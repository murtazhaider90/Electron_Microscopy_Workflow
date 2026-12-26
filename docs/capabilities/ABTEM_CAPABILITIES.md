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

**API** means the fields of `SimulationRequest` in `abtem_ase_workbench.core`.

## Simulation types

| Mode | Window | API `mode` | abTEM objects | What is kept | Limits here | How verified |
|---|---|---|---|---|---|---|
| TEM image, HRTEM | Yes | `tem` | `PlaneWave`, `CTF` | Counts, the image without noise | | Native, Other software |
| Parallel-beam diffraction | Yes | `diffraction` | `PlaneWave.diffraction_patterns` | Unscaled intensities | No noise | Native, Other software, Experiment |
| Exit wave | Yes | `exit_wave` | `Waves` | Complex wave, phase, amplitude | No vibration, because an average has no phase | Native |
| STEM: BF, ADF, HAADF, any ring | Yes | `stem` | `Probe.scan`, `AnnularDetector` | One image per detector | | Native, Physics, Experiment |
| Differential phase contrast | Yes | `stem`, detector `quadrant` | `SegmentedDetector` | Two difference images | Four quadrants, not turned | Native, Physics |
| CBED | Yes | `cbed` | `Probe.build` | Pattern | One probe position | Native, Physics, Other software |
| 4D-STEM | Yes | `4dstem` | `PixelatedDetector` | All patterns, virtual images, centre of mass | 1 GB; larger from a script | Native, Physics |
| PRISM | Yes | `scan.prism_interpolation` | `SMatrix` | As STEM and 4D-STEM | Not with beam tilt; not with abTEM below 1.1 | Native; exact at interpolation 1 |
| Position-averaged CBED | From 4D-STEM: **Average pattern** | `4dstem` | | | | Native |
| Bloch waves | Script | | `BlochWaves`, `StructureFactor` | | | Not verified here |
| Core-loss EELS and EDX maps | Script | | `transition_potential_scan` | | Needs GPAW | Not verified here |
| Phonon-loss and momentum-resolved spectra | Script | | `phonon_loss_diffraction_patterns` | | | Not verified here |
| Magnetic specimens | Script | | `VectorPotentialArray`, `MagneticFieldArray` | | | Not verified here |

## Specimen and scattering

| Capability | Window | API | Limits here | How verified |
|---|---|---|---|---|
| Scattering factors: Lobato, Kirkland, Peng | Yes | `numerics.parametrization` | | Native |
| Slice thickness | Yes | `numerics.slice_thickness_angstrom` | 0.1 to 10 Å | Native |
| Infinite or finite projection | Yes | `numerics.projection` | | Native |
| Grid | Yes | `numerics.grid_points` | Same number along both sides, up to 4096 | Native |
| Frozen phonons, one or several amplitudes | Yes | `thermal` | Independent atoms, same amplitude in every direction | Native, Physics |
| Frozen phonons with a tensor per atom, or from dynamics | Script | | | Example script ran |
| Thickness series | Yes | `thickness_step_angstrom` | Images, diffraction, exit waves | Native, Physics |
| Charge densities from DFT | Script | | Needs GPAW | Not verified here |
| Partly occupied sites | Warning | | One atom per site is used | Tested |
| Turning a cell that is not rectangular | Yes | | Exact supercells only, made by this project | Physics; see [Crystallography](../CRYSTALLOGRAPHY.md) |
| Straining a cell to fit (`orthogonalize_cell`) | No, on purpose | | It can undo a tilt without a message | Tested |

## Lens, probe and illumination

| Capability | Window | API | Limits here | How verified |
|---|---|---|---|---|
| Defocus, Cs, C5, two-fold astigmatism, coma | Yes | `microscope` | | Native, Physics |
| Higher aberrations: C23, C32, C34, C41, C43, C45, C52, C54, C56 | Yes | `microscope.higher_aberrations` | abTEM's names; other names must be converted | Native |
| Objective aperture | Yes | `microscope.objective_aperture_mrad` | Round, centred | Native |
| Focus spread as a damping envelope | Yes | `microscope.focal_spread_angstrom` | Images | Native, Physics |
| Focus spread as an average over focus | Yes | `numerics.focal_samples` | Images and probes | Physics |
| Beam angular spread as a damping envelope | Yes | `microscope.angular_spread_mrad` | Images | Native, Physics |
| Beam tilt | Yes | `microscope.beam_tilt_*` | Up to 50 mrad | Physics |
| Precession: an average over tilts | Script | | | Not verified here |
| Defocus series | Parameter sweep | | One run per focus | Tested |
| Defocus series from one exit wave | Example script | | | Native |
| Phase plates, Zernike, Wiener filter | Script | | | Not verified here |

## Scans and detectors

| Capability | Window | API | Limits here | How verified |
|---|---|---|---|---|
| Grid scan of a chosen or automatic area | Yes | `scan` | Rectangular, along the screen axes | Native, Physics |
| Line scan, free positions | Script | | | Not verified here |
| Source size | Yes | `probe.source_size_angstrom` | Gaussian | Tested |
| Dose and counting noise | Yes | `scan.dose_per_angstrom2` | Ideal detector. 4D patterns have no noise | Tested |
| Rings with any angles, several at once | Yes | `scan.detectors` | Refused beyond the angles that the calculation holds | Native |
| More segments, turned segments, detector sensitivity | Script | | | Not verified here |
| Scan distortion, MTF, line profiles, radial averages | Script | | | Not verified here |
| Centre of mass, virtual detectors | Yes | `4dstem` | | Physics |
| Integrated centre of mass (iDPC) | Script | | | Not verified here |
| Ptychography | Use other software on the exported data | | | |

## Running and saving

| Capability | Window | API | Limits here | How verified |
|---|---|---|---|---|
| Processor | Yes | `numerics.device="cpu"` | | Tested |
| Graphics card | Yes, if CuPy and an NVIDIA card are found | `"gpu"` | Not in the Windows installer | **Never run**: no card was available |
| Progress and cancelling | Yes | `progress` | Scans report a percentage | Tested |
| Batches | Parameter sweep; example script for folders | | | Tested |
| Raw numbers | Export: NPZ and 32-bit TIFF | `SimulationResult.channels`, `.arrays` | | Tested |
| Files larger than memory (Zarr) | Example script | | | Ran |
| HyperSpy, xarray, quantEM objects | Script | | Those packages | Not verified here |
