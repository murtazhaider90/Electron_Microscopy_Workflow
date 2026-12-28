# Science notes

What the workbench calculates, the conventions it uses and where it stops. ASE
holds the atomic structure. abTEM calculates the electron scattering. The
workbench passes your specimen, orientation and settings to them and adds no
scattering physics of its own.

Each statement marked *(tested)* is checked by the automated tests.

## Corrected in 2.0: beam angular spread

Versions before 2.0 passed the beam angular spread to abTEM in radians, but
abTEM expects milliradians. The value that reached abTEM was therefore 1000
times too small, and the damping of fine detail by partial spatial coherence was
practically absent.

- Affected: every TEM image made before 2.0 with a nonzero angular spread. That
  includes all four presets and the default of the Python function (1.2 mrad).
- Not affected: diffraction patterns, and images made with zero angular spread.
- Now: an angular spread of 1.2 mrad gives the same image as abTEM called
  directly with 1.2 mrad *(tested)*.

Earlier images can differ visibly from new ones, most strongly far from focus or
with a large spherical aberration. Repeat them if you rely on fine detail.

Each result's JSON record gives the value sent to the engine as
`engine_angular_spread_mrad`. TEM records without that entry predate the correction.

## The orientation you see is the orientation simulated

- The viewer and the simulation share one 3×3 rotation matrix, held in full
  (float64) precision. It is stored unchanged in results, projects and replay
  bundles *(tested)*.
- Angles on screen are for reading only. The matrix is never rebuilt from them.
- The columns of the matrix are screen right, screen up and the beam axis, in
  specimen coordinates. abTEM's beam travels along +z, which is the third column.
  The viewer draws atoms with a larger z in front, so the side of the specimen
  facing you is the side where the beam leaves it.
- The viewer has no perspective, so what overlaps on screen overlaps along the
  beam.
- The image is turned from abTEM's array order to screen order after the
  calculation. This affects the picture only. An atom that is right of centre in
  the viewer is right of centre in the image *(tested on an asymmetric
  particle)*.
- Simulation works on a copy. Your specimen is not changed *(tested)*.

## Which orientations can be simulated

| Specimen | Supported | Blocked |
| --- | --- | --- |
| Finite particle | Any orientation, if the box is rectangular and contains every atom | Box too small, or not rectangular |
| 2D material | Plan view, with the sheet in the screen plane and any in-plane turn that the cell search can fit | Any out-of-plane tilt |
| 3D crystal | Orientations for which a rectangular repeating cell exists and is found | All others |
| Repeating in one direction | None | All. Cut a finite specimen instead |

abTEM calculates on a rectangular, repeating box. A tilted crystal fits into such
a box without distortion only if the tilt lines up with its lattice. Otherwise,
the crystal would have to be strained to fit, and you would be looking at a
different material. The workbench stops instead and says so *(tested)*. It
accepts a cell only if it is an exact repeat of your lattice to within 10⁻⁸ Å.

In practice:

- Cubic crystals work along every zone axis, up to a size limit. Si was checked along
  [001] to [134], among others.
- Hexagonal Ti works along [001], [100], [110] and [120], but not along [101], where
  no exact cell exists.
- The search stops at 100 lattice steps and 500 000 atoms, so a blocked orientation is
  not always proof that no suitable cell exists. [Crystallography](CRYSTALLOGRAPHY.md)
  has the exact condition.
- The rotation about the beam matters too. **Zone axis** chooses one that puts a
  lattice row horizontally, which usually makes the cell fit. A further free turn
  can undo that.

For any other tilt, use **Cut finite specimen**. The piece can be turned freely,
but it has edges, and its diffraction spots are broadened by its size.

## Signs and units

Positive defocus is underfocus: abTEM's `defocus` equals −C10. A single carbon
atom at 200 kV turns dark at +30 nm and bright at −30 nm *(tested)*.

Both windows measure defocus from the **middle of the specimen**. abTEM itself
measures it from the face of the calculation box where the beam leaves, so adding
vacuum used to shift the focus although no atom had moved. The distance is now
added before the engine is called, and the record states both values
(`defocus`, `engine_defocus_angstrom`, `defocus_reference`) *(tested)*. The older
functions in `backend` keep abTEM's convention unless
`defocus_reference="specimen_centre"` is given.

## What counts as a particle

XYZ files have no cell, and CIF and POSCAR files always claim to repeat in all
directions, even for one particle in an empty box. The program therefore decides
from the atoms:

- If at least 5 Å across every repeating lattice plane is empty, the specimen is
  one particle. It is simulated without neighbours, and joined first if the file
  stores it across the cell boundary.
- If the specimen does repeat and the chosen angle can be represented exactly, it
  is simulated as repeating.
- Otherwise the ASE window simulates exactly the atoms shown, without neighbours,
  and says so. The standalone window asks you to cut a finite piece.
- A particle without a suitable box gets a cube that holds it at every angle.

Positions relative to each other and the view matrix are never changed, and a
finite specimen never becomes periodic *(tested)*.

| Quantity | In the window | Core API (`core.models`) | Older functions (`backend`) |
| --- | --- | --- | --- |
| Accelerating voltage | kV | kV | V |
| Defocus | nm | Å | Å |
| Spherical aberration Cs, C5 | µm | Å | Å |
| Astigmatism, coma | nm | Å | Å |
| Directions of astigmatism and coma | degrees | degrees | radians |
| Focus spread | nm | Å | Å |
| Beam angular spread | mrad | mrad | radians |
| Dose | e⁻/Å² | e⁻/Å² | e⁻/Å² |
| Diffraction angle limit | mrad | mrad | mrad |
| Pixel size, TEM image | | Å | Å |
| Pixel size, diffraction | | 1/Å | 1/Å |

1 nm = 10 Å, 1 µm = 10 000 Å and 1 mm = 10⁷ Å. Diffraction spacing is g = 1/d,
without a factor of 2π.

### Focus spread and angular spread: which width?

Instrument data sheets may give a standard deviation, a 1/e width or a full width
at half maximum. These differ, so check before you copy a number.

- **Focus spread** is the 1/e width of the distribution. abTEM 1.0.10 and 1.1.0
  both document it so.
- **Beam angular spread** is documented differently: abTEM 1.0.10 calls it the
  standard deviation, and 1.1.0 calls it the 1/e width. The formula is the same in
  both, exp[−(α/2)² |∇χ|²], so equal input gives equal damping. That formula
  corresponds to an illumination distribution exp(−θ²/α²), for which α is the 1/e
  width. Treat the value as a 1/e width in either version.

To convert from a standard deviation σ, use √2 σ.

## Microscope presets

The presets are starting values, not calibrations of real instruments.

| Preset | Voltage | Cs | Focus spread | Angular spread |
| --- | --- | --- | --- | --- |
| Low-voltage (Cs-corrected) | 80 kV | 0.12 µm (1200 Å) | 0.8 nm | 1.2 mrad |
| HRTEM 200 kV, Cs-corrected | 200 kV | 0 (0.001 Å) | 0.4 nm | 0.3 mrad |
| HRTEM 300 kV, Cs-corrected | 300 kV | 0 (0.001 Å) | 0.3 nm | 0.2 mrad |
| Conventional 300 kV | 300 kV | 1.2 mm (1.2 × 10⁷ Å) | 0.8 nm | 0.5 mrad |

**Corrected in 2.0.** The conventional preset had Cs = 1.2 µm, 1000 times too
small. It is now 1.2 mm with 58.3 nm underfocus, the values that
[EPFL's electron microscopy centre](https://www.epfl.ch/research/facilities/cime/wp-content/uploads/2019/02/Chapter-5-Cs-TEM-vs-Cs-STEM.pdf)
gives for an uncorrected 300 kV instrument. The low-voltage preset keeps Cs =
0.12 µm, which only a corrected microscope has, and is now labelled that way. If
your microscope differs, enter its own values.

## What the image values mean

**TEM image.** abTEM gives the intensity for a beam of unit intensity. The
workbench multiplies it by the dose and the pixel area, draws Poisson noise from
the result, then scales the image so that its darkest pixel is 0 and its
brightest is 1.

**Raw values.** Since 2.1, every result also keeps the unscaled numbers: electrons per
pixel, intensity without noise, or fractions of the beam. Choose them with **Show** above
the picture, or export them. What follows describes the standard picture.

**Diffraction.** abTEM gives the intensity of each diffracted beam. The central
beam is removed unless you keep it, and the pattern is scaled from 0 to 1 in the
same way. No noise is added.

**Compress brightness** in the results view changes only the display: it shows
intensities over several powers of ten together. The stored values stay linear.
Results made with the older `log_scale` option store ln(1 + intensity) instead and
are labelled **Log-scaled**.

It follows that:

- Grey levels of two results are not on the same scale. The same specimen in a
  weak and a strong contrast setting can look equally contrasty.
- Values of the standard picture are not electron counts. The raw **Counts** are, for an
  ideal detector. A real camera also blurs and amplifies.
- Within one linear diffraction pattern, the values of spots are proportional to
  their intensities. Read them below the image. Do not judge them by eye while
  **Compress brightness** is on.
- The same seed, specimen, settings and library versions give the same image apart
  from rounding. Rounding can shift the noise in a few pixels: in repeated runs of
  one 64-point test, fewer than 1 % of pixels changed, by 0.0005 at most on the
  scale from 0 to 1. Other versions or computers can differ slightly more.

## Numerical settings

- The grid has the same number of points along both sides of the box, so pixels
  are not square when the box is not. Scale bars use the measured pixel sizes.
- **Quality** sets that number. It is not a statement of accuracy. To test
  convergence, repeat a run with a finer grid and compare.
- Defaults: Lobato scattering factors, infinite projection, slices of 1 Å, isolated
  neutral atoms, calculation on the processor (CPU). All but the neutral atoms can be
  changed under **Calculation details**. [Numerics](NUMERICS.md) shows their effect.

## What is not modelled

Inelastic scattering, bonding, the detector's blur and gain, beam damage and drift. Atoms are at
rest unless you switch vibration on. [Limitations](LIMITATIONS.md) has the full list and what each
point does to a comparison.

A simulation that resembles your image supports a model. It does not prove it:
other structures, thicknesses and focus values can look the same.

## Where the evidence is

- [VERIFICATION.md](VERIFICATION.md): comparison with other software and with
  published measurements.
- [SCIENTIFIC_VALIDATION.md](SCIENTIFIC_VALIDATION.md): independent audit against
  direct ASE and abTEM calculations.
- [SCIENTIFIC_RESOLUTION.md](SCIENTIFIC_RESOLUTION.md): how each finding was
  resolved, and the exact orientation policy.
- `tests/test_core.py`, `tests/test_ctf_units.py`, `tests/test_scientific_*.py`:
  the tests themselves.
