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

- Cubic crystals work along common zone axes. Si was checked along [001], [110],
  [111], [112], [123], [012], [103], [113] and [114].
- Hexagonal Ti works along [001], [100], [110] and [120], but not along [101].
- The search for a cell is limited, so a blocked orientation is not proof that no
  suitable cell exists.
- The rotation about the beam matters too. **Zone axis** chooses one that puts a
  lattice row horizontally, which usually makes the cell fit. A further free turn
  can undo that.

For any other tilt, use **Cut finite specimen**. The piece can be turned freely,
but it has edges, and its diffraction spots are broadened by its size.

## Signs and units

Positive defocus is underfocus: abTEM's `defocus` equals −C10. A single carbon
atom at 200 kV turns dark at +30 nm and bright at −30 nm *(tested)*.

Defocus is measured from the face of the calculation box where the beam leaves,
which is abTEM's reference plane, not from the specimen. Finite specimens and
sheets are centred in their box, so the middle of the specimen is half a box
height further away. At the middle of the specimen the defocus is therefore

    defocus shown = defocus entered − box height / 2

For example, 5 nm with a 32 Å box is 3.4 nm at the specimen's centre. Adding
vacuum makes the box taller and shifts the focus, even though the atoms have not
moved. The window shows the value at the specimen's centre under the defocus
field, and each result records the distance as
`preparation.specimen_centre_to_exit_face_angstrom` *(tested)*. To compare
results from boxes of different height, keep the value at the centre equal.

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

The presets are starting values, not calibrations of real instruments. They are
the same values as in earlier versions.

| Preset | Voltage | Cs | Focus spread | Angular spread |
| --- | --- | --- | --- | --- |
| Low-voltage TEM | 80 kV | 0.12 µm (1200 Å) | 0.8 nm | 1.2 mrad |
| HRTEM 200 kV, Cs-corrected | 200 kV | 0 (0.001 Å) | 0.4 nm | 0.3 mrad |
| HRTEM 300 kV, Cs-corrected | 300 kV | 0 (0.001 Å) | 0.3 nm | 0.2 mrad |
| Conventional 300 kV | 300 kV | 1.2 µm (12 000 Å) | 0.8 nm | 0.5 mrad |

**Cs in the low-voltage and conventional presets is very small.** An uncorrected
objective lens typically has a Cs of about 0.5 to 3 mm, which is hundreds to
thousands of times larger. If you are simulating an uncorrected microscope, enter the
Cs of your instrument.

## What the image values mean

**TEM image.** abTEM gives the intensity for a beam of unit intensity. The
workbench multiplies it by the dose and the pixel area, draws Poisson noise from
the result, then scales the image so that its darkest pixel is 0 and its
brightest is 1.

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
- Values are not electron counts and cannot be compared quantitatively with a
  camera.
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
- Fixed settings: Lobato scattering factors, infinite projection, slices of 1 Å,
  isolated neutral atoms, calculation on the processor (CPU).

## What is not modelled

- Thermal vibration (frozen phonons, Debye–Waller factors), and so thermal
  diffuse scattering. High-angle spots come out too strong.
- Inelastic scattering: plasmon and core losses, and the background they cause.
- Bonding and charge transfer. Atoms are neutral and independent.
- Beam damage and specimen drift. Dose affects noise only.
- The detector: no modulation transfer function (MTF), no gain or readout noise.
- The objective aperture. No angular cut-off is applied to the image.
- Convergent beams, and with them CBED, STEM and 4D-STEM. Diffraction uses a
  parallel beam.
- Amorphous support films and contamination, unless you add their atoms yourself.

A simulation that resembles your image supports a model. It does not prove it:
other structures, thicknesses and focus values can look the same.

## Where the evidence is

- [SCIENTIFIC_VALIDATION.md](SCIENTIFIC_VALIDATION.md): independent audit against
  direct ASE and abTEM calculations.
- [SCIENTIFIC_RESOLUTION.md](SCIENTIFIC_RESOLUTION.md): how each finding was
  resolved, and the exact orientation policy.
- `tests/test_core.py`, `tests/test_ctf_units.py`, `tests/test_scientific_*.py`:
  the tests themselves.
