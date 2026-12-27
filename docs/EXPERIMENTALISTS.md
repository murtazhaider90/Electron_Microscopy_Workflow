# For experimentalists

What you can conclude from a simulated image, how to compare it with your own, and
how to report it. No programming is needed. [Verification](VERIFICATION.md) has the
evidence behind the statements here.

## What to trust

| Question | Use it? | Why |
| --- | --- | --- |
| How does this particle look from that direction? | Yes | The simulated angle matches the angle on screen. Checked against ASE's drawing and published tilt experiments |
| Which zone axis or tilt am I at? | Yes | Spot positions, missing reflections and spots that vanish with tilt agree with experiment |
| What is the lattice spacing of this spot? | Yes, if the model has the right lattice constant | The spacing comes from your model, not from the simulation |
| How does contrast change with defocus or thickness? | Yes, for trends | Compare a series, not one image |
| Is this spot stronger than that one? | With care | The strong graphene spots are within about 15 %. One bilayer ratio is off by more |
| Which atom is heavier in a dark-field scan? | With care | Published signal ratios are met within about 10 to 15 %. Thickness, vibration and small detector angles change the order |
| How strong is the contrast, in numbers? | No | The raw values assume an ideal detector. Real ones blur and amplify |
| Is there charge transfer or bonding? | No | Atoms are treated as isolated and neutral |
| How bright are high-angle spots? | Only with vibration switched on | Real atoms vibrate. Set the amplitude for your material and temperature |
| How strong is the background? | No | Inelastic scattering is not included |
| What do edge fringes or the phase of a particle say about its thickness? | No | The average potential can be about 50 % too high |

## Before you compare

Collect these for your micrograph. A simulation cannot make up for a wrong one.

- [ ] Voltage
- [ ] Pixel size, calibrated on a known lattice
- [ ] Cs, or that the microscope is corrected
- [ ] Defocus, and **its sign convention**. Here, positive is underfocus
- [ ] Focus spread and angular spread, and how your data sheet defines their widths
- [ ] Dose in electrons per Å²
- [ ] Specimen: structure file, thickness along the beam, tilt

## A comparison that holds up

1. **Start with diffraction.** It does not depend on defocus. Match the zone axis and
   spacings first. If they do not fit, the model or the tilt is wrong.
2. **Set the thickness.** Repeat the crystal cell, or build the particle at its real
   size.
3. **Simulate a defocus series** around your value, not a single image, with
   **Simulate → Parameter sweep…**.
4. **Check the numerics.** Repeat one image at the next higher quality. If the features
   you interpret change, use the higher quality.
5. **Open your image** with **Compare with experiment…**, check its pixel size, and align it.
6. **Try to prove yourself wrong.** Simulate the next most likely structure, a tilt a
   few degrees away and another thickness. If they match as well, the image does not
   decide between them.

Expect real images to have lower contrast. A large part of that well-known difference
comes from [the blur of the camera](https://doi.org/10.1103/PhysRevLett.102.220801),
which is not simulated here. Vibration, contamination and drift reduce it further.
Compare patterns and positions, not contrast values.

## Comparing with numbers

This tutorial compares a measured atomic-resolution scan with a simulation, step by step. It uses a real
image of silicon along [110] that is stored with the documentation, so you can repeat it. The comparison
[window](USER_GUIDE.md#compare-with-your-own-image) does steps 1 to 4 without programming. The functions
belong to `abtem_ase_workbench.application` and can be used in [scripts](SCRIPTING.md).

**1. Open the measurement.** Values and data type stay as they are in the file.

```python
from abtem_ase_workbench.application.measured import load_measured

image = load_measured("scan.dm4")  # also DM3, MRC, EMD, SER, TIFF, NPY, PNG
print(image.calibration, image.microscope, image.notes)
```

DM3, DM4, MRC, EMD and SER need two more packages: `pip install "abtem-ase-tem-tool[microscopy]"`.
A missing pixel size or voltage is reported as unknown, never guessed.

**2. Take the raw simulation**, not the picture:
`simulation = SimulatedData.from_result(result, "HAADF")`.

**3. Align and compare.** `raw` is the measurement from step 1.

<!-- tested: silicon -->
```python
from abtem_ase_workbench.application.analysis import compare_images
from abtem_ase_workbench.application.registration import register_periodic

match = register_periodic(
    simulation.array,
    simulation.calibration.pixel,
    raw.array,
    raw.calibration.pixel,
    rotation_deg=-3,
    blur_angstrom=0.4,
)
print("Pixel size from the lattice:", match.pixel_angstrom, "in the file:", raw.calibration.pixel)

numbers = compare_images(raw.array, match.model, scaling="scale and offset")
print("Correlation", numbers.ncc, " unexplained contrast", numbers.r_contrast)
```

`rotation_deg` is how far your lattice is turned against the simulation, counter-clockwise, to about 3°.
The fit then finds position, pixel size, rotation and scan distortion. For particles, use `register`.

**4. Judge the number.** A correlation is limited by noise. If you have two scans of the same area,
`register(first, second, "affine").ncc` shows how well the measurement agrees with itself. A perfect model
reaches the square root of that value, not 1.

**5. Test wrong answers.** Repeat step 3 with another thickness, tilt or structure. For TEM images,
`tableau_requests` and `rank_candidates` in `application.tableau` do this for thickness and defocus and say
how many combinations match equally well.

**6. Save.** `save_numbers` writes unscaled values, `save_figure` a figure in millimetres with scale bar
and colour bar. Both store every step and setting.

What the numbers mean:

| Number | Good for | Blind to |
| --- | --- | --- |
| `ncc`, correlation | Is the pattern right? | Brightness and contrast |
| `r_contrast`, 0 is perfect and 1 is no better than a flat image | How much of the contrast is explained? | Absolute signal, if the scale was fitted |
| `r_factor` | Diffraction, or background removed | Looks good for any image with a bright background |
| `residual` | Where does it fail? | – |

Name the `scaling` that you used when you report a number. With `scale and offset`, contrast is fitted and
therefore not tested.

**Many structures or settings.** One saved request can be run over a folder:

```text
python -m abtem_ase_workbench.application.batch setup.emwrun particles/*.xyz --output results
```

[Validation](validation/README.md) shows complete examples with their results.

## Tilting: particle, sheet or crystal

- **Particles** can be simulated at any angle.
- **Crystals** only at angles where the lattice fits a rectangular box, such as common
  zone axes. A few degrees off a zone axis, cut a finite piece. Its edges and broadened
  spots are not in your specimen.
- **Sheets** face on, or as a cut piece at any tilt.

## Scans: STEM, CBED and 4D-STEM

- [ ] Probe semi-angle, and the **real** inner and outer angles of each detector. Ask how they were
      calibrated; nominal values can be wrong
- [ ] Defocus of the probe, from the middle of the specimen. Positive focuses it deeper
- [ ] Vibration on, for any detector that starts above about 50 mrad
- [ ] Source size. Without it, atoms look sharper than in any real image
- [ ] **Atom placement** set to *Exact places*, as in every new session. *Shared on the grid* can make equal
      atoms look unequal

To scan one feature, select its atoms and press **Centre on selected atoms**.

## Allowing for vibration

Set **Vibrating copies** under **Vibration and thickness** to 8 for a look and 30 or
more for numbers, and the amplitude for each
element. From a temperature factor B in Å², the amplitude is √(B / 79). Results get smoother
with more copies.

By hand: for a crystal of one element, multiply the intensity of each simulated spot by
exp(−B g² / 2), where g = 1/d and B = 8π²⟨u²⟩ is the usual temperature factor in Å².
Measured spots at high angle are weaker than simulated ones by about this factor. This
holds for thin specimens.

## Reporting it

Give enough for someone else to repeat it. A template:

> TEM images were simulated with Electron Microscopy Workbench [version], which uses abTEM
> [version] [1] and ASE [version] [2]. The multislice method was applied to a potential
> of independent neutral atoms [at rest / with N frozen-phonon configurations] (Lobato–Van Dyck scattering factors) with
> 1 Å slices and [N × N] grid points, giving [value] Å pixels. The model was
> [structure, source, size, thickness], viewed along [direction]. Imaging parameters
> were [voltage] kV, defocus [value] nm (positive: underfocus, from the specimen
> centre), Cs = [value] µm, focus spread [value] nm and beam angular spread [value] mrad
> (1/e widths), and a dose of [value] e⁻ Å⁻² with Poisson noise. Inelastic scattering and the detector response were not included.

For scans, add: probe semi-angle, detector angles, scan step, source size, probe box, and for
vibration the number of copies and the amplitudes.

Every value is under **Details** of the result and in its JSON record. The
[README](../README.md#cite) has references 1 and 2. Attach the `.emw` project or the
replay folder as supplementary data.

## If something looks wrong

Compare with the [limitations](LIMITATIONS.md) first. If a result
still contradicts a measurement, please report it with the project file, your
measurement and its conditions. That is the most useful report this project can get.
