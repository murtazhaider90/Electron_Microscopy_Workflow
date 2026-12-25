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
| How strong is the contrast, in numbers? | No | Grey levels are scaled for each image, and the detector is not modelled |
| Is there charge transfer or bonding? | No | Atoms are treated as isolated and neutral |
| How bright are high-angle spots, or the background? | No | Atoms are at rest. Real ones vibrate |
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
5. **Open your image** with **Compare with experiment…** and enter its pixel size.
6. **Try to prove yourself wrong.** Simulate the next most likely structure, a tilt a
   few degrees away and another thickness. If they match as well, the image does not
   decide between them.

Expect real images to have lower contrast. A large part of that well-known difference
comes from [the blur of the camera](https://doi.org/10.1103/PhysRevLett.102.220801),
which is not simulated here. Vibration, contamination and drift reduce it further.
Compare patterns and positions, not contrast values.

## Tilting: particle, sheet or crystal

- **Particles** can be simulated at any angle.
- **Crystals** only at angles where the lattice fits a rectangular box, such as common
  zone axes. A few degrees off a zone axis, cut a finite piece. Its edges and broadened
  spots are not in your specimen.
- **Sheets** face on, or as a cut piece at any tilt.

## Allowing for vibration by hand

For a crystal of one element, multiply the intensity of each simulated spot by
exp(−B g² / 2), where g = 1/d and B = 8π²⟨u²⟩ is the usual temperature factor in Å².
Measured spots at high angle are weaker than simulated ones by about this factor. This
holds for thin specimens.

## Reporting it

Give enough for someone else to repeat it. A template:

> TEM images were simulated with Electron Microscopy Workbench 2.0.0, which uses abTEM
> [version] [1] and ASE [version] [2]. The multislice method was applied to a potential
> of independent neutral atoms at rest (Lobato–Van Dyck scattering factors) with
> 1 Å slices and [N × N] grid points, giving [value] Å pixels. The model was
> [structure, source, size, thickness], viewed along [direction]. Imaging parameters
> were [voltage] kV, defocus [value] nm (positive: underfocus, from the specimen
> centre), Cs = [value] µm, focus spread [value] nm and beam angular spread [value] mrad
> (1/e widths), and a dose of [value] e⁻ Å⁻² with Poisson noise. Thermal vibration,
> inelastic scattering and the detector response were not included.

Every value is under **Details** of the result and in its JSON record. The
[README](../README.md#cite) has references 1 and 2. Attach the `.emw` project or the
replay folder as supplementary data.

## If something looks wrong

Compare with the [limits](SCIENCE_NOTES.md#what-is-not-modelled) first. If a result
still contradicts a measurement, please report it with the project file, your
measurement and its conditions. That is the most useful report this project can get.
