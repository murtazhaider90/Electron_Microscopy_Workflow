# Comparison with measured images and patterns

Complete measured data against simulations: one diffraction pattern and two atomic-resolution scans, from
open repositories. This is **experimental validation**. Whether the program solves its equations correctly is a
separate question, answered in [Verification](../VERIFICATION.md).

| Case | Result | What it supports |
| --- | --- | --- |
| [Gold rings](#gold-nanoparticles-ring-pattern) | Seven rings within 0.5 % of the expected radii. Ring intensities 20 % off | The pattern is face-centred cubic. Intensities are **not** good enough to tell gold from aluminium |
| [Silicon [110]](#silicon-110-haadf) | Correlation 0.78 of at most 0.82 with this noise. Averaged cell: 0.98 | Column positions and shape. Atom pairs 1.28 Å apart, simulated 1.36 Å |
| [Strontium titanate [001]](#strontium-titanate-001-haadf) | Correlation 0.50 in a noisy image. Averaged cell: 0.96 | Positions and the order of brightness. **Titanium columns are much brighter than simulated** |

Repeat it with `python docs/validation/compare.py`. The simulations come from
[`simulate.py`](simulate.py), sources and licences are in [`data/README.md`](data/README.md), and
`tests/test_experimental_validation.py` holds the results. No published paper describes these three files, so
thickness, tilt and detector angles are not known. That is the main limit of this page. The
[protocol](PROTOCOL.md) describes measurements that would test more.

## What was known and what was fitted

| | Gold rings | Silicon | Strontium titanate |
| --- | --- | --- | --- |
| Read from the file | 200 kV, exposure 0.5 s, camera | 200 kV, camera length 105 mm | 200 kV, probe 25.0 mrad, camera length 85 mm |
| Assumed | Gold, 4.0786 Å; round grains of 25 Å in all directions | Silicon [110], no tilt | SrTiO₃ [001], no tilt; vibration amplitudes |
| Varied, all results reported | Aluminium instead of gold | 50, 100, 200 Å; 15, 20, 25 mrad; inner angle 50, 70, 90 mrad | 50, 100 Å; inner angle 50, 70, 90 mrad |
| Fitted | Centre, pixel size, smooth background, one scale, one width | Lattice vectors, position, gain, offset, blur | The same |

Ranges were chosen before the first comparison.

The outer detector angle was taken as 160 mrad. Specimen preparation is not documented for any of the files.

### A correction made on the way

In the first simulations, equal silicon atoms came out unequal. That was visible without any measurement and had three
causes, which were removed one after the other:

1. abTEM's own placement shares each atom between grid points ([Numerics](../NUMERICS.md#atoms-between-grid-points)).
   All three cases were repeated with exact placement.
2. For silicon, slices of 1.92 Å did not fit the layers of atoms
   ([Numerics](../NUMERICS.md#two-crystals-light-and-heavy)).
3. Five copies of the vibrating crystals were too few. Now there are 20.

| | First | Now | Measured |
| --- | --- | --- | --- |
| Silicon: distance of a pair | 1.40 Å | 1.36 Å | 1.28 Å |
| Silicon: dip between the atoms | 0.42 | 0.33 | 0.38 |
| Silicon: correlation, whole image | 0.779 | 0.782 | – |
| Titanate: titanium over strontium | 0.45 | 0.47 | 0.77 |
| Gold rings: R factor | 0.18 | 0.20 | – |

With five copies and the first two causes removed, the distance came out as 1.32 Å. That better match was chance. The gold
rings now fit the measurement slightly worse, and diffsims slightly better.

## Gold nanoparticles, ring pattern

![Left: measured rings on one half, simulated rings on the other. Right: radial profiles on a logarithmic scale, and the share of each ring.](gold_rings.png)

512 random orientations of one grain were simulated as finite particles with vibration, and averaged.

- **Positions.** After fitting one pixel size, the seven clear rings lie within 0.5 % of the radii of a
  face-centred lattice. The fitted pixel is 8.7 % larger than the one in the file, so the camera length in the
  file is not calibrated. Because the pixel is fitted, the lattice constant itself is not tested.
- **Intensities.** R = 0.20 over eight rings. The simulation has too little in 111 (−17 %) and 222 (−41 %), and too much
  in 331 and 400. Rings 311 and 222, and 331 and 420, overlap, and the background had to be fitted under them, so
  the small rings are uncertain by more than the difference between two halves of the pattern suggests.
- **Independent software.** diffsims, which calculates single scattering only, gives R = 0.18. The
  two calculations agree within 5 %, as they should for grains this small.
- **Test of the test.** Aluminium has the same lattice type. Its intensities fit slightly *better*
  (R = 0.17). So this pattern cannot confirm the element, and an R of 0.2 must not be read as proof of a
  model. Preferred orientation, larger grains and the background are possible reasons for the misfit. They
  were not examined.

## Silicon [110], HAADF

![Measured, simulated and difference images of silicon atom pairs, the averaged unit cell, and a line through the brightest pair.](silicon.png)

- **Whole image.** Correlation 0.78 over 147 456 pixels. Two scans of the same area agree with each other by
  0.67, so even a perfect model could only reach √0.67 = 0.82. Corrected for noise: 0.96.
- **Wrong position.** Shifted by half a cell, the correlation is −0.47.
- **Averaged cell** (50 cells). Correlation 0.98. The rest is 3.0 times the noise, so a real difference remains. The
  measured pair is 1.28 Å apart, against 1.36 Å in the simulation and in the crystal. The difference is one
  pixel of the measurement; its reason is not known. The dip between the atoms is 0.38 deep, against 0.33.
- **What it cannot decide.** Between 50 and 100 Å, with any of the probe angles and detectors, the correlation stays
  between 0.779 and 0.782. Only 200 Å fits worse (0.744). The blur (0.3 Å) stands for source size, vibration of the microscope and focus together.
- **Calibration.** The lattice gives 0.0837 and 0.0847 Å per pixel, the file 0.0867 Å.

## Strontium titanate [001], HAADF

![Measured, simulated and difference images of strontium titanate, the averaged unit cell, and a line through strontium.](strontium_titanate.png)

- **Whole image.** Correlation 0.50. There is only one scan, so the limit set by noise is unknown. Half a cell to
  the side it is −0.23, and with strontium and titanium exchanged 0.38.
- **Averaged cell** (133 cells). Correlation 0.96; the rest is 2.9 times the noise.
- **Disagreement.** Above the background, titanium columns have 0.77 of the signal of strontium, but only 0.47 in
  the best simulation. Changing thickness or inner angle within the ranges above does not remove it. Possible reasons are
  a smaller inner angle than assumed, tilt, a surface layer or a thicker specimen. The file does not allow a
  decision, so none is claimed. That the crystal is strontium titanate was also taken from its lattice and
  the order of brightness; the file does not name it.

## Uncertainty

- Pixel sizes and distortions come from the lattice of the image, with an error of about 0.05 pixels. They are
  thereby removed from the comparison, not tested.
- Distortion that changes within the image stays: 4 × 4 parts move by 0.04 Å (silicon) and 0.08 Å (titanate)
  against the model, root mean square.
- Vibration was averaged over 20 copies. Equal columns of silicon still differ by a few per cent by chance, so
  differences of that size between measurement and simulation mean nothing. A first run with five copies gave
  up to 10 %.
- Gain and offset of the detector are unknown and fitted. **Absolute intensity is therefore not tested here.**
  [Published detector signals](../VERIFICATION.md#dark-field-signals) test it for atoms and thin sheets.
