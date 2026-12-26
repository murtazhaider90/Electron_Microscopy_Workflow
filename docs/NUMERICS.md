# Numerics and convergence

How large the errors of the calculation itself are, and which setting to change. These errors
come on top of those of the physics ([Limitations](LIMITATIONS.md)). All numbers were measured with
this program and abTEM 1.1.0.

## In short

| You calculate | Start with | Then check |
| --- | --- | --- |
| Images of a few nanometres | **Standard**, pixels of 0.1 Å or less | **Fine** |
| Diffraction | **Standard** | Spots at high angle with **Fine** |
| BF and ADF scans | **Standard** | Box of 20 Å or more |
| HAADF scans | The grid that the window asks for, often 1024 | Vibration with 30 or more copies |
| Anything you publish | | Twice the grid, half the slices, twice the copies |

**Change one thing at a time and look at the feature that you interpret,** not at the picture as a
whole. A setting that is good for one specimen can be too coarse for another.

## Grid

The box is divided into *N* × *N* points. Two limits follow from the pixel *d*:

- The wave carries angles up to ⅔ · λ/(2*d*). abTEM removes everything beyond, to prevent aliasing.
  The program refuses detectors that reach further.
- With the default projection, abTEM shares each atom between its four nearest grid points. An atom
  half a pixel off the grid loses the fraction sin²(π *k* *d* / 2) of its scattering, where
  *k* = angle/λ, for a shift in one or both directions, depending on the direction of scattering.
  **Equal atoms then look unequal at high angles.** The window warns above 10 %.

| 200 kV, box of 16 Å | Pixel | Largest angle | Loss at 80 mrad | Loss at 150 mrad |
| --- | --- | --- | --- | --- |
| 256 | 0.0625 Å | 134<!--=angle_256--> mrad | 34<!--=loss_256_80--> % | not reached |
| 512 | 0.0313 Å | 268<!--=angle_512--> mrad | 9.5<!--=loss_512_80--> % | 30.7<!--=loss_512_150--> % |
| 1024 | 0.0156 Å | 535<!--=angle_1024--> mrad | 2.4<!--=loss_1024_80--> % | 8.4<!--=loss_1024_150--> % |

*Tested against single atoms in* `test_loss_between_grid_points_is_what_the_warning_says`.

Images of two tilted particles, compared with 1536 points and 0.5 Å slices, are in
[Microscopy physics](MICROSCOPY_PHYSICS.md). In short: about 6 % for gold and 3 % for silicon at
**Standard**, of the image's own contrast.

## A scan as an example

SrTiO₃ along [001], 39 Å thick, 200 kV, 20 mrad probe, atoms at rest. One cell was scanned with
detectors from 80 to 150 mrad (HAADF), 30 to 80 mrad (ADF) and 0 to 10 mrad (BF). The table gives
the root mean square change of the image, as a fraction of its mean signal.

| Change | HAADF | ADF | BF |
| --- | --- | --- | --- |
| Grid 384 instead of 1152 (pixel 0.041 Å) | 7.8 % | 0.4 % | 0.03 % |
| Grid 512 (0.031 Å) | 4.8 % | 0.2 % | 0.02 % |
| Grid 768 (0.020 Å) | 1.5 % | 0.05 % | 0.01 % |
| Slices of 2 Å instead of 0.5 Å | 0.1 % | 0.7 % | 0.4 % |
| Slices of 1 Å | 0.03 % | 0.2 % | 0.1 % |
| Box of 7.8 Å instead of 31.2 Å | 7.7 % | 4.6 % | 2.1 % |
| Box of 11.7 Å | 4.4 % | 6.9 % | 2.6 % |
| Box of 15.6 Å (default: at least 15 Å) | 2.2 % | 1.2 % | 0.4 % |
| Box of 23.4 Å | 0.6 % | 1.9 % | 1.1 % |
| Kirkland instead of Lobato | 1.8 % | 0.9 % | 0.1 % |
| Peng instead of Lobato | **49 %** | 1.3 % | 0.2 % |
| Atoms cut by 0.5 Å slices instead of whole | **18 %** | 2.3 % | 0.3 % |
| PRISM, interpolation 1 | 0.00 % | 0.00 % | 0.00 % |

What this says:

- **For high angles the grid matters most,** by the mechanism above.
- **1 Å slices are thin enough here.** That can differ for heavier atoms and lower voltages.
- **The box does not converge smoothly,** because the probe meets its own copies in changing ways.
  About 1 to 2 % remains at 15 to 25 Å. An aberrated or defocused probe needs more.

`python tests/convergence_modes.py` repeats the table. It takes about half an hour.

## Atom models

The Lobato and Kirkland tables give the same scattering within 3 % in amplitude up to 6 Å⁻¹
*(tested for C, Sr and Au)*. The potential that abTEM builds from the Peng table agrees up to about
3.5 Å⁻¹, which is 88<!--=peng_angle--> mrad at 200 kV. Beyond, it differs by up to 15 % in amplitude and 30 % in
signal. The window warns if a detector reaches there.

## Whole atoms or cut atoms

**Whole atoms** (infinite projection) is an approximation: an atom acts as if it had no depth.
**Cut by slices** (finite projection) sounds better, but with thick slices it is worse. If a cut goes
through a nucleus, its two halves scatter one after the other. For a carbon atom on a cut, the signal
from 80 to 135 mrad fell by 39 % with slices of 1 Å and by 14 % with 0.5 Å. With 0.125 Å
it came to 95 % of the value for whole atoms. For gold it was 20 % **above** it, and still changing
between 0.25 and 0.125 Å.

So use whole atoms, unless you check convergence with slices of 0.25 Å or less. The gold result also
means that HAADF signals of heavy atoms carry an uncertainty of this size from the projection.
Which of the two is closer to experiment was not checked.

## Vibration

Each copy of the specimen gives a different random pattern. The spread of one scan point between
independent sets of copies, for the SrTiO₃ scan above:

| Copies | HAADF | ADF | BF |
| --- | --- | --- | --- |
| 4 | 16 % | 15 % | 1.1 % |
| 8 | 15 % | 17 % | 0.7 % |
| 16 | 11 % | 14 % | 0.6 % |

The spread falls with the root of the number of copies, so a value to 5 % needs far more copies than a
picture to look at. The mean over the whole cell is much more precise. Vibration itself changed the mean
signal by −8 % (HAADF), +41 % (ADF) and +1 % (BF), so it must not be left out for dark-field work.
Four sets were compared, so the spreads themselves are uncertain by about a third.

## PRISM

At interpolation 1 it gives the numbers of the exact method. With interpolation 2 the program
doubles the box; the result equals the exact method in the box of the original size. It pays off for
scans with many positions only. For one small cell, it took seven times *longer* than the exact method,
and in large boxes it needs much memory.

## Rounding and repeatability

- abTEM calculates with 32-bit numbers. Relative errors are about 10⁻⁶ to 10⁻⁵ after a hundred slices.
- The FFT library is told to choose its method without timing, so that a run repeats on the same
  computer. A pixel can still differ in its last digit, which can move single noise counts.
- Positions, cells and the view matrix are 64-bit numbers until they enter the engine.

## Checklist for a convergence test

1. Simulate with your settings.
2. **Simulate > Parameter sweep** over **Grid**, then over **Slice thickness**.
3. Compare the raw numbers with **Show**, not the scaled pictures.
4. With vibration: repeat with another **Vibration seed**. The difference between the two is the error.
5. Write the changes into your methods section.
