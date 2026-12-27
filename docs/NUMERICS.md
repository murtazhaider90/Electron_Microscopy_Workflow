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
| HAADF scans | Exact placement of atoms, and pixels of 0.03 Å or less | Vibration with 30 or more copies |
| Anything you publish | | Twice the grid, half the slices, twice the copies |

**Change one thing at a time and look at the feature that you interpret,** not at the picture as a
whole. A setting that is good for one specimen can be too coarse for another.

## Grid

The box is divided into *N* × *N* points. Two limits follow from the pixel *d*:

- The wave carries angles up to ⅔ · λ/(2*d*). abTEM removes everything beyond, to prevent aliasing.
  The program refuses detectors that reach further.
- With the default projection, abTEM shares each atom between its four nearest grid points. An atom
  half a pixel off the grid along *x* loses the fraction sin²(π *k* *d*) of the signal that it scatters
  along *x*, where *k* = angle/λ. **Equal atoms then look unequal at high angles.** The window warns
  above 10 %.
- A probe of semi-angle α₀ needs the potential up to α₀ beyond the detector. A ring within α₀ of the
  grid's largest angle is therefore too weak: carbon, 20 mrad, limit 134 mrad, ring from 120 to 130 mrad:
  −43 %. Below the limit minus α₀ the loss was 0.1 %. The program warns
  *(*`test_the_outermost_ring_of_a_grid_is_incomplete_and_warned_about`*)*.

| 200 kV, box of 16 Å | Pixel | Largest angle | Loss at 80 mrad | Loss at 150 mrad |
| --- | --- | --- | --- | --- |
| 256 | 0.0625 Å | 134<!--=angle_256--> mrad | 34<!--=loss_256_80--> % | not reached |
| 512 | 0.0313 Å | 268<!--=angle_512--> mrad | 9.5<!--=loss_512_80--> % | 30.7<!--=loss_512_150--> % |
| 1024 | 0.0156 Å | 535<!--=angle_1024--> mrad | 2.4<!--=loss_1024_80--> % | 8.4<!--=loss_1024_150--> % |

*Tested against single atoms in* `test_loss_between_grid_points_is_what_the_warning_says`.

### Atoms between grid points

| What was examined | Result |
| --- | --- |
| Cause | Bilinear sharing in `abtem.integrals.superpose_deltas`. It multiplies the scattering by cos(π *k* *d*) for half a pixel. abTEM divides by a correction for this, but with *k d* in place of π *k d*, so it restores at most 2 % |
| Shifting the specimen by a part of a pixel | Helps only if all atoms share one offset. Useless for a tilted or vibrating specimen |
| Finite projection | No such sharing, but it needs slices of 0.25 Å or less; see below |
| A finer grid | The loss falls with *d*², while the time grows with the number of points. It is not a smooth fall: silicon with 512 points in three cells was **worse** (23 %) than with 384 (2 %), because 384 puts every atom on a point |
| Own integrator, passed to `abtem.Potential(integrator=…)` | **Removes the effect.** Same scattering factors, but the position enters as exp(−2π*i* **k**·**r**). It took 0.5 s where the default took 0.9 s, for 2560 atoms on 512 points |

The last one is the setting `projection="infinite_exact"`. The transform of a single atom then equals
its scattering factor within 3 × 10⁻⁶ of the largest value, wherever the atom is. **Recommendation:**
use it for every detector above about 50 mrad. The default is still abTEM's own, so that results
of earlier versions can be repeated. What it does not cure: a heavy atom needs a fine grid for its
sharp centre as well. For gold at 256 points (0.063 Å) it was 8 to 11 % off between 80 and 110 mrad, and
2 % at 512. *Tests:* `test_atom_placement.py`.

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
Four sets were compared, so the spreads themselves are uncertain by about a third. The probe positions of
this table and of the table above are those of version 2.1, at the corners of the pixels.

## PRISM

At interpolation 1 it gives the numbers of the exact method, within 10⁻⁶ of the maximum. With interpolation 2 the program
doubles the box; the result equals the exact method in the box of the original size. It pays off for
scans with many positions only. For one small cell, it took seven times *longer* than the exact method,
and in large boxes it needs much memory.

## Two crystals: light and heavy

Silicon (38 Å) and gold (41 Å) along [001], 200 kV, 20 mrad probe, atoms at rest, 5 × 5 points over
one cell, box of 16.3 Å. Root mean square change of each image, over its mean, against 1152 points
with exact placement.

| | Silicon HAADF | ADF | BF | Gold HAADF | ADF | BF |
| --- | --- | --- | --- | --- | --- | --- |
| 384 points, default placement | 1.9 % | 0.33 % | 0.01 % | 5.8 % | 0.49 % | 0.38 % |
| 384 points, exact placement | 0.14 % | 0.23 % | 0.02 % | 7.3 % | 0.62 % | 0.22 % |
| 512 points, default placement | 22.6 % | 1.4 % | 0.14 % | 0.38 % | 0.22 % | 0.36 % |
| 512 points, exact placement | 1.0 % | 0.16 % | 0.01 % | 1.7 % | 0.22 % | 0.30 % |
| 768 points, default placement | 0.62 % | 0.06 % | 0.00 % | 0.34 % | 0.12 % | 0.14 % |
| 768 points, exact placement | 0.21 % | 0.04 % | 0.00 % | 0.28 % | 0.08 % | 0.15 % |
| 2.0 Å slices against 0.5 Å | 0.06 % | 0.38 % | 0.37 % | 4.9 % | 0.49 % | 0.30 % |
| 1.0 Å slices against 0.5 Å | 0.02 % | 0.10 % | 0.09 % | 0.13 % | 0.09 % | 0.08 % |
| 0.25 Å slices against 0.5 Å | 0.03 % | 0.10 % | 0.09 % | 0.09 % | 0.06 % | 0.05 % |

- **Silicon with 512 points and default placement is 23 % wrong in the dark field.** Its atoms fall between
  grid points there. Exact placement gives 1 %.
- In gold all atoms fall on grid points for all three grids, so exact placement cannot help. At 384 and 512
  points it is slightly worse. The probable reason: abTEM corrects for the sharing by up to 2 % even for atoms on
  grid points, and here that offsets part of the error of the coarse grid.
- Slices of 1 Å are enough for both. With 2 Å, gold is 5 % off in the dark field.
- **Do not use slices about as thick as the layers of atoms.** abTEM divides the box into equal steps and rounds
  their number up. Silicon along [110] has 26 layers in 49.924 Å, 1.9202 Å apart. "1.92 Å" gives 27 steps, and the
  layers are displaced along the beam by up to one of them. Between 70 and 110 mrad the scan then changes by 16 % with
  abTEM 1.1, and more than doubles with 1.0.10. Exactly one step for each layer and steps of 0.96 Å agree
  within 0.4 % (6 % with 1.0.10). The window warns above 1 Å *(*`test_slices_that_do_not_fit_the_layers…`*)*.
- PRISM with interpolation 1 equals the exact scan within 10⁻⁵ for both crystals (256 points, ring 80 to 110 mrad).

`python tests/convergence_materials.py` repeats this section.

## How many copies

Every scan with ring detectors and every convergent-beam pattern that averages two or more copies now
reports its own random error under `statistical_error` in the record. It is found while the copies are
calculated:

- *of a point*: s/√*n*, with the standard deviation s between the *n* copies, root mean square over the
  image;
- *of the mean*: the same for the average of the whole image, taken from the averages of the copies.
  Neighbouring points share the same atoms, so it is **not** the first number over √points.

For a wanted error ε, **n = n₀ (ε₀/ε)²**, where ε₀ was found with *n₀* copies: a tenth of the error
needs a hundred times the copies (`core.engine.copies_needed`). The reported error was compared
with the scatter of 24 independent runs *(*`test_reported_error_is_the_scatter_between_independent_runs`*)*.
It covers chance only, not grid, slices, or the vibration model. Not reported for focus steps, quadrants,
4D-STEM, images and parallel-beam patterns; use the helper below.

## Check your own request

```python
from abtem_ase_workbench.core.convergence import as_text, convergence_check, copies_for

rows = convergence_check(request)  # finer grid, thinner slices, other copies, exact scan
print(as_text(rows))
print(copies_for(request, rows, 0.05))  # copies for 5 % at a point
```

One setting changes at a time, and the random copies stay the same while grid and slices change. The
line for the random copies compares two independent averages and is divided by √2. Each line costs at least
one run of your request, the finer grid about twice as much. The result says how much a picture *still
changes*. That is an estimate of the error, not a bound.

## Rounding and repeatability

- abTEM calculates with 32-bit numbers. Relative errors are about 10⁻⁶ to 10⁻⁵ after a hundred slices.
- 10 000 random drags of the view, multiplied in 64-bit numbers, differed by less than 10⁻¹² from the same
  product in 80-bit numbers: below 10⁻⁹ Å for a specimen of 1000 Å
  *(*`test_ten_thousand_mixed_turns_lose_nothing`*)*.
- Electrons are not created. The sum over a pattern stays below 1 + 2 × 10⁻⁵; what is missing went beyond
  the grid's largest angle, and gets less with every finer grid
  *(*`test_electrons_leave_only_through_the_filter`*)*.
- The FFT library is told to choose its method without timing, so that a run repeats on the same
  computer. A pixel can still differ in its last digit, which can move single noise counts.
- Positions, cells and the view matrix are 64-bit numbers until they enter the engine.

## Checklist for a convergence test

1. Simulate with your settings.
2. **Simulate > Parameter sweep** over **Grid**, then over **Slice thickness**.
   Or let `convergence_check` do both from a script.
3. Compare the raw numbers with **Show**, not the scaled pictures.
4. With vibration: repeat with another **Vibration seed**. The difference between the two is the error.
5. Write the changes into your methods section.
