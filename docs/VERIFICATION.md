# How the results were checked

Two questions matter: does the micrograph show the particle at the angle on
screen, and is the physics right? Each was checked against something outside this
program: ASE's own drawing, a second simulation program, and published measurements.

**In short.** Angles, spot positions and missing spots agree. Spot intensities agree
with other software, and with experiment to within about 15 % for the strong graphene
spots. Most of that difference is chemical bonding, which this kind of simulation
leaves out. One bilayer ratio and the average potential of some crystals are
clearly too high. No complete micrograph has been compared with experiment.

- [Is it the angle you see?](#is-it-the-angle-you-see)
- [Does it agree with other software?](#does-it-agree-with-other-software)
- [Does it agree with experiment?](#does-it-agree-with-experiment)
- [Found and fixed on the way](#found-and-fixed-on-the-way)
- [What has not been checked](#what-has-not-been-checked)

## Is it the angle you see?

The real ASE window was driven automatically: structures were opened from files,
turned with the mouse, with ASE's own rotation dialog, with typed angles and with
zone axes, and simulated with the Run button. Atom positions in the micrograph were
compared with the circles that **ASE itself drew on the screen**.

![For six specimens, the ASE window next to the simulated micrograph at the same scale. Outlines, tilt and atom positions agree.](images/ase_window_check.png)

| Check | Result |
| --- | --- |
| Ten specimens from XYZ, CIF, POSCAR, PDB, extended XYZ and ASE trajectory files, 30 to 1660 atoms | Positions agree within 0.02 Å (0.08 Å for the 1660-atom particle) |
| Mirrored, transposed, upside-down or 5° wrong views | Clearly rejected, except where the specimen looks the same |
| One particle stored nine ways (no cell, tight box, skewed cell, periodic flags, split across the cell and others) at four angles | Same rigid particle each time. Five of them were also imaged at three angles, with the same image |

Run it with `xvfb-run -a pytest --run-gui --run-slow tests/test_ase_gui_end_to_end.py`
and `pytest --run-slow tests/test_particle.py`.

## Does it agree with other software?

[py4DSTEM](https://github.com/py4dstem/py4DSTEM) calculates electron scattering with
Bloch waves. This program uses abTEM, which uses the multislice method. The two
share neither code nor method. Seven crystal orientations were compared: Si, GaAs,
Au, NaCl, Ti and TiO₂, at 80, 200 and 300 kV.

![Simulated micrographs of seven crystals in the top row, and images calculated independently with py4DSTEM below. They look the same; gold differs slightly.](images/independent_check.png)

| Check | Result |
| --- | --- |
| Engine against Bloch waves, same averaged crystal, about 20 and 60 Å | Diffracted intensities differ by 0.6 % or less; gold 2 to 4 % |
| Whole program against Bloch waves, about 20 Å | 0.1 to 3.6 %; gold 7 % |
| Undiffracted beam at about 60 Å, which falls as low as 0.32 | Within 0.03 |
| Micrographs, three lens settings, about 60 Å | Correlation 0.97 to 0.999; gold 0.82 to 0.87 |
| Reflections forbidden by the crystal structure | No intensity |
| Polar GaAs | Fits the right way round, not reversed |

The scattering factors are the published Lobato tables in both programs, so these
checks test the calculation, not the tables. The reference file also holds results
with the independent Weickenmeier-Kohl tables. At about 60 Å they differ from the
Lobato ones by 0.4 to 4 %, and by 9 % for gold.

**Why gold agrees less.** The reference averages the crystal along the beam. The
program keeps its atomic layers, which scatter some electrons into extra rings. This
matters more for heavy atoms and thick specimens, so beyond about 60 Å the two
numbers drift apart for every material. That is a limit of the comparison. It has
not been checked independently which of the two is closer to experiment.

Run it with `pytest --run-slow tests/test_diffraction_references.py`. The reference
numbers are stored, so py4DSTEM is not needed. `tests/reference_data/` has the script
that made them.

## Does it agree with experiment?

![Left: intensities of four diffraction orders of graphene, measured and simulated; the second order is 0.89 simulated and 1.03 measured, the others agree closely. Right: a spot of simulated two-layer graphene against tilt, with a zero at 6 degrees and maxima near minus 11 and plus 22 degrees, next to the published angles.](images/experiment_check.png)

### Tilted particles

Two stacked layers of graphene are a sensitive test of tilt: a few degrees make some
diffraction spots vanish and others four times stronger. Round flakes of 4.4 nm were
treated as finite particles, turned out of plane and simulated at 80 kV, exactly as in
the window.

| Quantity | Published | Program |
| --- | --- | --- |
| First-order spot of two layers vanishes at | 6° [1, 2] | 6.0° |
| It is strongest at | −12° and 23° [1] | −11.3° and 22.4° |
| Second-order spot first vanishes at | about 11° [2] | 10.4° |
| One layer: change with tilt | Weak, no minimum [3] | Falls to 0.8 at 30°, no minimum |

The angles in [1] accompany a measured tilt series and its model; those in [2] are
calculated. The sign depends on the stacking.

### Spot intensities

| Quantity, 80 kV | Measured | Program |
| --- | --- | --- |
| Graphene, 2nd over 1st order | 0.95 ± 0.14 [4], 1.05 [2], 1.03 [5] | 0.89 |
| Graphene, 3rd, 4th and 5th over 1st | 0.16, 0.05, 0.12 [5] | 0.14, 0.05, 0.12 |
| Boron nitride, the two kinds of 1st-order spot | 1.05 [5] | 1.06 |
| Boron nitride, 2nd over weaker 1st | 1.07 [5] | 0.94 |
| Two-layer graphene, 2nd over 1st | about 2.5, other reports 2.0 to 2.9 [4] | **3.4** |

- **0.89 is the correct answer to the question the program is asked.** The authors of
  [5] state the same number for isolated atoms, and obtain the measured ratio only
  when they include bonding. The scattering tables of Lobato, Kirkland and Peng all
  give 0.89. Some rows for isolated atoms in the table of [5] are higher, up to 0.99.
- **Vibration** would lower the simulated ratios by a further 7 to 24 %, from the measured
  motion of the atoms [2]. The open symbols in the figure include it. So the good
  agreement of the 4th and 5th order is partly two errors that cancel.
- **The two-layer ratio is too high,** and the reason has not been established. Reference [2]
  calculates 3.8 for ideal layers. Real layers are rippled by a few degrees [3], which
  weakens the second order.

### Strength of the potential

| Quantity | Measured | Program | Difference |
| --- | --- | --- | --- |
| Si (111), scattering factor for electrons | 3.07 Å [6] | 3.26 Å | +6 % |
| Mean inner potential, PbS | 17.19 ± 0.12 V [7] | 16.80 V | −2 % |
| Mean inner potential, GaAs | 14.53 ± 0.17 V [7] | 15.42 V | +6 % |
| Mean inner potential, MgO | 13.01 ± 0.08 V [7] | 18.55 V | **+43 %** |
| Mean inner potential, Si | 9.26 ± 0.08 V [7] | 13.95 V | **+51 %** |

The Si (111) value was converted from the published X-ray factor of 10.615 with the
Mott–Bethe formula, after removing vibration (⟨u²⟩ = 0.0058 Å² at 300 K [8]). The
program's own value, with vibration added, is 10.41. That is the neutral-atom value in [6].

The mean inner potential is the average over the whole crystal. Bonding affects it far
more than it affects the diffracted beams. Published values also
[differ by a few volts](https://doi.org/10.1016/j.ultramic.2023.113862) for the same material. It does not move atoms or spots. It does
change the phase between a particle and the vacuum around it, and with it the
**fringes at particle edges** and any thickness read from phase. Do not use the program
for those.

### Sources

1. S. H. Sung *et al.*, *Phys. Rev. Materials* **3**, 064003 (2019).
   [doi:10.1103/PhysRevMaterials.3.064003](https://doi.org/10.1103/PhysRevMaterials.3.064003)
2. B. Shevitski *et al.*, *Phys. Rev. B* **87**, 045417 (2013).
   [doi:10.1103/PhysRevB.87.045417](https://doi.org/10.1103/PhysRevB.87.045417)
3. J. C. Meyer *et al.*, *Nature* **446**, 60 (2007).
   [doi:10.1038/nature05545](https://doi.org/10.1038/nature05545)
4. E. Tillotson *et al.*, *2D Mater.* **13**, 025007 (2026), an interlaboratory study.
   Its ± is the expanded uncertainty (k = 2).
   [doi:10.1088/2053-1583/ae2ca1](https://doi.org/10.1088/2053-1583/ae2ca1)
5. T. Susi *et al.*, *Ultramicroscopy* **197**, 16 (2019).
   [doi:10.1016/j.ultramic.2018.11.002](https://doi.org/10.1016/j.ultramic.2018.11.002)
6. G. Ren, J. M. Zuo and L.-M. Peng, *Micron* **28**, 459 (1997).
   [doi:10.1016/S0968-4328(97)00034-6](https://doi.org/10.1016/S0968-4328%2897%2900034-6)
7. M. Gajdardziska-Josifovska *et al.*, *Ultramicroscopy* **50**, 285 (1993), abstract.
   [doi:10.1016/0304-3991(93)90197-6](https://doi.org/10.1016/0304-3991%2893%2990197-6)
8. Table 2 of [PMC8086158](https://pmc.ncbi.nlm.nih.gov/articles/PMC8086158/table/table2),
   57.7 and 59.5 × 10⁻⁴ Å².

Numbers were taken from the text, tables and abstracts of these papers. No curve was
read off a published figure.

Run it with `pytest --run-slow tests/test_published_experiments.py`, or print every
value and redraw the figure with
`python tests/published_experiments.py docs/images/experiment_check.png`.

## Found and fixed on the way

These checks are not a formality. They found errors that no internal test had shown:

| Found by | Error |
| --- | --- |
| Reading the engine's source | Beam angular spread 1000 times too small |
| A published microscope's data | Cs of the conventional preset 1000 times too small |
| Driving the ASE window | Fixed atoms not turned, repeated views stacked, settings changed by the preview |
| Published graphene intensities | With abTEM 1.0.10, an atom whose coordinate was a rounding error below zero was left out without a message. Fe along [111] lost 4 of 12 atoms |

The last one is corrected before the engine is called, and a run now stops if the
engine would use fewer atoms than the specimen has. The Windows installer was never
affected, because it contains abTEM 1.1.0.

## What has not been checked

- **No complete experimental micrograph has been compared.** The lens part of the
  calculation was checked against a textbook formula and an independent program, not
  against a microscope.
- Tilted particles were compared with experiment for graphene only. For other
  particles the evidence is the position check, and the engine's agreement for crystals.
- The published numbers are for thin, light materials and for silicon. Thick or heavy
  specimens were compared with software only.
- The comparisons use a flat, clean, resting specimen. Real ones are none of these.
- STEM, thermal vibration, beam damage and detector blur are not modelled.
