# How the results were checked

Two questions matter: does the micrograph show the particle at the angle on
screen, and is the physics right? Each was checked against something outside this
program.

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

## Is the physics right?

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

## What has not been checked

- No experimental micrograph has been compared.
- The independent physics check covers crystals. Particles rely on the same engine
  and on the position check above.
- STEM, thermal vibration, beam damage and detector blur are not modelled.
