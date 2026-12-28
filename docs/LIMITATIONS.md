# Limitations

What the program leaves out, where it stops, and what has not been checked. Read this before you
draw a conclusion that depends on one of these points. Each item has a class:

| Class | Meaning | Who can change it |
| --- | --- | --- |
| **Model** | The physics is simplified on purpose | Nobody, with this method |
| **Numerics** | An error that a finer calculation makes smaller | You, with a setting |
| **Upstream** | A limit or an error of ASE, abTEM or their files | Their developers. The program refuses, warns or works around it |
| **Application** | A limit or a defect of this program | This project |

## Physics that is not included

All of class *Model*, unless marked.

| Left out | Effect on your comparison |
| --- | --- |
| Inelastic scattering (plasmons, core losses) | Real images and patterns have a background and less contrast, most of all in thick specimens |
| Bonding and charge transfer | The first diffraction orders of light materials are off by up to about 15 %. The average potential of silicon and MgO is 51 % and 43 % too high, because free neutral atoms are added up. [Independent tables give the same](MICROSCOPY_PHYSICS.md#independent-atoms). Do not use edge fringes or phase for thickness |
| Absorption | None. Electrons scattered beyond the grid's limit are removed, which is not the same thing |
| Correlated vibration, anharmonic vibration | Atoms vibrate independently. Streaks between spots differ from reality. A script can use molecular dynamics |
| Order in mixed crystals, displacements around atoms of another size | Random arrangements put every element on the same average site |
| Beam damage, charging, drift, contamination | None |
| Detector: blur (MTF), gain, dark noise, sensitivity | None. Noise is counting noise only |
| Partial coherence of the STEM source beyond a Gaussian blur | None |
| Aberrations from tilting the illumination | The tilt acts like a tilt of the specimen |
| Magnetic specimens, core-loss maps | *Application*: only from a script, with abTEM directly |
| Lens distortions, scan distortions | None |

## Where each model holds

The limits are not sharp. They say from where on you should check, and why.

| Model | Voltage | Thickness | Angle | Elements | Why, and evidence |
| --- | --- | --- | --- | --- | --- |
| Free, neutral atoms | Any | Any | Poor below about 0.5 1/Å (13 mrad at 200 kV), good above | Worst for light and for ionic materials | Bonds move outer electrons, which scatter to small angles. [Spots and potentials against experiment](VERIFICATION.md#does-it-agree-with-experiment) |
| `lobato`, `kirkland` tables | Any | Any | Agree within 3 % up to 6 1/Å | C, Sr, Au tested | Fits to the same kind of free atoms. [Numerics](NUMERICS.md#atom-models) |
| `peng` table | Any | Any | Up to 3.5 1/Å (88 mrad at 200 kV) | All | Gaussians fall too fast. The program warns |
| Paraxial wave equation (multislice) | From about 60 kV. The program accepts 20 kV and more; below 60 kV nothing was compared | Phase error 2π*t*α⁴/(8λ): at 200 kV and 100 Å it is 0.02 rad at 50 mrad and 0.3 rad at 100 mrad | Spots up to about 50 mrad. Ring detectors go further, because they add intensities | Any | Electrons that turn back or lose speed along the axis are not described. `kerr50` and `kerr100` in [Physics](MICROSCOPY_PHYSICS.md#4-multislice) |
| Whole atoms in one slice (`infinite`, `infinite_exact`) | Any | Any | Unclear above 80 mrad for heavy atoms | Gold differs by 20 % from atoms cut into 0.125 Å slices, carbon by 5 % | An atom has no depth. Not decided which is closer to experiment. [Numerics](NUMERICS.md#whole-atoms-or-cut-atoms) |
| Frozen vibration | Any above | Any | All, also between spots | Amplitudes above about 0.2 Å are no longer harmonic in most crystals (not tested) | An electron passes in 10⁻¹⁶ s for 100 Å, a vibration takes 10⁻¹³ s. The sum of elastic and phonon scattering is right, their separation is missing. Checked against the Debye–Waller factor |
| Random arrangements of mixed sites | Any | Any | All | Any | Exact for a random alloy without distortions. Checked for one layer |
| Damping envelopes for images | Any | Thin, weak objects | Up to the information limit | Light | They drop the beats between scattered beams. **Focus steps** avoid this for the focus spread. `test_focus_average_agrees_with_the_envelope_for_a_weak_object` |
| PRISM, interpolation 1 | Any | Any | Any | Any | Equal to the exact method |
| PRISM, interpolation 2 and more | Any | The spread probe must fit into 1/*f* of the box | Worse at high angles | Any | The probe is cut out of a window. [Measured errors](NUMERICS.md#prism) |
| Beam tilt | Any | Any | Tilts up to 50 mrad | Any | A sheared column is no turned crystal |

## Numerical approximations

| Approximation | Class | Test it by |
| --- | --- | --- |
| Finite grid | Numerics | Raising **Quality** |
| Atoms shared between grid points: up to 20 % and more at high angles, not falling steadily with the grid | Upstream | **Atom placement: Exact places** [removes it](NUMERICS.md#atoms-between-grid-points). It is the start value of the window, but not of scripts |
| Rings within one probe semi-angle of the grid's limit are too weak | Numerics | Following the warning: more grid points |
| Slices of 1 Å, atoms wholly in one slice | Numerics, Model | **Calculation details**: thinner slices, or atoms cut by slices |
| One table of scattering factors | Model | Another **Atom model** |
| Damping envelopes instead of true partial coherence | Model | **Focus steps** |
| A limited number of copies of a vibrating or mixed specimen | Numerics | The error in the record, more copies, another seed |
| PRISM above 1 | Numerics | One scan with the exact method |
| Probe overlapping its own copies | Numerics | A larger **Smallest box for the probe** |

`core.convergence.convergence_check` makes several of these tests from a script.

## Specimens and views that are refused

| Refused | Class |
| --- | --- |
| A repeating crystal at an angle where no rectangular box exists, or where it would need more than 500 000 atoms or lattice steps above 100. This is the rule, not the exception, for monoclinic and triclinic crystals. Cut a finite piece instead | Numerics: periodic FFTs need a rectangular box, and the program does not strain a crystal to get one |
| A repeating sheet that is tilted out of plane | Same |
| Specimens that repeat in one direction only, and slabs whose vacuum is not along the third cell vector | Application |

## Data that cannot be carried along

| Item | Class | What happens |
| --- | --- | --- |
| Partly occupied sites | Application | Random arrangements if you set their number; otherwise full atoms of the main element, with a warning |
| Type numbers in LAMMPS files without masses | Upstream: the file does not name elements | A notice. **Edit → Elements of atom types** sets one element for each type |
| Constraints when an oriented specimen is exported | Application | They are turned exactly. `FixCartesian` becomes a plane or a line. Left out, with a warning: `FixSymmetry`, parametric relations, `FixScaled` on an oblique box of a particle, classes of your own. The plugin for ASE's window exports no constraints at all |
| The same, in the file | Upstream | Extended XYZ stores `FixAtoms` and `FixCartesian` only and drops others **without a message**. Use `.traj` or `.json` |
| Forces under `FixScaled` when the cell is not along x, y and z | Upstream | ASE 3.29 and 3.30 remove a wrong component. It affects relaxations, not images |
| Constraints in supercells and cuts | Upstream, Application | Fixed atoms are kept, others are dropped with a notice |

## Limits of the program

| Item | Class |
| --- | --- |
| **Graphics cards:** the option calls abTEM's own support. No card was available, so it has never been run here. Run `python tests/gpu_consistency.py` first; see [Reproducibility](REPRODUCIBILITY.md) | Application, unverified |
| **Memory:** raw 4D-STEM data above 1 GB is refused in the window. Use a script | Application |
| **Speed:** a scan calculates one image per probe position and can take hours for thick specimens. PRISM, a smaller area or a larger step helps | Application |
| **PRISM** cannot tilt the beam | Upstream |
| **PRISM** is refused on abTEM below 1.1, whose results were wrong as soon as the lens had any aberration or defocus | Upstream |
| **TEM images** hold the value at the lower left corner of each pixel. A drawn image is displaced by half a grid pixel, usually below 0.05 Å, as a whole. Distances in it are right. Scans and patterns have no such offset | Application |
| **The plugin for ASE's window** offers TEM images and diffraction only, and warns about fewer file problems than the main window | Application |
| **A project stores one frame** of a trajectory | Application |
| **macOS** has not been tested. The Windows installer is not signed | Application |

## What has not been validated

- **Two scans and one ring pattern have been compared completely**, all from public files whose thickness,
  tilt and detector angles are not recorded. Column positions agree. In strontium titanate, titanium is much brighter
  than simulated, and the reason is not known. [Results](validation/README.md).
- **No HRTEM image and no convergent-beam pattern** from a microscope has been compared.
- **Absolute dark-field signal** was compared for atoms and thin sheets only, not for crystals.
- Thick or heavy specimens were compared with other software only, and gold agrees least.
- Source size, dose and noise in scans are checked against their formulas, not against a
  microscope.
- 4D-STEM and differential phase contrast were compared with abTEM and with the expected
  direction of deflection, not with measurements.
- The conversion of aberrations from other notations is checked against the published formulas, not
  against the report of a real corrector. The direction in which your instrument counts angles must be
  found by a [comparison of your own](MICROSCOPY_PHYSICS.md#other-notations-for-aberrations).
- Random arrangements of mixed sites were checked against theory for one layer, not against experiment.

[Verification](VERIFICATION.md) has the evidence for everything else, including the comparisons
that did not agree.
