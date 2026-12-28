# Limitations

What the program leaves out, where it stops, and what has not been checked. Read this
before you draw a conclusion that depends on one of these points.

## Physics that is not included

| Left out | Effect on your comparison |
| --- | --- |
| Inelastic scattering (plasmons, core losses) | Real images and patterns have a background and less contrast, most of all in thick specimens |
| Bonding and charge transfer | The first diffraction orders of light materials are off by up to about 15 %. The average potential of some crystals is about 50 % too high (Si, MgO), so do not use edge fringes or phase for thickness |
| Absorption | None. Electrons scattered beyond the grid's limit are removed, which is not the same thing |
| Correlated vibration | Atoms vibrate independently. Streaks between spots differ from reality. A script can use molecular dynamics |
| Beam damage, charging, drift, contamination | None |
| Detector: blur (MTF), gain, dark noise, sensitivity | None. Noise is counting noise only |
| Aperture diffraction, partial coherence of the STEM source beyond a Gaussian blur | None |
| Magnetic specimens, core-loss maps | Only from a script, with abTEM directly |
| Lens distortions, scan distortions | None |

## Approximations you can test

| Approximation | Test it by |
| --- | --- |
| Finite grid | Raising **Quality** |
| Slices of 1 Å, atoms wholly in one slice | **Calculation details**: thinner slices, or atoms cut by slices |
| One table of scattering factors | Another **Atom model** |
| Damping envelopes instead of true partial coherence | **Focus steps** |
| A limited number of vibrating copies | More copies, another seed |
| PRISM above 1 | One scan with the exact method |
| Probe overlapping its own copies | A larger **Smallest box for the probe** |

## Specimens and views that are refused

- A repeating crystal at an angle where no rectangular box exists, or where it would need more
  than 500 000 atoms or lattice steps above 100. Cut a finite piece instead.
- A repeating sheet that is tilted out of plane.
- Specimens that repeat in one direction only, and slabs whose vacuum is not along the third
  cell vector.
- Partly occupied sites are simulated as full atoms of the main element, with a warning.

## Limits of the program

- **Graphics cards:** the option exists and calls abTEM's own support. No card was available,
  so it has never been run here. Check one result against the processor.
- **Memory:** raw 4D-STEM data above 1 GB is refused in the window. Use a script.
- **Speed:** a scan calculates one image per probe position and can take hours for thick
  specimens. PRISM, a smaller area or a larger step helps.
- **PRISM** cannot tilt the beam, and is refused on abTEM below 1.1, whose results were wrong
  as soon as the lens had any aberration or defocus.
- **The plugin for ASE's window** offers TEM images and diffraction only, and warns about
  fewer file problems than the main window.
- **A project stores one frame** of a trajectory.
- **Exported oriented specimens** do not turn constraints that hold a direction (`FixedPlane`,
  `FixedLine`).
- **macOS** has not been tested. The Windows installer is not signed.

## What has not been validated

- **No complete experimental image or CBED pattern has been compared with a simulation.** The
  published numbers used are spot intensities, tilt angles, potentials and detector signals.
- Thick or heavy specimens were compared with other software only, and gold agrees least.
- Source size, dose and noise in scans are checked against their formulas, not against a
  microscope.
- 4D-STEM and differential phase contrast were compared with abTEM and with the expected
  direction of deflection, not with measurements.
- Higher aberrations are passed to abTEM and compared with it. Their names and signs were not
  compared with the report of a real corrector. Do that before you enter values.

[Verification](VERIFICATION.md) has the evidence for everything else, including the comparisons
that did not agree.
