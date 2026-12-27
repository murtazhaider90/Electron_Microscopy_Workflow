# Audit of the abTEM layer

This audit asks: does each simulation give exactly what abTEM gives for the same settings,
are the settings translated correctly, and does the program refuse what abTEM would get wrong?

| | |
|---|---|
| Tests | `tests/test_audit_abtem_layer.py` (A), `tests/test_documented_physics.py` (P), `tests/test_cbed_references.py` (C) |
| Run | `pytest --run-slow` with these files |
| Versions | abTEM 1.1.0 with ASE 3.30.0, and abTEM 1.0.10 with ASE 3.29.0 |
| Test specimen | Finite, tilted off every axis, three elements, no symmetry, unless a crystal is needed |
| Not covered | Calculation on a graphics card. No card was available |

"Same" means a largest difference below 2 parts in 100 000 of the largest value, which is the
rounding of 32-bit numbers.

## Same numbers as abTEM called directly

| Mode or setting | Result | Test |
|---|---|---|
| TEM image, with and without noise | Same; the counts are Poisson counts of the native intensity | A `test_tem_image_equals…`, `test_noise_is_poisson…` |
| Diffraction, exit wave | Same | A `test_diffraction_equals…`, `test_exit_wave_equals…` |
| STEM with several detectors | Same, in blocks of four rows or in one scan | A `test_stem_equals_native_abtem` |
| CBED, 4D-STEM | Same; the patterns add up to the detectors | A `test_cbed_equals…`, `test_4dstem_equals…` |
| PRISM at interpolation 1 | Same as the exact method | A `test_prism_without_interpolation…` |
| Kirkland and Peng tables, 0.5 Å slices, finite projection | Same | A `test_potential_choices_reach_the_engine` |
| Objective aperture, nine higher aberrations | Same | A `test_aperture_and_higher_aberrations…` |
| Frozen phonons | Same for the same seed | A `test_vibration_equals_native_frozen_phonons` |

## Agreement with something that is not abTEM

| Item | Compared with | Result | Test |
|---|---|---|---|
| Wavelength | Published values | Agrees to the digits printed | A `test_wavelength…` |
| Multislice | Written by hand in NumPy | Within 2 × 10⁻⁵ | P |
| CBED discs, point by point | Bloch waves (py4DSTEM) | Silicon: correlation 0.985 or better; see [Verification](../VERIFICATION.md) | C |
| Spots with vibration | Debye–Waller factor | Within 0.02 | A `test_vibration_weakens…` |
| Focus of the probe | Own Fresnel propagation to the waist | At the depth set | A `test_probe_comes_to_its_focus…` |
| Beam tilt | A specimen turned the other way | Correlation 0.96; 0.48 with the wrong sign | A `test_positive_beam_tilt…` |
| Direction of deflection (DPC, centre of mass) | Electrons are pulled towards the nuclei | Correct on all four sides | A `test_electrons_are_deflected…` |
| Atom positions in a scan | The viewer | Same place | A `test_scan_shows_atoms…` |
| Probe or scan area on a chosen atom | Particle, crystal, sheet | On the atom | A `test_scan_area_and_probe…` |
| Larger probe box | The same crystal repeated | Within 2 % | A `test_repeating_the_probe_box…` |
| Thickness series | Separate thinner crystals | Within 0.5 % | A `test_thickness_series_equals…` |
| Averaging over focus | Damping envelope, for a weak object | Agrees | A `test_focus_average_agrees…` |

## Behaviour of abTEM that users should not meet

Each was found by measurement. None is changed inside abTEM.

| Behaviour | Versions | What this program does |
|---|---|---|
| `orthogonalize_cell` strains or turns a crystal to fit a box | Both | Never uses it. Exact supercells or a refusal |
| It moves atoms within 0.01 Å of a cell face, and misses boxes with indices above 5 | 1.1.0; both | Own integer search |
| Detectors may reach angles where the wave has been set to zero by the anti-aliasing filter | Both | Refuses them and says how many grid points are needed |
| PRISM gives intensities up to 9 times the beam as soon as there is a defocus or aberration | 1.0.10 | Refuses PRISM on that version |
| PRISM has no beam tilt | Both | Refuses the combination |
| PRISM with interpolation *f* uses only 1/*f* of the box | Both | Makes the box *f* times larger |
| An atom at −10⁻¹⁷ Å is left out | 1.0.10 | Rounds to zero; counts the atoms |
| An atom between grid points loses scattering at high angles, up to 43 % in one coarse case. The correction in `integrals.sinc` lacks a factor π | Both | Warns, with the grid that is needed. The option `infinite_exact` places atoms exactly |
| A ring detector within one probe semi-angle of the grid's limit is accepted, and its signal is up to 43 % too weak | Both | Warns since 2.2 |
| Slices may be thinner than requested, so a fixed number of them is not a fixed thickness | 1.1.0 | Picks the slice boundary nearest to each multiple |
| Probe defocus counts from the entrance face, image defocus from the exit face | Both | Converts both to the middle of the specimen |
| Angular spread in mrad, other angles in radians | Both | Converts, with tests |
| Computing several detectors one by one repeats the whole scan | Both | Computes them together, three times faster for three detectors |

## Data that is kept

| Mode | Unscaled values | Raw data |
|---|---|---|
| TEM | Electrons per pixel; intensity without noise | |
| Diffraction | Fraction of the beam per pixel, central beam included | |
| STEM | Fraction of the beam per detector; electrons, if a dose is set | |
| CBED | Fraction of the beam per pixel | |
| 4D-STEM | Virtual images, centre of mass in mrad, average pattern | Every pattern |
| Exit wave | Phase, amplitude | The complex wave |

Saving and opening a project, and repeating a run, return the same numbers (A
`test_every_new_setting_survives_storage`). Version 2.0 kept only pictures scaled from 0 to 1.

## Open points

- Graphics cards are untested.
- The names of higher aberrations follow abTEM. Conversions from two other notations are tested against the
  published formulas, not against a real corrector.

Closed in 2.2: scan pixels were drawn from their position to the right and up, so a scan appeared
shifted by half a step. The probe now stands in the middle of each pixel (`test_scan_geometry.py`).
