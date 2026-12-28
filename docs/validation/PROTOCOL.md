# Protocol for a validation at the microscope

The [cases with public data](README.md) leave questions open, because thickness, detector angles or focus
were not recorded. This protocol closes them. It needs one or two days at a microscope with TEM and STEM.
Write down the acceptance decision before looking at a comparison, and report every specimen, including
those that fail.

## What is still untested

| Question | Specimen here |
| --- | --- |
| HRTEM image against defocus and thickness | Si [110], graphene |
| Absolute HAADF signal, as a fraction of the beam | SrTiO₃ [001] |
| Convergent-beam pattern against thickness | Si [110], SrTiO₃ [001] |
| A particle tilted by a known angle | Gold nanoparticles |
| Phase and contrast of one atomic layer | Graphene |

## Specimens

| | Specimen | Requirement |
| --- | --- | --- |
| A | Silicon, [110] cross-section, commercial test specimen | Wedge from below 10 to 100 nm. Damaged layer below 3 nm per side |
| B | SrTiO₃, [001], low-voltage ion polished or cleaved | As A |
| C | Gold nanoparticles, 3 to 8 nm, on ultrathin carbon | Separate particles, plasma-cleaned |
| D | Graphene, free-standing, one layer | Clean areas of at least 20 nm. 80 kV or less |

## Settings to record

Save the native files (DM4, EMD, SER with EMI). Never save only an exported picture. For each file note:

1. Voltage; spherical aberration or the complete aberration table with its date.
2. Defocus steps, with sign convention. Here, positive is underfocus.
3. Focus spread: energy width of the source and chromatic aberration, or the measured value.
4. Condenser aperture and probe semi-angle, measured on the diffraction pattern of the probe.
5. Camera length, and inner and outer detector angles, measured by scanning the beam over the detector.
6. Beam current, dwell time, exposure time, and the camera's counts per electron.
7. Stage tilt. Specimen temperature if it is not room temperature.

## Calibration, on the same day

| Quantity | How | Function | Needed |
| --- | --- | --- | --- |
| Image pixel | Silicon lattice, at the magnification used | `measure_lattice`, `calibrate_real` | 0.5 % |
| Diffraction pixel | Rings of evaporated gold | `fit_rings`, `calibrate_reciprocal` | 0.5 % |
| Scan distortion | Same area at scan rotations of 0° and 90° | `register(..., "affine")` | 1 % |
| Camera blur | Image of a sharp edge, for the camera's transfer function | – | Curve |
| Detector scale | Scan of the detector, with the beam blanked and unblanked | – | 5 % |
| Thickness | Position-averaged CBED, or EELS with a stated mean free path | – | 10 % |

Thickness must not come from the image that is compared.

## Measurements

1. **A, HRTEM.** At three thicknesses below 20 nm: 20 images in focus steps of 5 nm through zero, three
   exposures each. Then one diffraction pattern of each area, and one CBED pattern.
2. **B, HAADF.** At three thicknesses: ten fast scans of the same area, at two camera lengths. Then the
   detector scan, and one CBED pattern.
3. **C, tilt.** One particle at stage tilts of −20° to 20° in steps of 5°, one image and one HAADF scan each.
4. **D, one layer.** A diffraction pattern at tilts of 0°, 10° and 20°, and a focal series of ten images.

Repeat one measurement of every kind at the end of the session. The difference is the reproducibility.

## Analysis

1. Open each file with `load_measured`. Keep the history of every step with the results.
2. Build the specimen with the measured thickness. Enter the measured settings. Fit nothing yet.
3. Check convergence of grid, slices and vibrating copies as in [Numerics](../NUMERICS.md).
4. Register with `register`. Only position, rotation, scale and shear may be fitted.
5. Compare with `compare_images`: `fixed` where the detector scale is known, `scale and offset` elsewhere.
6. Compare with the wrong candidates too: thickness ± 30 %, defocus ± 10 nm, tilt + 1°, and one other structure.
7. Only then fit unknown quantities, and list them as fitted.

## Acceptance, decided beforehand

| Comparison | Agreement | Disagreement |
| --- | --- | --- |
| Ring or spot positions after one scale | Within 0.5 % | Above 1 % |
| Strong reflections (above 10 % of the strongest), thin specimen | R factor below 0.15 | Above 0.3 |
| Whole image, correlation divided by the noise ceiling | Above 0.9 | Below 0.7 |
| Averaged cell, `r_contrast` | Below 0.2 | Above 0.4 |
| Absolute HAADF signal per column | Within 15 % | Above 30 % |
| Right candidate against the wrong ones of step 6 | Best by more than the repeat difference | Another one is better |
| Image contrast (standard deviation over mean), camera blur included | Within 30 % | Above a factor of 2 |

Between the two columns the result is undecided and needs better data. The noise ceiling is the square root
of the correlation between two exposures of the same area.

These limits follow from what is known: independent atoms change strong reflections by up to 15 %
([Verification](../VERIFICATION.md#spot-intensities)), and published dark-field signals agree within 10 to 15 %.

## What to publish

Native files, the calibration images, the `.emw` project, the output of the comparison, and the settings table,
under a licence that allows reuse, for example CC BY 4.0 on Zenodo. An issue in this repository with the link
is enough to have the case added here.
