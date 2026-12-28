# From each setting to abTEM

What the program passes to abTEM for every field of a `SimulationRequest`, with the unit
conversion. `tests/test_settings_mapping.py` reads this table: it fails if a field is missing here,
and it compares the values that arrive in abTEM's objects for random settings.

Units: abTEM takes energies in eV, lengths in Å, scattering angles in mrad, and the *directions* of
aberrations in radians. *c* is the distance from the middle of the specimen to the face of the box
where the beam enters (probes) or leaves (images).

## Microscope

| Field | abTEM | Conversion | Modes |
| --- | --- | --- | --- |
| `microscope.voltage_kv` | `energy` of `PlaneWave`, `Probe`, `CTF`, `SMatrix` | × 1000 | All |
| `microscope.defocus_angstrom` | `defocus` of `CTF` or `Probe` (= −C10) | + *c* | Images, probes |
| `microscope.cs_angstrom` | `Cs` (= C30) | None | Images, probes |
| `microscope.c5_angstrom` | `C5` (= C50) | None | Images, probes |
| `microscope.astigmatism_angstrom` | `astigmatism` (= C12) | None | Images, probes |
| `microscope.astigmatism_angle_deg` | `astigmatism_angle` (= phi12) | Degrees to radians | Images, probes |
| `microscope.coma_angstrom` | `coma` (= C21) | None | Images, probes |
| `microscope.coma_angle_deg` | `coma_angle` (= phi21) | Degrees to radians | Images, probes |
| `microscope.higher_aberrations` | The same names | `phi…` from degrees to radians | Images, probes |
| `microscope.focal_spread_angstrom` | `focal_spread` of `CTF`, or a weighted sum over `defocus` | None. 1/e half-width | Images; probes only with focus steps |
| `microscope.angular_spread_mrad` | `angular_spread` of `CTF` | None. 1/e half-width | Images |
| `microscope.objective_aperture_mrad` | `semiangle_cutoff` of `CTF` | None | Images |
| `microscope.beam_tilt_right_mrad` | `tilt[0]` of `PlaneWave` or `Probe` | None | All, except PRISM |
| `microscope.beam_tilt_up_mrad` | `tilt[1]` | None | All, except PRISM |
| `microscope.preset_id` | Nothing | A label | |

## Calculation

| Field | abTEM | Conversion | Modes |
| --- | --- | --- | --- |
| `numerics.grid_points` | `gpts` of `Potential` | Both sides equal | All |
| `numerics.slice_thickness_angstrom` | `slice_thickness` of `Potential` | None | All |
| `numerics.parametrization` | `parametrization` of `Potential` or of the integrator | None | All |
| `numerics.projection` | `projection`; `infinite_exact` is `integrator=ExactPlacementIntegrals(…)` | | All |
| `numerics.focal_samples` | Nothing | Number of `defocus` values in a sum over ±3 standard deviations | Images, probes |
| `numerics.device` | `device` | `cpu` leaves abTEM's default | All |
| `thickness_step_angstrom` | `exit_planes` of `Potential` | Nearest slice boundary | Images, diffraction, exit waves |

## Specimen

| Field | abTEM | Conversion | Modes |
| --- | --- | --- | --- |
| `specimen` | `atoms` of `Potential` | Turned, made rectangular by whole lattice repeats | All |
| `view_axes` | Nothing | Positions and lattice are multiplied by it | All |
| `thermal.configurations` | `num_configs` of `FrozenPhonons` | None | All but exit waves |
| `thermal.rms_displacement_angstrom` | `sigmas` | None. Per axis | All but exit waves |
| `thermal.seed` | `seed` | None; with random occupancy one seed per copy is derived from it | All but exit waves |
| `occupancy.configurations` | Length of `AtomsEnsemble` | | All but exit waves |
| `occupancy.seed` | Nothing | Seeds the choice of elements | All but exit waves |

## Probe, scan, detectors, noise

| Field | abTEM | Conversion | Modes |
| --- | --- | --- | --- |
| `probe.semiangle_mrad` | `semiangle_cutoff` of `Probe` or `SMatrix` | None | Probes |
| `probe.source_size_angstrom` | Nothing | Gaussian blur of the scan, FWHM / 2.355 | Scans |
| `probe.position_angstrom` | `CustomScan` | + middle of the specimen in the box | CBED |
| `probe.minimum_box_angstrom` | Nothing | Whole repeats of the box; × *f* for PRISM | Probes |
| `scan.step_angstrom` | `gpts` of `GridScan` | Whole number of steps across the area | Scans |
| `scan.region_angstrom` | `start` and `end` of `GridScan` | + middle of the specimen; first point half a step inside | Scans |
| `scan.detectors` | `AnnularDetector(inner, outer)`, `SegmentedDetector` | Open outer angle becomes the grid's limit | STEM |
| `scan.dose_per_angstrom2` | Nothing | Poisson counts of signal × dose × step² | STEM |
| `scan.seed` | Nothing | Seeds these counts | STEM |
| `scan.prism_interpolation` | `interpolation` of `SMatrix`; 0 uses `Probe.scan` | None | Scans |
| `scan.max_angle_mrad` | `max_angle` of `PixelatedDetector` | None | 4D-STEM |
| `tem.dose_per_angstrom2` | Nothing | Poisson counts of intensity × dose × pixel area | Images |
| `tem.seed` | Nothing | Seeds these counts | Images |
| `diffraction.max_angle_mrad` | `max_angle` of `diffraction_patterns` | Empty means `"cutoff"` | Diffraction, CBED |
| `diffraction.block_direct_beam` | `block_direct` | For the picture only, not the stored numbers | Diffraction |
| `diffraction.log_scale` | Nothing | log(1 + *I*) of the picture | Diffraction |

`mode`, `purpose`, `label`, `provenance` and `request_id` choose or name a run and never reach abTEM.
