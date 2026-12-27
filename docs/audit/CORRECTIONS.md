# Integration errors and corrections

Every error found where this program meets ASE and abTEM, in all versions so far. "Images
affected" says whether earlier results should be repeated.

## Errors in released versions

| Error | Effect | Images affected | Corrected in | Test |
|---|---|---|---|---|
| Beam angular spread sent in radians, abTEM expects mrad | Damping 1000 times too weak | **All TEM images before 2.0 with an angular spread** | 2.0 | `test_ctf_units.py` |
| Cs of the conventional 300 kV preset 1000 times too small | Looked like a corrected microscope | Images with that preset before 2.0 | 2.0 | `test_core.py` |
| Defocus measured from the face of the box | Vacuum changed the focus | TEM images before 2.0 in boxes with vacuum | 2.0 | `test_core.py` |
| Crystals strained to fit a box, without a message | Another tilt or another crystal | Tilted crystals before 2.0 | 2.0 | `test_scientific_resolution.py` |
| Atoms at a tiny negative coordinate left out (abTEM 1.0.10) | Missing atoms | Some crystal views, not with the Windows installer | 2.0 | `test_scientific_resolution.py` |
| Fixed atoms not turned in ASE's window | Mixed orientation | Structures with constraints before 2.0 | 2.0 | `test_ase_gui_end_to_end.py` |
| Atoms within 0.01 Å of a cell face moved onto it (abTEM 1.1.0) | Distances wrong by up to about 0.01 Å | Too small to see; numbers can change slightly | 2.1 | `test_supercell_keeps_every_distance…` |
| Partly occupied sites treated as full, often without a message | An alloy imaged as a pure crystal | **CIF or PDB files with shared sites** | 2.1, warning | `test_partial_occupancy_is_explained` |
| LAMMPS type numbers read as hydrogen and helium | Wrong elements | **LAMMPS data files without masses** | 2.1, warning | `test_partial_occupancy_and_type_numbers…` |
| Zone-axis views with an unlucky roll, or indices above 5, refused | No image, although one exists | None | 2.1 | `test_cubic_zone_axes…`, `test_centred_lattice…` |
| Constraints, energies, cell offset and tags lost in projects | Lost data | None | 2.1 | `test_snapshot_and_project_keep_everything` |
| Scans drawn half a step to the right and up | Every position in a scan wrong by half a step, 0.14 Å with the automatic step at 200 kV and 20 mrad. Signals right | **Positions read from scans of 2.1.** A repeated run stands half a step further | 2.2 | `test_scan_geometry.py` |
| Atoms shared between four grid points, which is abTEM's default | Equal atoms look unequal in dark-field scans: 23 % error for silicon at standard quality | **Dark-field scans of 2.1**, most with a ring above 50 mrad. TEM images and spots change little | 2.2 in the window; scripts keep abTEM's default until they set `projection="infinite_exact"` | `test_atom_placement.py` |
| Rings near the grid's largest angle accepted without a word | Up to 43 % of the signal missing | **Scans of 2.1 whose detector ends within one probe semi-angle of the limit** | 2.2, warning | `test_the_outermost_ring_of_a_grid_is_incomplete_and_warned_about` |
| Slices above 1 Å accepted without a word up to 2 Å | Layers of atoms displaced along the beam; 16 % to a factor of two in a narrow dark-field ring of silicon | Scans of 2.1 with a slice thickness set between 1 and 2 Å. The start value of 1 Å is not affected | 2.2, warning | `test_slices_that_do_not_fit_the_layers…` |
| `FixedPlane` and similar constraints not turned in an exported oriented specimen | A relaxation of the exported file moved atoms in wrong directions | None | 2.2 | `test_specimen_transforms.py` |
| [Numerics](../NUMERICS.md) gave the loss between grid points as sin²(π*kd*/2); the program used sin²(π*kd*) | Wrong formula on the page, right numbers | None | 2.2 | `test_atom_placement.py` |

The [ASE audit](ASE_LAYER_AUDIT.md) lists the smaller editing errors.

## Errors found while adding the new modes

These never reached a release. They are listed because each is easy to make again.

| Error | How it was found | Test |
|---|---|---|
| Sign of the beam tilt documented backwards | Comparison with a turned specimen | `test_positive_beam_tilt…` |
| Probe placed relative to the middle of the box, not of the specimen on screen | The germanium-to-carbon ratio of a published measurement came out as 11 instead of 21 | `test_scan_area_and_probe…` |
| Thickness steps too short with abTEM 1.1.0 (13 Å for 20 Å) | Writing down what the code does | `test_thickness_series_keeps…` |
| PRISM probes without enough room | The same | `test_prism_interpolation_keeps_room…` |
| Every detector repeated the whole scan | Timing | |
| An explained refusal stopped the worker process instead of reaching the window | A test through the real window | `test_engine_refusals_reach_the_window` |
| Dose ignored for quadrants and 4D-STEM without a word | Review | `test_probe_warnings` |

## Known disagreements that are not errors in the integration

Kept visible on purpose; see [Verification](../VERIFICATION.md).

- Mean inner potentials of Si and MgO are 51 % and 43 % above experiment, because atoms are
  treated as isolated.
- Gold agrees less with Bloch-wave calculations than light crystals do.
- The second-order spot of two-layer graphene is 3.4 times the first, against about 2.5 measured.
