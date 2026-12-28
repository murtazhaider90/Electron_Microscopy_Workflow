# Audit of the ASE layer

This audit asks one question: does the specimen side of the workbench do exactly
what ASE does, and does it say so when it cannot?

Every check is an automated test. The expected value comes from a call to ASE or
from arithmetic written out in the test, never from the code being tested. The
test structures have several elements, no symmetry and, where a cell matters, a
triclinic one.

| | |
|---|---|
| Tests | `tests/test_audit_ase_layer.py` (L) and `tests/test_audit_ase_gui.py` (G, needs a display) |
| Run | `pytest --run-gui tests/test_audit_ase_layer.py tests/test_audit_ase_gui.py` |
| Versions | ASE 3.30.0 with abTEM 1.1.0, and ASE 3.29.0 with abTEM 1.0.10 |
| Not covered | The abTEM engine, and the correctness of ASE itself |

Twelve of the fixes were undone one at a time in a copy of the source. At least
one test failed for each of them.

## Orientation

| Item | Compared with | Result | Verdict | Test |
|---|---|---|---|---|
| Drag rotation | Formula in `ase.gui.view.View.move` (0.01 rad per pixel), 500 random drags | Largest difference 1.0e-15 | Correct | L `test_drag_is_the_rotation_of_ase_gui` |
| View matrix | `ase.utils.rotate`, `Atoms.rotate`, `irotate`, 50 random orientations | Within 1e-12 Å | Correct | L `test_view_matrix_is_ase_rotation…` |
| Drift | 20 000 small turns against one large turn | 1.2e-14; orthonormal to 2.2e-16 | Correct | L `test_many_small_turns_do_not_drift` |
| Drift correction (SVD) | It must move the matrix by no more than its own error | Holds for 50 cases | Correct | L `test_drift_correction_returns_the_nearest_rotation` |
| Projection and mirroring | ASE's drawing formula; signed volume of four atoms | Within 1e-10 px; sign kept | Correct | L `test_projection_matches_ase_gui_without_mirroring` |
| Picking | The atom that ASE draws last | Same atom | Correct | L `test_picking_takes_the_atom_ase_draws_in_front` |
| Rotation applied once | Positions at each step: view, request, engine input, exported file | One rotation; 1e-12 Å, 1e-7 Å in the file | Correct | L `test_orientation_is_applied_exactly_once` |

## Editing

| Item | Compared with | Result | Verdict | Test |
|---|---|---|---|---|
| Delete, move, cell, boundaries, repeat, supercell, wrap, centre, add | The matching ASE call, including all per-atom arrays | Same within 1e-12 | Correct | L `test_edit_equals_native_ase` |
| Moving a fixed atom by hand | `ase.gui` writes positions directly, so it moves | Same | Correct | L `test_fixed_atoms_can_be_moved_by_hand_as_in_ase_gui` |
| Supercell with fixed atoms | Mapping of copies to originals | ASE's `make_supercell` drops constraints and `info` | **Fixed**: both are kept | L `test_fixed_atoms_follow_the_atoms` |
| Editing only tags, moments or fixed atoms | The edit must be stored and undoable | It was silently ignored, because `Atoms ==` compares only positions, elements, cell and boundaries | **Fixed** | L `test_edits_that_ase_calls_equal_are_still_edits` |
| Stored energy after an edit | It must not outlive the geometry | The old energy was saved with the new structure, or saving failed | **Fixed**: it is dropped | L `test_stored_energy_is_dropped…` |
| New element on an atom with its own mass | Standard mass of the new element | ASE keeps the old mass | **Changed on purpose**: the mass is reset | L `test_new_element_gets_its_own_mass` |
| Rotate selected atoms | `Atoms.rotate` on the same atoms | Same | New | L `test_rotating_part_of_a_specimen…`, G `test_rotate_dialog…` |
| Distance, angles, dihedral | `get_distance`, `get_angle`, `get_dihedral` | Same digits | New | L `test_measurements_are_ase_values` |

Measured values are for the atoms as drawn (`mic=False`). In a repeating specimen
the value between the nearest copies is added in brackets when it differs. ASE's
window shows distances and angles as drawn, but the dihedral between nearest
copies. Atom numbers start at 1 here and at 0 in ASE.

## Keeping data

| Item | Before | Now | Test |
|---|---|---|---|
| Constraints, cell offset, stored energy and forces in snapshots and projects | Dropped | Kept | L `test_snapshot_and_project_keep_everything` |
| The same data when a file is opened in the window | Dropped | Kept; the energy is shown in the summary | G `test_opening_keeps_constraints_and_results` |
| Two specimens in a project that differ only in tags | Merged into one | Kept apart | L `test_project_keeps_specimens_that_differ_in_tags_only` |
| Geometry checksum of existing projects | | Unchanged; the test pins the 2.0 value | L `test_extra_data_does_not_change_the_geometry_checksum` |
| Damaged constraints in a project | Not read | Reported as a file that cannot be opened | L `test_damaged_constraints…` |
| Per-atom data after cutting a finite piece | Dropped | Kept, with fixed atoms and `info` | L `test_cut_keeps_atom_data` |
| Particle joined or boxed | Kept, except stored energy | Same | L `test_particle_treatment_keeps_atom_data` |
| Constraints other than `FixAtoms` in a supercell or cut | Dropped silently | Dropped with a notice that names them | G `test_other_constraints_are_announced…` |
| Data that a file format cannot hold | Lost silently | The saved file is read back and a notice lists what is missing (up to 20 000 atoms) | G `test_saving_says_what_the_format_cannot_store` |

### Partly occupied sites

ASE loads a site shared by two elements as one full atom of the main element.
An image of that structure is not an image of the alloy. The Qt window noticed
this only for some CIF files. `core.specimen_tools.occupancy_problem` now covers
shared and partly empty sites in CIF and the occupancy column in PDB, and both
windows show the message; only the Qt one has a test. Tests: L `test_partial_occupancy_is_explained`,
L `test_pdb_occupancy_and_other_inputs`, G `test_partial_occupancy_and_type_numbers…`.

### Element numbers in LAMMPS data files

Without a mass section, ASE reads type 1 as hydrogen and type 2 as helium. The Qt
window now says that the file names no elements. Test: G, same as above.

### What each format keeps

Found by writing a structure with ASE and reading it again. Distances, elements
and handedness are tested for ten formats (L `test_formats_return_the_same_structure`).

| Format | Positions and cell | Per-atom arrays | Fixed atoms | Energy, forces |
|---|---|---|---|---|
| extxyz | Yes | All | Yes | Yes |
| traj, json, db | Yes | Standard ones, not custom ones | Yes | Yes |
| vasp | Yes | Momenta | Yes | No |
| cif | Yes | Not tags | No | No |
| xyz | No cell | No | No | No |
| pdb | About 1e-4 Å | Adds an occupancy column | No | No |
| cfg | Yes | Yes | No | No |
| xsf, cube, gen, res | Yes | No | No | No |

No format tested keeps the cell offset. An `.emw` project keeps everything in the table.

## Builders, cuts and boxes

| Item | Compared with | Result | Verdict | Test |
|---|---|---|---|---|
| Icosahedron, decahedron, octahedron | `ase.cluster` | Same atoms | Correct | L `test_particles_are_ase_clusters` |
| Crystals, slabs, sheets, tubes | `ase.build` | Same atoms | Correct | L `test_crystals_slabs_sheets_and_tubes…` |
| Perovskite | `ase.spacegroup.crystal`, space group 221 | Same atoms | Correct | L `test_perovskite_is_a_real_perovskite` |
| Supercell atom count | Determinant of the matrix | Equal | Correct | L `test_supercell_atom_count…` |
| Block, disc and sphere cuts | Brute-force list of lattice points, including triclinic cells, unwrapped atoms and atoms on a face | Every atom exactly once | Correct | L `test_cut_contains_every_atom_exactly_once` |
| Box that is safe for any tilt | Many random orientations | No atom leaves the box | Correct | L `test_box_holds_the_specimen_at_every_angle` |
| Box after a cell offset | Offset must be zero | The old offset stayed | **Fixed** | L `test_cut_keeps_atom_data` |
| Particle split by a triclinic boundary | The unsplit particle | Same distances | Correct | L `test_particle_is_joined…` |
| Drawn cell | Cell offset, as in ASE | It ignored the offset | **Fixed** | L `test_cell_is_drawn_where_ase_puts_it` |

## Added to match ASE's window

| Feature | Notes | Test |
|---|---|---|
| Step through, scrub and play the frames of a file | Edits stay with their frame until another file is opened. The orientation is kept. A project stores only the frame shown | G `test_frames_can_be_stepped_edited_and_played` |
| Fix and release selected atoms | Fixed atoms carry a cross. An atom in front hides the cross of the one behind | G `test_fix_release…`, G `test_an_atom_in_front_hides_the_mark…` |
| Invert the selection, select fixed atoms | | G `test_fix_release_and_selection_actions` |
| Rotate selected atoms | Right-hand rule, about the mean position | G `test_rotate_dialog…` |
| Position, distance, angles or dihedral for one to four selected atoms | Shown in the status line | G `test_readout_measures_the_selected_atoms` |

## Effect on images

Constraints now travel with the specimen to the engine. Fe was turned to [111],
[110] and [001] with and without fixed atoms, and the positions given to abTEM
differed by 0.0 Å. This was a single comparison, not an automated test.

## Open points

- Constraints defined by a user's own Python class cannot be stored in a project.
- A specimen that repeats along one direction only is not supported by the engine,
  nor is a slab whose vacuum is not along the third cell vector.
- The read-back check after saving is skipped above 20 000 atoms.
- Extended XYZ drops `FixedPlane` and most other constraints without a message; ASE does this.

Closed in 2.2, in `tests/test_specimen_transforms.py`:

- Constraints that hold a direction are turned with an exported oriented specimen, and when every
  atom is turned in the editor. Fourteen kinds were compared by the motion and the energy that they allow.
  What cannot be turned is left out with a warning. A turned *part* of a specimen leaves directions
  alone, as `Atoms.rotate` does.
- LAMMPS type numbers can be given elements with `assign_elements_by_type`.
- Partly occupied sites can be simulated as random arrangements.
