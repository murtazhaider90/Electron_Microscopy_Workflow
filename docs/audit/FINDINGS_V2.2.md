# Findings of the 2.2 audit

The whole repository at version 2.1.0 was examined: code, science, files and processes, interface, tests,
documentation and releases. *Defect* means that the fault was reproduced. *Risk* means that it was found by
reading or measuring, and no wrong outcome was seen. Severity is for the user: **high** can lead to a wrong
scientific conclusion without a message, **medium** loses work or accuracy, **low** is a nuisance.

Security findings S1 to S10 are in the [threat model](../THREAT_MODEL.md#findings-of-the-22-audit).

## Science

| Id | Finding | Severity | Kind | Where | Resolution | Checked by |
| --- | --- | --- | --- | --- | --- | --- |
| F1 | Equal atoms look unequal in dark-field scans, because abTEM shares each atom between four grid points. 23 % error for silicon at standard quality | High | Defect (upstream default) | `preparation.py`, `placement.py` | Option `infinite_exact`; start value of the window; warning for the other setting | `test_atom_placement.py`, [two crystals](../NUMERICS.md#two-crystals-light-and-heavy) |
| F2 | Scans were drawn half a step to the right and up | High for positions | Defect | `core/engine.py` | The probe stands in the middle of each pixel | `test_scan_geometry.py` |
| F3 | A ring near the grid's largest angle loses up to 43 % of its signal without a message | High | Defect | `core/validation.py` | Warning with the grid that is needed | `test_the_outermost_ring_of_a_grid_is_incomplete_and_warned_about` |
| F4 | Mixed or partly empty sites were simulated as pure | High | Defect, 2.1 only warned | `occupancy.py` | Random fillings, averaged | `test_random_copies.py` |
| F5 | LAMMPS type numbers became hydrogen, helium …; `.data` files were taken for another format | High | Defect, 2.1 only warned | `core/specimen_tools.py`, `structure_files.py` | Dialog and function to name the elements; recognised by content | `test_specimen_transforms.py`, `test_qt_sites.py` |
| F6 | Constraints with a direction were not turned in an exported oriented specimen | Medium | Defect | `core/specimen_tools.py` | Turned exactly, or left out with a message | `test_specimen_transforms.py` |
| F7 | Averages over random copies had no error estimate | Medium | Risk | `core/engine.py` | Standard error in the record, and a helper for the number of copies | `test_random_copies.py` |
| F8 | Signs and factors of aberrations in other notations were left to the user | Medium | Risk | `core/aberrations.py` | Conversions for Krivanek and Uhlemann–Haider | `test_aberration_notation.py` |
| F9 | The formula for the loss between grid points was wrong in the documentation | Low | Defect | `NUMERICS.md` | Corrected | `test_atom_placement.py` |
| F10 | No complete measured image had been compared | Medium | Risk | – | Three public data sets, with disagreements reported | [Validation](../validation/README.md), `test_experimental_validation.py` |
| F11 | During this work: the first validation runs used the setting of F1 and, for silicon, slices that did not fit the layers (F12), so equal silicon atoms differed | Medium | Defect, never released | `docs/validation/simulate.py` | Repeated; first and last results are reported | [Validation](../validation/README.md#a-correction-made-on-the-way) |
| F12 | Slices about as thick as the layers of atoms displace the layers without a message: 16 % to a factor of two in a narrow dark-field ring of silicon. Only with slices above the usual 1 Å | High | Defect (engine divides into whole slices) | `core/validation.py` | Warning above 1 Å, was 2 Å | `test_slices_that_do_not_fit_the_layers_displace_them_and_are_warned_about` |

Open, and not defects of this program: the average potential of silicon and MgO, whole against cut atoms for
heavy elements, the brightness of titanium in the strontium titanate image. See
[Limitations](../LIMITATIONS.md).

## Code

| Id | Finding | Severity | Kind | Resolution | Checked by |
| --- | --- | --- | --- | --- | --- |
| C1 | `backend.py` mixed cells, potentials, lens and files; functions of complexity 38, 35 and 28 | Low | Risk | Split by topic; every old name still works | `test_package.py`, exact tests in `test_critical_math.py` |
| C2 | One function of complexity 76 checked all requests | Low | Risk | One function for each topic in `core/validation.py` | `test_core.py` |
| C3 | More than 120 broad exception handlers, 31 of them silent | Medium | Risk | Named exceptions. What remains is marked with its reason, and the window has one boundary, `gui_qt/boundary.py` | Ruff rules `BLE` and `S110` on every change |
| C4 | No static types: 412 findings by Pyright | Low | Risk | Core, services and scripting surface are free of findings and stay so | Pyright on every change |
| C5 | Layers could import each other freely | Low | Risk | Written down and tested | `test_architecture.py` |
| C6 | Stored settings of a wrong type failed later with a raw error | Low | Defect | Refused when read | `test_file_safety.py` |
| C7 | A file needed by the release check was hidden by `.gitignore` | Medium | Defect, never released | Pattern limited to the top folder | `test_supply_chain.py` |
| C8 | A table of vibration amplitudes for each element could not be read back from a project | Medium | Defect | Typed reading of tables | `test_validation.py`, `test_jobs_and_projects.py` |
| C9 | HyperSpy and EMD files stayed locked on Windows after they were read | Low | Defect, never released | The file is closed and its reader dropped | `test_measured.py`, installer's smoke test on Windows |
| C10 | The tests did not notice every inverted condition in the validation rules | Low | Risk | Tests for both sides of each condition | [Mutation check](#do-the-tests-notice-mistakes) |

## Interface

| Id | Finding | Severity | Kind | Resolution |
| --- | --- | --- | --- | --- |
| U1 | Half of the window was empty before the first result, and the image had 240 px of height on a small laptop | Medium | Defect | Panels that can be moved and closed; the picture gets the centre |
| U2 | Images had no axes and no scale of values | Medium | Defect | Axes, colour bar and scale bar |
| U3 | Errors covered the window; warnings moved the controls | Low | Defect | One message area with buttons that help |
| U4 | Measured images had to be converted to TIFF, aligned by hand and judged by eye | Medium | Risk | Microscope files, automatic alignment, numbers, difference |
| U5 | Clipped text and unnamed controls at some sizes and fonts | Low | Defect | Tests over five window sizes, two font sizes and a wide font |

[Before and after](../UI_REVIEW.md).

## Do the tests notice mistakes?

`python tests/mutation_check.py` changes one operator or number at a time and runs the tests that belong to it.

| Group | Noticed |
| --- | --- |
| Orientation | 49 of 73 (67 %) |
| Boxes | 74 of 110 (67 %) |
| Defocus and preparation | 74 of 118 (63 %), before the test of thickness planes was added |
| Validation rules | 162 of 196 (83 %), was 144; a test for the warning about Peng's atom model was added after this count |

The survivors were read. The two gaps that mattered, thickness planes and that warning, were closed. Most others change a tolerance (`1e-9` to `1e-8`), `<` to `<=` at a value that floating point
never hits, or a default of the old function interface, which the window and `core` always set themselves. The
rest are exact limits, such as warning at 2001 instead of 2000 probe positions. No survivor turns, mirrors or
rescales a result. The percentages are for these functions only, not for the whole program.

## Not resolved

| Item | Why |
| --- | --- |
| Calculation on a graphics card was never run | No card was available. `tests/gpu_consistency.py` is ready |
| The installer is not signed | Needs a certificate from the owner |
| macOS, a screen reader and a real Windows desktop were not tried by a person | Not available |
| `specimen/widget.py`, `gui.py` (old plugin) stay large | They work and are covered by tests; splitting them has more risk than use |
| Structure files are parsed inside the window's process | Next step in the [threat model](../THREAT_MODEL.md#what-remains) |
