# Documentation

| Read this | For |
| --- | --- |
| [User guide](USER_GUIDE.md) | Doing things in the window, and solving problems |
| [For experimentalists](EXPERIMENTALISTS.md) | What to trust, comparing with your images, reporting |
| [Scripts](SCRIPTING.md) | Using all of ASE and abTEM with your own Python files |
| [Limitations](LIMITATIONS.md) | What is left out, refused or not validated |
| [Reproducibility](REPRODUCIBILITY.md) | Repeating a result, and what to publish with it |
| [Science notes](SCIENCE_NOTES.md) | Conventions, units, limits and the correction made in 2.0 |
| [Validation with real images](validation/README.md) | Silicon, strontium titanate and gold rings against simulations |
| [Validation protocol](validation/PROTOCOL.md) | Measurements that would close the open questions |
| [Verification](VERIFICATION.md) | How angles and physics were checked against other software and experiment |
| [Windows distribution](WINDOWS_DISTRIBUTION.md) | Building and checking the installer |
| [Testing](../TESTING.md) | Automated tests and what they guard |
| [Manual checklist](../SIMPLE_TEST_CHECKLIST.md) | Checking a release by hand |
| [Contributing](../CONTRIBUTING.md) | Development set-up and rules |

The science, with equations, sources and tests:

| Read this | For |
| --- | --- |
| [Mathematical foundations](MATHEMATICAL_FOUNDATIONS.md) | Orientation: matrices, rotations, projection |
| [Crystallography](CRYSTALLOGRAPHY.md) | Lattices, exact boxes, finite pieces |
| [Microscopy physics](MICROSCOPY_PHYSICS.md) | Potential, multislice, lens, probe, detectors, vibration |
| [Numerics](NUMERICS.md) | Grid, slices, convergence, with measured errors |
| [Bibliography](BIBLIOGRAPHY.md) | Every work cited |

What is available, and what was found:

| Document | Contents |
| --- | --- |
| [ASE capabilities](capabilities/ASE_CAPABILITIES.md) | Every group of ASE functions: window, script, limits, tests |
| [abTEM capabilities](capabilities/ABTEM_CAPABILITIES.md) | The same for abTEM |
| [ASE audit](audit/ASE_LAYER_AUDIT.md) | How the specimen side was checked |
| [abTEM audit](audit/ABTEM_LAYER_AUDIT.md) | How the simulation side was checked |
| [Findings, 2.2](audit/FINDINGS_V2.2.md) | The audit of the whole repository: defects, risks, what was done |
| [Corrections](audit/CORRECTIONS.md) | Every integration error found, and which images it affects |

Design and earlier evidence, for maintainers:

| Document | Contents |
| --- | --- |
| [Architecture](ARCHITECTURE.md) | The parts, how a run passes through them, adding a mode |
| [Python interface](API.md), [compatibility](COMPATIBILITY.md) | Names that scripts may rely on, and what is promised |
| [Decision records](adr/README.md) | Why the program is built as it is |
| [Threat model](THREAT_MODEL.md) | Protection against harmful files and packages |
| [Interface design](UI_DESIGN.md), [review](UI_REVIEW.md) | Rules, and before and after |
| [Specimen view](specimen-view.md) | Choice of 3D renderer and the editing model |
| [Scientific validation](SCIENTIFIC_VALIDATION.md) | Independent audit of October 2026 |
| [Scientific resolution](SCIENTIFIC_RESOLUTION.md) | How its findings were resolved |
| [Design proposal](history/DESIGN_PROPOSAL_2_0.md), [interface specification](history/UX_SPEC_2_0.md) | From before version 2.0 |
| [Exact orientation fix, 1.4](history/ORIENTATION_FIX_1_4.md) | Historical note |
