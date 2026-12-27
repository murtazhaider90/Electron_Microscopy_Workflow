# Testing

There are automated tests in `tests/` and a short
[manual checklist](SIMPLE_TEST_CHECKLIST.md) for releases.

## Run the tests

```sh
pip install -e ".[qt,dev]"
pytest                          # fast: geometry, contracts, files, packaging
pytest --run-slow               # also the physics tests, which run abTEM
xvfb-run -a -s "-screen 0 1600x1000x24" pytest --run-slow --run-gui   # everything, on Linux
ruff check .
ruff format --check .
pyright                         # types of core, services and the scripting surface
```

`pyright` must find ASE and abTEM: run it in the same environment, or add
`--pythonpath path/to/python`.

| Group | Needs | Skipped when |
| --- | --- | --- |
| Fast | ASE | never |
| `--run-slow` | abTEM | the option is not given, or abTEM is missing |
| `--run-gui` | Qt, VisPy, Tkinter and a display or Xvfb | the option is not given |

No test is expected to be skipped in a full run. A skip means that part of the
product was not tested. Read the reason with `pytest -rs`.

If Qt cannot start under Xvfb, install the system libraries listed at the top of
`.github/workflows/tests.yml`.

## Continuous integration

| Workflow | When | What |
| --- | --- | --- |
| `Tests` | Pull requests and `main` | Lint and physics tests on Python 3.11, 3.12 and 3.13 and on the oldest supported ASE and abTEM; all window tests on 3.12, with the newest and the oldest engines, failing on an unexpected skip; wheel and source archive |
| `Windows distribution` | Pull requests that change the application or packaging, version tags, by hand | Physics tests on Windows, the installer, and its checks. See [Windows distribution](docs/WINDOWS_DISTRIBUTION.md) |

## What the scientific tests guard

These are requirements. If one fails, the change is wrong until shown otherwise.

| Guarantee | Test files |
| --- | --- |
| The viewer's matrix reaches abTEM unchanged, for every boundary type. Fixtures are asymmetric, so that a mirror or an extra turn shows | `test_rotation_policy.py`, `test_scientific_geometry.py`, `test_core.py`, `test_specimen.py` |
| The heaviest atom appears in the image where the viewer shows it | `test_core.py` |
| Images and diffraction patterns equal those of abTEM called directly | `test_scientific_pipeline.py`, `test_core.py`, `test_ctf_units.py` |
| Units at the boundary to abTEM, including angular spread in mrad | `test_ctf_units.py`, `test_core.py` |
| Positive defocus is underfocus | `test_core.py` |
| A finite particle is never tiled | `test_backend_physics.py` |
| Silicon [001] obeys the diamond selection rules | `test_backend_physics.py` |
| A tilted finite particle, spot intensities and potentials against published measurements | `test_published_experiments.py` |
| No atom is lost on the way into the engine | `test_scientific_resolution.py` |
| Every mode equals abTEM called directly, and the focus, tilt and position conventions hold | `test_audit_abtem_layer.py` |
| Convergent-beam discs equal Bloch waves | `test_cbed_references.py` |
| Detector signals against published measurements | `test_published_stem.py` |
| Specimen handling equals ASE called directly | `test_audit_ase_layer.py`, `test_audit_ase_gui.py` |
| Formulas and numbers in the documentation | `test_documented_mathematics.py`, `test_documented_physics.py` |
| Scripts run only on request, and the examples work | `test_scripting.py`, `test_qt_new_modes.py` |
| Noise has Poisson statistics for the given dose | `test_backend_physics.py`, `test_scientific_pipeline.py` |
| An orientation that would need strain is refused | `test_scientific_resolution.py`, `test_core.py` |
| The input structure is never changed | `test_scientific_geometry.py`, `test_core.py` |
| Projects are restored without loss, and replay bundles repeat a run | `test_application.py` |
| `core` and `application` work without Qt, VisPy or Tk | `test_core.py`, `test_package.py` |

## Adding a test

- Every scientific fix needs a test that fails without it.
- Every orientation test needs a specimen without symmetry.
- Compare with ASE or abTEM called directly, not with a stored image.
- Mark tests that run abTEM with `slow` and tests that open a window with `gui`.
- Do not loosen a tolerance or add a skip to make a test pass.
