# Contributing

Bug reports, corrections and small, focused pull requests are welcome.
[AGENTS.md](AGENTS.md) holds the project's rules, and they apply to everyone, as does the
[code of conduct](CODE_OF_CONDUCT.md). The
most important: the orientation in the viewer is the orientation simulated,
physics is never changed to make a picture look right, and a scientific test is
never weakened to make it pass.

## Report a problem

Say what you did, what you expected and what happened. Attach the project file
(`.emw`) if you can share the specimen. For a crash, add the newest file from
**Help → Open diagnostic logs**. Logs can contain file names and folder paths, so
read them first.

If you think a simulated image is wrong, include the JSON record that **Export
result** writes next to the image. A comparison with abTEM called directly is the
most useful evidence.

## Set up

You need Python 3.11 or later and, for the legacy plugin, Tkinter.

```sh
git clone https://github.com/murtazhaider90/electron_microscopy_workflow
cd electron_microscopy_workflow
python -m venv .venv
. .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -e ".[qt,dev]"
emw
```

## Before you open a pull request

```sh
ruff check .
pytest --run-slow
xvfb-run -a -s "-screen 0 1600x1000x24" pytest --run-slow --run-gui   # Linux
```

[TESTING.md](TESTING.md) explains the groups of tests. Then check that:

- a scientific fix has a test that fails without it, and an orientation fix has a
  test with an asymmetric specimen
- new scientific controls have help text, including the unit
- numbers in the science pages that carry a hidden tag such as `<!--=key-->` still match;
  a test recomputes them
- user-visible changes are listed in `CHANGELOG.md`
- the pull request does one thing, on its own branch

## Where things are

| Folder | Contents |
| --- | --- |
| `abtem_ase_workbench/core` | Requests, results, validation, errors. No window code |
| `abtem_ase_workbench/application` | Simulation queue, sweeps, project files, export. No window code |
| `abtem_ase_workbench/gui_qt` | The Qt window |
| `abtem_ase_workbench/specimen` | Specimen editing model and the 3D canvas |
| `abtem_ase_workbench/backend.py` | Calls to ASE and abTEM |
| `abtem_ase_workbench/gui.py` | The legacy ASE/Tk plugin |
| `abtem_ase_workbench/scripting.py`, `examples/scripts` | Running a user's own Python files |
| `emworkbench` | Start-up, logs and the installation check |
| `packaging` | Icon and Windows installer |

`core` and `application` must not import Qt, VisPy or Tk. A test checks this.
[Architecture](docs/ARCHITECTURE.md#adding-a-simulation-type) lists the steps for a new simulation type.

## Release

1. Set the version in `pyproject.toml`, `abtem_ase_workbench/__init__.py` and
   `CITATION.cff`, and add it to `CHANGELOG.md`. A test checks that they agree. Write
   the release notes in `docs/releases/v2.0.0.md`, named after the tag.
2. Merge, then push a tag such as `v2.0.0`. The Windows workflow builds and checks
   the installer and creates a draft release with those notes. If you publish a release
   on GitHub's page instead, the workflow adds the notes and files to it.
3. Follow the manual checks in
   [docs/WINDOWS_DISTRIBUTION.md](docs/WINDOWS_DISTRIBUTION.md), then publish the
   draft.

Contributions are accepted under the [MIT licence](LICENSE).
