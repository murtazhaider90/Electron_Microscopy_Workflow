# Architecture

How the program is put together, which part decides what, and how to extend it. The
rules behind it are in [AGENTS.md](../AGENTS.md). The original design proposals from
before version 2.0 are kept in [history](history/).

## The parts

An arrow means "imports". Everything points down, and `tests/test_architecture.py` keeps it so.

```mermaid
flowchart TD
    Start[emworkbench: start-up, command line] --> Qt[gui_qt: the window]
    Start --> Launcher[launcher: ASE's own window]
    Launcher --> Tk[gui, gui_database, widgets: the plugin]
    Start --> Script[scripting: the user's Python files]
    Qt --> App[application: jobs, sweeps, projects, measured images, alignment, export]
    Qt --> Specimen[specimen: editing model and 3D view]
    Script --> App
    Tk --> Particle[particle, validators, export, database_2d]
    App --> Core
    Specimen --> Core
    Particle --> Core[core: requests, results, checks, engine modes]
    Core --> Backend[backend: TEM and diffraction, stable names]
    Backend --> Parts[orientation, cells, occupancy, placement, preparation, imaging, pictures]
    Parts --> ASE
    Parts --> abTEM
    Core --> abTEM
```

| Part | Decides | Must not |
| --- | --- | --- |
| `core/models.py` | What a request and a result contain, with units in every name | Import a window toolkit or abTEM |
| `core/validation.py` | Which requests are allowed, one function for each topic | Calculate, or change a request |
| `core/api.py` | Which engine function runs a request, and what comes back | Contain physics |
| `core/engine.py` | STEM, CBED, 4D-STEM, exit waves: box, units, limits, channels | Reimplement what abTEM does |
| `core/specimen_tools.py` | Zone-axis views, finite cuts, boxes, occupancy | |
| `orientation.py` | View matrices, crystal directions, turning a copy of the atoms | Change the caller's atoms |
| `cells.py` | Exact rectangular boxes for crystals and sheets, checks for particles | Strain or approximate |
| `preparation.py` | abTEM's potential, and the comparison of its geometry with ours | |
| `occupancy.py`, `placement.py` | Random filling of shared sites; atoms placed exactly on the grid | |
| `imaging.py` | Plane wave, lens, focus spread | |
| `pictures.py` | Noise, display scaling, array order, records, PNG files | Change physics |
| `backend.py` | The TEM and diffraction functions, loading abTEM, the old names | |
| `application/` | Queue, cancelling, sweeps, project files, export | Import a window toolkit |
| `application/measured.py`, `alignment.py` | Reading microscope files; shift, turn and scale between two images, and how well they agree | Change the measured values |
| `scripting.py` | The names a script finds, and how its results come back | Run anything unasked |
| `specimen/`, `gui_qt/` | What the person sees and edits | Calculate physics |
| `gui.py`, `gui_database.py`, `widgets.py`, `launcher.py` | The plugin for ASE's own window | |
| `particle.py`, `validators.py`, `export.py`, `database_2d.py` | What only that plugin needs, without Tk | |
| `emworkbench/` | Start-up, command line, logs, installation check | |

`core`, `application` and `scripting` work without Qt, VisPy or Tk, and abTEM is loaded only by
the first simulation.

### Coupling worth knowing

- **abTEM** is imported inside functions, because it takes longer to load than the window.
  `backend._load_abtem` does it once and explains a failure.
- **`core/engine.py` uses names of `backend` that begin with an underscore**
  (`_prepare_potential`, `_plane_wave`, ...). They are the shared preparation, kept under their old
  names; see [decision 4](adr/0004-backend-surface.md).
- **`gui_qt/main_window.py` asks `emworkbench/desktop.py`** how the program starts a second copy of
  itself. This is the only import that goes up. The test lists it.
- **Two exports.** `export.py` writes a script for the plugin's image; `application/export.py`
  writes results and replay folders. They share no logic.
- **Two checks.** `validators.py` gives advice for the plugin's fields, which have no request;
  `core/validation.py` checks requests. Physical limits are enforced below both.

## One simulation, step by step

```mermaid
sequenceDiagram
    participant W as Window
    participant Q as Job queue
    participant P as Worker process
    participant E as ASE and abTEM
    W->>W: copy specimen, matrix and settings into a request
    W->>Q: submit
    Q->>P: send the request
    P->>P: validate_request
    P->>E: turn a copy of the atoms, find an exact box
    E->>P: potential, waves, detectors
    P-->>Q: progress in per cent (scans)
    P->>Q: result: channels, raw arrays, record
    Q->>W: result, or an explained error
```

1. **Capture.** `SpecimenSnapshot` copies atoms, cell, constraints and per-atom data into
   read-only arrays. The request adds the view matrix in full precision and all settings. It
   never changes afterwards.
2. **Check.** `validate_request` finds impossible settings before anything runs, and
   returns warnings for trade-offs.
3. **Prepare.** `apply_view_rotation` turns a copy of the atoms with the matrix, once.
   `prepare_potential` finds the exact box, counts the atoms that the engine will use and
   compares the engine's geometry with its own. Any difference stops the run.
4. **Calculate.** TEM and diffraction run in `backend.py`; the other modes in
   `core/engine.py`. Both use the same prepared potential.
5. **Return.** `SimulationResult` holds a picture for display, unscaled `channels` with units
   and calibration, larger `arrays`, and a record of what happened.

## Results and channels

`result.image` is scaled from 0 to 1 for display. Numbers for analysis are in
`result.channels`: each `Channel` has a name, a 2D array with row 0 at the top, a pixel size,
a unit and the quantity that it holds. The exit wave and 4D data are in `result.arrays`, in
abTEM's order (x first), with the axes named in the record.

## Files

| File | Holds | Format |
| --- | --- | --- |
| `.emw` | Specimen, view, settings and all results | ZIP with JSON and NumPy arrays, no pickled objects |
| `.emwrun` | One request, for replay | As above |

A project has a schema number. This version writes 2 and reads 1 and 2. A file from a newer
version is refused with a message. Opening a file checks sizes and types and never runs code.

## Errors

Everything that can go wrong for a user is a `WorkbenchError` with a code, a sentence that says
what happened and one that says what to do. `translate_exception` turns engine errors into
these. The technical detail goes to the log, never to the window. Scripts are the exception:
their author sees the full Python error.

## Two windows, one engine

The Qt window is the main one. The plugin for ASE's own window stays supported: it starts with
`abtem-ase-gui`, with `emw --ase-workbench`, or from **Tools > Open specimen in the ASE
window**, which sends a copy of the specimen at the same angle. It offers TEM images and
diffraction, with the same backend. The newer modes are in the Qt window and in scripts.

## Adding a simulation type

1. Add the name to `MODES` in `core/models.py`, and new settings as fields with units.
   Raise `REQUEST_SCHEMA` if older versions could misread the request.
2. Write `run_...` in `core/engine.py`. Build abTEM's objects with `build_native`, check
   limits that abTEM does not check, and return channels, arrays and a record. Add it to `RUNNERS`.
3. Add its limits to `core/validation.py`, with a message that says what to do.
4. Test it against abTEM called directly, and against a law or a program that is not abTEM.
   Use a specimen without symmetry. `tests/test_audit_abtem_layer.py` has the pattern.
5. In `gui_qt/setting_fields.py`, add a line to `EXTRA_FIELDS` with the modes that use it.
   Add help in `help_texts.py`, and the staleness rule in `result_text.py`.
6. Add it to [the capability table](capabilities/ABTEM_CAPABILITIES.md) and to
   [Microscopy physics](MICROSCOPY_PHYSICS.md).

## Decisions

The larger ones have [records](adr/README.md) with context and consequences.

| Decision | Reason |
| --- | --- |
| One 3×3 matrix, never angles | Angles lose digits and depend on conventions. See [Mathematical foundations](MATHEMATICAL_FOUNDATIONS.md) |
| Refuse instead of straining a crystal | A strained crystal is another material. See [Crystallography](CRYSTALLOGRAPHY.md) |
| A worker process | A calculation can be stopped at once, and a crash leaves the window open |
| Own exact supercells instead of `orthogonalize_cell` | abTEM 1.1.0 moves atoms by up to 0.01 Å, and its search is short |
| Scans in blocks of four rows | Progress and cancelling. The numbers equal those of one large scan |
| Scripts in their own process, no sandbox | A sandbox would forbid the things that scripts are for. The window says so before a run |
| Fixed FFT planning (`FFTW_ESTIMATE`) | The same input gives the same digits on the same computer |
