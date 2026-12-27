# Specimen subsystem

## Renderer decision

Use VisPy with its PySide6 backend. VisPy provides a Qt-native canvas, GPU
marker and line buffers, orthographic scientific rendering, and explicit
transforms without requiring a camera represented by Euler angles. The prototype
was exercised with PySide6 6.12 / VisPy 0.17 under Xvfb and Mesa software OpenGL;
an actual framebuffer test locates asymmetric atoms at backend-predicted pixels.
This is a suitability evaluation, not a claim of measured million-atom performance.

VTK (and PyVistaQt) is a mature alternative with richer mesh pipelines and
hardware picking, but its larger dependency/distribution footprint and additional
camera convention adapter do not solve a missing requirement for atoms, bonds
and cell lines here. Qt3D requires more custom scientific primitives and is not
better supported for this ASE workflow. Nothing demonstrated a clear advantage
over the preferred VisPy renderer, so no renderer substitution is needed.

Atoms are shaded spheres whose size follows the covalent radius, with a real
depth buffer, so atoms, bonds and cell edges hide each other correctly. The
orthographic view deliberately avoids perspective: the screen projection is the
beam projection used by abTEM. Picking uses the same sphere surfaces, so a click
always selects the atom you see.

## Install and launch

```sh
pip install -e '.[qt,dev]'
abtem-specimen            # stand-alone specimen editor
```

VisPy needs a working OpenGL context; software Mesa is enough for CI.

## Where things are

| File | Contents |
| --- | --- |
| `specimen/model.py` | `Specimen` (structure, view matrix, undo), `View`, and the build recipes. No Qt. |
| `specimen/widget.py` | `SpecimenCanvas` (VisPy rendering, mouse, overlay) and the small stand-alone `SpecimenEditor` (`abtem-specimen`). |
| `gui_qt/specimen_view.py` | `SpecimenView`: the specimen half of the main window, with toolbar, readouts and actions. |
| `gui_qt/specimen_actions.py`, `specimen_files.py`, `frame_bar.py` | Its commands, reading and writing of files, and the control for several frames. |
| `gui_qt/specimen_dialogs.py` | One name for the dialogs in `build_dialog.py`, `import_dialogs.py`, `atom_dialogs.py`, `cell_dialogs.py` and `orientation_dialogs.py`. |

## Using the view

- **Orient**: drag to turn the specimen. The side facing you follows the pointer.
  Arrow keys and the tilt buttons turn it by the step you set.
- **Select**: click an atom or drag a rectangle; hold Ctrl to add. A rectangle
  also selects atoms hidden behind others. Selected atoms get a white ring.
- **Pan**: drag to move the picture. Right-, middle- or Shift-drag pans in every
  mode, and the wheel zooms about the pointer. F fits the specimen.
- Below the picture: the kind of boundaries, the nearest zone axis with the angle
  to it (repeating specimens only), and the beam direction.
- Structure files can be dropped onto the view. Files with several structures
  ask which one to load.

Bonds are a distance-based drawing aid. They are off at first for specimens made
only of metals, and skipped above 20,000 atoms; the line below the picture says so.

## Beam direction on screen

The columns of the view matrix are screen right, screen up and beam, and they
form a right-handed set. abTEM propagates along +z, so in this view the beam
points **towards the observer**: atoms drawn in front are near the exit side.
The overlay therefore says "Viewed along the beam".

## Canonical scientific contract

`abtem_ase_workbench.specimen` imports only ASE, NumPy and existing pure orientation
helpers. Import `.widget` explicitly to use Qt. `Specimen` owns an ASE `Atoms`;
public reads and backend handoffs are defensive copies, including structure
metadata. It does not reimplement ASE builders, file formats or cell operations.

`model.view.axes` is the exact proper 3×3 rotation matrix, copied on access.
Its columns are screen right, screen up and beam in specimen coordinates:

```python
projected = positions @ model.view.axes
inputs = model.backend_inputs()
# Existing scientific API; no Euler conversion, no changed physics:
image, metadata = simulate_tem_from_atoms(**inputs, ...)
```

Pan, zoom and pivot are separate presentation values. Screen coordinates are:

```
q = (positions - pivot) @ axes
pixel = q[:, :2] * [scale, -scale] + viewport_size / 2 + pan
```

VisPy receives these projected coordinates and a fixed noninteractive pixel
camera. It has no second orientation that could diverge from the backend matrix.
The y inversion converts Cartesian up to screen down and is not a physical
rotation. Drag rotation composes Rodrigues matrices; SVD corrects numerical
orthogonality drift. Neither orientation nor simulation mutates source positions.
The existing backend retains its finite/slab/crystal rotation policy.

## Editing, building and history

- `SpecimenView.set_specimen` starts a new document from a copy and clears the
  history. A finite cluster without a box gets a cube that allows any tilt, and a
  visible note says so.
- `Specimen.edit(label, operation)` works on a copy and commits it only if it
  succeeds. An edit that changes nothing creates no undo step. Undo restores
  atoms, selection, view matrix and the record of how the view was chosen.
- Each structure edit, drag, button press or held arrow key is one undo step.
  History keeps 100 steps, and fewer for very large structures.
- `orientation_source` records how the view was set. Zone-axis and plane indices
  are dropped from it if a cell edit makes them wrong.
- Numbers in dialogs are rounded for display. Fields you do not touch keep their
  full precision.
- Changing cell lengths or angles keeps the cell's orientation, so the lattice
  does not turn relative to the atoms.

Build recipes delegate to ASE and check the atom count (limit 200,000) first:

| Category | Boundaries |
| --- | --- |
| Crystal | repeats along a, b, c; conventional cell by default |
| Surface, 2D material | repeats in the plane; vacuum along z |
| Nanoparticle | finite, in a box that allows any tilt |
| Nanotube | finite by default; optionally endless, which the simulation engine does not accept |

A piece cut from a crystal remembers its lattice in
`atoms.info["crystal_cell_angstrom"]`, so zone axes still work for it.

2D databases usually store layers as fully repeating cells. The import dialog
offers, ticked by default, to repeat the layer in its plane only and centre it
with vacuum. The entry's identity is kept in `atoms.info["database"]`.

Extended XYZ keeps the cell, boundaries and exact view. Other formats may not.
Saving goes through a temporary file, so a failed save leaves the old file intact.

## Tests

`tests/test_specimen.py` (no Qt) covers the model. `tests/test_specimen_gui.py`
checks rendered pixels against backend-predicted positions.
`tests/test_qt_specimen.py` covers `SpecimenView` and its dialogs with asymmetric
structures.

```sh
xvfb-run -a pytest --run-gui tests/test_specimen.py tests/test_specimen_gui.py tests/test_qt_specimen.py
```

## Limits

- Building, file reading and cutting run in the GUI thread; database loading does not.
- OpenGL point sprites limit the zoom: the largest atom is at most 240 px wide.
- Trajectories, volumetric data, constraints and symmetry tools are not included.
