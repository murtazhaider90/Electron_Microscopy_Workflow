# Manual checklist

For checking a release by hand, about 20 minutes. Use the installed application,
or `emw` from source. A step passes only if you see the stated result and no
unexpected message.

## 1. Start
- Start the application. The welcome page appears.
- **Help → About** shows the expected version, and the ASE and abTEM versions.

## 2. First result
- Choose the example **Gold nanoparticle**, then **Simulate**.
- The window stays usable during the run: you can open a menu.
- A TEM image with a scale bar appears.

## 3. Orientation matches
- Open `examples/orientation_marker_Pt4.extxyz`. It has no symmetry.
- Turn it to a clearly lopsided view, then simulate.
- The image shows the same arrangement: nothing is mirrored or turned.
- Turn it again. The earlier result is marked as belonging to previous settings.
- Simulate and compare again.

## 4. Finite particle
- Build a nanoparticle, use **Fit box for any tilt**, tilt it and simulate.
- One particle appears, with no copies at the edges.

## 5. Crystal and diffraction
- Choose **Silicon crystal, [110]**, set the simulation type to **Both**, simulate.
- The diffraction pattern is symmetric. The strongest spots have d = 3.14 Å
  (the 111 planes), and the next have d = 1.92 Å (220).

## 6. Unsupported tilt
- Drag the silicon crystal a few degrees and simulate.
- A message says that the crystal cannot be simulated exactly at this angle, and
  offers to cut a finite specimen. Do so, then simulate. It works.

## 7. Cancel
- Choose the finest quality, simulate, then press **Cancel**.
- It stops within a few seconds, and a new run works.

## 8. Microscope
- Apply each preset. The values change, and **Changed from preset** appears after
  you edit one.
- Point at, then click, a few **?** buttons. The help names the unit.

## 9. Sweep
- Run a defocus sweep with three values into an empty folder.
- The folder holds three images, three JSON records and one CSV index.

## 10. Project
- Save the project, quit, start again and open it.
- Specimen, orientation, settings and results are as before.

## 11. Compare with your own image
- Open a PNG or TIFF next to a result.
- Without a pixel size, the comparison says that it is not calibrated.

## 12. Export
- Export a result. A PNG and a JSON record are written.
- The JSON record contains `angular_spread_mrad`, `view_axes` and the engine
  versions.

## 13. Damaged file
- Rename a text file to `broken.emw` and open it.
- A plain message appears and the current work is kept.

## 14. Legacy plugin
- Run `abtem-ase-gui` (from source). The ASE window opens, and **Tools →
  Electron Microscopy Workbench** opens the older interface.
