# User guide

How to get from an atomic model to a simulated image, and what to do when
something stops. For conventions, units and limits, see the
[science notes](SCIENCE_NOTES.md).

The settings of a simulation are on the left, the specimen and the image in the middle, and the list of
results on the right. A name with a dotted line below it has an explanation: point at it, or select
its field, and read it at the bottom of the panel. Click the name, or press F1 in the field, to keep it open.

![The window with a strontium titanate crystal and its simulated TEM image side by side. On the left the simulation settings, on the right the list of results, display settings and details.](images/workbench.png)

**Arrange it.** The three buttons at the right end of the toolbar show the specimen, both pictures, or the image.
Panels can be moved, closed and pulled out of the window. **View → Panels** brings them back, and
**View → Reset layout** restores the first arrangement. The window remembers how you leave it.
**View → Theme** follows your system, or stays light or dark.

- [Open or build a specimen](#open-or-build-a-specimen)
- [Turn it to the angle you want](#turn-it-to-the-angle-you-want)
- [Set the microscope](#set-the-microscope)
- [Simulate](#simulate)
- [Read the result](#read-the-result)
- [Run a defocus series](#run-a-defocus-series)
- [Compare with your own image](#compare-with-your-own-image)
- [Save and export](#save-and-export)
- [Scripts and the ASE window](#scripts-and-the-ase-window)
- [When something goes wrong](#when-something-goes-wrong)
- [Keyboard](#keyboard)

## Open or build a specimen

**Try an example.** The start page and **File → Examples** offer a gold
nanoparticle, a silicon crystal along [110] and an MoS₂ sheet.

**Open a file.** Use **File → Open…** or drop the file onto the window. CIF, XYZ, extended
XYZ, POSCAR, PDB and other formats that ASE recognises work. A file with several
structures asks which one to use. Your file is never changed.

**Build one.** **Specimen → Build specimen…** makes crystals, surfaces, nanoparticles, 2D materials and
nanotubes. Lattice constants start from reference values. Change them to match your
sample.

**Import a 2D material.** **Specimen → Import 2D material…** searches a 2DMatPedia file
(JSON or JSON lines) or a folder of structure files, such as a C2DB download, that
you already have. Nothing is sent over the network.

### Check the boundaries

The status bar shows how the specimen repeats. This changes the physics, so it is
never switched for you.

| Shown as | Meaning | Use for |
| --- | --- | --- |
| Finite particle | Does not repeat | Nanoparticles, pieces cut from a crystal |
| 2D periodic material | Repeats in its plane | Sheets and surfaces |
| 3D periodic crystal | Repeats in every direction | Crystal interiors |

If a file says something else than you expect, correct it under
**Specimen → Cell and boundaries…**.

### Make it thick enough

A crystal that is one cell thick scatters very weakly. **Specimen → Repeat cell…** adds
copies along a, b and c. The thickness along the beam is listed in the **Details** panel for
each result, and includes vacuum.

### Edit atoms

Choose **Select atoms** above the picture, then click atoms or drag a rectangle. The
**Edit** menu can add, move, rotate, fix, change and delete atoms. With one to four atoms selected,
the line below the picture shows position, distance, angle or dihedral. A file with several frames gets a
slider and a play button. Everything can be undone with
Ctrl+Z.

LAMMPS data files number their atom types and often name no elements. The window says so. Choose the element
of each type with **Edit → Elements of atom types…** before you simulate.

## Turn it to the angle you want

**The view you see is the orientation that is simulated.** The beam is
perpendicular to the screen.

- **Drag** with **Turn specimen** chosen. The arrow buttons and arrow keys tilt by the step shown next to
  them, and the two round arrows roll about the beam.
- **Zone axis…** points a crystal direction [u v w] along the beam. [001], [110] and [111] have their own buttons.
- **Specimen → Plane normal…** points the direction perpendicular to a lattice plane
  (h k l) along the beam. Outside cubic crystals this differs from the zone axis
  with the same numbers.
- **Specimen → Exact view matrix…** shows the matrix itself, and accepts one from
  another program.

**Move picture**, the mouse wheel and **Fit** change only the picture, not the orientation.

### Which tilts work

- **Finite particles** can be tilted to any angle. If the particle then sticks out
  of its box, use **Specimen → Fit box for any tilt…**.
- **Crystals** work at zone axes where the lattice fits a rectangular box, such as
  [001], [110] and [111] in silicon. A free drag usually leaves such an orientation.
- **Repeating sheets** work in plan view only.

To tilt a crystal or sheet freely, for example slightly off a zone axis, use
**Specimen → Cut finite specimen…**. It carves a block, disc or sphere in the current
view. The piece has edges, so leave room around the part that interests you.

## Set the microscope

In the **Simulation** panel:

1. Choose a preset. Presets are starting values, not a calibration. Only
   **Conventional 300 kV** describes a microscope without Cs correction. Enter your
   own values if you know them.
2. Set the voltage in kV.
3. Set the defocus in nm. **Positive is underfocus.** It is
   measured from the middle of the specimen.
4. Choose the simulation type:

   | Type | Shows |
   | --- | --- |
   | TEM image | The specimen in a wide beam |
   | Diffraction | How a parallel beam is scattered |
   | STEM image | A focused probe scans the specimen. One picture for each detector |
   | Convergent-beam diffraction (CBED) | The pattern of one still probe |
   | 4D-STEM | A pattern for every scan position |
   | Exit wave | Phase and amplitude just behind the specimen, before any lens |

5. Choose the quality. **Standard** suits most specimens of a few nanometres. The
   line below shows the pixel size this gives. For lattice detail, aim for about
   0.1 Å or less for each pixel.

Further sections open when you click their titles: lens aberrations and focus spread; illumination, aperture and
dose; probe and scan; diffraction pattern; vibration and thickness. **Calculation details** holds slices, atom
model, beam tilt and the like; the usual values suit most work. Only settings that the chosen type uses
are shown. Changes to a preset are listed under it. The disk beside the preset keeps your values as your own microscope.

### Scans

![The window after a STEM scan of strontium titanate along [001]. The HAADF image shows bright strontium and weaker titanium columns, and the plot below it the values along a line through two strontium columns.](images/stem_window.png)

1. Choose **STEM image** and set the **Probe semi-angle**.
2. **Detectors → Edit…** lists the rings. Enter your microscope's angles.
3. The scan covers one repeat of a crystal, or the whole particle. For one feature, select its
   atoms with the **Select atoms** tool and press **Centre on selected atoms** under
   **Probe and scan**, then set width and height.
4. A scan calculates one pattern for every position, so it takes minutes rather than seconds.
   The progress is shown in per cent. A smaller area, a larger step or **PRISM** is faster.

For CBED, the same button places the still probe.

### Vibration and thickness

**Vibrating copies** averages over randomly displaced atoms. Set it to 8 for a look, 30 or more for numbers, and give the
amplitude in Å: one number, or one for each element, such as `Si 0.076, O 0.1`.

**Fillings of shared sites** appears if the structure file says that a site holds one element or another, or is
sometimes empty. The sites are then filled at random, this many times, and the results averaged. Repeat a
small cell first. While it is **Off**, each site holds its main element.

**Thickness series step** keeps the result every so many Å on the way through the specimen. Choose
the thickness above the picture afterwards.

## Simulate

Press **Simulate** in the toolbar, or Ctrl+Enter. The first run takes longer because the engine has
to start. The time elapsed is shown at the bottom, and for scans the
progress in per cent.

You can keep working during a run. A run uses the specimen and settings from the
moment you pressed the button. **Cancel** stops it and keeps finished results.

If the button is grey, the message above the pictures says what is missing.

## Read the result

Move the pointer over the image. The status bar shows the position and the value under it, with its unit. The wheel
zooms and dragging moves the image.

- **Measure distance** reads the length of a line that you drag.
- **Line profile** plots the values along that line. **Results → Save profile data…** writes them as a table (CSV).
- **Axes**, **Scale bar** and **Colour bar** can be switched on and off. The colour bar shows which grey level means which value.
- The **Display** panel holds colours and contrast. They change the display only.

**Picture**, above the image, switches between the pictures of one run: detectors, thicknesses,
phase and amplitude, or the unscaled numbers behind a TEM image. The same pictures are listed below the run
in the **Results** panel.

The standard picture of a TEM or diffraction run has values from 0 (darkest) to 1 (brightest). They are not electron
counts, and the grey levels of two such results are not on a common scale. The other pictures have their real unit.

**Previous settings** means that the specimen, orientation or a setting has changed
since this result. Simulate again to update it. **Use these settings** does the
reverse: it returns to the setup of the result you are looking at.

### TEM images

Atoms can look dark or bright, depending on defocus, thickness and Cs. A brighter
spot is not necessarily a heavier atom, and at some settings the spots are not at
atom positions at all. Change the defocus by a few nanometres to see how stable the
picture is.

### Diffraction patterns

Put the pointer on a spot to read its distance from the centre, |g|, its lattice
spacing d = 1/|g|, and its angle in mrad.

Example: silicon along [110], with a = 5.431 Å. The strongest spots have d = 3.14 Å,
the {111} planes. Next come d = 1.92 Å {220}, then 1.36 Å {400} and 1.64 Å {311}.

- Positions are read to the nearest pixel. A larger calculation box gives smaller
  pixels in the pattern, and so a finer reading.
- The central beam is left out by default because it outshines the spots. To see
  it, switch off **Hide central beam** under **Diffraction pattern** and simulate
  again.
- **Compress**, in the Display panel, shows weak and strong spots together. It changes only the
  display.
- A finite specimen gives broadened spots, with streaks or rings from its shape.
- A spot that your kinematic table forbids can appear in a thick crystal through
  repeated scattering.

## Run a defocus series

1. Set everything up as for a single image.
2. Choose **Simulate → Parameter sweep…**.
3. Tick **Defocus** and enter the first value, the last value and how many. You can
   also vary voltage, focus spread, angular spread, probe angle, grid and slices. Every combination is
   simulated, up to 500 runs.
4. To save all images with an index table (CSV), choose an empty folder.
5. Press **Run sweep**.

All runs share the same specimen, orientation and noise seed. Results appear in the
list as they finish.

## Compare with your own image

1. Select a result and choose **Results → Compare with experiment…**.
2. Choose **Open image…**. TIFF, PNG and JPEG always work. DM3, DM4, MRC, EMD, SER and HyperSpy files work
   in the Windows program, and elsewhere after `pip install ".[microscopy]"`. If a file holds several
   images, choose one under **Image of the file**.
3. Check the **pixel size**. Without it the two images cannot share a scale, and the comparison says
   **Uncalibrated**. For diffraction, also enter the pixel where the central beam lies.
4. If the simulation is one repeat of a crystal, set **Crystal cells across** and **up** to cover more of your
   image.
5. Bring matching features close to each other with **Move** and **Turn**, then press
   **Align automatically**. It can find the shift alone, the turn as well, or also the pixel size with
   your crystal as the ruler. **Undo alignment** takes it back.
6. Look at the result. A crystal looks the same after one lattice step, so the wrong atoms can lie on each
   other. Use **Mirror left-right** only if you know that your camera mirrors images, because it reverses
   handedness.

![The comparison window with a measured scan of silicon along [110] on the left and the simulation on the right. Below them their difference, which shows mostly noise. On the right the fitted position, the pixel size and the correlation of 0.914.](images/v2.2/comparison_measured.png)

**Side by side** shows both, **Overlay** blends them, and **Blink** shows one at a time, with
**Switch image** to change over. **Line profile** plots both along one line.

**Agreement in numbers** gives the correlation, the part of the contrast that is left over, and the R factor.
They use the unscaled values, not the picture on screen. **Show the difference** draws your image minus
the simulation, and for patterns **Show the mean over rings** plots both against the distance from the
beam. [What the numbers mean](EXPERIMENTALISTS.md#comparing-with-numbers).

**Save comparison…** writes a figure and a record of every setting and number. **Export numbers…** writes both
images on one grid, and their difference, as a NumPy file.

A good match supports your model but does not prove it. Try the next most likely structure as well.

## Save and export

**Save project** (Ctrl+S) writes one `.emw` file with the specimen, exact
orientation, settings and all results. Send this file to a colleague who uses the
workbench.

**Export result…** (Ctrl+E) can write:

| Item | Use it for |
| --- | --- |
| Figure (PNG) | Slides and papers. Contrast, colours and scale bar as displayed, with axes and colour bar if you wish |
| Figure for print (PDF) | Journals: sharp text, scale bar and a scale of values, in the width you choose. Every setting is stored inside |
| Result image and settings (PNG + JSON) | Keeping the unaltered image with its full record |
| Numbers for analysis (NPZ + 32-bit TIFF) | Unscaled values with units, for Python, ImageJ or DigitalMicrograph |
| Shown picture for HyperSpy (HSPY) | Unscaled values with calibrated axes |
| Oriented specimen (extended XYZ) | Using the turned atoms in another program. The beam runs along z |
| Replay folder | Repeating the run with a Python script |

In a paper, state the workbench, abTEM and ASE versions. They are in the JSON record
and in the **Details** panel. The [README](../README.md#cite) lists what to cite.

## Scripts and the ASE window

**Tools → Run a Python script…** runs your own file with all of ASE and abTEM. See
[Scripts](SCRIPTING.md). Run only scripts that you trust.

**Tools → Open specimen in the ASE window…** opens a copy of the specimen, at the same angle, in
ASE's own window with the original plugin. To bring changes back, save there and open the file here.

## When something goes wrong

Messages appear above the pictures, with buttons for what can help. Your specimen and settings are kept.

| Message | Meaning | What to do |
| --- | --- | --- |
| This crystal cannot be simulated exactly at this angle. | The tilted lattice does not fit a rectangular repeating box. Continuing would mean straining the crystal | Choose a zone axis, or cut a finite specimen |
| A repeating 2D sheet cannot be tilted out of plane. | As above, for a sheet | Return to the plan view, or cut a finite specimen |
| The specimen sticks out of its calculation box at this angle. | The particle is wider than its box after turning | **Fit box for any tilt** |
| A finite specimen needs a rectangular calculation box. | The box is slanted | **Fit box for any tilt** |
| The specimen has no usable calculation box. | The file has no cell, or a side of zero length | **Fit box for any tilt** for a particle. Set the cell for a crystal |
| Specimens repeating along one direction only are not supported. | For example, an endless nanotube | Switch repeating off under **Cell and boundaries…**, then fit the box |
| The simulation engine would have altered this specimen, so the run was stopped. | A safety check found a difference between your specimen and the one the engine would use | Choose a zone axis or cut a finite specimen. Please report it |
| A detector reaches … mrad, but this calculation only holds angles up to … | The grid is too coarse for the detector | Press **Use … grid points**, or lower the outer angle |
| This would produce more than 1 GB of raw data. | Too many patterns, or too large ones | A smaller area, a larger step or a smaller pattern angle. Or a [script](SCRIPTING.md) |
| There was not enough memory for this calculation. | The grid or the specimen is too large | Choose a lower quality or a smaller specimen |
| The simulation engine stopped unexpectedly. | The engine process ended. Too little memory is the usual cause | Choose a lower quality, then try again |
| The simulation engine could not start. | abTEM is missing or damaged | Reinstall |
| Something went wrong and this was not completed. | An error without a known cause | Try again, then send the diagnostic log |
| “…” could not be opened. | The project is damaged, or the file is not a project | Use another copy |
| This file was saved by a newer version. | | Update the workbench |

Warnings do not stop a run. The usual one is that pixels will be too coarse for fine
detail: choose a higher quality or a smaller box.

**The specimen view is blank or the window does not open.** The 3D view needs
OpenGL 2 or later. Over Remote Desktop, in a virtual machine or with an old graphics
driver, start the application with `--software-opengl`. On Windows, add it after the
path in the shortcut's **Target** field.

**Diagnostic logs.** Choose **Help → Open diagnostic logs**. If the window does not
open at all, look in `%LOCALAPPDATA%\ElectronMicroscopyWorkbench\Logs` on Windows or
`~/.local/state/ElectronMicroscopyWorkbench/log` on Linux. Logs can contain file
names, so read them before you send them.

**Check the installation.** `emw --smoke-test report.json` runs a small simulation
and writes what it found.

## Keyboard

| Key | Action |
| --- | --- |
| Ctrl+O, Ctrl+S, Ctrl+Shift+S | Open, save, save as |
| Ctrl+Z, Ctrl+Shift+Z | Undo, redo |
| Ctrl+Enter | Simulate |
| Ctrl+E | Export the result |
| Ctrl+1, Ctrl+2, Ctrl+3 | Specimen and image, specimen only, image only |
| F6, Shift+F6 | Next or previous part of the window |
| F1 | Help for the current field |
| Ctrl+B | Build a specimen |
| F, in the specimen view | Fit to view |
| Arrow keys, in the specimen view | Tilt by one step |
| Arrow keys, in an image | Move the reading cross. Hold Shift for ten pixels |
| Delete, in the specimen view | Delete the selected atoms |
