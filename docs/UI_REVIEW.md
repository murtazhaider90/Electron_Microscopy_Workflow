# Interface review, 2.2

Version 2.1 (before) and 2.2 (after) with the same content: strontium titanate along [001],
640 atoms, and three real runs of 2.1's engine code (STEM on a 320 grid, diffraction, TEM).

The pictures are renderings of the running application under a virtual display with software
OpenGL. There was no window manager, so the title bars of dialogs were added when the pictures
were made. The "experiment" in the comparison is **not a measurement**: it is the simulated
image, blurred, with noise.

The principles are in [Interface design](UI_DESIGN.md).

## What was wrong

- Half of the window stayed empty until the first result.
- The image had 240 px of height at 1366 × 768, below labels, coloured boxes and buttons.
  Contrast, history and details had to be scrolled.
- Numbered cards and a full-width Simulate button took 350 px of the settings column.
- Commands were words or typed characters; sizes, corners and gaps differed between rows.
- Orientation tools took two rows whatever the width.
- Errors appeared in boxes that covered the window; warnings pushed the settings up.
- Images had no axes, and no scale for their values.

## Before and after

All at 1366 × 768, light theme, unless stated.

| Workspace | Before | After |
| --- | --- | --- |
| Start | ![Three numbered cards on the left, a card with buttons in the middle, an empty right half](images/v2.2/start_before.png) | ![Settings on the left, plain lists of commands and examples, result panels on the right](images/v2.2/start_after.png) |
| Specimen | ![The crystal in the middle third](images/v2.2/specimen_before.png) | ![The crystal fills the centre, with one row of tools](images/v2.2/specimen_after.png) |
| Orientation | ![Tilted crystal in 2.1](images/v2.2/orientation_before.png) | ![Tilted crystal in 2.2](images/v2.2/orientation_after.png) |
| Editing atoms | ![Two selected atoms in 2.1](images/v2.2/editing_before.png) | ![Two selected atoms in 2.2, with their distance below the picture](images/v2.2/editing_after.png) |
| Atom table | ![Atom table in 2.1](images/v2.2/atoms_dialog_before.png) | ![Atom table in 2.2](images/v2.2/atoms_dialog_after.png) |
| Builder | ![Builder in 2.1](images/v2.2/builder_before.png) | ![Builder in 2.2](images/v2.2/builder_after.png) |
| Simulation settings | ![Scan settings in 2.1](images/v2.2/simulation_settings_before.png) | ![Scan settings in 2.2, in sections with aligned columns](images/v2.2/simulation_settings_after.png) |
| STEM result | ![A small image below labels and buttons](images/v2.2/stem_result_before.png) | ![Image with axes and colour bar beside the crystal; list of runs, display and details on the right](images/v2.2/stem_result_after.png) |
| STEM result, 1920 × 1080 | ![STEM result in 2.1](images/v2.2/stem_result_1920_before.png) | ![STEM result in 2.2](images/v2.2/stem_result_1920_after.png) |
| Diffraction | ![Diffraction in 2.1](images/v2.2/diffraction_before.png) | ![Diffraction in 2.2, with axes in reciprocal ångström](images/v2.2/diffraction_after.png) |
| Comparison | ![Comparison in 2.1](images/v2.2/comparison_before.png) | ![Comparison in 2.2](images/v2.2/comparison_after.png) |
| Sweep | ![Sweep in 2.1](images/v2.2/sweep_before.png) | ![Sweep in 2.2](images/v2.2/sweep_after.png) |
| Script | ![Script window in 2.1](images/v2.2/script_before.png) | ![Script window in 2.2](images/v2.2/script_after.png) |

A real measurement, added after the pictures above: the comparison window with an unchanged microscope file of
silicon along [110] ([source](validation/data/README.md)) and a simulation of one crystal cell, repeated 4 × 5 times:
[light](images/v2.2/comparison_measured.png), [dark](images/v2.2/comparison_measured_dark.png). "Fit brightness by" is now called "Brightness fit".

New in 2.2, or in the dark theme:
[line profile](images/v2.2/line_profile_after.png),
[export](images/v2.2/export_after.png),
[dark result](images/v2.2/stem_result_dark_after.png),
[dark sweep](images/v2.2/sweep_dark_after.png).

## Checked

`tests/test_qt_layout.py` looks for clipped text, overlapping controls, controls outside their
window and commands hidden behind a toolbar's overflow button. It goes through all simulation
types with every section open, three results and each choice of pictures. It opens every dialog.

| Logical size | Font | By test | By eye |
| --- | --- | --- | --- |
| 960 × 540 (1920 × 1080 at 200 %) | system | yes | yes, at 200 % |
| 1280 × 720 | system, 13 pt | yes | yes, at 100, 150 and 200 % |
| 1366 × 768 | system | yes | yes, both themes, and 13 pt |
| 1920 × 1080 | system, 13 pt | yes | yes, both themes |
| 2560 × 1440 | system | yes | yes |

Not checked: a real Windows or macOS desktop, a real graphics card, and a screen reader. Names for
screen readers are tested to exist, not to be heard.

## Known flaws

- At 960 × 540 a two-line warning takes a third of the image's height until it is dismissed.
- In narrow windows the second column of the list of runs is cut short. The tooltip has the whole text.
- The labels drawn in the specimen view keep 12 px with a larger font.

## Where each command of 2.1 is now

| 2.1 | 2.2 |
| --- | --- |
| Card 1: Open, Build | File → Open, Specimen → Build specimen, main toolbar, start page |
| Card 1: Edit menu | Edit (atoms) and Specimen (cell, vacuum, cutting) |
| Card 1: formula, boundaries, cell | Status bar. Stored energies: accessible description of the specimen view |
| File menu: import 2D, examples, save, save as, save specimen, export, quit | The same, with Import 2D material under Specimen. New: Open recent |
| Edit menu: undo, redo, selection, atoms, fixing | The same |
| Edit menu: cell, repeat, supercell, wrap, vacuum, fit box, cut | Specimen |
| View menu: zone axis, plane normal, matrix, reset | Specimen. Zone axis and reset also above the picture |
| Orient, Select, Pan, Fit; tilt and roll arrows, step; [001] [110] [111] | Toolbar above the specimen; also in the menus View and Specimen |
| View menu: fit, bonds, cell | View → Specimen picture, and the toolbar |
| Specimen and results, specimen only, results only (Ctrl+1 to 3) | The same keys, View, and the right end of the main toolbar |
| "Show results" in narrow windows | The same three buttons |
| Light and dark theme | View → Theme, with "Same as the system" |
| Card 3: preset, save, voltage, defocus, type, probe angle, detectors, quality | Simulation panel, first two sections |
| Advanced settings | Sections for lens, illumination, probe and scan, diffraction, vibration |
| Calculation details | Section of the same name |
| Simulate, sweep, cancel | Simulate menu, main toolbar, status bar (Cancel) |
| Warnings above the button; error boxes with fixes | Lines above the pictures, with the same fixes |
| Show (picture of a run) | Picture, above the image, and the list of runs |
| Fit, 1:1, zoom, Measure | Toolbar above the image, View → Image, Results |
| Colours, contrast, auto, reset, compress brightness | Display panel |
| History strip | Results panel |
| Use these settings, Compare, Export, Remove, Copy all metadata | Toolbar of the Results panel, its context menu, and the menu Results |
| Labels: previous settings, compressed, log-scaled, beam hidden | "Previous settings" above the image, the others in the line below it |
| Details | Details panel |
| Comparison: all commands | Toolbar and panel of the comparison window |
| Tools and Help menus | The same. New: explain the selected setting (F1) |
