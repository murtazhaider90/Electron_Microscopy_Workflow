# Interface design

Rules for the Qt window, and why it is arranged as it is. Pictures and checks are in the
[interface review](UI_REVIEW.md); how to use it is in the [user guide](USER_GUIDE.md).

## Arrangement

The work has two activities. People set up a run, looking at the atoms and the settings
together. Then they examine a result, looking at the image, often next to the atoms that
made it. Both need a large picture, so the pictures get the centre and everything else is a
panel at the side.

| Place | Content | Why there |
| --- | --- | --- |
| Centre, left | Specimen | It is also the orientation control: the view shown is the view simulated |
| Centre, right | Image | Beside the atoms that made it. Takes no room before the first result |
| Dock, left | Simulation: type, quality, microscope, then closed sections | Read from top to bottom before a run |
| Dock, right | Results, Display, Details | Used after a run |
| Main toolbar | Open, save, undo, build, simulate, sweep, compare, export, choice of pictures | Commands for the whole window |
| Toolbar above each picture | Tools for that picture only | Close to where they act |
| Above the pictures | Warnings and errors | One place, never in front of the work |
| Status bar | Last event, value under the pointer, specimen, engine, progress, Cancel | Facts that change while working |

Specimen, orientation, microscope, simulation and results were considered as five separate
workspaces. Every one of them needs the specimen view, and defocus or tilt is changed while
looking at the last image, so tabs would hide what is being compared.

A central area below 690 px shows one picture at a time, and a new result comes to the front. In a
window below 700 px in height, Display and Details share a tab. Docks can be moved, closed and
floated. **View → Reset layout** restores the first arrangement.

## Rules

- **Native parts.** Qt widgets on the Fusion style, with flat outlines from one short style
  sheet in `gui_qt/theme.py`. No other file sets a colour.
- **Spacing.** Multiples of 4 px: 4 between related controls, 8 between groups, 12 at the edge
  of a dialog. Corners are 2 px. Panel widths are counted in characters, so they grow with the font.
- **Type.** The system font in its own size. Titles are semi-bold in the same size. There are no larger headings.
- **Icons.** Drawn for this program as SVG: a 20 × 20 grid, one 1.4 px line, round ends, no
  fill. They take the text colour of the theme. Only Simulate uses the accent.
- **Accent.** Selection, focus, the default button, Simulate and the first curve of a plot.
- **Disclosure.** Type, quality, preset, voltage and defocus are open. The rest is in closed
  sections, and a section that the chosen type does not use is absent.
- **Help.** A dotted line under a name says that help exists. Pointing at it or moving the
  focus into its field shows the text at the foot of the panel; a click or F1 opens it as a popup.
- **Messages.** One line above the pictures, with buttons for the fixes that apply. A lasting
  condition that was dismissed returns only when it changes. A dialog explains a failure beside its
  own buttons. Modal questions are used only where data could be lost.
- **Images.** The surround is dark in both themes, so that grey levels look the same. Axes, scale
  bar and colour bar can be switched off. The colour bar gives the values and unit behind the
  display, also with compressed brightness.
- **Failures.** `gui_qt/boundary.py` is the only place that catches every exception. Code
  elsewhere catches named ones.

## Colours

Contrast ratios by the WCAG 2 formula. AA asks for 4.5 for text and 3 for outlines.
`tests/test_qt_layout.py` checks every pair in `TEXT_PAIRS` and `OUTLINE_PAIRS`.

| Role | Light | on window | Dark | on window |
| --- | --- | --- | --- | --- |
| Window | `#f0f0f0` | | `#2b2b2b` | |
| Text | `#1c1c1c` | 15.0 | `#e4e4e4` | 11.1 |
| Secondary text | `#575757` | 6.3 | `#b0b0b0` | 6.5 |
| Accent | `#1b5e9b` | 5.9 | `#74afe0` | 6.0 |
| Warning | `#7a4f00` | 6.3 | `#f0cd7c` | 9.3 |
| Error | `#a3231a` | 6.6 | `#ffa198` | 7.3 |
| Input outline | `#808080` | 3.5 | `#8c8c8c` | 4.2 |

Disabled text is below AA, which WCAG allows.

## Rejected

| Idea | Reason |
| --- | --- |
| Numbered cards for the steps | Three of the four held one sentence or repeated a menu |
| Everything in one long column | Common settings scrolled away as soon as a section was opened |
| A question mark beside every field | Fifteen or more circles in a column, and no place to read the text |
| Labels in coloured boxes for states | They looked like buttons. States are plain text in the line below the image |
| A large Simulate button in the panel | It took 40 px from the settings and repeated the menu |
| A strip of thumbnails for results | It could not show the pictures inside a run, or more than a few runs |
| Light surround for images | Dark-field images and diffraction patterns lose their weak detail |
