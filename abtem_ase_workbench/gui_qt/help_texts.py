"""Single source of contextual help: ``HELP[key] = (title, text)``.

Each text gives the plain meaning, unit, effect and any caveat. Ranges appear
only where they are defensible. Sign and unit conventions are those verified
against abTEM by the tests in ``tests/test_core.py`` and ``tests/test_ctf_units.py``.
"""

HELP = {
    # -- specimen ----------------------------------------------------------
    "specimen": ("Specimen", "The atomic model to simulate. Open a structure file or build one. "
                 "Editing here never changes your original file."),
    "boundaries": ("Repeating boundaries", "Whether the specimen repeats along each cell axis. A finite particle "
                   "does not repeat. A 2D material repeats in its plane only. A crystal repeats along all three "
                   "axes. This changes the physics, so it is never switched for you."),
    "box": ("Calculation box", "The space the calculation covers, in Å. A larger box shows a wider field but needs "
            "a finer grid for the same detail. A box does not make the specimen repeat."),
    "fit_box": ("Fit box for any tilt", "Centres a finite specimen in a cube large enough to hold it at every "
                "angle, plus the vacuum you choose. The atoms keep their exact arrangement."),
    "vacuum": ("Vacuum", "Empty space around the specimen, in Å. Too little lets opposite edges influence each "
               "other. About 5 Å or more per side is a common starting point. Changing the height of "
               "the box also shifts the focus of TEM images."),
    "repeat": ("Repeat cell", "Copies the cell along a, b and c. Use it for a wider field of view, or a thicker "
               "crystal along the beam."),
    "cut": ("Cut finite specimen", "Carves a block, disc or sphere out of a crystal in the current view. A finite "
            "specimen can be tilted to any angle, which a repeating crystal cannot."),
    "wrap": ("Wrap into cell", "Moves atoms that lie outside the cell to the equivalent position inside it, along "
             "repeating axes only. Nothing is deleted."),
    # -- orientation -------------------------------------------------------
    "orientation": ("Orientation", "The view you see is exactly the view that is simulated, looking along "
                    "the beam. Electrons travel out of the screen towards you. Dragging turns the specimen. Zooming and panning only change the display."),
    "zone_axis": ("Zone axis [u v w]", "Points a crystal direction along the beam, using the current cell. It also "
                  "turns the crystal so that a lattice row lies horizontally where possible."),
    "plane_normal": ("Plane normal (h k l)", "Points the direction perpendicular to a lattice plane along the beam. "
                     "Outside cubic crystals this differs from the zone axis with the same numbers."),
    "nearest_zone": ("Nearest zone axis", "The closest low-index crystal direction to the beam, and the angle "
                     "between them. It is only a readout; the view is never snapped to it."),
    "tilt_step": ("Tilt step", "How far each arrow button or arrow key turns the specimen, in degrees."),
    # -- microscope --------------------------------------------------------
    "preset": ("Microscope preset", "Starting values for voltage, spherical aberration and coherence. Presets are "
               "illustrative, not a calibration of your instrument. Every value can be changed."),
    "voltage": ("Accelerating voltage", "Beam voltage in kV. It sets the electron wavelength and how strongly atoms "
                "scatter. Use the value of your microscope."),
    "defocus": ("Defocus", "Focus offset in nm. Positive is underfocus. It is measured from the "
                "face of the calculation box where the beam leaves, so a taller box shifts the focus. The line below "
                "shows the value at the middle of your specimen. Defocus changes phase contrast and "
                "which details are transferred, so atoms can look dark or bright. A brighter spot is not "
                "necessarily a heavier atom."),
    "cs": ("Spherical aberration (Cs)", "Main fixed lens aberration, in µm (1000 µm = 1 mm). Uncorrected microscopes "
           "are typically around 0.5 to 3 mm; corrected ones are close to zero. Use your instrument's value."),
    "c5": ("Fifth-order aberration (C5)", "Higher-order spherical aberration, in µm. It matters mainly for "
           "aberration-corrected instruments. Leave at zero if unknown."),
    "astigmatism": ("Two-fold astigmatism", "Extra focus along one direction, and equally less at right angles to "
                    "it, in nm. It stretches image "
                    "detail. Zero is a well-aligned microscope."),
    "astigmatism_angle": ("Astigmatism direction", "Direction of the astigmatism in the image, in degrees."),
    "coma": ("Axial coma", "Aberration from a tilted beam, in nm. It smears detail to one side. Zero is a "
             "well-aligned microscope."),
    "coma_angle": ("Coma direction", "Direction of the coma in the image, in degrees."),
    "focal_spread": ("Focus spread", "Blurring from small variations in beam energy and lens current, in nm. Larger "
                     "values remove fine detail."),
    "angular_spread": ("Beam angular spread", "Convergence of the illumination, in mrad. Larger values remove fine "
                       "detail, most strongly far from focus or with a large Cs."),
    "dose": ("Electron dose", "Electrons per square ångström, e⁻/Å². Lower doses give noisier images. Beam damage "
             "is not simulated."),
    "seed": ("Noise seed", "Starting number for the random noise. The same seed and settings give the same image."),
    "quality": ("Calculation quality", "Number of grid points across the box. More points show finer detail but take "
                "longer. It does not guarantee that the model matches reality."),
    # -- diffraction -------------------------------------------------------
    "mode": ("Simulation type", "TEM image shows the specimen in real space. Diffraction shows how a parallel beam "
             "is scattered, similar to selected-area diffraction. Both runs the two, one after the other."),
    "max_angle": ("Largest angle", "Outer limit of the diffraction pattern, in mrad. Automatic uses the full range "
                  "that the grid supports."),
    "block_direct": ("Hide central beam", "Removes the unscattered beam, which is usually far brighter than the "
                     "spots. The hidden intensity is not kept in the result."),
    "log_scale": ("Compress brightness", "Shows strong and weak spots together using a logarithmic scale. This "
                  "only changes the display; the result keeps its original values."),
    # -- results -----------------------------------------------------------
    "result": ("Result", "Each result keeps the exact specimen, orientation and settings that produced it. Values "
               "are scaled from 0 (darkest) to 1 (brightest) and are not detector counts."),
    "contrast": ("Contrast", "Changes how the result is displayed, not the result itself."),
    "stale": ("Previous settings", "The specimen, orientation or settings have changed since this result was "
              "calculated. Simulate again to update it."),
    "thickness": ("Thickness along beam", "Depth of the calculation box along the beam, including vacuum. Crystals "
                  "one cell thick scatter very weakly; repeat the cell to make them thicker."),
    "sweep": ("Parameter sweep", "Runs one simulation for every combination of the values you list, with the same "
              "specimen and orientation. Useful for defocus series."),
    # -- comparison --------------------------------------------------------
    "compare": ("Compare with experiment", "Places your own image next to a simulation. This is a visual aid, not "
                "a fit or a proof that a structure is correct."),
    "calibration": ("Pixel size", "Size of one pixel in your experimental image, in nm. Without it, physical "
                    "scales cannot be matched and the comparison is labelled uncalibrated."),
}
