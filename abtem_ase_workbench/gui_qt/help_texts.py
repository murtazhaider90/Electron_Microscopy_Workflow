"""Single source of contextual help: ``HELP[key] = (title, text)``.

Each text gives the plain meaning, unit, effect and any caveat. Ranges appear
only where they are defensible. Sign and unit conventions are those verified
against abTEM by the tests in ``tests/test_core.py`` and ``tests/test_ctf_units.py``.
"""

HELP = {
    # -- specimen ----------------------------------------------------------
    "specimen": (
        "Specimen",
        "The atomic model to simulate. Open a structure file or build one. "
        "Editing here never changes your original file.",
    ),
    "boundaries": (
        "Repeating boundaries",
        "Whether the specimen repeats along each cell axis. A finite particle "
        "does not repeat. A 2D material repeats in its plane only. A crystal repeats along all three "
        "axes. This changes the physics, so it is never switched for you.",
    ),
    "box": (
        "Calculation box",
        "The space the calculation covers, in Å. A larger box shows a wider field but needs "
        "a finer grid for the same detail. A box does not make the specimen repeat.",
    ),
    "fit_box": (
        "Fit box for any tilt",
        "Centres a finite specimen in a cube large enough to hold it at every "
        "angle, plus the vacuum you choose. The atoms keep their exact arrangement.",
    ),
    "vacuum": (
        "Vacuum",
        "Empty space around the specimen, in Å. Too little lets opposite edges influence each "
        "other. About 5 Å or more per side is a common starting point.",
    ),
    "repeat": (
        "Repeat cell",
        "Copies the cell along a, b and c. Use it for a wider field of view, or a thicker crystal along the beam.",
    ),
    "cut": (
        "Cut finite specimen",
        "Carves a block, disc or sphere out of a crystal in the current view. A finite "
        "specimen can be tilted to any angle, which a repeating crystal cannot.",
    ),
    "wrap": (
        "Wrap into cell",
        "Moves atoms that lie outside the cell to the equivalent position inside it, along "
        "repeating axes only. Nothing is deleted.",
    ),
    # -- orientation -------------------------------------------------------
    "orientation": (
        "Orientation",
        "The view you see is exactly the view that is simulated, looking along "
        "the beam. Electrons travel out of the screen towards you. Dragging turns the specimen. Zooming and panning only change the display.",
    ),
    "zone_axis": (
        "Zone axis [u v w]",
        "Points a crystal direction along the beam, using the current cell. It also "
        "turns the crystal so that a lattice row lies horizontally where possible.",
    ),
    "plane_normal": (
        "Plane normal (h k l)",
        "Points the direction perpendicular to a lattice plane along the beam. "
        "Outside cubic crystals this differs from the zone axis with the same numbers.",
    ),
    "nearest_zone": (
        "Nearest zone axis",
        "The closest low-index crystal direction to the beam, and the angle "
        "between them. It is only a readout; the view is never snapped to it.",
    ),
    "tilt_step": ("Tilt step", "How far each arrow button or arrow key turns the specimen, in degrees."),
    # -- microscope --------------------------------------------------------
    "preset": (
        "Microscope preset",
        "Starting values for voltage, spherical aberration and coherence. Presets are "
        "illustrative, not a calibration of your instrument. Every value can be changed.",
    ),
    "voltage": (
        "Accelerating voltage",
        "Beam voltage in kV. It sets the electron wavelength and how strongly atoms "
        "scatter. Use the value of your microscope.",
    ),
    "defocus": (
        "Defocus",
        "Focus offset in nm, measured from the middle of the specimen. Positive is underfocus. "
        "It changes phase contrast and which details are transferred, so atoms can look dark or bright. "
        "A brighter spot is not necessarily a heavier atom.",
    ),
    "cs": (
        "Spherical aberration (Cs)",
        "Main fixed lens aberration, in µm (1000 µm = 1 mm). Uncorrected microscopes "
        "are typically around 0.5 to 3 mm; corrected ones are close to zero. Use your instrument's value.",
    ),
    "c5": (
        "Fifth-order aberration (C5)",
        "Higher-order spherical aberration, in µm. It matters mainly for "
        "aberration-corrected instruments. Leave at zero if unknown.",
    ),
    "astigmatism": (
        "Two-fold astigmatism",
        "Extra focus along one direction, and equally less at right angles to "
        "it, in nm. It stretches image "
        "detail. Zero is a well-aligned microscope.",
    ),
    "astigmatism_angle": ("Astigmatism direction", "Direction of the astigmatism in the image, in degrees."),
    "coma": (
        "Axial coma",
        "Aberration from a tilted beam, in nm. It smears detail to one side. Zero is a well-aligned microscope.",
    ),
    "coma_angle": ("Coma direction", "Direction of the coma in the image, in degrees."),
    "focal_spread": (
        "Focus spread",
        "Blurring from small variations in beam energy and lens current, in nm. Larger values remove fine detail.",
    ),
    "angular_spread": (
        "Beam angular spread",
        "Convergence of the illumination, in mrad. Larger values remove fine "
        "detail, most strongly far from focus or with a large Cs.",
    ),
    "dose": (
        "Electron dose",
        "Electrons per square ångström, e⁻/Å². Lower doses give noisier images. Beam damage is not simulated.",
    ),
    "seed": ("Noise seed", "Starting number for the random noise. The same seed and settings give the same image."),
    "quality": (
        "Calculation quality",
        "Number of grid points across the box. More points show finer detail but take "
        "longer. It does not guarantee that the model matches reality.",
    ),
    "higher_aberrations": (
        "Higher aberrations",
        "Remaining aberrations of corrected lenses, with their directions. "
        "Take them from the corrector's report, and check its naming and signs first.",
    ),
    "aperture": (
        "Objective aperture",
        "Blocks electrons scattered beyond this half-angle, in mrad. It increases "
        "contrast and removes detail finer than the wavelength divided by the angle.",
    ),
    "beam_tilt": (
        "Beam tilt",
        "Tilts the incoming beam by a small angle, in mrad. With a positive value to the "
        "right, electrons travel towards the right through the specimen. It does not change the view.",
    ),
    # -- probe and scan ----------------------------------------------------
    "semiangle": (
        "Probe semi-angle",
        "Half-angle of the cone that forms the focused probe, in mrad. Larger angles "
        "give a smaller probe, if the aberrations are small enough, and less depth of focus.",
    ),
    "detectors": (
        "Detectors",
        "Rings that collect scattered electrons. A high inner angle (HAADF) shows heavier "
        "atoms brighter. A bright field disc (BF) shows phase contrast. Four quadrants give the deflection of "
        "the beam (DPC).",
    ),
    "scan_step": (
        "Scan step",
        "Distance between probe positions, in Å. Automatic uses the largest step that "
        "keeps all the detail this probe can show.",
    ),
    "scan_area": (
        "Scan area",
        "Automatic covers one repeat of a crystal, or a particle with a small margin. A "
        "chosen area is measured from the middle of the specimen as you see it. To place it on an atom, select the "
        "atom and press Centre on selected atoms.",
    ),
    "scan_dose": (
        "Electron dose",
        "Electrons per square ångström over the whole scan. Counting noise is added for "
        "each detector, and the result without noise is kept too.",
    ),
    "pattern_angle": (
        "Largest pattern angle",
        "Outer limit of each stored pattern, in mrad. Automatic is twice "
        "the probe semi-angle. Larger patterns need much more memory.",
    ),
    "source_size": (
        "Source size",
        "Full width at half maximum of the electron source, as seen on the specimen, in Å. It blurs the finished scan.",
    ),
    "probe_position": (
        "Probe position",
        "Where the probe stands, in Å from the middle of the specimen as you see it. "
        "To place it on an atom, select the atom and press Centre on selected atoms. The "
        "pattern changes with it when the disks overlap.",
    ),
    "probe_box": (
        "Smallest box for the probe",
        "A crystal is repeated until its box is at least this wide, in Å. "
        "In a box that is too small, the probe overlaps its own copies.",
    ),
    "prism": (
        "PRISM",
        "A faster way to calculate large scans. 1 is accurate. Higher numbers are faster and less "
        "accurate, so compare one scan with the exact method. It cannot tilt the beam.",
    ),
    # -- specimen physics --------------------------------------------------
    "vibration": (
        "Vibrating copies",
        "Atoms vibrate. This averages the result over copies of the specimen with "
        "randomly displaced atoms (frozen phonons), which gives thermal diffuse scattering. More copies "
        "give a smoother average and take longer in proportion.",
    ),
    "occupancy": (
        "Fillings of shared sites",
        "Some structure files say that a site holds one element or another, or is sometimes empty. This fills such "
        "sites at random, this many times, and averages the results. Off keeps the main element on every site. "
        "Repeat a small cell first: one cell alone has few sites to fill. With vibration, every copy gets both.",
    ),
    "occupancy_seed": (
        "Filling seed",
        "Starting number of the random fillings. The same number gives the same specimens again.",
    ),
    "amplitude": (
        "Vibration amplitude",
        "Root mean square displacement along one direction, in Å. Give one number, or one for "
        "each element such as: Si 0.076, O 0.1. From a B factor it is the square root of B / 79.",
    ),
    "vibration_seed": (
        "Vibration seed",
        "Starting number for the random displacements. The same seed gives the same displacements.",
    ),
    "thickness_series": (
        "Thickness series",
        "Also keeps the result every so many Å on the way through the specimen, "
        "from the side where the beam enters. Choose the thickness above the picture afterwards.",
    ),
    # -- calculation -------------------------------------------------------
    "slices": (
        "Slice thickness",
        "The specimen is divided into slices along the beam. Thinner slices are more "
        "accurate and slower. 1 Å suits most work.",
    ),
    "atom_model": (
        "Atom model",
        "Published tables of how strongly each element scatters. They agree "
        "closely at small angles. Lobato and Kirkland also agree at large ones; Peng does not.",
    ),
    "projection": (
        "Atom placement",
        "“Exact places” puts each atom wholly into its slice, exactly where it is. “Shared on the grid” divides each atom "
        "between the four nearest grid points; equal atoms then look unequal in dark-field images unless the grid "
        "is fine. Versions before 2.2 did this. “Cut by slices” spreads an atom over the slices it reaches, "
        "and needs slices of 0.25 Å or less.",
    ),
    "focus_steps": (
        "Focus steps",
        "Number of focus values averaged to include the focus spread. Automatic uses a "
        "damping envelope for TEM images, and ignores focus spread for scans and CBED.",
    ),
    "device": (
        "Calculate on",
        "A graphics card needs an NVIDIA GPU and the package CuPy. The Windows installer "
        "contains the processor version only.",
    ),
    "script": (
        "Python script",
        "Runs your own Python file with the open specimen, all of ASE and abTEM, and these "
        "settings. Pictures that it sends back appear in the results.",
    ),
    # -- diffraction -------------------------------------------------------
    "mode": (
        "Simulation type",
        "TEM image: what the specimen looks like in a wide beam. Diffraction: how a parallel "
        "beam is scattered. STEM: a focused probe scans the specimen, and ring detectors collect electrons. CBED: "
        "the pattern of one still probe. 4D-STEM: a pattern for every scan position. Exit wave: the electron wave "
        "just behind the specimen, before any lens.",
    ),
    "channel": (
        "What is shown",
        "One run can give several pictures, such as one for each detector or thickness. "
        "Choosing another one calculates nothing.",
    ),
    "max_angle": (
        "Largest angle",
        "Outer limit of the diffraction pattern, in mrad. Automatic uses the full range that the grid supports.",
    ),
    "block_direct": (
        "Hide central beam",
        "Removes the unscattered beam, which is usually far brighter than the "
        "spots. The hidden intensity is not kept in the result.",
    ),
    "log_scale": (
        "Compress brightness",
        "Shows strong and weak spots together using a logarithmic scale. This "
        "only changes the display; the result keeps its original values.",
    ),
    # -- results -----------------------------------------------------------
    "result": (
        "Result",
        "Each result keeps the exact specimen, orientation and settings that produced it. Values "
        "are scaled from 0 (darkest) to 1 (brightest) and are not detector counts.",
    ),
    "contrast": ("Contrast", "Changes how the result is displayed, not the result itself."),
    "stale": (
        "Previous settings",
        "The specimen, orientation or settings have changed since this result was "
        "calculated. Simulate again to update it.",
    ),
    "thickness": (
        "Thickness along beam",
        "Depth of the calculation box along the beam, including vacuum. Crystals "
        "one cell thick scatter very weakly; repeat the cell to make them thicker.",
    ),
    "sweep": (
        "Parameter sweep",
        "Runs one simulation for every combination of the values you list, with the same "
        "specimen and orientation. Useful for defocus series.",
    ),
    # -- comparison --------------------------------------------------------
    "compare": (
        "Compare with experiment",
        "Places your own image next to a simulation, aligns it, and measures how well they agree. "
        "Agreement is no proof that a structure is correct: other structures can look the same.",
    ),
    "stack": (
        "Image of the file",
        "This file holds several images. Choose which one to compare. They are not added up.",
    ),
    "repeat_picture": (
        "Crystal cells",
        "This picture is exactly one repeat of the crystal. Lay it beside itself to cover as much of your image "
        "as you like. Nothing is calculated again, and simulated noise repeats as well.",
    ),
    "auto_align": (
        "Automatic alignment",
        "Finds the shift, and if you wish the turn and the pixel size, that gives the best match near the present position. "
        "A crystal looks the same after one lattice step, so check the result by eye. "
        "Turns must be right to a few degrees beforehand, and pixel sizes to about one per cent.",
    ),
    "fit_brightness": (
        "Brightness fit",
        "Detectors rarely count in the units of a simulation. A gain and an offset make up for sensitivity and dark "
        "level, but then absolute brightness is not tested. Choose “None” only if your image is already in the "
        "simulation's units.",
    ),
    "agreement": (
        "Agreement in numbers",
        "Correlation is 1 for equal patterns and 0 for unrelated ones; noise in your image lowers it. "
        "“Left over” is the part of the image's contrast that the simulation does not explain. The R factor "
        "looks small for every image with a bright background. All are calculated from the unscaled values.",
    ),
    "difference": (
        "Difference",
        "Your image minus the simulation, after the brightness fit. Grey is no difference, "
        "white means that your image is brighter.",
    ),
    "rings": (
        "Mean over rings",
        "Average of both patterns at each distance from the central beam. Set the beam centre first.",
    ),
    "calibration": (
        "Pixel size",
        "Size of one pixel in your experimental image, in nm. Without it, physical "
        "scales cannot be matched and the comparison is labelled uncalibrated.",
    ),
    # -- display and comparison of results --------------------------------
    "print_width": (
        "Width of the figure",
        "Journals print one column about 85 mm wide and a full page about 170 mm. Letters keep their size of 8 points.",
    ),
    "compress": (
        "Compress brightness",
        "Shows weak and strong spots together. Each step down in brightness then "
        "means a tenfold drop, over the number of steps (decades) you choose. Only the display changes; "
        "the pixel values shown below the image and the saved result stay linear.",
    ),
    "central_beam_hidden": (
        "Central beam hidden",
        "The unscattered beam was left out of this calculation. Its "
        "intensity is not kept, so it cannot be shown without simulating again.",
    ),
    "log_scaled": (
        "Log-scaled result",
        "This result was stored on a logarithmic scale. Its values are not proportional to intensity.",
    ),
    "measure": (
        "Measure distance",
        "Drag a line on the image. With the keyboard, move the cross with the arrow "
        "keys and press Space at each end of the line.",
    ),
    "alignment": (
        "Alignment",
        "Moves and turns a copy of your image over the simulation. Positive shifts go right "
        "and up; positive angles turn counter-clockwise. Your file and the simulated specimen do not change.",
    ),
    "mirror": (
        "Mirror left-right",
        "Flips your image. This changes its handedness: a left-handed structure looks "
        "right-handed. Use it only if you know that your microscope or camera mirrors images.",
    ),
    "beam_centre": (
        "Beam centre",
        "Pixel of your pattern where the unscattered beam lies, counted from the top "
        "left. It is placed on the centre of the simulated pattern, and the pattern turns about it.",
    ),
    "opacity": ("Experiment opacity", "0 % shows only the simulation, 100 % only the experiment."),
    "profile": (
        "Line profile",
        "Brightness along a line, after the contrast settings. Equal heights do not mean "
        "equal scattering, because both images are scaled separately.",
    ),
    "figure_contents": (
        "Figure and result",
        "The figure is what you see: contrast, colours, compressed brightness "
        "and scale bar. The result image keeps the linear values from 0 to 1. Neither "
        "contains detector counts.",
    ),
    # -- building and editing ----------------------------------------------
    "material": ("Material", "A common compound with its lattice constant filled in, or any element you choose below."),
    "structure": (
        "Crystal structure",
        "How the atoms are stacked. The usual structure of each element is chosen for you.",
    ),
    "lattice": (
        "Lattice constant",
        "Edge length of the conventional unit cell, in Å. The starting value is a "
        "room-temperature reference value. Change it to match your own sample.",
    ),
    "cell_shape": (
        "Rectangular cell",
        "Builds the crystal from its conventional cell, so zone axis numbers have their "
        "usual meaning. Switch off to use the smallest possible cell.",
    ),
    "surface": (
        "Surface (h k l)",
        "The crystal plane that faces the beam. The slab repeats in its plane only, with vacuum above and below.",
    ),
    "layers": (
        "Layers",
        "Thickness of the slab, counted in repeats of the cell along the surface normal. One repeat "
        "can contain more than one plane of atoms.",
    ),
    "particle": (
        "Particle shape",
        "Closed-shell shapes commonly seen for metal nanoparticles, or a sphere cut from "
        "a crystal. Particles never repeat.",
    ),
    "shells": (
        "Shells",
        "Number of atomic shells around the centre, counting the central atom. More shells make a larger particle.",
    ),
    "decahedron": (
        "Decahedron size",
        "Number of atoms along the edges of the end faces and side faces, and the depth "
        "of the notches (Marks re-entrance). Zero means no notches.",
    ),
    "octahedron": (
        "Octahedron size",
        "Number of atoms along each edge of the full octahedron, and the number of layers removed from each corner.",
    ),
    "cuboctahedron": ("Cuboctahedron size", "Number of atoms along each edge."),
    "phase": ("Stacking", "2H has the upper and lower atoms aligned above each other. 1T has them rotated."),
    "sheet_thickness": ("Layer thickness", "Distance between the top and bottom atoms of the layer, in Å."),
    "chiral": (
        "Chiral indices (n, m)",
        "Two numbers that fix the diameter and twist of the tube. Equal numbers give "
        "an armchair tube; m = 0 gives a zigzag tube.",
    ),
    "bond": ("Bond length", "Distance between neighbouring atoms, in Å. About 1.42 Å for carbon."),
    "tube_periodic": (
        "Endless tube",
        "Makes the tube repeat along its axis. The simulation engine does not accept "
        "specimens that repeat along one axis only, so leave this off to simulate the tube.",
    ),
    "fractional": (
        "Keep fractional positions",
        "Stretches the atoms together with the cell. Off, the atoms stay where they are and only the cell changes.",
    ),
    "supercell": (
        "Supercell",
        "Builds new cell edges as whole-number combinations of the present edges a, b and c. "
        "Use it to change the shape of the repeating cell.",
    ),
    "matrix": (
        "Exact view matrix",
        "The three directions that define the view, in specimen coordinates. The simulation "
        "uses this matrix directly. Rounded numbers are adjusted to the nearest true rotation.",
    ),
    "isolate": (
        "Repeat in the plane only",
        "Databases store 2D materials as cells that repeat in all directions. "
        "This makes the layer repeat in its plane only and centres it with vacuum on both sides.",
    ),
    "database": (
        "2D database",
        "A 2DMatPedia file (JSON or JSON lines), or a folder of structure files such as a C2DB "
        "download. Nothing is sent over the network.",
    ),
    "rotate_atoms": (
        "Rotate selected atoms",
        "Positive angles turn anticlockwise when the axis points towards you. "
        "To turn the whole specimen, drag it in the picture instead.",
    ),
    "frame": ("Frame", "This file contains several structures, for example the steps of a relaxation. Choose one."),
}
