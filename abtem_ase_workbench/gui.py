"""Plugin window for ASE's own GUI: TEM images and diffraction at the angle on screen.

It reads the structure and the view matrix of the running ASE window (``gui.atoms``,
``gui.axes``), makes a copy ready for that angle (:func:`particle.as_viewed`) and calls
``backend``. The edited structure is never changed by a simulation.

ASE projects ``positions @ gui.axes``, so column 2 of the matrix is the beam. The
X/Y/Z fields show the same matrix as angles: a timer copies the view into the fields,
and an edited field turns the view. A run always uses the matrix, never the fields,
because the fields are rounded.

Pictures are drawn by matplotlib inside Tk widgets, without pyplot, so that no second
main loop starts. Runs take place in the window's own process and block it; the Qt
window has a job queue. Errors of a run are shown in a dialog and written to the log.
"""

import csv
import itertools
import json
import logging
import os
import subprocess
import sys
import tkinter as tk
from dataclasses import replace
from tkinter import filedialog, ttk
from typing import Any

import ase.gui.ui as ui
import numpy as np
from ase.gui.i18n import _
from ase.io import write
from ase.utils import irotate, rotate

from .backend import (
    ABTEM_VERSION,
    ASE_VERSION,
    HAVE_ABTEM,
    apply_view_rotation,
    save_gray_png,
    simulate_diffraction_from_atoms,
    simulate_tem_from_atoms,
)
from .export import build_repro_script
from .gui_database import DatabaseTab
from .orientation import nearest_zone_axis, plane_normal_direction, set_view_axes, zone_axis_direction
from .particle import as_viewed
from .presets import INSTRUMENT_PRESETS, PRESET_LABELS
from .validators import validate_run
from .widgets import NOT_A_NUMBER, Panel, PictureArea, bind_wheel_recursive, make_scrollable_tab, number_or

log = logging.getLogger(__name__)

SWEEP_COLUMNS = [
    "filename",
    "defocus",
    "focal_spread",
    "angular_spread",
    "voltage",
    "sampling",
    "dose",
    "image_size",
    "wave_resolution",
    "Cs",
    "C5",
    "astigmatism",
    "astigmatism_angle",
    "coma",
    "coma_angle",
    "gaussian_spread",
    "x_rotation",
    "y_rotation",
    "z_rotation",
    "rotate_cell",
    "rotation_mode",
    "error",
]


def report(title, err):
    """Show an error of the current event and keep its traceback in the log."""
    log.error("%s", title, exc_info=err)
    ui.error(title, str(err))


def parse_float_list(text):
    """Parse a comma-separated list of floats (supports 0.2e-3 etc.)."""
    return [float(token) for token in str(text).replace(";", ",").split(",") if token.strip()]


class ABTEMSimulation:
    """Tool window: live view readout + X/Y/Z rotation + abTEM TEM simulation."""

    VIEW_POLL_MS = 150  # live-readout refresh interval
    PREVIEW_PX = 192  # interactive-preview image size (kept small on purpose)

    def __init__(self, gui: Any) -> None:
        self.gui = gui
        self._syncing_from_view = False  # the timer is writing the X/Y/Z fields
        self._syncing_sliders = False  # the program is moving the preview sliders
        self._tab_scrollers = []  # [(canvas, inner_frame), ...]
        self._preview_after_id = None
        self._sliders = {}  # key -> (scale, value_label, field, fmt)
        self._slider_set = {}  # slider values set by the program
        self._session_outputs = []  # (path, kind) written this session
        self._last_meta = None
        self._last_poll_error = ""

        # How the view was set, recorded with each run.
        self.orientation_source = "mouse_view"  # or manual_angles, zone_axis, plane_normal
        self.zone_axis_uvw = None
        self.plane_hkl = None
        self.nearest_zone_axis = None
        self.nearest_zone_axis_error_deg = None
        self._treatment = None  # how the last specimen was prepared
        self._last_axes = None  # last axes we observed/set (mouse detect)
        self._last_zone_input = None  # beam, cell and index limit of the zone readout
        self._field_text = {}  # X/Y/Z text that matches the view
        self._source_atoms = None  # structure the provenance is about
        self._miller_cell = None  # cell that the Miller indices refer to

        # Where the structure came from, recorded with each run.
        self.structure_source = None  # 2dmatpedia_json/c2db/local_file/...
        self.structure_database_id = None
        self.structure_formula = None
        self.structure_name = None
        self.structure_metadata = {}

        self.win: Any = ui.Window(_("ASE Electron Microscopy Workbench"))
        self._build_frame(self.win.win)
        self._update_view_readout()  # starts the timer

    def _build_frame(self, top):
        """Buttons, status line, title and the tabs, which scroll so that the window fits a laptop."""
        top.update_idletasks()
        height = min(800, max(420, top.winfo_screenheight() - 120))
        top.geometry(f"680x{int(height)}")
        top.minsize(520, 440)

        # Packed first, so always visible.
        action = tk.Frame(top)
        action.pack(side="bottom", fill="x", padx=6, pady=(2, 6))
        tk.Button(action, text=_("Run TEM / HRTEM Image"), command=self.run).pack(side="left", padx=3)
        tk.Button(action, text=_("Run Diffraction Pattern"), command=self.run_diffraction).pack(side="left", padx=3)
        tk.Button(action, text=_("Update Quick Preview"), command=self.update_preview).pack(side="left", padx=3)
        tk.Button(action, text=_("Close"), command=self.win.close).pack(side="right", padx=3)
        self.status = ui.Label("")
        self.status.pack(top, side="bottom", anchor="w")

        ui.Label(_("ASE Electron Microscopy Workbench"), color="#003366").pack(top, side="top", anchor="w")
        ui.Label(
            _(
                "ASE structure → abTEM simulation pipeline. Runs on a COPY "
                "of the current structure; your edited structure is not "
                "modified."
            ),
            color="gray",
        ).pack(top, side="top", anchor="w")
        if not HAVE_ABTEM:
            ui.Label(_("abTEM is not installed — `pip install abtem` to enable simulation."), color="red").pack(
                top, side="top", anchor="w"
            )

        notebook = self._notebook = ttk.Notebook(top)
        notebook.pack(side="top", fill="both", expand=True, padx=4, pady=4)

        def tab(title):
            return make_scrollable_tab(notebook, title, self._tab_scrollers)

        structure, _frame = tab(_("Structure & Orientation"))
        preparation, _frame = tab(_("Sample Preparation"))
        microscope, _frame = tab(_("Microscope Setup"))
        image, self._image_tab = tab(_("TEM / HRTEM Image"))
        diffraction, self._diff_tab = tab(_("Diffraction"))
        preview, self._preview_tab = tab(_("Preview & Sweep"))
        database, _frame = tab(_("2D Materials"))
        results, _frame = tab(_("Results & Export"))
        about, _frame = tab(_("Help / About"))

        self._build_microscope_tab(microscope)  # first: the preview sliders read its fields
        self._build_orientation_tab(structure)
        self._build_sample_prep_tab(preparation)
        self._build_image_tab(image)
        self._build_diffraction_tab(diffraction)
        self._build_preview_tab(preview)
        self._build_sweep_controls(preview)
        self._database = DatabaseTab(database, self.win, self.status, self._load_structure_into_gui)
        self._build_results_tab(results)
        self._build_help_tab(about)

        for canvas, inner in self._tab_scrollers:
            bind_wheel_recursive(canvas, canvas)
            bind_wheel_recursive(inner, canvas)
        notebook.bind("<<NotebookTabChanged>>", self._on_tab_changed)

    # ---------------------------------------------------------------------- tabs

    def _build_orientation_tab(self, p):
        p.add(ui.Label(_("Current structure"), color="#0055aa"))
        self.lbl_structure = ui.Label(_("(no structure)"), justify="left")
        p.add(self.lbl_structure)

        p.add(ui.Label(_("Current ASE view orientation (live)"), color="#0055aa"))
        p.add(
            _("Rotate the structure in the ASE view with the mouse, or type X/Y/Z angles below — the two stay in sync.")
        )
        self.lbl_dir = ui.Label(_("View / beam direction:  --"))
        self.lbl_matrix = ui.Label(_("View matrix:  --"), justify="left")
        p.add(self.lbl_dir)
        p.add(self.lbl_matrix)

        p.add(ui.Label(_("Rotation angles (applied order X → Y → Z)"), color="#0055aa"))
        p.add(_("Editing a field rotates the ASE view in the same window."))
        p.add(_("Treat the specimen as:"))
        self.rot_mode = ui.RadioButtons(
            [
                _("Auto (recommended): any particle at any angle"),
                _("Exactly the atoms shown, without neighbours"),
                _("Repeating crystal only: refuse inexact angles"),
            ],
            values=["auto", "finite", "periodic"],
            vertical=True,
        )
        self.rot_mode.value = "auto"
        p.add(self.rot_mode)

        # SpinBox `callback` fires on arrow-clicks and on Enter; <FocusOut>
        # (bound below) commits a typed value when the field loses focus.
        self.rx = ui.SpinBox(0.0, -360.0, 360.0, 1.0, self._on_field_changed, rounding=3, width=8)
        self.ry = ui.SpinBox(0.0, -360.0, 360.0, 1.0, self._on_field_changed, rounding=3, width=8)
        self.rz = ui.SpinBox(0.0, -360.0, 360.0, 1.0, self._on_field_changed, rounding=3, width=8)
        p.add([_("X rotation (degrees):"), self.rx])
        p.add([_("Y rotation (degrees):"), self.ry])
        p.add([_("Z rotation (degrees):"), self.rz])
        for f in (self.rx, self.ry, self.rz):
            f.widget.bind("<FocusOut>", self._apply_typed_angles)

        # ---- Miller indices / zone axis ---------------------------------
        p.add(ui.Label(_("Crystallographic orientation (Miller indices)"), color="#0055aa"))
        p.add(
            _("Zone axis [u v w] = beam direction through the crystal.  Plane (h k l) = direction of the plane normal.")
        )
        p.add(
            _(
                "Selecting Miller indices only changes the view and the X/Y/Z "
                "fields; abTEM still rotates the atoms, not a screenshot."
            )
        )
        if not np.any(self.gui.atoms.pbc):
            p.add(ui.Label(_("Note: Miller indices are most meaningful for crystalline periodic cells."), color="gray"))

        self.lbl_zone = ui.Label(_("Nearest zone axis:  --"))
        p.add(self.lbl_zone)
        self.zone_max_index = ui.SpinBox(4, 1, 12, 1, width=5)
        self.zone_tol = ui.SpinBox(5.0, 0.0, 90.0, 0.5, rounding=1, width=6)
        p.add([_("Max Miller index (for readout):"), self.zone_max_index, _("  Tolerance (degrees):"), self.zone_tol])

        self.uvw_u = ui.SpinBox(1, -20, 20, 1, width=4)
        self.uvw_v = ui.SpinBox(0, -20, 20, 1, width=4)
        self.uvw_w = ui.SpinBox(0, -20, 20, 1, width=4)
        p.add([_("Zone axis [u v w]:"), self.uvw_u, self.uvw_v, self.uvw_w])
        p.add(ui.Button(_("Set View to Zone Axis [u v w]"), self._on_set_zone_axis))
        p.add(
            [
                ui.Button("[100]", self._on_set_zone_axis, (1, 0, 0)),
                ui.Button("[010]", self._on_set_zone_axis, (0, 1, 0)),
                ui.Button("[001]", self._on_set_zone_axis, (0, 0, 1)),
                ui.Button("[110]", self._on_set_zone_axis, (1, 1, 0)),
                ui.Button("[111]", self._on_set_zone_axis, (1, 1, 1)),
            ]
        )

        self.hkl_h = ui.SpinBox(1, -20, 20, 1, width=4)
        self.hkl_k = ui.SpinBox(0, -20, 20, 1, width=4)
        self.hkl_l = ui.SpinBox(0, -20, 20, 1, width=4)
        p.add([_("Plane normal (h k l):"), self.hkl_h, self.hkl_k, self.hkl_l])
        p.add(ui.Button(_("Set View Normal to Plane (h k l)"), self._on_set_plane_normal))
        p.add(
            [
                ui.Button("(100)", self._on_set_plane_normal, (1, 0, 0)),
                ui.Button("(110)", self._on_set_plane_normal, (1, 1, 0)),
                ui.Button("(111)", self._on_set_plane_normal, (1, 1, 1)),
            ]
        )

    def _build_sample_prep_tab(self, p):
        p.add(ui.Label(_("Sample preparation"), color="#0055aa"))
        p.add(
            _("Set boundary conditions and vacuum before simulating. 2D materials use periodic x/y and vacuum along z.")
        )

        p.add(ui.Label(_("Vacuum & centering"), color="#0055aa"))
        self.vacuum = ui.SpinBox(18.0, 0.0, 100.0, 1.0, rounding=1, width=6)
        p.add([_("Vacuum along z (Å):"), self.vacuum])
        p.add(ui.Button(_("Center Structure in Box"), self.on_center_only))

        p.add(ui.Label(_("Boundary conditions"), color="#0055aa"))
        p.add(
            [
                ui.Button(_("Set as Finite Particle (no PBC)"), self.on_set_flake),
                ui.Button(_("Set as Fully Periodic Crystal"), self.on_set_periodic),
            ]
        )
        p.add(ui.Button(_("Center Slab + Set 2D PBC (periodic x/y, vacuum z)"), self.on_center_slab_2d))
        p.add(ui.Button(_("Set as 2D Slab (periodic x/y) without recentering"), self.on_set_2d_slab))

        p.add(ui.Label(_("Supercell / repeat"), color="#0055aa"))
        self.rep_x = ui.SpinBox(1, 1, 20, 1, width=4)
        self.rep_y = ui.SpinBox(1, 1, 20, 1, width=4)
        self.rep_z = ui.SpinBox(1, 1, 20, 1, width=4)
        p.add([_("Repeat (nx, ny, nz):"), self.rep_x, self.rep_y, self.rep_z])
        p.add(ui.Button(_("Apply Repeat / Build Supercell"), self.on_apply_repeat))
        p.add(
            ui.Label(
                _("Tip: a few unit cells of thickness along the beam give clearer diffraction spots."), color="gray"
            )
        )

    def _build_image_tab(self, p):
        p.add(ui.Label(_("TEM / HRTEM image simulation"), color="#0055aa"))
        p.add(_("Full multislice image using the current orientation and the Microscope Setup parameters."))
        self.out_path = ui.Entry("", width=32)
        p.add(
            [_("Output image (PNG), optional:"), self.out_path, ui.Button(_("Choose Output File"), self.browse_output)]
        )
        self.save_meta = ui.CheckButton(_("Also save metadata JSON sidecar"), value=True)
        p.add(self.save_meta)
        p.add(ui.Button(_("Run TEM / HRTEM Image"), self.run))

        self._image = PictureArea(p.frame, 3.4, 320, _("(no image yet)"))
        self._image_ax = self._image.axes

    def _build_diffraction_tab(self, p):
        p.add(ui.Label(_("Diffraction pattern (SAED-style)"), color="#0055aa"))
        p.add(
            _("Plane-wave diffraction from the oriented structure; the beam travels along the current view direction.")
        )
        self.diff_max_angle = ui.SpinBox(0.0, 0.0, 500.0, 5.0, rounding=1, width=8)
        p.add([_("Maximum collection angle (mrad, 0 = automatic):"), self.diff_max_angle])
        self.diff_block_direct = ui.CheckButton(_("Block the direct (central) beam"), value=False)
        p.add(self.diff_block_direct)
        self.diff_log = ui.CheckButton(_("Logarithmic intensity scale (recommended)"), value=True)
        p.add(self.diff_log)
        p.add(_("Voltage, sampling and grid come from Microscope Setup."))
        self.diff_out_path = ui.Entry("", width=32)
        p.add(
            [
                _("Output image (PNG), optional:"),
                self.diff_out_path,
                ui.Button(_("Choose Output File"), self.browse_diff_output),
            ]
        )
        p.add(ui.Button(_("Run Diffraction Pattern"), self.run_diffraction))

        self._diffraction = PictureArea(p.frame, 3.2, 300, _("(no diffraction yet)"))
        self._diff_ax = self._diffraction.axes

    def _build_microscope_tab(self, p):
        p.add(ui.Label(_("Instrument presets"), color="#0055aa"))
        p.add(
            _("Pick a preset to fill the voltage and coherence fields for a typical instrument, then adjust as needed.")
        )
        self.preset_box = ui.ComboBox(
            [_(label) for _key, label in PRESET_LABELS], [key for key, _label in PRESET_LABELS]
        )
        p.add([_("Preset:"), self.preset_box, ui.Button(_("Apply Preset"), self.on_apply_preset)])

        p.add(ui.Label(_("Beam & detector"), color="#0055aa"))
        self.voltage = ui.SpinBox(80.0, 10.0, 1000.0, 10.0, rounding=1, width=8)
        p.add([_("Accelerating voltage (kV):"), self.voltage])
        # 5 nm underfocus: visible phase contrast with a corrected lens.
        self.defocus = ui.SpinBox(50.0, -100000.0, 100000.0, 1.0, rounding=2, width=8)
        p.add([_("Defocus at the middle of the specimen (Å, positive = underfocus):"), self.defocus])
        self.sampling = ui.SpinBox(0.05, 0.005, 2.0, 0.01, rounding=3, width=8)
        p.add([_("Real-space sampling (Å/pixel):"), self.sampling])
        self.dose = ui.SpinBox(50000.0, 1.0, 1.0e9, 1000.0, rounding=0, width=10)
        p.add([_("Electron dose (e⁻/Å²):"), self.dose])

        p.add(ui.Label(_("Simulation grid"), color="#0055aa"))
        self.image_size = ui.SpinBox(512, 16, 4096, 64, width=8)
        p.add([_("Output image size (pixels):"), self.image_size])
        self.wave_res = ui.SpinBox(512, 16, 4096, 64, width=8)
        p.add([_("Wavefunction resolution (grid points):"), self.wave_res])

        p.add(ui.Label(_("Lens aberrations (CTF)"), color="#0055aa"))
        self.cs = ui.SpinBox(0.0, -1e6, 1e6, 1.0, rounding=3, width=10)
        p.add([_("Spherical aberration Cs (Å):"), self.cs])
        self.c5 = ui.SpinBox(0.0, -1e6, 1e6, 1.0, rounding=3, width=10)
        p.add([_("Fifth-order aberration C5 (Å):"), self.c5])
        self.astigmatism = ui.SpinBox(0.5, -1e6, 1e6, 0.1, rounding=3, width=10)
        p.add([_("Two-fold astigmatism (Å):"), self.astigmatism])
        self.astigmatism_angle = ui.SpinBox(0.0, -1e6, 1e6, 0.1, rounding=3, width=10)
        p.add([_("Astigmatism angle (radians):"), self.astigmatism_angle])
        self.coma = ui.SpinBox(5.0, -1e6, 1e6, 0.5, rounding=3, width=10)
        p.add([_("Coma (Å):"), self.coma])
        self.coma_angle = ui.SpinBox(0.0, -1e6, 1e6, 0.1, rounding=3, width=10)
        p.add([_("Coma angle (radians):"), self.coma_angle])

        p.add(ui.Label(_("Partial coherence"), color="#0055aa"))
        self.focal_spread = ui.SpinBox(8.0, 0.0, 1e6, 0.5, rounding=3, width=10)
        p.add([_("Focal spread / chromatic (Å):"), self.focal_spread])
        self.angular_spread = ui.SpinBox(1.2e-3, 0.0, 1.0, 1e-4, rounding=6, width=10)
        p.add([_("Angular spread / source size (radians):"), self.angular_spread])
        self.gaussian_spread = ui.SpinBox(0.0, 0.0, 1e6, 0.1, rounding=4, width=10)
        p.add([_("Gaussian spread (unitless):"), self.gaussian_spread])
        p.add(
            ui.Label(
                _(
                    "Note: Gaussian spread is not supported by abTEM 1.x; if set, it "
                    "is recorded in the metadata as ignored rather than applied."
                ),
                color="gray",
            )
        )

    def _build_preview_tab(self, p):
        # Suppress slider side effects (field writes / auto-preview) while we
        # construct and seed the sliders from the current field values.
        self._syncing_sliders = True

        p.add(ui.Label(_("Quick preview"), color="#0055aa"))
        p.add(
            _(
                "Move a slider to pick one parameter combination and preview a "
                "small image; the sliders also update the Microscope fields."
            )
        )

        frame = p.frame

        self.auto_preview = ui.CheckButton(_("Auto-update preview (~500 ms after a slider settles)"), value=False)
        p.add(self.auto_preview)
        p.add(ui.Button(_("Update Quick Preview"), self.update_preview))

        self.preview_image_size = ui.SpinBox(192, 16, 2048, 32, width=8)
        p.add([_("Preview image size (pixels):"), self.preview_image_size])
        self.preview_wave_res = ui.SpinBox(192, 16, 2048, 32, width=8)
        p.add([_("Preview resolution (grid points):"), self.preview_wave_res])

        # Sliders for the three sweep variables (+ dose), linked to the fields.
        self._add_preview_slider(frame, "defocus", _("Defocus (Å):"), -30.0, 10.0, 0.5, self.defocus, "{:g} Å")
        self._add_preview_slider(frame, "focal", _("Focal spread (Å):"), 0.0, 30.0, 0.5, self.focal_spread, "{:g} Å")
        self._add_preview_slider(
            frame, "angular", _("Angular spread (rad):"), 0.0, 3.0e-3, 1.0e-4, self.angular_spread, "{:g} rad"
        )
        self._add_preview_slider(
            frame, "dose", _("Electron dose (e⁻/Å²):"), 1000.0, 500000.0, 1000.0, self.dose, "{:g}"
        )

        self._preview = PictureArea(frame, 2.9, self.PREVIEW_PX + 60, _("(no preview yet)"))
        self._preview_ax = self._preview.axes
        self._syncing_sliders = False

    def _build_sweep_controls(self, p):
        # ---- Parameter sweep (same tab) ----------------------------------
        p.add(ui.Label(_("Parameter sweep (batch export)"), color="#0055aa"))
        p.add(
            _(
                "Sweeps defocus × focal spread × angular spread over the value "
                "lists below, saving one PNG + JSON per combination and a CSV "
                "index. Uses the current orientation, cell mode and settings."
            )
        )
        self.bench_folder = ui.Entry("", width=32)
        p.add([_("Output folder:"), self.bench_folder, ui.Button(_("Choose Output Folder"), self.browse_bench_folder)])
        self.bench_prefix = ui.Entry("sweep", width=16)
        p.add([_("Filename prefix:"), self.bench_prefix])
        self.bench_defocus = ui.Entry("-1, -2, -3, -5", width=32)
        self.bench_focal = ui.Entry("2.0, 4.0, 6.0, 8.0", width=32)
        self.bench_angular = ui.Entry("0.2e-3, 0.5e-3, 0.8e-3, 1.2e-3", width=32)
        p.add([_("Defocus values (Å):"), self.bench_defocus])
        p.add([_("Focal spread values (Å):"), self.bench_focal])
        p.add([_("Angular spread values (rad):"), self.bench_angular])
        for field in (self.bench_defocus, self.bench_focal, self.bench_angular):
            field.entry.bind("<KeyRelease>", lambda e: self._update_sweep_count())
        self.lbl_sweep_count = ui.Label("")
        p.add(self.lbl_sweep_count)
        p.add(ui.Button(_("Run Parameter Sweep"), self.run_benchmark))
        self._update_sweep_count()

    def _add_preview_slider(self, parent, key, label, frm, to, res, field, fmt):
        """A labelled tk.Scale linked to a normal Microscope ``field``."""
        row = tk.Frame(parent)
        row.pack(anchor="w", fill="x", pady=1)
        tk.Label(row, text=label, width=22, anchor="w").pack(side="left")
        scale = tk.Scale(
            row,
            from_=frm,
            to=to,
            resolution=res,
            orient="horizontal",
            length=220,
            showvalue=False,
            command=lambda _v, k=key: self._on_preview_slider(k),
        )
        val = tk.Label(row, text="", width=12, anchor="w")
        # Register before .set so the command callback can find the entry.
        self._sliders[key] = (scale, val, field, fmt)
        self._set_slider(key)
        scale.pack(side="left", padx=4)
        val.pack(side="left")

    def _build_results_tab(self, p):
        p.add(ui.Label(_("Results & export"), color="#0055aa"))
        p.add(_("Files written this session, and tools to reproduce or share the current setup."))
        frame = p.frame
        lb_row = tk.Frame(frame)
        lb_row.pack(anchor="w", fill="x", pady=2)
        self.results_listbox = tk.Listbox(lb_row, height=8, width=52, exportselection=False)
        sb = tk.Scrollbar(lb_row, orient="vertical", command=self.results_listbox.yview)
        self.results_listbox.configure(yscrollcommand=sb.set)
        self.results_listbox.pack(side="left")
        sb.pack(side="left", fill="y")

        p.add(ui.Button(_("Open Output Folder"), self.on_open_output_folder))
        p.add(ui.Button(_("Copy Last-Run Metadata to Clipboard"), self.on_copy_metadata))
        p.add(ui.Label(_("Reproducibility"), color="#0055aa"))
        p.add(ui.Button(_("Export Oriented Structure (.extxyz)"), self.on_export_structure))
        p.add(ui.Button(_("Export Reproducible Python Script (.py)"), self.on_export_script))

    def _build_help_tab(self, p):
        p.add(ui.Label(_("ASE Electron Microscopy Workbench"), color="#003366"))
        p.add(_("ASE structure → abTEM simulation pipeline."))
        p.add(
            _(
                "The exact current ASE view matrix is used for every simulation; "
                "X/Y/Z are only controls/readout for that same view."
            )
        )
        p.add(ui.Label(_("Workflow"), color="#0055aa"))
        p.add(_("1. Load/build a structure in ASE (or the 2D Materials tab)."))
        p.add(_("2. Sample Preparation: set boundary conditions and vacuum."))
        p.add(_("3. Structure & Orientation: choose a zone axis or angles."))
        p.add(_("4. Microscope Setup: pick a preset and parameters."))
        p.add(_("5. Run a TEM/HRTEM image or a diffraction pattern; or sweep."))
        p.add(_("6. Results & Export: reproduce and share."))
        p.add(ui.Label(_("Terminology"), color="#0055aa"))
        p.add(_("Zone axis [u v w]: crystal direction the beam travels along."))
        p.add(_("Plane (h k l): a lattice plane; its normal sets the view."))
        p.add(_("Defocus: lens focus offset (positive = underfocus)."))
        p.add(_("Cs: spherical aberration; sampling: Å per pixel."))
        p.add(ui.Label(_("Citation"), color="#0055aa"))
        p.add(_("abTEM: Madsen & Susi, Open Research Europe (2021)."))
        p.add(_("ASE: Larsen et al., J. Phys. Condens. Matter (2017)."))
        p.add(ui.Label(_("Versions"), color="#0055aa"))
        p.add(ui.Label(_("abTEM {}   ASE {}").format(ABTEM_VERSION or _("not installed"), ASE_VERSION or "?")))

    # ----------------------------------------------------------------- structure

    def _load_structure_into_gui(self, atoms, entry=None):
        """Replace the current ASE GUI structure and remember where the new one came from."""
        try:
            self.gui.new_atoms(atoms)
            self.gui.clear_history()
        except Exception as err:  # event boundary: ASE redraws, and notifies its other windows
            report(_("Could not load into ASE GUI"), err)
            return
        # Record provenance.
        if entry is not None:
            self.structure_source = entry.source
            self.structure_database_id = entry.id
            self.structure_formula = entry.formula
            self.structure_name = entry.name
            self.structure_metadata = dict(entry.metadata or {})
            self._source_atoms = self.gui.atoms
        self.status.text = _("Loaded {} into ASE GUI ({} atoms).").format(
            entry.formula if entry else self.gui.atoms.get_chemical_formula(), len(self.gui.atoms)
        )

    def _apply_pbc(self, pbc, center_z=False, label=""):
        if not len(self.gui.atoms):
            ui.error(_("No structure"), _("Load a structure first."))
            return
        atoms = self._shown_atoms()
        try:
            atoms.set_pbc(list(pbc))
            if center_z:
                atoms.center(vacuum=float(self.vacuum.value), axis=2)
        except NOT_A_NUMBER as err:  # the vacuum field, or a cell without a z direction
            report(_("Could not update cell"), err)
            return
        self._replace_shown_atoms(atoms)
        self.status.text = _("{} — pbc now {}.").format(label, self.gui.atoms.pbc.tolist())

    def on_center_slab_2d(self):
        self._apply_pbc([True, True, False], center_z=True, label=_("Centered slab + 2D PBC"))

    def on_set_2d_slab(self):
        self._apply_pbc([True, True, False], center_z=False, label=_("Set as 2D slab"))

    def on_set_flake(self):
        self._apply_pbc([False, False, False], center_z=False, label=_("Set as finite flake"))

    def on_set_periodic(self):
        self._apply_pbc([True, True, True], center_z=False, label=_("Set as fully periodic crystal"))

    def on_center_only(self):
        self._apply_pbc(self.gui.atoms.pbc.tolist(), center_z=True, label=_("Centered structure"))

    def on_apply_repeat(self):
        if not len(self.gui.atoms):
            ui.error(_("No structure"), _("Load a structure first."))
            return
        try:
            repeat = nx, ny, nz = tuple(int(field.value) for field in (self.rep_x, self.rep_y, self.rep_z))
        except NOT_A_NUMBER:
            ui.error(_("Bad repeat"), _("Enter integer repeat counts."))
            return
        if repeat == (1, 1, 1):
            self.status.text = _("Repeat (1,1,1) — nothing to do.")
            return
        try:
            self._replace_shown_atoms(self._shown_atoms() * repeat)
        except (ValueError, MemoryError) as err:
            report(_("Repeat failed"), err)
            return
        self.status.text = _("Built {}×{}×{} supercell ({} atoms).").format(nx, ny, nz, len(self.gui.atoms))

    def on_apply_preset(self):
        preset = INSTRUMENT_PRESETS.get(self.preset_box.value)
        if not preset:
            self.status.text = _("Choose a preset first.")
            return
        self.voltage.value = preset["voltage"]
        self.cs.value = preset["cs"]
        self.focal_spread.value = preset["focal_spread"]
        self.angular_spread.value = preset["angular_spread"]
        if "defocus" in preset:  # uncorrected lenses need their matching focus
            self.defocus.value = preset["defocus"]
        self.status.text = _("Applied preset: {} kV.").format(preset["voltage"])

    def _shown_atoms(self):
        """A copy of the atoms on screen, with the cell that they really fill.

        View > Repeat copies the atoms but leaves ``gui.atoms.cell`` at one
        cell, with the factor in ``gui.images.repeat``. Read literally, the
        copies would be folded back on top of each other.
        """
        atoms = self.gui.atoms.copy()
        atoms.set_cell(atoms.cell.array * np.reshape(self.gui.images.repeat, (3, 1)))
        return atoms

    def _replace_shown_atoms(self, atoms):
        """Show ``atoms``, made from :meth:`_shown_atoms`, in ASE.

        ASE applies View > Repeat to new atoms, and these contain it already.
        """
        same_source = self.gui.atoms is self._source_atoms
        self.gui.images.repeat_images([1, 1, 1])
        self.gui.new_atoms(atoms)
        self.gui.clear_history()
        if same_source and self._source_atoms is not None:
            self._source_atoms = self.gui.atoms

    def _update_structure_summary(self):
        atoms = self.gui.atoms
        if not len(atoms):
            self.lbl_structure.text = _("(no structure loaded)")
            return
        a, b, c = atoms.cell.lengths()
        al, be, ga = atoms.cell.angles()
        self.lbl_structure.text = _(
            "Atoms: {n}   Formula: {f}\n"
            "PBC: {pbc}\n"
            "Cell (Å): a={a:.3f} b={b:.3f} c={c:.3f}\n"
            "Angles (°): α={al:.1f} β={be:.1f} γ={ga:.1f}"
        ).format(
            n=len(atoms), f=atoms.get_chemical_formula(), pbc=atoms.pbc.tolist(), a=a, b=b, c=c, al=al, be=be, ga=ga
        )

    # -------------------------------------------------------- results and export

    def _record_output(self, path, kind):
        if not path:
            return
        self._session_outputs.append((path, kind))
        self.results_listbox.insert("end", f"[{kind}]  {os.path.basename(path)}")

    def on_open_output_folder(self):
        folder = None
        if self._session_outputs:
            folder = os.path.dirname(os.path.abspath(self._session_outputs[-1][0]))
        if not folder or not os.path.isdir(folder):
            ui.error(_("No output yet"), _("Run a simulation that saves a file first."))
            return
        try:
            if sys.platform.startswith("darwin"):
                subprocess.Popen(["open", folder])
            elif os.name == "nt":
                os.startfile(folder)
            else:
                subprocess.Popen(["xdg-open", folder])
            self.status.text = _("Opened {}").format(folder)
        except OSError as err:
            report(_("Could not open folder"), err)

    def on_copy_metadata(self):
        if not self._last_meta:
            ui.error(_("No run yet"), _("Run a TEM image or diffraction first."))
            return
        text = json.dumps(self._last_meta, indent=2)
        try:
            self.win.win.clipboard_clear()
            self.win.win.clipboard_append(text)
            self.status.text = _("Copied last-run metadata to clipboard.")
        except tk.TclError as err:
            report(_("Clipboard failed"), err)

    def _ask_target(self, title, initialfile, kind):
        """Path to write to, or an empty string. ``kind`` names the files with this ending."""
        ending = os.path.splitext(initialfile)[1]
        return filedialog.asksaveasfilename(
            parent=self.win.win,
            title=title,
            defaultextension=ending,
            initialfile=initialfile,
            filetypes=[(kind, "*" + ending), ("All files", "*")],
        )

    def on_export_structure(self):
        if not len(self.gui.atoms):
            ui.error(_("No structure"), _("Load a structure first."))
            return
        path = self._ask_target(_("Export oriented structure"), "structure.extxyz", "Extended XYZ")
        if not path:
            return
        try:
            write(path, apply_view_rotation(*self._viewed_specimen()))
        except Exception as err:  # event boundary: ASE has a writer for each format, with errors of any kind
            report(_("Export failed"), err)
            return
        self._record_output(path, "structure")
        self.status.text = _("Exported oriented structure: {}").format(os.path.basename(path))

    def on_export_script(self):
        path = self._ask_target(_("Export reproducible script"), "reproduce_tem.py", "Python")
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(self._build_repro_script())
        except (OSError, *NOT_A_NUMBER) as err:
            report(_("Export failed"), err)
            return
        self._record_output(path, "script")
        self.status.text = _("Exported script: {}").format(os.path.basename(path))

    def _build_repro_script(self):
        """A script that repeats the image with the current field values."""
        self._apply_typed_angles()
        lens = self._lens()
        return build_repro_script(
            dict(
                rot=tuple(float(field.value) for field in (self.rx, self.ry, self.rz)),
                view_axes=self._current_view_axes().tolist(),
                rc=None,
                defocus_reference="specimen_centre",
                treat=self._treat(),
                repeat=tuple(int(n) for n in self.gui.images.repeat),  # the file holds one cell, the view may show more
                volt=lens["voltage"],
                defocus=lens["defocus"],
                sampling=lens["sampling"],
                dose=lens["dose"],
                isize=int(self.image_size.value),
                wres=int(self.wave_res.value),
                cs=lens["Cs"],
                c5=lens["C5"],
                ast=lens["astigmatism"],
                asta=lens["astigmatism_angle"],
                coma=lens["coma"],
                comaa=lens["coma_angle"],
                fs=lens["focal_spread"],
                angs=lens["angular_spread"],
            )
        )

    # ----------------------------------------------------------- view and fields

    def _update_view_readout(self):
        """Timer: copy the view of the ASE window into the labels and fields. Never runs abTEM."""
        if not self.win.exists:
            return  # window closed -> stop the loop
        try:
            self._refresh_view_readout()
        except Exception as err:  # timer boundary: one bad update must not end the readout
            if str(err) != self._last_poll_error:  # it comes back every 150 ms
                self._last_poll_error = str(err)
                log.exception("The view readout failed")
        try:
            self.win.win.after(self.VIEW_POLL_MS, self._update_view_readout)
        except tk.TclError:
            log.debug("The window was destroyed together with the ASE window")

    def _refresh_view_readout(self):
        """One readout update. Also called before a run, so that the metadata
        describe the view simulated and not the one 150 ms ago."""
        self._drop_outdated_provenance()
        axes = np.asarray(self.gui.axes, dtype=float)
        beam = axes[:, 2] / np.linalg.norm(axes[:, 2])
        self.lbl_dir.text = _("View direction (beam):  [{:6.3f}, {:6.3f}, {:6.3f}]").format(*beam)
        self.lbl_matrix.text = self._format_matrix(axes)
        # A view that none of our own setters made was turned with the mouse or
        # by ASE, so earlier Miller indices no longer describe it.
        if self._last_axes is None:
            self._last_axes = np.array(axes)
        elif not np.allclose(axes, self._last_axes, atol=1e-6):
            self._note_view("mouse_view")
        self._update_zone_readout(beam)
        self._sync_fields_from_view(*irotate(axes))
        self._update_structure_summary()

    def _note_view(self, source, uvw=None, hkl=None):
        """Remember how the current view was set."""
        self.orientation_source, self.zone_axis_uvw, self.plane_hkl = source, uvw, hkl
        self._last_axes = np.array(self.gui.axes, dtype=float)

    def _drop_outdated_provenance(self):
        """Forget database source and Miller indices of a replaced structure."""
        atoms = self.gui.atoms
        if self._source_atoms is not None and atoms is not self._source_atoms:
            self._source_atoms = None
            self.structure_source = self.structure_database_id = None
            self.structure_formula = self.structure_name = None
            self.structure_metadata = {}
        if self._miller_cell is not None and not np.array_equal(atoms.cell.array, self._miller_cell):
            self._miller_cell = None
            self.orientation_source = "mouse_view"
            self.zone_axis_uvw = self.plane_hkl = None

    def _current_focus_widget(self):
        try:
            return self.win.win.focus_get()
        except KeyError:  # tkinter does not know the list that a combo box opens
            return None

    def _sync_fields_from_view(self, x, y, z):
        """Write the view angles into the X/Y/Z fields, guarded & focus-aware.

        The guard flag stops any field callback fired during this write from
        looping back to the view. We also skip the fields while the user is
        typing in one, so we never clobber an unfinished number, and only
        rewrite a field whose value actually changed (avoids flicker).
        """
        focused = self._current_focus_widget()
        fields = ((self.rx, x), (self.ry, y), (self.rz, z))
        if any(f.widget is focused and self._is_edited(f) for f, _ in fields):
            return
        self._syncing_from_view = True
        try:
            for f, val in fields:
                val = round(float(val), 3)
                cur = number_or(f, None)
                if cur is None or abs(cur - val) > 1e-4:
                    f.value = val
                self._field_text[f] = f.widget.get()
        finally:
            self._syncing_from_view = False

    def _is_edited(self, field):
        """Whether the user typed in an angle field and has not applied it."""
        return field in self._field_text and field.widget.get() != self._field_text[field]

    def _apply_typed_angles(self, *args):
        """Apply typed angles, if there are any.

        Leaving a field or pressing Run must not touch an unedited view: the
        fields are rounded, and rounding alone moves the view off an exact zone
        axis, where a crystal can no longer be simulated as repeating.
        """
        if any(self._is_edited(f) for f in (self.rx, self.ry, self.rz)):
            self._on_field_changed()

    @staticmethod
    def _format_matrix(a):
        lines = [_("View matrix (rows = crystal x,y,z; col 2 = beam):")]
        for r in a:
            lines.append("  [{: .3f} {: .3f} {: .3f}]".format(r[0], r[1], r[2]))
        return "\n".join(lines)

    def _current_view_axes(self):
        """Return a defensive copy of ASE GUI's exact current view matrix.

        This matrix is the single source of truth for every simulation/export.
        The X/Y/Z controls are only an editable representation of this matrix.
        """
        axes = np.asarray(self.gui.axes, dtype=float)
        if axes.shape != (3, 3) or not np.all(np.isfinite(axes)):
            raise ValueError(_("ASE view matrix is invalid."))
        return np.array(axes, dtype=float, copy=True)

    def _on_field_changed(self, *args):
        """B. User edited an X/Y/Z field -> rotate the CURRENT ASE GUI view.

        Sets gui.axes with ASE's own convention (ase.utils.rotate, matrix =
        Rx.Ry.Rz -- identical to ASE's Rotate tool) and redraws the same
        canvas. No preview window is opened, and the atoms are not touched.
        """
        if self._syncing_from_view:
            return  # this change was our own poll-write; ignore it
        try:
            x, y, z = (float(field.value) for field in (self.rx, self.ry, self.rz))
        except NOT_A_NUMBER:
            return  # an unfinished number
        self.gui.axes = rotate(f"{x}x,{y}y,{z}z")
        self.gui.draw()
        for field in (self.rx, self.ry, self.rz):
            self._field_text[field] = field.widget.get()
        self._note_view("manual_angles")
        self.status.text = _("ASE view updated from X/Y/Z fields ({:.2f}, {:.2f}, {:.2f})°").format(x, y, z)

    # ------------------------------------------------------------ Miller indices

    def _valid_cell(self):
        """Return the current cell if usable for Miller math, else None
        (after showing a clear error)."""
        atoms = self.gui.atoms
        if not len(atoms):
            ui.error(_("No structure"), _("Load or build a structure in ASE GUI first."))
            return None
        if not self._is_crystal_cell(atoms.cell.array):
            ui.error(_("Invalid cell"), _("Miller indices require a valid crystal cell (non-zero volume)."))
            return None
        return atoms.cell

    @staticmethod
    def _is_crystal_cell(cell):
        return bool(np.all(np.isfinite(cell)) and abs(np.linalg.det(cell)) >= 1e-9)

    def _set_view_direction(self, direction_cart):
        """Turn the ASE view so that the beam (column 2 of its matrix) runs along ``direction_cart``."""
        self.gui.axes = set_view_axes(direction_cart)
        self.gui.draw()
        self._sync_fields_from_view(*irotate(self.gui.axes))  # at once, without waiting for the timer

    def _on_set_zone_axis(self, uvw=None):
        """Set the view so the beam looks along crystal direction [u v w]."""
        try:
            u, v, w = (float(t) for t in uvw or (self.uvw_u.value, self.uvw_v.value, self.uvw_w.value))
        except NOT_A_NUMBER:
            ui.error(_("Bad zone axis"), _("Enter numeric u, v, w."))
            return
        cell = self._valid_cell()
        if cell is None:
            return
        if u == 0 and v == 0 and w == 0:
            ui.error(_("Bad zone axis"), _("[0 0 0] is not a direction."))
            return
        self._set_view_direction(zone_axis_direction([u, v, w], cell.array))
        self._note_view("zone_axis", uvw=[u, v, w])
        self._miller_cell = np.array(cell.array)
        self.status.text = _("View set to zone axis [{:g} {:g} {:g}].").format(u, v, w)

    def _on_set_plane_normal(self, hkl=None):
        """Set the view along the normal of plane (h k l) via reciprocal cell."""
        try:
            h, k, l = (float(t) for t in hkl or (self.hkl_h.value, self.hkl_k.value, self.hkl_l.value))
        except NOT_A_NUMBER:
            ui.error(_("Bad plane"), _("Enter numeric h, k, l."))
            return
        cell = self._valid_cell()
        if cell is None:
            return
        if h == 0 and k == 0 and l == 0:
            ui.error(_("Bad plane"), _("(0 0 0) is not a plane."))
            return
        self._set_view_direction(plane_normal_direction([h, k, l], cell.reciprocal().array))
        self._note_view("plane_normal", hkl=[h, k, l])
        self._miller_cell = np.array(cell.array)
        self.status.text = _("View set normal to plane ({:g} {:g} {:g}).").format(h, k, l)

    def _update_zone_readout(self, beam):
        """Refresh the 'Approx zone axis' label from the current beam dir."""
        limit = int(number_or(self.zone_max_index, 4))
        cell = np.array(self.gui.atoms.cell.array)
        if self._last_zone_input is not None:  # the search is slow for a timer, so only after a change
            last_beam, last_cell, last_limit = self._last_zone_input
            if np.allclose(beam, last_beam, atol=1e-4) and np.array_equal(cell, last_cell) and limit == last_limit:
                return
        self._last_zone_input = np.array(beam), cell, limit
        if not len(self.gui.atoms):
            self.lbl_zone.text = _("Approx zone axis:  (load a structure)")
            return
        if not self._is_crystal_cell(cell):
            self.lbl_zone.text = _("Approx zone axis:  (needs a valid crystal cell)")
            self.nearest_zone_axis = self.nearest_zone_axis_error_deg = None
            return
        best, err = nearest_zone_axis(beam, cell, limit)
        if best is None or err is None:
            return
        self.nearest_zone_axis = list(best)
        self.nearest_zone_axis_error_deg = round(float(err), 3)
        if err <= number_or(self.zone_tol, 5.0):
            self.lbl_zone.text = _("Approx zone axis: [{} {} {}]   error: {:.1f}°").format(*best, err)
        else:
            self.lbl_zone.text = _(
                "Approx zone axis: near [{} {} {}]   error: {:.1f}° (not close to low-index zone)"
            ).format(*best, err)

    # ---------------------------------------------------------- what a run needs

    def _treat(self):
        """The choice under "Treat the specimen as", in the words of ``particle.as_viewed``."""
        return {"finite": "isolated"}.get(self.rot_mode.value, self.rot_mode.value)

    def _viewed_specimen(self):
        """The structure as shown now, ready to simulate with the view matrix.

        Every run, preview, sweep and export goes through here, so they all
        see the same specimen. ``self.gui.atoms`` is never modified.
        Returns ``(atoms, view_axes)``; the treatment is kept for the metadata.
        """
        self._apply_typed_angles()
        self._refresh_view_readout()
        axes = self._current_view_axes()
        atoms, self._treatment = as_viewed(self._shown_atoms(), axes, self._treat())
        notes = [self._treatment.note]
        hidden = np.sum(~self.gui.images.visible[: len(self.gui.atoms)])
        if hidden:
            notes.append(_("{} hidden atoms are included.").format(hidden))
        occupancy = atoms.info.get("occupancy") or {}
        if any(value < 0.9999 for site in occupancy.values() for value in site.values()):
            notes.append(_("Partly occupied sites were simulated as full, with the element in the atom list."))
        self._treatment = replace(self._treatment, note=" ".join(notes))
        return atoms, axes

    def _lens(self):
        """Beam and lens settings of the fields, in the units of ``simulate_tem_from_atoms``."""
        return dict(
            voltage=float(self.voltage.value) * 1e3,  # kV -> V
            defocus=float(self.defocus.value),
            sampling=float(self.sampling.value),
            dose=float(self.dose.value),
            Cs=float(self.cs.value),
            C5=float(self.c5.value),
            astigmatism=float(self.astigmatism.value),
            astigmatism_angle=float(self.astigmatism_angle.value),
            coma=float(self.coma.value),
            coma_angle=float(self.coma_angle.value),
            focal_spread=float(self.focal_spread.value),
            angular_spread=float(self.angular_spread.value),
            gaussian_spread=float(self.gaussian_spread.value),
        )

    def _extra_metadata(self):
        """Where the structure and the view came from, for the record of a run."""
        return {
            "orientation_source": self.orientation_source,
            "ase_view_axes": self._current_view_axes().tolist(),
            "ase_view_angles_display_xyz": [round(float(a), 3) for a in irotate(self.gui.axes)],
            "zone_axis_uvw": self.zone_axis_uvw,
            "plane_hkl": self.plane_hkl,
            "nearest_zone_axis": self.nearest_zone_axis,
            "nearest_zone_axis_error_deg": self.nearest_zone_axis_error_deg,
            "structure_source": self.structure_source,
            "structure_database_id": self.structure_database_id,
            "structure_formula": self.structure_formula,
            "structure_name": self.structure_name,
            "structure_pbc": self.gui.atoms.pbc.tolist(),
            "structure_metadata": self.structure_metadata or {},
            "specimen_treatment": (self._treatment.to_dict() if self._treatment else None),
        }

    def _validate_before(self, kind):
        """``(errors, warnings)`` for the current fields and structure."""
        image_size, wave_resolution = int(number_or(self.image_size, 0)), int(number_or(self.wave_res, 0))
        specimen = self.gui.atoms
        if len(specimen):
            try:
                specimen, _axes = self._viewed_specimen()
            except Exception as err:  # event boundary: shown as the reason why nothing can run
                log.info("The specimen cannot be simulated as shown", exc_info=True)
                return [str(err)], []
        hard, soft = validate_run(
            specimen,
            kind=kind,
            have_abtem=HAVE_ABTEM,
            rotate_cell_effective=None,
            image_size=image_size,
            wave_resolution=wave_resolution,
            sampling=number_or(self.sampling, 0.0),
            sweep_total=self._sweep_total() if kind == "sweep" else 0,
        )
        if kind != "diffraction" and 0 < image_size < wave_resolution:
            soft.append(
                _(
                    "The image will show only the lower left {:.0f} % of "
                    "the width and height, so the specimen may be cut "
                    "off. To see all of it, set the output image size to "
                    "the wavefunction resolution ({})."
                ).format(100 * image_size / wave_resolution, wave_resolution)
            )
        return hard, soft

    def _passes_validation(self, kind):
        hard, soft = self._validate_before(kind)
        if hard:
            ui.error(_("Cannot run"), "\n".join("• " + h for h in hard))
            return False
        if soft:
            msg = _("Please check:") + "\n" + "\n".join("• " + s for s in soft) + "\n\n" + _("Run anyway?")
            return bool(ui.ask_question(_("Warning"), msg))
        return True

    def _pump_events(self):
        """Repaint/flush the Tk window so progress is visible during a run."""
        try:
            self.win.win.update()
        except tk.TclError:
            log.debug("The window was closed during a run")

    @staticmethod
    def _image_extent(img, meta):
        """Physical size of the image, so unequal box sides are not distorted."""
        step = meta.get("actual_sampling_angstrom") or meta.get("reciprocal_sampling_inverse_angstrom")
        if not step:
            return None
        rows, columns = np.shape(img)[:2]
        return (0, columns * step[0], 0, rows * step[1])

    # ----------------------------------------------------------------- TEM image

    def browse_output(self):
        path = self._ask_target(_("Save TEM image as"), "simulated_image.png", "PNG image")
        if path:
            self.out_path.value = path

    def run(self):
        """Run TEM from the exact current ASE view on a copy of gui.atoms."""
        if not self._passes_validation("image"):
            return
        out = self.out_path.value.strip() or None
        want_meta = bool(self.save_meta.value)
        self.status.text = _("Running… (window may be unresponsive)")
        self.win.win.update_idletasks()
        try:
            specimen, axes = self._viewed_specimen()
            img, meta = simulate_tem_from_atoms(
                specimen,
                output_file=out if want_meta else None,
                view_axes=axes,
                defocus_reference="specimen_centre",
                image_size=int(self.image_size.value),
                wave_resolution=int(self.wave_res.value),
                extra_metadata=self._extra_metadata(),
                **self._lens(),
            )
            if out and not want_meta:
                save_gray_png(img, out)
                meta["output_image"] = out
        except Exception as err:  # event boundary: fields, specimen, engine and disk
            self.status.text = _("Failed.")
            report(_("TEM simulation failed"), err)
            return
        self._notebook.select(self._image_tab)
        self._image.show(
            img, _("TEM / HRTEM image"), cmap="gray", vmin=0.0, vmax=1.0, extent=self._image_extent(img, meta)
        )
        self._last_meta = meta
        self._record_output(out, "image")
        self.status.text = "  ".join(self._run_summary(img, meta, out))

    def _run_summary(self, img, meta, out):
        bits = [_("Done."), _("{}×{} px").format(*img.shape), _("orientation=exact ASE view"), self._treatment.note]
        if out:
            bits.append(_("saved {}").format(meta["output_image"]))
            step = meta["actual_sampling_angstrom"]
            if not np.isclose(*step, rtol=1e-3):
                bits.append(_("(PNG pixels are {:.3f} × {:.3f} Å, so other programs show it stretched)").format(*step))
            if "metadata_file" in meta:
                bits.append(meta["metadata_file"])
        if meta["ctf_unsupported_ignored"]:
            bits.append(_("ignored: {}").format(", ".join(meta["ctf_unsupported_ignored"])))
        return bits

    # --------------------------------------------------------------- diffraction

    def browse_diff_output(self):
        path = self._ask_target(_("Save diffraction image as"), "diffraction.png", "PNG image")
        if path:
            self.diff_out_path.value = path

    def run_diffraction(self):
        """Compute a diffraction pattern from the current oriented structure."""
        if not self._passes_validation("diffraction"):
            return
        self._notebook.select(self._diff_tab)
        out = self.diff_out_path.value.strip() or None
        max_angle = number_or(self.diff_max_angle, 0.0)
        self.status.text = _("Running diffraction…")
        self._pump_events()
        try:
            specimen, axes = self._viewed_specimen()
            img, meta = simulate_diffraction_from_atoms(
                specimen,
                output_file=out,
                view_axes=axes,
                voltage=float(self.voltage.value) * 1e3,
                sampling=float(self.sampling.value),
                wave_resolution=int(self.wave_res.value),
                image_size=int(self.image_size.value),
                max_angle=max_angle if max_angle > 0 else None,
                block_direct=bool(self.diff_block_direct.value),
                log_scale=bool(self.diff_log.value),
                extra_metadata=self._extra_metadata(),
            )
        except Exception as err:  # event boundary: fields, specimen, engine and disk
            self.status.text = _("Diffraction failed.")
            report(_("Diffraction failed"), err)
            return
        self._diffraction.show(img, _("diffraction"), cmap="inferno", extent=self._image_extent(img, meta))
        self._last_meta = meta
        self._record_output(out, "diffraction")
        bits = [_("Diffraction done."), _("{}×{} px").format(*img.shape), self._treatment.note]
        if out:
            bits.append(_("saved {}").format(meta["output_image"]))
        self.status.text = "  ".join(bits)

    # ------------------------------------------------------------------- preview

    def _on_preview_slider(self, key):
        """A slider moved: update its value label + linked normal field now,
        then (if Auto preview is on) debounce a preview render."""
        scale, label, field, fmt = self._sliders[key]
        value = float(scale.get())
        # Tk reports programmatic changes too, and only later, when idle. Writing
        # those back would replace field values outside the slider's range.
        if value == self._slider_set.get(key):
            return
        self._slider_set.pop(key, None)
        label.configure(text=fmt.format(value))
        if self._syncing_sliders:
            return  # programmatic set: no side effects
        field.value = value
        if self.auto_preview.value:
            self._schedule_preview()

    def _schedule_preview(self):
        """Cancel any pending preview and schedule one ~500 ms later."""
        if self._preview_after_id is not None:
            self.win.win.after_cancel(self._preview_after_id)
        self._preview_after_id = self.win.win.after(500, self.update_preview)

    def _sync_sliders_from_fields(self):
        """Seed each slider from its linked Microscope field (guarded)."""
        self._syncing_sliders = True
        try:
            for key in self._sliders:
                self._set_slider(key)
        finally:
            self._syncing_sliders = False

    def _set_slider(self, key):
        """Show the linked field's value without changing the field."""
        scale, label, field, fmt = self._sliders[key]
        value = number_or(field, None)
        if value is None:
            return
        scale.configure(from_=min(value, float(scale.cget("from"))), to=max(value, float(scale.cget("to"))))
        scale.set(value)
        self._slider_set[key] = float(scale.get())
        label.configure(text=fmt.format(value))

    def _on_tab_changed(self, *args):
        if self._notebook.select() == str(self._preview_tab):
            self._sync_sliders_from_fields()

    def update_preview(self):
        """Render one preview into the Preview tab.

        Uses the CURRENT values of the normal Microscope fields (which the
        sliders keep updated) plus the preview grid sizes.
        """
        self._notebook.select(self._preview_tab)
        if not HAVE_ABTEM:
            self.status.text = _("Preview needs abTEM installed.")
            return
        if not len(self.gui.atoms):
            self.status.text = _("Load a structure to preview.")
            return
        self.status.text = _("Rendering preview…")
        self._pump_events()
        try:
            specimen, axes = self._viewed_specimen()
            lens = self._lens()
            img, meta = simulate_tem_from_atoms(
                specimen,
                view_axes=axes,
                defocus_reference="specimen_centre",
                image_size=int(self.preview_image_size.value),
                wave_resolution=int(self.preview_wave_res.value),
                **lens,
            )
        except Exception as err:  # event boundary, as in run(); a preview has no dialog
            log.exception("Preview failed")
            self.status.text = _("Preview failed: {}").format(err)
            return
        title = _("def {:g} | fs {:g} | ang {:g} | dose {:g}").format(
            lens["defocus"], lens["focal_spread"], lens["angular_spread"], lens["dose"]
        )
        extent = self._image_extent(img, meta)
        self._preview.show(img, title, title_size=8, cmap="gray", vmin=0.0, vmax=1.0, extent=extent)
        self.status.text = _("Preview updated.")

    # --------------------------------------------------------------------- sweep

    def browse_bench_folder(self):
        path = filedialog.askdirectory(parent=self.win.win, title=_("Choose benchmark output folder"))
        if path:
            self.bench_folder.value = path

    def _sweep_values(self):
        """Defocus [Å], focal spread [Å] and angular spread [rad] values of the sweep fields."""
        return [parse_float_list(field.value) for field in (self.bench_defocus, self.bench_focal, self.bench_angular)]

    def _sweep_total(self):
        try:
            return int(np.prod([len(values) for values in self._sweep_values()]))
        except ValueError:
            return 0  # an unfinished number; the run itself explains it

    def _update_sweep_count(self):
        try:
            counts = [len(values) for values in self._sweep_values()]
        except ValueError:
            self.lbl_sweep_count.text = _("Estimated simulations: —")
            return
        self.lbl_sweep_count.text = _("Estimated simulations: {} × {} × {} = {} images").format(
            *counts, int(np.prod(counts))
        )

    @staticmethod
    def _bench_row(fname, meta):
        """One index row from a returned metadata dict."""
        ctf = meta["ctf_parameters"]
        xyz = meta["user_metadata"]["ase_view_angles_display_xyz"]
        return {
            "filename": fname,
            "defocus": meta.get("defocus"),
            "focal_spread": ctf.get("focal_spread"),
            "angular_spread": ctf.get("angular_spread"),
            "voltage": meta.get("accelerating_voltage"),
            "sampling": meta.get("sampling"),
            "dose": meta.get("electron_dose"),
            "image_size": meta.get("image_size"),
            "wave_resolution": meta.get("wave_resolution"),
            "Cs": ctf.get("Cs"),
            "C5": ctf.get("C5"),
            "astigmatism": ctf.get("astigmatism"),
            "astigmatism_angle": ctf.get("astigmatism_angle"),
            "coma": ctf.get("coma"),
            "coma_angle": ctf.get("coma_angle"),
            "gaussian_spread": ctf.get("gaussian_spread"),
            "x_rotation": xyz[0],
            "y_rotation": xyz[1],
            "z_rotation": xyz[2],
            "rotate_cell": meta.get("rotate_cell"),
            "rotation_mode": meta.get("rotation_mode"),
        }

    def run_benchmark(self):
        """Sweep defocus × focal_spread × angular_spread; one image per combo.

        The specimen, the view and all other settings are read once, before the first image.
        """
        if not self._passes_validation("sweep"):
            return
        folder = self.bench_folder.value.strip()
        if not folder:
            ui.error(_("No output folder"), _("Choose an output folder for the sweep."))
            return
        try:
            os.makedirs(folder, exist_ok=True)
        except OSError as err:
            report(_("Cannot create folder"), err)
            return
        try:
            values = self._sweep_values()
        except ValueError as err:
            ui.error(_("Bad sweep values"), _("Could not parse a comma-separated number list: {}").format(err))
            return
        if not all(values):
            ui.error(_("Empty sweep"), _("Each of defocus / focal spread / angular spread needs at least one value."))
            return
        try:
            specimen, axes = self._viewed_specimen()
            settings = dict(
                self._lens(),
                view_axes=axes,
                defocus_reference="specimen_centre",
                image_size=int(self.image_size.value),
                wave_resolution=int(self.wave_res.value),
                extra_metadata=self._extra_metadata(),
            )
        except Exception as err:  # event boundary: fields and specimen
            report(_("Cannot run"), err)
            return
        prefix = self.bench_prefix.value.strip() or "benchmark"
        rows = self._run_sweep(specimen, settings, list(itertools.product(*values)), folder, prefix)

        index_note = f"{prefix}_benchmark_index.csv"
        try:
            with open(os.path.join(folder, index_note), "w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=SWEEP_COLUMNS)
                writer.writeheader()
                writer.writerows(rows)
            self._record_output(os.path.join(folder, index_note), "sweep-index")
        except OSError as err:
            log.exception("The index of a sweep was not written")
            index_note = _("index FAILED: {}").format(err)
        failed = sum("error" in row for row in rows)
        self.status.text = _("Sweep done: {} images ({} ok, {} failed). Index: {}").format(
            len(rows), len(rows) - failed, failed, index_note
        )

    def _run_sweep(self, specimen, settings, combinations, folder, prefix):
        """One image file for each combination; returns the rows of the index."""
        rows = []
        for number, (defocus, focal, angular) in enumerate(combinations, 1):
            fname = f"{prefix}_def{defocus:g}_fs{focal:g}_ang{angular:g}.png"
            self.status.text = _("Benchmark image {} / {}  (def={}, fs={}, ang={})").format(
                number, len(combinations), f"{defocus:g}", f"{focal:g}", f"{angular:g}"
            )
            self._pump_events()
            changes = dict(defocus=defocus, focal_spread=focal, angular_spread=angular)
            try:
                _img, meta = simulate_tem_from_atoms(
                    specimen, output_file=os.path.join(folder, fname), **{**settings, **changes}
                )
                rows.append(self._bench_row(fname, meta))
            except Exception as err:  # one failed image must not lose the others; it is listed in the index
                log.exception("Sweep image %s failed", fname)
                rows.append({"filename": fname, "error": str(err)})
                self.status.text = _("Benchmark image {} / {} FAILED: {}").format(number, len(combinations), err)
                self._pump_events()
        return rows
