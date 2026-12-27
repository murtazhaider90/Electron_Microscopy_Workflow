"""The workbench window: specimen, microscope, simulation and results in one place."""

import logging
from pathlib import Path
import re
import shutil
import tempfile

from ase.io import write as write_atoms
from PySide6.QtCore import QByteArray, QProcess, QSettings, Qt, QTimer, QUrl
from PySide6.QtGui import QAction, QActionGroup, QDesktopServices, QKeySequence, QShortcut
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMenu,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QScrollArea,
    QSplitter,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from .. import __version__, backend
from ..application.jobs import TERMINAL
from ..application.project_store import ProjectState, load_project, save_project
from ..application.sweeps import write_sweep_index
from ..core import SimulationRequest, WorkbenchError
from ..core.api import MAX_GRID, validate_request
from .examples import EXAMPLES
from .jobs_adapter import JobsAdapter
from .microscope_panel import MicroscopePanel
from .results_view import MODE_LABELS, ResultsView
from .script_window import ScriptWindow
from .specimen_view import SpecimenView
from .sweep_dialog import SweepDialog
from .theme import apply_theme
from .widgets import commit_fields, role_label, section_title, show_error

log = logging.getLogger(__name__)
APP_NAME = "Electron Microscopy Workbench"
NARROW = 1180  # below this width, specimen and results do not fit side by side
PROJECT_FILTER = "Workbench projects (*.emw)"
STAGES = {
    "": "Starting the engine",
    "preparing": "Preparing the specimen",
    "computing": "Calculating scattering",
    "finishing": "Finishing",
}


def child_command(*args):
    """This same application with other arguments: the frozen program, or Python from the source tree."""
    from emworkbench.desktop import child_command as command

    return command(*args)


class WelcomePage(QWidget):
    """Shown while there is no specimen."""

    def __init__(self, window):
        super().__init__()
        outer = QVBoxLayout(self)
        outer.addStretch(1)
        panel = QFrame()
        panel.setObjectName("panel")
        panel.setMaximumWidth(460)
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(22, 20, 22, 20)
        layout.setSpacing(10)
        title = QLabel("See how your specimen may look in the microscope")
        title.setObjectName("sectionTitle")
        title.setWordWrap(True)
        layout.addWidget(title)
        layout.addWidget(
            role_label("Open or build a specimen, turn it to the angle you want, choose a microscope, then simulate.")
        )
        row = QHBoxLayout()
        self.open_button = QPushButton("Open specimen…")
        self.open_button.clicked.connect(window.open_dialog)
        self.build_button = QPushButton("Build specimen…")
        self.build_button.clicked.connect(window.view.build)
        row.addWidget(self.open_button)
        row.addWidget(self.build_button)
        layout.addLayout(row)
        layout.addWidget(role_label("Or start from an example", "sectionTitle"))
        self.example_buttons = []
        for name, description, factory in EXAMPLES:
            button = QPushButton(name)
            button.setToolTip(description)
            button.setAccessibleDescription(description)
            button.clicked.connect(lambda checked=False, n=name, f=factory: window.open_example(n, f))
            layout.addWidget(button)
            self.example_buttons.append(button)
        outer.addWidget(panel, 0, Qt.AlignmentFlag.AlignHCenter)
        outer.addStretch(2)


class MainWindow(QMainWindow):
    child_command = staticmethod(child_command)

    def __init__(self, settings=None, log_folder=None, service=None):
        super().__init__()
        self.settings = settings if settings is not None else QSettings("ElectronMicroscopyWorkbench", "Workbench")
        self.log_folder = Path(log_folder) if log_folder else None
        self.project_path = None
        self._dirty = False
        self._loading = False
        self._sweep = None  # {"ids": [...], "results": {}, "folder": Path | None, "failed": n}
        self._dropped_in_batch = False
        self._script_window = None
        self._temporary = []  # folders of specimens sent to the ASE window
        self.setAcceptDrops(True)
        self.setMinimumSize(900, 600)

        self.view = SpecimenView()
        self.results = ResultsView()
        self.panel = MicroscopePanel(self.settings)
        self.jobs_adapter = JobsAdapter(service, self)
        self._build_layout()
        self._build_status_bar()
        self._build_menus()

        self.view.physics_changed.connect(self._specimen_changed)
        self.view.message.connect(self._say)
        self.view.confirm_replace = self._confirm_discard
        self.view.document_replaced.connect(self._new_document)
        self.results.results_changed.connect(self._results_changed)
        self.results.message.connect(self._say)
        self.results.use_settings_requested.connect(self.use_settings)
        self.panel.changed.connect(self._setup_changed)
        self.panel.centre_requested.connect(self._centre_on_selection)
        self.jobs_adapter.event.connect(self._job_event)
        self.jobs_adapter.busy_changed.connect(self._busy_changed)
        self._elapsed_timer = QTimer(self)
        self._elapsed_timer.setInterval(500)
        self._elapsed_timer.timeout.connect(self._show_progress)

        self._restore_layout()
        self._specimen_changed()
        self._set_dirty(False)
        self._say("Ready")
        QTimer.singleShot(0, self._warm_up)

    # -- construction -------------------------------------------------------
    def _build_layout(self):
        rail = QWidget()
        rail.setObjectName("scrollBody")
        column = QVBoxLayout(rail)
        column.setContentsMargins(8, 8, 6, 8)
        column.setSpacing(8)

        specimen = QFrame()
        specimen.setObjectName("panel")
        box = QVBoxLayout(specimen)
        box.addWidget(section_title("1  Specimen", "specimen"))
        self.specimen_label = role_label("", "body")
        self.specimen_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        box.addWidget(self.specimen_label)
        row = QHBoxLayout()
        for text, slot in (("Open…", self.open_dialog), ("Build…", self.view.build)):
            button = QPushButton(text)
            button.clicked.connect(slot)
            row.addWidget(button)
        self.edit_button = QPushButton("Edit")
        row.addWidget(self.edit_button)
        box.addLayout(row)
        column.addWidget(specimen)

        orient = QFrame()
        orient.setObjectName("panel")
        box = QVBoxLayout(orient)
        box.addWidget(section_title("2  Orientation", "orientation"))
        box.addWidget(role_label("Drag the specimen in the viewer. The view shown there is the one simulated."))
        column.addWidget(orient)
        column.addWidget(self.panel)
        column.addStretch(1)

        self.rail = QScrollArea()
        self.rail.setWidgetResizable(True)
        self.rail.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.rail.setWidget(rail)

        # Simulate stays visible whatever the rail is scrolled to.
        left = QWidget()
        left.setMinimumWidth(345)
        left.setMaximumWidth(420)
        left_layout = QVBoxLayout(left)
        left_layout.setContentsMargins(0, 0, 0, 0)
        left_layout.setSpacing(0)
        left_layout.addWidget(self.rail, 1)
        footer = QVBoxLayout()
        footer.setContentsMargins(8, 6, 6, 8)
        self.notice = role_label("", "warning")
        self.notice.hide()
        footer.addWidget(self.notice)
        self.simulate_button = QPushButton("4  Simulate")
        self.simulate_button.setObjectName("primary")
        self.simulate_button.clicked.connect(self.simulate)
        footer.addWidget(self.simulate_button)
        left_layout.addLayout(footer)

        self.centre = QStackedWidget()
        self.welcome = WelcomePage(self)
        self.centre.addWidget(self.welcome)
        self.centre.addWidget(self.view)
        self.splitter = QSplitter(Qt.Orientation.Horizontal)
        for widget in (left, self.centre, self.results):
            self.splitter.addWidget(widget)
        self.splitter.setStretchFactor(0, 0)
        self.splitter.setStretchFactor(1, 1)
        self.splitter.setStretchFactor(2, 1)
        self.splitter.setCollapsible(0, False)
        self.setCentralWidget(self.splitter)

    def _build_status_bar(self):
        self.status = QLabel()
        self.status.setContentsMargins(8, 0, 0, 0)
        self.statusBar().addWidget(self.status, 1)
        self._narrow = False
        self.pane_button = QPushButton("Show results")
        self.pane_button.clicked.connect(self._swap_pane)
        self.statusBar().addPermanentWidget(self.pane_button)
        self.pane_button.hide()
        self.progress = QProgressBar()
        self.progress.setFixedWidth(150)
        self.progress.setTextVisible(False)
        self.progress.setAccessibleName("Simulation progress")
        self.cancel_button = QPushButton("Cancel")
        self.cancel_button.clicked.connect(self.cancel)
        for widget in (self.progress, self.cancel_button):
            self.statusBar().addPermanentWidget(widget)
            widget.hide()

    def _action(self, menu, text, slot, shortcut=None):
        action = QAction(text, self)
        if shortcut:
            action.setShortcut(QKeySequence(shortcut))
        action.triggered.connect(lambda checked=False: slot())
        menu.addAction(action)
        return action

    def _results_changed(self):
        self._set_dirty(True)
        self._update_enabled()

    def _build_menus(self):
        a = self.view.actions
        bar = self.menuBar()
        menu = bar.addMenu("&File")
        self.open_action = self._action(menu, "Open specimen or project…", self.open_dialog, "Ctrl+O")
        a["open"].setShortcut(QKeySequence())  # the window's own Open also reads projects
        menu.addAction(a["build"])
        menu.addAction(a["import_2d"])
        examples = menu.addMenu("Examples")
        for name, _, factory in EXAMPLES:
            self._action(examples, name, lambda n=name, f=factory: self.open_example(n, f))
        menu.addSeparator()
        self._action(menu, "Save project", self.save, "Ctrl+S")
        self._action(menu, "Save project as…", self.save_as, "Ctrl+Shift+S")
        menu.addAction(a["save_as"])
        self.export_action = self._action(menu, "Export result…", self.results.export_current, "Ctrl+E")
        menu.addSeparator()
        self._action(menu, "Quit", self.close, "Ctrl+Q")

        edit = bar.addMenu("&Edit")
        groups = (
            ("undo", "redo"),
            ("select_all", "select_element", "select_invert", "select_fixed"),
            ("add_atom", "edit_atoms", "rotate_atoms", "delete"),
            ("fix_atoms", "release_atoms"),
            ("cell", "repeat", "supercell", "wrap"),
            ("vacuum", "fit_box", "cut"),
        )
        specimen_menu = QMenu(self.edit_button)
        for keys in groups:
            for key in keys:
                edit.addAction(a[key])
                if key not in ("undo", "redo"):
                    specimen_menu.addAction(a[key])
            edit.addSeparator()
            specimen_menu.addSeparator()
        self.edit_button.setMenu(specimen_menu)

        view = bar.addMenu("&View")
        for keys in (("zone_axis", "plane_normal", "matrix", "reset_orientation"), ("fit", "show_bonds", "show_cell")):
            for key in keys:
                view.addAction(a[key])
            view.addSeparator()
        for text, shortcut, sizes in (
            ("Specimen and results", "Ctrl+1", (1, 1)),
            ("Specimen only", "Ctrl+2", (1, 0)),
            ("Results only", "Ctrl+3", (0, 1)),
        ):
            self._action(view, text, lambda s=sizes: self.arrange(*s), shortcut)
        view.addSeparator()
        self.theme_actions = QActionGroup(self)
        for theme in ("light", "dark"):
            action = self._action(view, f"{theme.capitalize()} theme", lambda t=theme: self.set_theme(t))
            action.setCheckable(True)
            action.setData(theme)
            self.theme_actions.addAction(action)

        run = bar.addMenu("&Simulate")
        self.simulate_action = self._action(run, "Simulate", self.simulate)
        self.simulate_action.setShortcuts([QKeySequence("Ctrl+Return"), QKeySequence("Ctrl+Enter")])  # both Enter keys
        self.sweep_action = self._action(run, "Parameter sweep…", self.sweep)
        self.cancel_action = self._action(run, "Cancel", self.cancel)
        run.addSeparator()
        self.compare_action = self._action(run, "Compare with experiment…", self.results.compare_current)

        tools = bar.addMenu("&Tools")
        self.script_action = self._action(tools, "Run a Python script…", self.open_script_window)
        self.ase_action = self._action(tools, "Open specimen in the ASE window…", self.open_ase_window)

        help_menu = bar.addMenu("&Help")
        self._action(help_menu, "Quick start", self.show_quick_start)
        if self.log_folder:
            self._action(
                help_menu,
                "Open diagnostic logs",
                lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.log_folder))),
            )
        self._action(help_menu, f"About {APP_NAME}", self.show_about)

        for key, step in (("F6", 1), ("Shift+F6", -1)):
            QShortcut(QKeySequence(key), self, activated=lambda s=step: self._next_region(s))

    # -- documents ----------------------------------------------------------
    def open_dialog(self):
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open specimen or project",
            self.settings.value("folder", "", str),
            "Specimens and projects (*.cif *.xyz *.extxyz *.vasp *.poscar *.pdb *.traj *.json *.emw POSCAR* CONTCAR*);;"
            f"{PROJECT_FILTER};;All files (*)",
        )
        if path:
            self.open_document(path)

    def open_document(self, path):
        """Open a structure file or ``.emw`` project. Returns True on success."""
        path = Path(path)
        if not self._confirm_discard():
            return False
        try:
            if path.suffix.lower() == ".emw":
                self._load_state(load_project(path, lazy=True))  # raw 4D data stays in the file
                self.project_path = path
            else:
                # May be cancelled in the frame selector; only then is nothing loaded.
                revision = self.view.model.revision
                self.view.open_path(str(path))
                if self.view.model.revision == revision:
                    return False
                self._new_document()
        except Exception as exc:
            log.warning("Could not open %s", path, exc_info=True)
            show_error(self, exc)
            return False
        self.settings.setValue("folder", str(path.parent))
        self._set_dirty(False)
        self._say(f"Opened {path.name}")
        return True

    def open_example(self, name, factory):
        if not self._confirm_discard():
            return
        atoms, axes = factory()
        self.view.set_specimen(atoms, f"Built-in example: {name}", axes)
        self._new_document()
        self._set_dirty(False)
        self._say(f"{name} loaded. Drag to turn it, then press Simulate.")

    def _new_document(self):
        self.jobs_adapter.cancel_all()
        self.project_path = None
        self.results.clear()
        self._specimen_changed()

    def _load_state(self, state):
        self.jobs_adapter.cancel_all()
        self._loading = True
        try:
            setup = state.setup
            self.view.set_specimen(setup.specimen.to_atoms(), setup.specimen.source, setup.view_axes)
            self.view.orientation_source = {k: v for k, v in setup.provenance.items() if k != "structure_source"}
            self.panel.set_settings(setup, state.ui.get("mode"))
            self.results.set_results(state.results)
            self.results.set_display_state(state.ui.get("results", {}))
        finally:
            self._loading = False
        self._specimen_changed()

    def save(self):
        return self._save_to(self.project_path) if self.project_path else self.save_as()

    def save_as(self):
        start = self.project_path or Path(self.settings.value("folder", "", str)) / "project.emw"
        path, _ = QFileDialog.getSaveFileName(self, "Save project", str(start), PROJECT_FILTER)
        if not path:
            return False
        path = Path(path)
        return self._save_to(path if path.suffix.lower() == ".emw" else path.with_name(path.name + ".emw"))

    def _save_to(self, path):
        commit_fields(self.panel)
        try:
            save_project(
                ProjectState(
                    self.current_request(),
                    self.results.results,
                    {"mode": self.panel.mode.currentData(), "results": self.results.display_state()},
                ),
                path,
            )
        except Exception as exc:
            log.exception("Saving failed")
            error = (
                exc
                if isinstance(exc, WorkbenchError)
                else WorkbenchError(
                    "save_failed",
                    f"The project could not be saved to “{path.name}”.",
                    "Your work is still open. Choose another folder and try again.",
                )
            )
            show_error(self, error)
            return False
        self.project_path = path
        self.settings.setValue("folder", str(path.parent))
        self._set_dirty(False)
        self._say(f"Saved {path.name}")
        return True

    def _set_dirty(self, dirty):
        self._dirty = dirty
        name = (
            self.project_path.name
            if self.project_path
            else (Path(self.view.source).name if self.view.source else "New project")
        )
        self.setWindowTitle(f"{name}[*] - {APP_NAME}")
        self.setWindowModified(dirty)

    def _confirm_discard(self):
        """True if it is fine to replace or close the current document."""
        commit_fields(self.panel)
        if not self._dirty:
            return True
        answer = QMessageBox.question(
            self,
            APP_NAME,
            "Save your changes to this project?",
            QMessageBox.StandardButton.Save | QMessageBox.StandardButton.Discard | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Save,
        )
        if answer == QMessageBox.StandardButton.Save:
            return bool(self.save())
        return answer == QMessageBox.StandardButton.Discard

    # -- setup --------------------------------------------------------------
    def current_request(self, mode=None, **changes):
        """Atomic snapshot of everything on screen that affects the physics."""
        return SimulationRequest(
            specimen=self.view.snapshot(),
            view_axes=self.view.view_axes(),
            mode=mode or self.panel.requested_modes()[0],
            provenance={**self.view.orientation_source, "structure_source": self.view.source},
            **self.panel.settings(),
            **changes,
        )

    def use_settings(self, request):
        """Return specimen, orientation and settings to those of an earlier result."""
        if request.specimen.checksum != self.view.snapshot().checksum:
            answer = QMessageBox.question(
                self,
                APP_NAME,
                "This result used a different version of the specimen. Replace the current specimen with that one?",
            )
            if answer != QMessageBox.StandardButton.Yes:
                return
            self.view.set_specimen(request.specimen.to_atoms(), request.specimen.source, request.view_axes)
        else:
            self.view.model.orient(request.view_axes)
        self.view.orientation_source = {
            k: v for k, v in request.provenance.items() if k not in ("structure_source", "sweep_index", "sweep_total")
        }
        self.panel.set_settings(request)
        self._say("Settings restored from the selected result")

    def _centre_on_selection(self):
        """Probe position or scan area on the middle of the selected atoms, as seen on screen."""
        chosen = sorted(self.view.model.selection)
        if not chosen:
            self._say("Select one or more atoms in the viewer first, with the Select tool.")
            return
        seen = (self.view.snapshot().arrays["positions"] @ self.view.view_axes())[:, :2]
        middle = (seen.min(axis=0) + seen.max(axis=0)) / 2
        right, up = seen[chosen].mean(axis=0) - middle
        self.panel.place_probe(float(right), float(up))
        self._say(f"Centred on {len(chosen)} selected atom{'' if len(chosen) == 1 else 's'}")

    def _specimen_changed(self):
        empty = len(self.view.model) == 0
        self.centre.setCurrentWidget(self.welcome if empty else self.view)
        self.specimen_label.setText("No specimen yet" if empty else self.view.summary())
        self.edit_button.setEnabled(not empty)
        self._setup_changed()

    def _setup_changed(self):
        if self._loading:
            return
        request = self.current_request()
        self._report = validate_request(request)
        empty = len(request.specimen) == 0
        self.panel.show_pixel_size(request)
        self.results.set_current_setup(None if empty else request)
        messages = [f"{e.summary} {e.action}".strip() for e in self._report.errors] or self._report.warnings
        role = "error" if self._report.errors else "warning"
        if self.notice.objectName() != role:
            self.notice.setObjectName(role)
            self.notice.style().unpolish(self.notice)
            self.notice.style().polish(self.notice)
        self.notice.setText("\n".join(messages))
        self.notice.setVisible(bool(messages) and not empty)
        self._update_enabled()
        self._set_dirty(not empty or bool(self.results.results))

    def _update_enabled(self):
        ready = self._report.ok and not self.jobs_adapter.busy
        for item in (self.simulate_button, self.simulate_action, self.sweep_action):
            item.setEnabled(ready)
        self.simulate_button.setToolTip("" if self._report.ok else self._report.errors[0].summary)
        self.cancel_action.setEnabled(self.jobs_adapter.busy)
        has_result = self.results.current is not None
        self.export_action.setEnabled(has_result)
        self.compare_action.setEnabled(has_result)

    # -- simulation ---------------------------------------------------------
    def _warm_up(self):
        try:
            self.jobs_adapter.warm_up()
        except OSError:
            log.exception("Worker could not be started early")  # reported on first run

    def simulate(self):
        commit_fields(self.panel)  # Ctrl+Enter leaves the focus in a half-typed field
        if not self.simulate_button.isEnabled():
            return
        request = self.current_request()
        self._dropped_in_batch = False
        for mode in self.panel.requested_modes():  # one snapshot, two explicit runs
            self.jobs_adapter.submit(request if mode == request.mode else request.with_changes(mode=mode))

    def sweep(self):
        commit_fields(self.panel)
        dialog = SweepDialog(self.current_request(), self)
        if dialog.exec():
            self.start_sweep(dialog.plan, dialog.folder)

    def start_sweep(self, plan, folder=None):
        self._sweep = {"results": {}, "folder": folder, "failed": 0, "done": 0, "total": len(plan)}
        self._dropped_in_batch = False
        self._sweep["ids"] = [self.jobs_adapter.submit(request) for request in plan.requests()]

    def cancel(self):
        self.jobs_adapter.cancel_all()

    def _busy_changed(self, busy):
        self.progress.setVisible(busy)
        self.cancel_button.setVisible(busy)
        if busy:
            self._elapsed_timer.start()
        else:
            self._elapsed_timer.stop()
        self._update_enabled()

    def _show_progress(self):
        job = self.jobs_adapter.service.current
        sweep = self._sweep
        if sweep:
            self.progress.setRange(0, sweep["total"])
            self.progress.setValue(sweep["done"])
        else:
            percent = re.search(r"(\d+)%", job.stage) if job else None
            self.progress.setRange(0, 100 if percent else 0)  # single images report no percentage
            if percent:
                self.progress.setValue(int(percent[1]))
        if job is None:
            if self.jobs_adapter.busy:
                self._say("Starting the engine…")
            return
        what = (
            f"Run {min(sweep['done'] + 1, sweep['total'])} of {sweep['total']}"
            if sweep
            else MODE_LABELS[job.request.mode]
        )
        stage, _, percent = job.stage.partition(" ")
        self._say(
            f"{what}: {STAGES.get(stage, 'Working').lower()}… {percent + ', ' if percent else ''}{job.elapsed:.0f} s"
        )

    def _job_event(self, event):
        if event.kind != "state" or event.state not in TERMINAL:
            self._show_progress()
            return
        sweep = self._sweep
        in_sweep = sweep is not None and event.job_id in sweep.get("ids", [event.job_id])
        if in_sweep:
            sweep["done"] += 1
        if event.state == "succeeded":
            self.results.add_result(event.result)
            if in_sweep:
                sweep["results"][event.job_id] = event.result
            if self._narrow:
                self.arrange(0, 1)
            self._set_dirty(True)
            self._say(f"Finished in {event.result.elapsed_seconds:.1f} s")
        elif event.state == "cancelled":
            self._say("Cancelled. Finished results are kept.")
        elif in_sweep:
            sweep["failed"] += 1
        elif not self._dropped_in_batch:
            # “Both” fails twice for one reason; explain it once.
            self._dropped_in_batch = True
            self._explain(event.error)
        if in_sweep and sweep["done"] == sweep["total"]:
            self._finish_sweep(event)
        self._update_enabled()

    def _finish_sweep(self, last_event):
        sweep, self._sweep = self._sweep, None
        results = [sweep["results"][i] for i in sweep["ids"] if i in sweep["results"]]
        text = f"Sweep finished: {len(results)} of {sweep['total']} runs completed"
        if sweep["folder"] and results:
            try:
                write_sweep_index(results, sweep["folder"])
                text += f", saved to {sweep['folder'].name}"
            except OSError:
                log.exception("Saving the sweep failed")
                show_error(
                    self,
                    WorkbenchError(
                        "save_failed",
                        "The sweep finished but could not be saved to that folder.",
                        "The results are still in the history. Use Export to save them elsewhere.",
                    ),
                )
        self._say(text)
        if sweep["failed"] and last_event.error is not None:
            self._explain(last_event.error)

    def _explain(self, error):
        """Explain a failed run and offer the fix that applies."""
        self._say("The simulation did not finish. Your specimen and settings are kept.")
        box = show_error(self, error)
        fixes = {
            "orientation_not_periodic": ("cut", "zone_axis"),
            "slab_tilt_unsupported": ("cut", "reset_orientation"),
            "box_too_small": ("fit_box",),
            "box_skewed": ("fit_box",),
            "slab_box_too_thin": ("vacuum",),
            "no_cell": ("fit_box", "cell"),
            "geometry_changed": ("zone_axis", "cut"),
        }
        finer = re.search(r"at least (\d+) grid points", error.action) if error.code == "detector_too_wide" else None
        if finer and int(finer[1]) <= MAX_GRID:
            button = box.addButton(f"Use {finer[1]} grid points", QMessageBox.ButtonRole.ActionRole)
            button.clicked.connect(lambda _checked=False: self.panel.set_grid(int(finer[1])))
        for key in fixes.get(error.code, ()):
            action = self.view.actions[key]
            button = box.addButton(action.text().replace("&", ""), QMessageBox.ButtonRole.ActionRole)
            button.clicked.connect(lambda checked=False, a=action: QTimer.singleShot(0, a.trigger))

    # -- scripts and the ASE window -----------------------------------------
    def open_script_window(self):
        """The person picks a script there and starts it; nothing runs by itself."""
        if self._script_window is None:
            commit_fields(self.panel)
            self._script_window = ScriptWindow(
                self.current_request, self.child_command, self, self.settings.value("folder", "", str)
            )
            self._script_window.result_ready.connect(self._script_result)
            self._script_window.structure_ready.connect(self._script_structure)
        self._script_window.show()
        self._script_window.raise_()

    def _script_result(self, result):
        self.results.add_result(result)
        self._results_changed()
        self._say(f"Result “{result.request.label or 'from the script'}” added")

    def _script_structure(self, snapshot):
        answer = QMessageBox.question(
            self,
            APP_NAME,
            f"The script returned a structure with {len(snapshot)} atoms. Replace the current specimen with it?",
        )
        if answer == QMessageBox.StandardButton.Yes and self._confirm_discard():
            self.view.set_specimen(snapshot.to_atoms(), snapshot.source)
            self._new_document()

    def open_ase_window(self):
        """Show a copy of the specimen, at the same angle, in ASE's own window with the original plugin."""
        folder = Path(tempfile.mkdtemp(prefix="emw-ase-"))
        self._temporary.append(folder)
        file = folder / "specimen.traj"
        try:
            atoms = self.view.snapshot().to_atoms()
            atoms.info["specimen_view_axes"] = self.view.view_axes().tolist()
            write_atoms(file, atoms)
        except Exception as exc:
            show_error(self, exc)
            return
        program, *arguments = self.child_command("--ase-workbench", str(file))
        if QProcess.startDetached(program, arguments)[0]:
            self._say("The ASE window opens with a copy. Save there and open the file here to bring changes back.")
        else:
            show_error(
                self,
                WorkbenchError(
                    "ase_window",
                    "The ASE window could not be started.",
                    "Save the specimen and open it with: emw --ase-workbench FILE",
                ),
            )

    # -- window -------------------------------------------------------------
    def _say(self, text):
        self.status.setText(text)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        narrow = self.width() < NARROW
        if narrow != self._narrow:
            self._narrow = narrow
            self.pane_button.setVisible(narrow)
            # Two squeezed panes would clip the image; show one at a time.
            self.arrange(*((0, 1) if narrow and self.results.current else (1, 0) if narrow else (1, 1)))

    def _swap_pane(self):
        showing_results = self.splitter.sizes()[2] > 0
        self.arrange(*((1, 0) if showing_results else (0, 1)))

    def arrange(self, specimen, results):
        available = max(self.splitter.width() - 350, 400)
        share = available // (specimen + results)
        self.splitter.setSizes([350, share * specimen, share * results])
        self.pane_button.setText("Show specimen" if results else "Show results")

    def _next_region(self, step):
        regions = [self.rail, self.centre, self.results]
        focus = QApplication.focusWidget()
        index = next(
            (i for i, r in enumerate(regions) if focus is not None and (r is focus or r.isAncestorOf(focus))), -1
        )
        for offset in range(1, 4):
            region = regions[(index + step * offset) % 3]
            for widget in region.findChildren(QWidget):
                if widget.isVisibleTo(self) and widget.isEnabled() and widget.focusPolicy() & Qt.FocusPolicy.TabFocus:
                    widget.setFocus(Qt.FocusReason.ShortcutFocusReason)
                    return

    def set_theme(self, theme):
        theme = apply_theme(QApplication.instance(), theme)
        self.view.set_theme(theme)
        self.results.set_theme(theme)
        self.settings.setValue("theme", theme)
        for action in self.theme_actions.actions():
            action.setChecked(action.data() == theme)

    def show_quick_start(self):
        QMessageBox.information(
            self,
            "Quick start",
            (
                "1. Open a structure file, build a specimen, or pick an example.\n"
                "2. Drag the specimen to the angle you want, or choose a zone axis. "
                "The view you see is the view that is simulated.\n"
                "3. Choose a microscope and set voltage and defocus.\n"
                "4. Press Simulate. The result appears on the right.\n\n"
                "Point at any ? for an explanation, or press F1 in a field."
            ),
        )

    def show_about(self):
        QMessageBox.about(
            self,
            f"About {APP_NAME}",
            (
                f"<b>{APP_NAME} {__version__}</b><br><br>"
                f"Atomic structures by ASE {backend.ASE_VERSION}. Electron scattering by abTEM "
                f"{backend.ABTEM_VERSION or '(not installed)'}.<br><br>"
                "Simulated images depend on the model and settings. They do not prove that a structure is correct."
            ),
        )

    def _restore_layout(self):
        self.set_theme(self.settings.value("theme", "light", str))
        self.panel.advanced.button.setChecked(self.settings.value("advanced", False, bool))
        self.panel.expert.button.setChecked(self.settings.value("expert", False, bool))
        geometry, splitter = self.settings.value("geometry"), self.settings.value("splitter")
        if isinstance(geometry, QByteArray) and self.restoreGeometry(geometry):
            pass
        else:
            area = self.screen().availableGeometry()
            self.resize(min(1440, area.width()), min(900, area.height()))
        if not (isinstance(splitter, QByteArray) and self.splitter.restoreState(splitter)):
            QTimer.singleShot(0, lambda: self._narrow or self.arrange(1, 1))

    def dragEnterEvent(self, event):
        if len(event.mimeData().urls()) == 1 and event.mimeData().urls()[0].isLocalFile():
            event.acceptProposedAction()

    def dropEvent(self, event):
        path = event.mimeData().urls()[0].toLocalFile()
        event.acceptProposedAction()
        if Path(path).suffix.lower() in (".png", ".jpg", ".jpeg", ".tif", ".tiff"):
            self._say("That is an image. Use Compare with experiment on a result to open it.")
            return
        QTimer.singleShot(0, lambda: self.open_document(path))

    def closeEvent(self, event):
        if not self._confirm_discard():
            event.ignore()
            return
        self.jobs_adapter.shutdown()
        if self._script_window is not None:
            self._script_window.shutdown()
        for folder in self._temporary:
            shutil.rmtree(folder, ignore_errors=True)
        self.settings.setValue("geometry", self.saveGeometry())
        self.settings.setValue("splitter", self.splitter.saveState())
        self.settings.setValue("advanced", self.panel.advanced.button.isChecked())
        self.settings.setValue("expert", self.panel.expert.button.isChecked())
        self.settings.sync()
        self.view.close()
        super().closeEvent(event)
