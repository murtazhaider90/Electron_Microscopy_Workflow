"""The workbench window: specimen, settings, simulation and results in one place.

This module assembles the parts and owns the open document. The arrangement on screen is
in ``window_layout``, menus and toolbar in ``window_menus``, running simulations in
``runs``, scripts and the ASE window in ``external_tools``.
"""

import json
import logging
from pathlib import Path

from PySide6.QtCore import QSettings, QTimer, QUrl
from PySide6.QtGui import QDesktopServices, QKeySequence, QShortcut
from PySide6.QtWidgets import QApplication, QFileDialog, QLabel, QMainWindow, QMessageBox, QProgressBar, QPushButton

from .. import __version__, backend
from ..application.project_store import ProjectState, load_project, save_project
from ..core import SimulationRequest, WorkbenchError
from ..core.api import validate_request
from ..occupancy import site_occupancies
from .boundary import attempt
from .external_tools import ExternalTools
from .help import show_help
from .jobs_adapter import JobsAdapter
from .messages import APP_NAME, show_error
from .microscope_panel import MicroscopePanel
from .results_view import ResultsView
from .runs import RunController
from .specimen_view import SpecimenView
from .start_page import StartPage
from .theme import THEMES, apply_theme
from .widgets import GROUP, ElidedLabel, commit_fields
from .window_layout import Workspace
from .window_menus import Menus

log = logging.getLogger(__name__)
RECENT = 8
PROJECT_FILTER = "Workbench projects (*.emw)"
QUICK_START = (
    "1. Open a structure file, build a specimen, or pick an example.\n"
    "2. Drag the specimen to the angle you want, or choose a zone axis. "
    "The view you see is the view that is simulated.\n"
    "3. In the Simulation panel, choose the type of simulation and a microscope, then set voltage and defocus.\n"
    "4. Press Simulate in the toolbar. The image appears beside the specimen.\n\n"
    "Point at a setting to read what it does, or press F1 in its field."
)


def child_command(*args):
    """This same application with other arguments: the frozen program, or Python from the source tree."""
    from emworkbench.desktop import child_command as command

    return command(*args)


class MainWindow(QMainWindow):
    child_command = staticmethod(child_command)

    def __init__(self, settings=None, log_folder=None, service=None):
        super().__init__()
        self.settings = settings if settings is not None else QSettings("ElectronMicroscopyWorkbench", "Workbench")
        self.log_folder = Path(log_folder) if log_folder else None
        self.project_path = None
        self._dirty = self._loading = False
        self.setAcceptDrops(True)
        self.setMinimumSize(800, 480)

        self.view = SpecimenView()
        self.results = ResultsView()
        self.panel = MicroscopePanel(self.settings)
        self.jobs_adapter = JobsAdapter(service, self)
        self.tools = ExternalTools(self)
        self.welcome = StartPage(self.open_dialog, self.view.build, self.open_example, self.open_document)
        self.workspace = Workspace(self, self.welcome, self.view, self.results, self.panel)
        self.centre, self.message_area = self.workspace.stack, self.workspace.messages
        self._build_status_bar()
        self.menus = Menus(self)
        self.simulate_button = self.main_toolbars[0].widgetForAction(self.menus.simulate)
        self.runs = RunController(self)
        for key, step in (("F6", 1), ("Shift+F6", -1)):
            QShortcut(QKeySequence(key), self, activated=lambda s=step: self.workspace.next_region(s))

        self.view.physics_changed.connect(self._specimen_changed)
        self.view.message.connect(self.say)
        self.view.notice_changed.connect(lambda text: self.message_area.set_state("specimen", text, "info"))
        self.view.confirm_replace = self._confirm_discard
        self.view.document_replaced.connect(self._new_document)
        self.results.results_changed.connect(self._results_changed)
        self.results.message.connect(self.say)
        self.results.use_settings_requested.connect(self.use_settings)
        self.panel.changed.connect(self._setup_changed)
        self.panel.centre_requested.connect(self._centre_on_selection)
        QApplication.instance().styleHints().colorSchemeChanged.connect(self._system_theme_changed)

        self.set_theme(self.settings.value("theme", "system", str))
        self.workspace.restore(self.settings)
        self._show_recent()
        self._specimen_changed()
        self._set_dirty(False)
        self.say("Ready")
        QTimer.singleShot(0, self._warm_up)

    def _build_status_bar(self):
        bar = self.statusBar()
        self.status = ElidedLabel()
        self.status.setAccessibleName("Status")
        bar.addWidget(self.status, 2)
        bar.addWidget(self.results.readout, 5)
        self.progress = QProgressBar()
        self.progress.setFixedWidth(110)
        self.progress.setTextVisible(False)
        self.progress.setAccessibleName("Simulation progress")
        self.cancel_button = QPushButton("Cancel")
        self.cancel_button.setAutoDefault(False)
        self.cancel_button.clicked.connect(lambda _checked=False: self.cancel())
        self.engine_label = QLabel("Engine idle")
        self.fact_labels = []
        for name in ("Specimen", "Boundaries", "Cell"):
            label = QLabel()
            label.setAccessibleName(name)
            self.fact_labels.append(label)
        for widget in (self.progress, self.cancel_button, *self.fact_labels, self.engine_label):
            bar.addPermanentWidget(widget)
            if isinstance(widget, QLabel):
                widget.setContentsMargins(GROUP, 0, 0, 0)
        self.progress.hide()
        self.cancel_button.hide()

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
        loaded, error = attempt(self._read_document, path)
        if error is not None:
            show_error(self, error)
        if not loaded:
            return False
        self._remember(path)
        self._set_dirty(False)
        self.say(f"Opened {path.name}")
        return True

    def _read_document(self, path):
        """True once the file is loaded; False if the person cancelled the choice of a frame."""
        if path.suffix.lower() == ".emw":
            self._load_state(load_project(path, lazy=True))  # raw 4D data stays in the file
            self.project_path = path
            return True
        revision = self.view.model.revision
        self.view.open_path(str(path))
        if self.view.model.revision == revision:
            return False
        self._new_document()
        return True

    def _remember(self, path):
        """Folder and list of recent files, newest first."""
        self.settings.setValue("folder", str(path.parent))
        recent = [str(path), *(p for p in self.recent_files() if p != str(path))][:RECENT]
        self.settings.setValue("recent", json.dumps(recent))
        self._show_recent()

    def recent_files(self):
        try:
            stored = json.loads(self.settings.value("recent", "[]", str))
        except ValueError:
            return []
        return [p for p in stored if isinstance(p, str)] if isinstance(stored, list) else []

    def _show_recent(self):
        recent = self.recent_files()
        self.menus.show_recent(recent)
        self.welcome.show_recent(recent)

    def open_example(self, name, factory):
        if not self._confirm_discard():
            return
        atoms, axes = factory()
        self.view.set_specimen(atoms, f"Built-in example: {name}", axes)
        self._new_document()
        self._set_dirty(False)
        self.say(f"{name} loaded. Drag to turn it, then press Simulate")

    def _new_document(self):
        self.jobs_adapter.cancel_all()
        self.project_path = None
        self.results.clear()
        self.message_area.clear("run")
        self.workspace.specimen_replaced()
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
        state = ProjectState(
            self.current_request(),
            self.results.results,
            {"mode": self.panel.mode.currentData(), "results": self.results.display_state()},
        )
        try:
            save_project(state, path)
        except (OSError, WorkbenchError) as exc:
            log.exception("Saving failed")
            show_error(
                self,
                exc
                if isinstance(exc, WorkbenchError)
                else WorkbenchError(
                    "save_failed",
                    f"The project could not be saved to “{path.name}”.",
                    "Your work is still open. Choose another folder and try again.",
                ),
            )
            return False
        self.project_path = path
        self._remember(path)
        self._set_dirty(False)
        self.say(f"Saved {path.name}")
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
        specimen = self.view.snapshot()
        self.panel.show_shared_sites(bool(site_occupancies(specimen)))
        return SimulationRequest(
            specimen=specimen,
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
        self.say("Settings restored from the selected result")

    def _centre_on_selection(self):
        """Probe position or scan area on the middle of the selected atoms, as seen on screen."""
        chosen = sorted(self.view.model.selection)
        if not chosen:
            self.say("Select one or more atoms in the viewer first, with the Select tool.")
            return
        seen = (self.view.snapshot().arrays["positions"] @ self.view.view_axes())[:, :2]
        middle = (seen.min(axis=0) + seen.max(axis=0)) / 2
        right, up = seen[chosen].mean(axis=0) - middle
        self.panel.place_probe(float(right), float(up))
        self.say(f"Centred on {len(chosen)} selected atom{'' if len(chosen) == 1 else 's'}")

    def _specimen_changed(self):
        empty = len(self.view.model) == 0
        self.centre.setCurrentWidget(self.welcome if empty else self.view)
        for label, text in zip(self.fact_labels, self.view.facts()):
            label.setText(text)
            label.setVisible(bool(text))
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
        level = "error" if self._report.errors else "warning"
        self.message_area.set_state("setup", "" if empty else "\n".join(messages), level)
        self.update_enabled()
        self._set_dirty(not empty or bool(self.results.results))

    def update_enabled(self):
        busy, menus = self.jobs_adapter.busy, self.menus
        for action in (menus.simulate, menus.sweep):
            action.setEnabled(self._report.ok and not busy)
        reason = "Simulate what is on screen" if self._report.ok else self._report.errors[0].summary
        menus.simulate.setToolTip(f"{reason} (Ctrl+Enter)")
        menus.cancel.setEnabled(busy)
        menus.ase.setEnabled(len(self.view.model) > 0)

    def take_result(self, result):
        """Add a finished run to the list and show it."""
        self.results.add_result(result)
        self.workspace.result_arrived()
        self._set_dirty(True)
        self.update_enabled()

    def _results_changed(self):
        self._set_dirty(True)
        self.update_enabled()

    # -- simulation, in runs.py ------------------------------------------------
    def simulate(self):
        self.runs.simulate()

    def sweep(self):
        self.runs.sweep()

    def start_sweep(self, plan, folder=None):
        self.runs.start_sweep(plan, folder)

    def cancel(self):
        self.jobs_adapter.cancel_all()

    def show_busy(self, busy):
        self.progress.setVisible(busy)
        self.cancel_button.setVisible(busy)
        self.engine_label.setText("Engine running" if busy else "Engine idle")
        self.update_enabled()

    def _warm_up(self):
        try:
            self.jobs_adapter.warm_up()
        except OSError:
            log.exception("Worker could not be started early")  # reported on first run

    # -- scripts and the ASE window, in external_tools.py -----------------------
    def open_script_window(self):
        self.tools.open_script_window()

    def open_ase_window(self):
        self.tools.open_ase_window()

    # -- window -------------------------------------------------------------
    def say(self, text):
        """What just happened, in the status bar."""
        self.status.setText(text)

    def set_theme(self, preference):
        """``"light"``, ``"dark"``, or ``"system"`` to follow the desktop."""
        preference = preference if preference in THEMES else "system"
        theme = apply_theme(QApplication.instance(), preference)
        self.view.set_theme(theme)
        self.results.set_theme(theme)
        self.settings.setValue("theme", preference)
        for action in self.menus.themes.actions():
            action.setChecked(action.data() == preference)

    def _system_theme_changed(self):
        if self.settings.value("theme", "system", str) == "system":
            self.set_theme("system")

    def explain_focus(self):
        """F1: the help of the control in use, or the quick start."""
        if not show_help(QApplication.focusWidget()):
            self.show_quick_start()

    def show_quick_start(self):
        QMessageBox.information(self, "Quick start", QUICK_START)

    def open_logs(self):
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.log_folder)))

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

    def showEvent(self, event):
        super().showEvent(event)
        self.workspace.first_show()

    def dragEnterEvent(self, event):
        if len(event.mimeData().urls()) == 1 and event.mimeData().urls()[0].isLocalFile():
            event.acceptProposedAction()

    def dropEvent(self, event):
        path = event.mimeData().urls()[0].toLocalFile()
        event.acceptProposedAction()
        if Path(path).suffix.lower() in (".png", ".jpg", ".jpeg", ".tif", ".tiff"):
            self.message_area.post(
                "That is an image, not a specimen.",
                "Select a result, choose Compare with experiment, and open the image there.",
                level="info",
            )
            return
        QTimer.singleShot(0, lambda: self.open_document(path))

    def closeEvent(self, event):
        if not self._confirm_discard():
            event.ignore()
            return
        self.jobs_adapter.shutdown()
        self.tools.shutdown()
        self.workspace.save(self.settings)
        self.settings.sync()
        self.view.close()
        super().closeEvent(event)
