"""Scripts and ASE's own window, both in processes of their own."""

from pathlib import Path
import shutil
import tempfile

from ase.io import write as write_atoms
from PySide6.QtCore import QObject, QProcess
from PySide6.QtWidgets import QMessageBox

from ..core.errors import WorkbenchError
from .boundary import attempt
from .messages import APP_NAME, show_error
from .script_window import ScriptWindow
from .widgets import commit_fields


class ExternalTools(QObject):
    """``window`` is the :class:`~.main_window.MainWindow` whose specimen is handed over."""

    def __init__(self, window):
        super().__init__(window)
        self.window, self.script_window = window, None
        self._temporary = []  # folders of specimens sent to the ASE window

    def open_script_window(self):
        """The person picks a script there and starts it; nothing runs by itself."""
        window = self.window
        if self.script_window is None:
            commit_fields(window.panel)
            self.script_window = ScriptWindow(
                window.current_request, window.child_command, window, window.settings.value("folder", "", str)
            )
            self.script_window.result_ready.connect(self._result)
            self.script_window.structure_ready.connect(self._structure)
        self.script_window.show()
        self.script_window.raise_()

    def _result(self, result):
        self.window.take_result(result)
        self.window.say(f"Result “{result.request.label or 'from the script'}” added")

    def _structure(self, snapshot):
        answer = QMessageBox.question(
            self.window,
            APP_NAME,
            f"The script returned a structure with {len(snapshot)} atoms. Replace the current specimen with it?",
        )
        if answer == QMessageBox.StandardButton.Yes and self.window._confirm_discard():
            self.window.view.set_specimen(snapshot.to_atoms(), snapshot.source)
            self.window._new_document()

    def open_ase_window(self):
        """Show a copy of the specimen, at the same angle, in ASE's own window with the original plugin."""
        folder = Path(tempfile.mkdtemp(prefix="emw-ase-"))
        self._temporary.append(folder)
        file, view = folder / "specimen.traj", self.window.view

        def write():
            atoms = view.snapshot().to_atoms()
            atoms.info["specimen_view_axes"] = view.view_axes().tolist()
            write_atoms(file, atoms)

        _, error = attempt(write)
        if error is not None:
            show_error(self.window, error)
            return
        program, *arguments = self.window.child_command("--ase-workbench", str(file))
        if QProcess.startDetached(program, arguments)[0]:
            self.window.say(
                "The ASE window opens with a copy. Save there and open the file here to bring changes back."
            )
        else:
            show_error(
                self.window,
                WorkbenchError(
                    "ase_window",
                    "The ASE window could not be started.",
                    "Save the specimen and open it with: emw --ase-workbench FILE",
                ),
            )

    def shutdown(self):
        if self.script_window is not None:
            self.script_window.shutdown()
        for folder in self._temporary:
            shutil.rmtree(folder, ignore_errors=True)
