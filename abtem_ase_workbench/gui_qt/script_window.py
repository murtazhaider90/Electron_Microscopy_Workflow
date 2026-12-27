"""Run a user's own Python script in a separate process and collect what it returns.

Nothing here executes code in the window's process. A script starts only after
the person chose a file and pressed Run; opening files never starts one.
"""

from pathlib import Path
import shutil
import tempfile

from PySide6.QtCore import QProcess, QTimer, Signal
from PySide6.QtGui import QFontDatabase
from PySide6.QtWidgets import QDialog, QFileDialog, QHBoxLayout, QLineEdit, QPlainTextEdit, QVBoxLayout

from ..application.project_store import load_project, load_request, save_request
from ..scripting import returned_files
from .boundary import attempt
from .help import attach_help
from .messages import show_error
from .widgets import EDGE, GAP, GROUP, ElidedLabel, push_button, role_label

WARNING = (
    "A script has the same rights as you: it can read, change and delete your files. "
    "Run it only if you wrote it or trust its author."
)


class ScriptWindow(QDialog):
    """Choose, start, follow and stop one script at a time."""

    result_ready = Signal(object)  # core SimulationResult
    structure_ready = Signal(object)  # core SpecimenSnapshot
    finished_run = Signal(bool)

    def __init__(self, request_source, command, parent=None, start_folder=""):
        """``request_source()`` gives the current setup; ``command(*args)`` runs this application again."""
        super().__init__(parent)
        self.setWindowTitle("Run a Python script")
        self.resize(720, 520)
        self.request_source, self.command = request_source, command
        self.process, self.folder, self._seen, self._stopped = None, None, set(), False
        self._start_folder = start_folder
        layout = QVBoxLayout(self)
        layout.setContentsMargins(EDGE, EDGE, EDGE, EDGE)
        layout.setSpacing(GROUP)
        row = QHBoxLayout()
        row.setSpacing(GAP)
        self.path = QLineEdit()
        self.path.setPlaceholderText("Choose a .py file")
        self.path.setAccessibleName("Script file")
        self.path.textChanged.connect(self._update)
        attach_help(self.path, "script")
        self.browse_button = push_button("Browse…", self._browse)
        # push_button leaves autoDefault off: Enter in the file field must not start a script.
        self.run_button, self.stop_button = push_button("Run", self.run), push_button("Stop", self.stop)
        row.addWidget(self.path, 1)
        for button in (self.browse_button, self.run_button, self.stop_button):
            row.addWidget(button)
        layout.addLayout(row)
        layout.addWidget(role_label(WARNING, "warning"))
        self.state = ElidedLabel()
        self.state.setAccessibleName("State of the script")
        layout.addWidget(self.state)
        self.output = QPlainTextEdit()
        self.output.setReadOnly(True)
        self.output.setAccessibleName("Script output")
        self.output.setFont(QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont))
        self.output.setMaximumBlockCount(20000)
        layout.addWidget(self.output, 1)
        self._timer = QTimer(self)
        self._timer.setInterval(400)
        self._timer.timeout.connect(self._collect)
        self._update()

    @property
    def running(self):
        return self.process is not None

    def _browse(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Choose a script", self.path.text() or self._start_folder, "Python scripts (*.py)"
        )
        if path:
            self.path.setText(path)

    def _update(self, *_):
        self.run_button.setEnabled(
            not self.running and Path(self.path.text()).suffix.lower() == ".py" and Path(self.path.text()).is_file()
        )
        self.stop_button.setEnabled(self.running)
        self.path.setEnabled(not self.running)
        self.browse_button.setEnabled(not self.running)

    def run(self):
        """Start the chosen script with a copy of the current specimen and settings."""
        self._clean()
        self.folder = Path(tempfile.mkdtemp(prefix="emw-script-"))
        self._seen, self._read, self._stopped = set(), 0, False
        self.output.clear()
        _, error = attempt(lambda: save_request(self.request_source(), self.folder / "input.emwrun"))
        if error is not None:
            self._clean()
            show_error(self, error)
            return
        self.process = QProcess(self)
        self.process.setWorkingDirectory(str(Path(self.path.text()).resolve().parent))
        self.process.finished.connect(self._ended)
        self.process.errorOccurred.connect(self._start_failed)
        program, *arguments = self.command(
            "--script",
            str(Path(self.path.text()).resolve()),
            "--output",
            str(self.folder / "results"),
            "--script-log",
            str(self.folder / "output.txt"),
            str(self.folder / "input.emwrun"),
        )
        self.process.start(program, arguments)
        self.state.setText("Running…")
        self._timer.start()
        self._update()

    def stop(self):
        if self.process is not None:
            self._stopped = True
            self.process.kill()

    def _start_failed(self, error):
        if error == QProcess.ProcessError.FailedToStart:
            self._ended(-1, None)

    def _collect(self):
        """Show new output, and hand over results that are completely written."""
        path = self.folder / "output.txt"
        if path.exists():
            with path.open("rb") as stream:
                stream.seek(self._read)
                data = stream.read()
            complete = data if not self.running else data[: data.rfind(b"\n") + 1]
            if complete:
                self._read += len(complete)
                self.output.appendPlainText(complete.decode("utf-8", "replace").rstrip("\n"))
        for file in returned_files(self.folder / "results"):
            if file.name in self._seen:
                continue
            self._seen.add(file.name)
            _, error = attempt(self._hand_over, file)
            if error is not None:
                show_error(self, error)

    def _hand_over(self, file):
        if file.suffix == ".emwrun":
            self.structure_ready.emit(load_request(file).specimen)
        else:
            for result in load_project(file).results:
                self.result_ready.emit(result)

    def _ended(self, code, _status):
        self._timer.stop()
        process, self.process = self.process, None
        if process is None:
            return
        process.deleteLater()
        self._collect()
        count = len(self._seen)
        found = f"{count} result{'' if count == 1 else 's'} returned."
        self.state.setText(
            f"Stopped. {found}"
            if self._stopped
            else f"Finished. {found}"
            if code == 0
            else f"The script ended with an error. {found} See the output below."
        )
        self._update()
        self.finished_run.emit(code == 0 and not self._stopped)

    def _clean(self):
        if self.folder is not None:
            shutil.rmtree(self.folder, ignore_errors=True)
            self.folder = None

    def shutdown(self):
        """Stop a running script and remove temporary files, before the window closes."""
        if self.process is not None:
            self.stop()
            self.process.waitForFinished(3000)
        self._clean()
