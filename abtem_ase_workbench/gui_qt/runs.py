"""Simulations and sweeps started from the window: progress, results and failures."""

import logging
import re

from PySide6.QtCore import QObject, QTimer

from ..application.jobs import TERMINAL
from ..application.sweeps import write_sweep_index
from ..core.api import MAX_GRID
from ..core.errors import WorkbenchError
from .messages import show_error
from .result_text import MODE_LABELS
from .sweep_dialog import SweepDialog
from .widgets import commit_fields

log = logging.getLogger(__name__)
STAGES = {
    "": "starting the engine",
    "preparing": "preparing the specimen",
    "computing": "calculating scattering",
    "finishing": "finishing",
}
# error code -> actions of the specimen view that solve it
FIXES = {
    "orientation_not_periodic": ("cut", "zone_axis"),
    "slab_tilt_unsupported": ("cut", "reset_orientation"),
    "box_too_small": ("fit_box",),
    "box_skewed": ("fit_box",),
    "slab_box_too_thin": ("vacuum",),
    "no_cell": ("fit_box", "cell"),
    "geometry_changed": ("zone_axis", "cut"),
}


class RunController(QObject):
    """Submits what is on screen and follows it. ``window`` is the :class:`~.main_window.MainWindow`."""

    def __init__(self, window):
        super().__init__(window)
        self.window, self.jobs = window, window.jobs_adapter
        self._sweep = None  # {"ids": [...], "results": {}, "folder": Path | None, "failed": n, ...}
        self._explained = False
        self._timer = QTimer(self)
        self._timer.setInterval(500)
        self._timer.timeout.connect(self.show_progress)
        self.jobs.event.connect(self._job_event)
        self.jobs.busy_changed.connect(self._busy_changed)

    def simulate(self):
        window = self.window
        commit_fields(window.panel)  # Ctrl+Enter leaves the focus in a half-typed field
        if not window.menus.simulate.isEnabled():
            return
        self._begin()
        request = window.current_request()
        for mode in window.panel.requested_modes():  # one snapshot, two explicit runs
            self.jobs.submit(request if mode == request.mode else request.with_changes(mode=mode))

    def sweep(self):
        commit_fields(self.window.panel)
        dialog = SweepDialog(self.window.current_request(), self.window)
        if dialog.exec():
            self.start_sweep(dialog.plan, dialog.folder)

    def start_sweep(self, plan, folder=None):
        self._begin()
        self._sweep = {"results": {}, "folder": folder, "failed": 0, "done": 0, "total": len(plan)}
        self._sweep["ids"] = [self.jobs.submit(request) for request in plan.requests()]

    def _begin(self):
        self._explained = False
        self.window.message_area.clear("run")

    def _busy_changed(self, busy):
        self.window.show_busy(busy)
        if busy:
            self._timer.start()
        else:
            self._timer.stop()

    def show_progress(self):
        job, sweep, bar = self.jobs.service.current, self._sweep, self.window.progress
        if sweep:
            bar.setRange(0, sweep["total"])
            bar.setValue(sweep["done"])
        else:
            percent = re.search(r"(\d+)%", job.stage) if job else None
            bar.setRange(0, 100 if percent else 0)  # single images report no percentage
            if percent:
                bar.setValue(int(percent[1]))
        if job is None:
            if self.jobs.busy:
                self.window.say("Starting the engine…")
            return
        what = MODE_LABELS[job.request.mode]
        if sweep:
            what = f"Run {min(sweep['done'] + 1, sweep['total'])} of {sweep['total']}"
        stage, _, percent = job.stage.partition(" ")
        percent = f"{percent}, " if percent else ""
        self.window.say(f"{what}: {STAGES.get(stage, 'working')}… {percent}{job.elapsed:.0f} s")

    def _job_event(self, event):
        window = self.window
        if event.kind != "state" or event.state not in TERMINAL:
            self.show_progress()
            return
        sweep = self._sweep
        in_sweep = sweep is not None and event.job_id in sweep.get("ids", [event.job_id])
        if in_sweep:
            sweep["done"] += 1
        if event.state == "succeeded":
            window.take_result(event.result)
            if in_sweep:
                sweep["results"][event.job_id] = event.result
            window.say(f"Finished in {event.result.elapsed_seconds:.1f} s")
        elif event.state == "cancelled":
            window.say("Cancelled. Finished results are kept.")
        elif in_sweep:
            sweep["failed"] += 1
        elif not self._explained:
            # “TEM image and diffraction” fails twice for one reason; explain it once.
            self._explained = True
            self.explain(event.error)
        if in_sweep and sweep["done"] == sweep["total"]:
            self._finish_sweep(event)
        window.update_enabled()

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
                    self.window,
                    WorkbenchError(
                        "save_failed",
                        "The sweep finished but could not be saved to that folder.",
                        "The results are still in the list. Use Export to save them elsewhere.",
                    ),
                )
        self.window.say(text)
        if sweep["failed"] and last_event.error is not None:
            self.explain(last_event.error)

    def explain(self, error):
        """Say why a run failed, with buttons for the fixes that apply. Returns the message."""
        window = self.window
        window.say("The simulation did not finish. Your specimen and settings are kept.")
        message = window.message_area.post(error.summary, error.action, key="run")
        finer = re.search(r"at least (\d+) grid points", error.action) if error.code == "detector_too_wide" else None
        if finer and int(finer[1]) <= MAX_GRID:
            points = int(finer[1])
            message.add_button(f"Use {points} grid points", lambda: window.panel.set_grid(points))
        for key in FIXES.get(error.code, ()):
            action = window.view.actions[key]
            message.add_button(action.text().replace("&", ""), action.trigger)
        return message
