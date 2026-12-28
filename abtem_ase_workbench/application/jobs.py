"""Simulation queue backed by one spawned worker process.

The calculation runs outside the caller's process, so a window stays
responsive, a native crash cannot take it down, and a running calculation can
really be stopped.  The service is poll-driven and single-threaded: call
:meth:`JobService.poll` regularly (the Qt adapter uses a timer) and handle the
events it returns.

    queued -> running -> succeeded | failed | cancelled | interrupted
"""

import logging
import multiprocessing
import os
import sys
import time
import traceback
import uuid
from collections import OrderedDict
from dataclasses import dataclass, field
from typing import Any

from ..core.errors import WorkbenchError, translate_exception
from .processes import OwnGroup, end_with_parent, kill_group

log = logging.getLogger(__name__)
TERMINAL = frozenset({"succeeded", "failed", "cancelled", "interrupted"})


@dataclass
class Job:
    job_id: str
    request: object
    state: str = "queued"
    stage: str = ""
    submitted: float = field(default_factory=time.monotonic)
    began: float | None = None
    ended: float | None = None

    @property
    def elapsed(self):
        if self.began is None:
            return 0.0
        return (self.ended if self.ended is not None else time.monotonic()) - self.began


@dataclass(frozen=True)
class JobEvent:
    """``kind`` is ``state`` or ``stage``. ``result``/``error`` only on terminal states."""

    job_id: str
    kind: str
    state: str
    stage: str = ""
    result: object = None
    error: WorkbenchError | None = None


def _quiet_engine():
    """Turn off abTEM's console progress bars; the window shows the status."""
    from .. import backend

    backend._load_abtem().config.set({"diagnostics.progress_bar": False})


def _worker_main(connection, runner):
    """Worker entry point. Must never import a GUI toolkit."""
    # If the window dies, nobody would stop a calculation that takes hours.
    group = OwnGroup()  # noqa: F841  (its handle must live as long as the process)
    end_with_parent()
    # A windowed Windows build has no console, so these are None and any
    # library that prints would fail in the middle of a calculation.
    for name in ("stdout", "stderr"):
        if getattr(sys, name) is None:
            setattr(sys, name, open(os.devnull, "w", encoding="utf-8"))  # noqa: SIM115  for the life of the process
    if runner is None:
        from ..core.api import run_simulation as runner

        connection.send(("ready",))
        try:  # warm start: pay the engine import before the first Simulate
            _quiet_engine()
        except RuntimeError:
            pass  # reported properly when a run needs it
    else:
        connection.send(("ready",))
    while True:
        try:
            message = connection.recv()
        except (EOFError, OSError, KeyboardInterrupt):
            return
        if message is None:
            return
        job_id, request = message
        try:
            result = runner(request, lambda stage, job=job_id: connection.send(("stage", job, stage)))
            connection.send(("done", job_id, result))
        except BrokenPipeError:
            return  # the window is gone
        except Exception as exc:  # noqa: BLE001  every failure is reported to the window
            connection.send(("failed", job_id, translate_exception(exc), traceback.format_exc()))


class JobService:
    """Runs requests one at a time, in order, with previews superseding previews.

    ``runner`` is a picklable ``runner(request, progress)`` used by tests; by
    default the worker calls :func:`core.api.run_simulation`.
    """

    def __init__(self, runner=None):
        self._runner = runner
        self._context = multiprocessing.get_context("spawn")
        self._process: Any = None
        self._connection: Any = None
        self._ready = self._ready_once = False
        self._queue = OrderedDict()
        self._current = None
        self._jobs = {}
        self._pending_events = []

    # -- public API ---------------------------------------------------------
    def warm_up(self):
        """Start the worker early so the first run does not wait for imports."""
        if self._process is None:
            self._start_worker()

    def submit(self, request):
        if getattr(request, "purpose", "full") == "preview":
            for job_id, job in list(self._queue.items()):
                if getattr(job.request, "purpose", "full") == "preview":
                    self.cancel(job_id)
        job = Job(uuid.uuid4().hex, request)
        self._jobs[job.job_id] = self._queue[job.job_id] = job
        if getattr(request, "purpose", "full") == "full":  # ahead of sweeps and previews
            others = [
                key for key, queued in self._queue.items() if getattr(queued.request, "purpose", "full") != "full"
            ]
            for key in others:
                self._queue.move_to_end(key)
        self._emit(job, "state")
        return job.job_id

    def cancel(self, job_id):
        """Cancel a queued or running job. Returns False if it already ended."""
        job = self._jobs.get(job_id)
        if job is None or job.state in TERMINAL:
            return False
        if self._queue.pop(job_id, None) is None:
            # A result that has already arrived wins over the cancellation.
            self._drain()
            if job.state in TERMINAL:
                return False
            self._stop_worker()
            self._current = None
        self._finish(job, "cancelled")
        return True

    def cancel_all(self):
        for job_id in [*reversed(self._queue), *([self._current.job_id] if self._current else [])]:
            self.cancel(job_id)

    def job(self, job_id):
        return self._jobs[job_id]

    @property
    def current(self):
        return self._current

    @property
    def active_jobs(self):
        return ([self._current] if self._current else []) + list(self._queue.values())

    @property
    def busy(self):
        return bool(self._current or self._queue)

    def poll(self):
        """Advance the queue and return new events, oldest first. Never blocks for long."""
        self._drain()
        if self._process is not None and not self._process.is_alive():
            self._drain()  # messages sent just before exit
            code = self._process.exitcode
            self._stop_worker()
            if self._current is not None:
                log.error("Simulation worker exited with code %s", code)
                job, self._current = self._current, None
                self._finish(
                    job,
                    "interrupted",
                    error=WorkbenchError(
                        "worker_crashed",
                        "The simulation engine stopped unexpectedly.",
                        "Your specimen and settings are kept. If the specimen is large, try a lower "
                        "calculation quality; the computer may have run out of memory.",
                    ),
                )
            elif self._queue and not self._ready_once:
                # Dying during start-up would otherwise respawn forever.
                for job in list(self._queue.values()):
                    self._finish(
                        job,
                        "failed",
                        error=WorkbenchError(
                            "engine_unavailable",
                            "The simulation engine could not start.",
                            "Reinstall Electron Microscopy Workbench, then try again.",
                        ),
                    )
                self._queue.clear()
        if self._current is None and self._queue:
            if self._process is None:
                self._start_worker()
            elif self._ready:  # the worker is blocked in recv(), so send() drains at once
                job_id, job = self._queue.popitem(last=False)
                self._current = job
                job.state, job.began = "running", time.monotonic()
                self._emit(job, "state")
                try:
                    self._connection.send((job_id, job.request))
                except (BrokenPipeError, OSError):
                    pass  # the next poll sees the dead worker
        events, self._pending_events = self._pending_events, []
        return events

    def wait(self, job_id, timeout=300.0, interval=0.01):
        """Block until a job ends (scripts and tests). Returns all events seen."""
        events, deadline = [], time.monotonic() + timeout
        while True:
            events += self.poll()
            if self._jobs[job_id].state in TERMINAL:
                return events + self.poll()
            if time.monotonic() > deadline:
                raise TimeoutError("The job did not finish in time.")
            time.sleep(interval)

    def shutdown(self):
        """Stop everything. Safe to call more than once."""
        self.cancel_all()
        if self._process is not None and self._ready:
            try:  # an idle worker can leave by itself and clean up after itself
                self._connection.send(None)
                self._process.join(1.5)
            except OSError:
                pass
        self._stop_worker()

    # -- internals ----------------------------------------------------------
    def _start_worker(self):
        self._ready = self._ready_once = False
        self._connection, child = self._context.Pipe()
        self._process = self._context.Process(
            target=_worker_main, args=(child, self._runner), daemon=True, name="emw-simulation"
        )
        self._process.start()
        child.close()

    def _stop_worker(self):
        process, self._process = self._process, None
        connection, self._connection = self._connection, None
        self._ready = False
        if connection is not None:
            connection.close()
        if process is not None:
            # An idle or running worker holds nothing that needs an orderly end. Its group is
            # ended even if the worker itself is dead, because what it started may not be.
            if not kill_group(process.pid) and process.is_alive():
                process.kill()
            process.join(5)
            process.close()

    def _drain(self):
        try:
            while self._connection is not None and self._connection.poll():
                message = self._connection.recv()
                if message[0] == "ready":
                    self._ready = self._ready_once = True
                    continue
                kind, job_id, *payload = message
                job = self._current
                if job is None or job.job_id != job_id:
                    continue
                if kind == "stage":
                    job.stage = payload[0]
                    self._emit(job, "stage")
                elif kind == "done":
                    self._current = None
                    self._finish(job, "succeeded", result=payload[0])
                else:
                    error, trace = payload
                    log.error("Simulation %s failed\n%s", job_id, trace)
                    self._current = None
                    self._finish(job, "failed", error=error)
        except (EOFError, OSError):
            pass  # worker death is handled in poll()

    def _finish(self, job, state, **payload):
        job.state, job.ended = state, time.monotonic()
        self._emit(job, "state", **payload)

    def _emit(self, job, kind, **payload):
        self._pending_events.append(JobEvent(job.job_id, kind, job.state, job.stage, **payload))
