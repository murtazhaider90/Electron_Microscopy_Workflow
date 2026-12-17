"""Bridge from the poll-driven job service to Qt signals on the GUI thread."""
from PySide6.QtCore import QObject, QTimer, Signal

from ..application.jobs import JobService


class JobsAdapter(QObject):
    event = Signal(object)        # application.jobs.JobEvent
    busy_changed = Signal(bool)

    def __init__(self, service=None, parent=None):
        super().__init__(parent)
        self.service = service or JobService()
        self._busy = False
        self._timer = QTimer(self)
        self._timer.setInterval(40)
        self._timer.timeout.connect(self._poll)

    @property
    def busy(self):
        return self.service.busy

    def warm_up(self):
        self.service.warm_up()

    def submit(self, request):
        job_id = self.service.submit(request)
        self._timer.start()
        self._update_busy()
        return job_id

    def cancel_all(self):
        self.service.cancel_all()
        self._poll()

    def shutdown(self):
        self._timer.stop()
        self.service.shutdown()

    def _poll(self):
        for event in self.service.poll():
            self.event.emit(event)
        self._update_busy()
        if not self.service.busy:
            self._timer.stop()

    def _update_busy(self):
        if self.service.busy != self._busy:
            self._busy = self.service.busy
            self.busy_changed.emit(self._busy)
