# 3. Simulations run in a separate process

**Status:** in force since 2.0.

**Context.** A run takes seconds to hours inside compiled code that offers no way to stop. A
thread cannot be stopped from outside, and a crash or lack of memory would take the window and
unsaved work with it.

**Decision.** `application/jobs.py` starts one worker process and sends it one request at a time.
Cancelling ends the process. Requests and results are plain records without handles to the
window, so they can be sent.

**Consequences.** Stopping is immediate and a crash is reported as a failed job. The first run
waits while the worker loads abTEM, and results are copied between processes. Everything in a
request must be picklable. The plugin for ASE's window has no worker and blocks during a run.

**Checked by** `tests/test_application.py`.
