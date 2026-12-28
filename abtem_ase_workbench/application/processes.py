"""Make sure that helper processes, and whatever they start, end with the program.

This is housekeeping, not a sandbox: a helper has all the rights of the person
who runs the workbench.
"""

import logging
import multiprocessing
import os
import signal
import sys
import threading
import time
from multiprocessing.connection import wait
from typing import Any

log = logging.getLogger(__name__)
_JOB_LIMITS, _KILL_ON_CLOSE = 9, 0x2000  # JobObjectExtendedLimitInformation, ..._LIMIT_KILL_ON_JOB_CLOSE
_SYNCHRONIZE, _FOREVER = 0x100000, 0xFFFFFFFF


class _WindowsJob:
    """A job object that holds this process.

    Windows ends every member when the last handle closes, which happens however this process ends.
    """

    def __init__(self):
        import ctypes as ctypes_module
        from ctypes import wintypes

        ctypes: Any = ctypes_module  # its Windows functions are unknown to type checkers elsewhere

        class Limits(ctypes.Structure):  # JOBOBJECT_EXTENDED_LIMIT_INFORMATION
            _fields_ = [  # noqa: RUF012  the name and form are given by ctypes
                ("PerProcessUserTimeLimit", ctypes.c_int64),
                ("PerJobUserTimeLimit", ctypes.c_int64),
                ("LimitFlags", wintypes.DWORD),
                ("MinimumWorkingSetSize", ctypes.c_size_t),
                ("MaximumWorkingSetSize", ctypes.c_size_t),
                ("ActiveProcessLimit", wintypes.DWORD),
                ("Affinity", ctypes.c_size_t),
                ("PriorityClass", wintypes.DWORD),
                ("SchedulingClass", wintypes.DWORD),
                ("IoCounters", ctypes.c_uint64 * 6),
                ("ProcessMemoryLimit", ctypes.c_size_t),
                ("JobMemoryLimit", ctypes.c_size_t),
                ("PeakProcessMemoryUsed", ctypes.c_size_t),
                ("PeakJobMemoryUsed", ctypes.c_size_t),
            ]

        self._limits = Limits
        self._ctypes = ctypes
        self._kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        self._kernel.CreateJobObjectW.restype = wintypes.HANDLE
        self._kernel.CreateJobObjectW.argtypes = [ctypes.c_void_p, wintypes.LPCWSTR]
        self._kernel.SetInformationJobObject.argtypes = [
            wintypes.HANDLE,
            ctypes.c_int,
            ctypes.c_void_p,
            wintypes.DWORD,
        ]
        self._kernel.AssignProcessToJobObject.argtypes = [wintypes.HANDLE, wintypes.HANDLE]
        self._kernel.GetCurrentProcess.restype = wintypes.HANDLE
        self._handle = self._kernel.CreateJobObjectW(None, None)
        self._set(_KILL_ON_CLOSE)
        if not self._kernel.AssignProcessToJobObject(self._handle, self._kernel.GetCurrentProcess()):
            raise ctypes.WinError(ctypes.get_last_error())

    def _set(self, flags):
        limits = self._limits(LimitFlags=flags)
        size = self._ctypes.sizeof(limits)
        if not self._kernel.SetInformationJobObject(self._handle, _JOB_LIMITS, self._ctypes.byref(limits), size):
            raise self._ctypes.WinError(self._ctypes.get_last_error())

    def release(self):
        self._set(0)


class OwnGroup:
    """Call in a helper process: what it starts can then be ended together with it."""

    def __init__(self):
        self._job = None
        try:
            if sys.platform == "win32":
                self._job = _WindowsJob()
            elif os.getpgrp() != os.getpid():
                os.setpgid(0, 0)
        except OSError:
            log.warning("Processes started from here may outlive it", exc_info=True)

    def release(self):
        """Let programs that were started on purpose outlive a normal end."""
        if self._job is not None:
            self._job.release()


def kill_group(pid):
    """End a helper that made its :class:`OwnGroup`, with everything it started. For a child of this process.

    On Windows the job object does the second part. Returns False if the process had no group (yet).
    """
    if sys.platform == "win32":
        return False
    try:
        if os.getpgid(pid) != pid:
            return False
        os.killpg(pid, signal.SIGKILL)
        return True
    except (ProcessLookupError, PermissionError):
        return False


def _wait_for_parent():
    parent = multiprocessing.parent_process()
    if parent is not None:
        wait([parent.sentinel])
    elif sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        kernel = ctypes.WinDLL("kernel32")
        kernel.OpenProcess.restype = wintypes.HANDLE
        kernel.WaitForSingleObject.argtypes = [wintypes.HANDLE, wintypes.DWORD]
        handle = kernel.OpenProcess(_SYNCHRONIZE, False, os.getppid())
        if not handle:  # already gone, or not ours to watch
            return False
        kernel.WaitForSingleObject(handle, _FOREVER)
    else:
        pid = os.getppid()
        while os.getppid() == pid:
            time.sleep(1)
    return True


def end_with_parent():
    """Call in a helper process: it ends at once, even in a long calculation, when its parent is gone."""

    def watch():
        if _wait_for_parent() and not kill_group(os.getpid()):
            os._exit(1)

    threading.Thread(target=watch, name="parent-watch", daemon=True).start()
