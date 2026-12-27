"""The one place where the interface catches every kind of exception.

Qt calls our slots from C++. An exception that leaves one is printed and lost, or ends
the program, and file readers and engines raise whatever they like. So every action a
person starts passes through :func:`attempt`: the traceback goes to the log, and the
person reads a plain sentence. Code elsewhere in ``gui_qt`` catches named exceptions only.
"""

from contextlib import contextmanager
import functools
import inspect
import logging

from ..core.errors import WorkbenchError, translate_exception

log = logging.getLogger(__name__)


def friendly_error(exc):
    """The :class:`WorkbenchError` that explains ``exc`` to the person at the screen."""
    if isinstance(exc, OSError) and not isinstance(exc, WorkbenchError):
        return WorkbenchError(
            "file_access",
            "The file could not be read or written.",
            "Check that the folder exists, has free space and allows changes.",
        )
    return translate_exception(exc)


def attempt(function, *args, **kwargs):
    """Call ``function`` and return ``(value, None)``, or ``(None, WorkbenchError)`` if it raised."""
    try:
        return function(*args, **kwargs), None
    except Exception as exc:  # the documented boundary, see above
        level = logging.DEBUG if isinstance(exc, (WorkbenchError, ValueError)) else logging.ERROR
        log.log(level, "%s failed", getattr(function, "__qualname__", function), exc_info=True)
        return None, friendly_error(exc)


@contextmanager
def explained_as(code, summary, action):
    """Turn whatever third-party code raises inside the block into this explanation."""
    try:
        yield
    except WorkbenchError:
        raise
    except Exception as exc:  # ASE's readers and writers raise any type
        raise WorkbenchError(code, summary, action) from exc


def guarded(method):
    """Slot wrapper: a failure becomes a message in the window instead of leaving the slot.

    Surplus signal arguments, such as ``clicked(bool)``, are dropped. The message is
    kept as ``self.error_box``.
    """
    parameters = list(inspect.signature(method).parameters.values())[1:]
    accepted = len([p for p in parameters if p.kind == p.POSITIONAL_OR_KEYWORD])

    @functools.wraps(method)
    def wrapper(self, *args, **kwargs):
        value, error = attempt(method, self, *args[:accepted], **kwargs)
        if error is not None:
            from .messages import show_error

            self.error_box = show_error(self, error)
        return value

    return wrapper
