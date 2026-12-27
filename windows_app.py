"""Frozen entry point. From source, run ``emw`` or ``python -m emworkbench.desktop``."""

import multiprocessing
import os
import sys

# A windowed executable has no console, so progress bars and warnings in the
# simulation worker would otherwise be written to None. The application itself
# sends such output to its crash log (emworkbench.runtime).
if "--multiprocessing-fork" in sys.argv:
    if sys.stdout is None:
        sys.stdout = open(os.devnull, "w", encoding="utf-8")
    if sys.stderr is None:
        sys.stderr = open(os.devnull, "w", encoding="utf-8")

if __name__ == "__main__":
    multiprocessing.freeze_support()
    from emworkbench.desktop import main

    raise SystemExit(main())
