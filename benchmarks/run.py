"""Measure start-up, loading, saving, memory and simulation time. Each case runs in its own process.

    python benchmarks/run.py [results.json] [--source FOLDER]

``--source`` measures another checkout with the same Python, to compare versions. Run nothing else
meanwhile. Each time is the median of three runs; memory is the largest resident size of the process.
"""

import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys

SETUP = """
import resource, sys, tempfile, time
from pathlib import Path
import numpy as np
from ase.build import bulk
start = time.perf_counter()
def report(seconds):
    print("RESULT", seconds, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
"""
QT = """
from PySide6.QtCore import QSettings
from emworkbench.desktop import create_application
app = create_application()
from abtem_ase_workbench.gui_qt.main_window import MainWindow
def window():
    w = MainWindow(QSettings(tempfile.mkdtemp() + "/s.ini", QSettings.Format.IniFormat))
    w.resize(1400, 900); w.show(); app.processEvents()
    return w
def close(w):
    w._dirty = False; w.close()
"""
CORE = """
from abtem_ase_workbench.core import *
from abtem_ase_workbench.core.api import run_simulation, validate_request
crystal = SpecimenSnapshot.from_atoms(bulk("Si", cubic=True).repeat((1, 1, 8)))
"""
BIG = """
from abtem_ase_workbench.application.project_store import ProjectState, load_project, save_project
from dataclasses import replace
base = SimulationRequest(crystal, np.eye(3), mode="4dstem")
rng = np.random.default_rng(0)
data = rng.random((40, 40, 128, 128), dtype=np.float32)
picture = rng.random((40, 40))
result = SimulationResult(base, picture, {"display_channel": "a"}, "2026-01-01T00:00:00+00:00", 1.0,
                          (Channel("a", picture, (0.1, 0.1), "Å", "x"),), {"data_4d": data})
path = Path(tempfile.mkdtemp()) / "big.emw"
"""
CASES = {
    "import of the core, without engines": "import abtem_ase_workbench.core; report(time.perf_counter() - start)",
    "window ready": QT + "w = window(); report(time.perf_counter() - start); close(w)",
    "show 50 000 atoms": QT + "w = window(); a = bulk('Au', cubic=True).repeat((25, 25, 20)); t = time.perf_counter()\n"
    "w.view.set_specimen(a, 'x', np.eye(3)); app.processEvents(); report(time.perf_counter() - t); close(w)",
    "turn 50 000 atoms, one frame": QT
    + "w = window(); w.view.set_specimen(bulk('Au', cubic=True).repeat((25, 25, 20)), 'x', np.eye(3)); app.processEvents()\n"
    "from scipy.spatial.transform import Rotation\n"
    "t = time.perf_counter()\n"
    "for n in range(10):\n"
    "    w.view.model.orient(Rotation.from_euler('xyz', [n, 2 * n, 0], degrees=True).as_matrix()); app.processEvents()\n"
    "    w.grab()\n"
    "report((time.perf_counter() - t) / 10); close(w)",
    "check a request": CORE + "r = SimulationRequest(crystal, np.eye(3), mode='stem'); t = time.perf_counter()\n"
    "for _ in range(50): validate_request(r)\n"
    "report((time.perf_counter() - t) / 50)",
    "TEM image, 43 Å silicon, 512 points": CORE
    + "run_simulation(SimulationRequest(crystal, np.eye(3), numerics=NumericalSettings(64))); t = time.perf_counter()\n"
    "run_simulation(SimulationRequest(crystal, np.eye(3), numerics=NumericalSettings(512))); report(time.perf_counter() - t)",
    "STEM, one cell, 256 points": CORE
    + "run_simulation(SimulationRequest(crystal, np.eye(3), numerics=NumericalSettings(64)))\n"
    "r = SimulationRequest(crystal, np.eye(3), mode='stem', numerics=NumericalSettings(256),"
    " scan=ScanSettings(0.5, None, (Detector('a', 0, 10), Detector('b', 30, 80), Detector('c', 80, 120))))\n"
    "t = time.perf_counter(); run_simulation(r); report(time.perf_counter() - t)",
    "save a 100 MB project": CORE + BIG + "t = time.perf_counter(); save_project(ProjectState(base, [result]), path)\n"
    "report(time.perf_counter() - t)",
    "open a 100 MB project": CORE + BIG + "save_project(ProjectState(base, [result]), path); t = time.perf_counter()\n"
    "load_project(path); report(time.perf_counter() - t)",
}


def main():
    arguments = sys.argv[1:]
    source = Path(__file__).resolve().parents[1]
    if "--source" in arguments:
        at = arguments.index("--source")
        source = Path(arguments[at + 1]).resolve()
        del arguments[at : at + 2]
    environment = {**os.environ, "PYTHONPATH": str(source)}
    out = {"python": platform.python_version(), "processor": platform.processor(), "cores": os.cpu_count(), "cases": {}}
    for name, code in CASES.items():
        seconds, memory = [], []
        for _ in range(3):
            done = subprocess.run(
                [sys.executable, "-c", SETUP + code], capture_output=True, text=True, env=environment, cwd=source
            )
            lines = [line for line in done.stdout.splitlines() if line.startswith("RESULT")]
            if not lines:
                print(name, "failed:", done.stderr[-400:])
                break
            seconds.append(float(lines[0].split()[1]))
            memory.append(float(lines[0].split()[2]))
        else:
            out["cases"][name] = {"seconds": statistics.median(seconds), "peak_mb": max(memory)}
            print(f"{name:42s} {statistics.median(seconds):8.3f} s   {max(memory):6.0f} MB", flush=True)
    if arguments:
        Path(arguments[0]).write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
