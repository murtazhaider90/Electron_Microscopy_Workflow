"""Simulate every structure file of a folder with the same view and settings.

    emw --script examples/scripts/batch_folder.py setup.emw --output results

Set the folder with the environment variable EMW_BATCH, or place this script beside the files.
Save a project first to choose microscope and view, and give that project as the input.
"""
import os
from pathlib import Path

from ase.io import read

from abtem_ase_workbench.core import SpecimenSnapshot, WorkbenchError

folder = Path(os.environ.get("EMW_BATCH", Path(__file__).parent))
files = sorted(p for p in folder.iterdir() if p.suffix.lower() in {".cif", ".xyz", ".extxyz", ".vasp", ".traj"})
print(f"{len(files)} structures in {folder}")
for file in files:
    specimen = SpecimenSnapshot.from_atoms(read(file), source=file.name)
    try:
        result = workbench.simulate(specimen=specimen, label=file.stem)
    except WorkbenchError as problem:                # one bad file does not stop the others
        print(f"{file.name}: {problem.summary}")
        continue
    workbench.add(result)
    print(f"{file.name}: done in {result.elapsed_seconds:.1f} s")
