"""Write the example projects of an old version. Run it with that version's source, never with the current one:

    git archive cfabc67 | tar -x -C /tmp/v2.0      (2.0.0; 152041f is 2.1.0)
    PYTHONPATH=/tmp/v2.0 python make_old_projects.py FOLDER

The files next to this script were made that way with ASE 3.30.0 and abTEM 1.1.0. ``expected.json``
holds digests and values taken from the objects in memory before they were saved, so the test
compares a file with what the old version knew, not with what the current version reads.
"""

import hashlib
import json
from pathlib import Path
import sys

from ase import Atoms
from ase.build import bulk
from ase.constraints import FixAtoms
from ase.utils import rotate
import numpy as np

import abtem_ase_workbench
from abtem_ase_workbench.application.project_store import ProjectState, save_project, save_request
from abtem_ase_workbench.core import NumericalSettings, SimulationRequest, SpecimenSnapshot
from abtem_ase_workbench.core.api import preset_settings, run_simulation
from abtem_ase_workbench.core.specimen_tools import fit_tilt_safe_box


def digest(array):
    array = np.asarray(array)
    return [list(array.shape), array.dtype.str, hashlib.sha256(array.tobytes()).hexdigest()]


def main(folder):
    version = abtem_ase_workbench.__version__
    atoms = Atoms("AuCuSiC", positions=[[0, 0, 0], [2.7, 0.6, 1.1], [-1.4, 2.9, 0.4], [0.7, -2.1, 2.6]])
    atoms = fit_tilt_safe_box(atoms, 4.0)
    atoms.set_array("site_id", np.arange(4))
    atoms.set_constraint(FixAtoms([1]))
    axes = rotate("31x,-17y,63z")
    tem = SimulationRequest(
        SpecimenSnapshot.from_atoms(atoms, source="asymmetric particle"),
        axes,
        microscope=preset_settings("lv80"),
        numerics=NumericalSettings(64),
        label="Größe ü",
    )
    requests = [tem, tem.with_changes(mode="diffraction")]
    if not version.startswith("2.0"):
        from abtem_ase_workbench.core import ProbeSettings, ScanSettings

        crystal = SpecimenSnapshot.from_atoms(bulk("Si", cubic=True), source="silicon")
        scan = ScanSettings(step_angstrom=1.4, max_angle_mrad=30)
        requests.append(
            tem.with_changes(
                specimen=crystal,
                view_axes=np.eye(3),
                mode="4dstem",
                probe=ProbeSettings(semiangle_mrad=15, minimum_box_angstrom=5),
                scan=scan,
            )
        )
    results = [run_simulation(request) for request in requests]
    ui = {"mode": "tem", "results": {}}
    save_project(ProjectState(tem, results, ui), folder / f"v{version}.emw")
    save_request(tem, folder / f"v{version}.emwrun")
    record = {
        "axes": axes.tolist(),
        "checksum": tem.specimen.checksum,
        "ui": ui,
        "results": [
            {
                "request": result.request.to_dict(),
                "image": digest(result.image),
                "metadata": json.loads(json.dumps(result.metadata)),
                "channels": {c.name: digest(c.array) for c in getattr(result, "channels", ())},
                "arrays": {name: digest(a) for name, a in getattr(result, "arrays", {}).items()},
            }
            for result in results
        ],
    }
    target = folder / "expected.json"
    known = json.loads(target.read_text(encoding="utf-8")) if target.exists() else {}
    known[version] = record
    target.write_text(json.dumps(known, indent=1, sort_keys=True), encoding="utf-8")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
