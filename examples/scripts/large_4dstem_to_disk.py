"""Native abTEM: a 4D-STEM data set too large for the window, written to disk while it is calculated.

The window keeps at most 1 GB of raw data. abTEM writes Zarr files of any size.
Open the result with: abtem.from_zarr("scan.zarr"), or with the zarr package.
"""

import abtem

from abtem_ase_workbench.core import ProbeSettings
from abtem_ase_workbench.core.engine import scan_region, scan_step

setup = request.with_changes(mode="4dstem", probe=ProbeSettings(semiangle_mrad=20))
run = workbench.native(setup)
start, end = scan_region(setup, run)
scan = abtem.GridScan(start=tuple(start), end=tuple(end), sampling=scan_step(setup), endpoint=False)
patterns = run.wave.scan(run.potential, scan=scan, detectors=abtem.PixelatedDetector(max_angle=40))
target = workbench.folder / "scan.zarr"
patterns.to_zarr(str(target))
print("saved", target, patterns.shape)
