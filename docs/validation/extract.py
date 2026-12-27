"""Cut the small data files in ``data/`` out of the original measurements.

    python docs/validation/extract.py FOLDER

FOLDER holds clones of https://github.com/pycroscopy/pyTEMlib and https://github.com/ercius/openNCEM.
Needs RosettaSciIO. The licences are in ``data/README.md``. Values are not scaled: only cut, and for the
gold pattern added up over 4 x 4 pixels.
"""

import json
from pathlib import Path
import sys

import numpy as np

from abtem_ase_workbench.application.measured import load_measured

DATA = Path(__file__).resolve().parent / "data"
GOLD = "pyTEMlib/example_data/GOLD-NP-DIFF.dm3"
SILICON = "openNCEM/ncempy/data/01_Si110_5images.emi"
TITANATE = "openNCEM/ncempy/data/Acquisition_18.emd"
CROP = 384  # pixels, from the top left corner


def about(data):
    record = data.record()
    record["microscope"].pop("microscope")
    return {k: record[k] for k in ("file", "file_sha256", "data_type", "shape", "frames", "calibration", "microscope")}


def main(folder):
    gold = load_measured(folder / GOLD)
    blocks = gold.array.reshape(512, 4, 512, 4).sum(axis=(1, 3), dtype=np.int64)
    np.savez_compressed(
        DATA / "gold_rings_measured.npz", counts=blocks.astype(np.int32), record=json.dumps(about(gold))
    )
    frames = [load_measured(folder / SILICON, frame=i) for i in (0, 1)]
    crops = np.stack([f.array[:CROP, :CROP] for f in frames])
    np.savez_compressed(
        DATA / "openncem" / "silicon_110_measured.npz", frames=crops, record=json.dumps(about(frames[0]))
    )
    titanate = load_measured(folder / TITANATE)
    crop = titanate.array[None, :CROP, :CROP]
    np.savez_compressed(
        DATA / "openncem" / "titanate_001_measured.npz", frames=crop, record=json.dumps(about(titanate))
    )


if __name__ == "__main__":
    (DATA / "openncem").mkdir(parents=True, exist_ok=True)
    main(Path(sys.argv[1]))
