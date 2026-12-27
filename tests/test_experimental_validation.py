"""Agreement with measured data, held at the level that docs/validation/README.md reports.

The measurements and the simulations are stored, so nothing is downloaded and the engine is not run here.
The limits are not targets: they are the documented results with a margin for rounding, so that a change of
the comparison code, for better or worse, is noticed. ``docs/validation/simulate.py`` repeats the simulations.
"""

import importlib.util
import re
from pathlib import Path

import pytest

from abtem_ase_workbench.application.measured import Calibration, MeasuredData, SimulatedData

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "docs" / "validation"

spec = importlib.util.spec_from_file_location("validation_compare", FOLDER / "compare.py")
compare = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compare)


@pytest.fixture(scope="module")
def rings():
    return compare.rings()[0]


@pytest.fixture(scope="module")
def silicon():
    return compare.lattice_image("silicon")


@pytest.mark.slow
def test_tutorial_for_experimentalists(silicon):
    text = (ROOT / "docs" / "EXPERIMENTALISTS.md").read_text(encoding="utf-8")
    code = re.search(r"<!-- tested: silicon -->\n```python\n(.*?)```", text, re.DOTALL)[1]
    item = next(i for i in compare.simulations("silicon") if i["key"] == "image_0")
    pixel = compare.NOMINAL_PIXEL["silicon"]
    names = {
        "raw": MeasuredData(compare.frames_of("silicon")[0], Calibration((pixel, pixel), "Å", "from file")),
        "simulation": SimulatedData(item["image"], Calibration(tuple(item["pixel_angstrom"]), "Å"), "fraction"),
    }
    exec(code, names)
    numbers, drawn = silicon
    assert names["numbers"].ncc == pytest.approx(numbers["ncc"], abs=0.02)
    # Found without the help of Fourier peaks, but the same lattice.
    found = numbers["pixel_along_right_angstrom"], numbers["pixel_along_up_angstrom"]
    assert names["match"].pixel_angstrom == pytest.approx(found, rel=2e-3)


@pytest.mark.slow
def test_ring_positions_and_their_limited_power_to_identify_the_element(rings):
    deviations = [abs(v) for v in rings["position_deviation"].values()]
    assert max(deviations) < 0.006
    gold, aluminium = rings["diffsims_gold"]["r_factor"], rings["diffsims_aluminium"]["r_factor"]
    assert rings["candidates"]["gold"]["r_factor"] == pytest.approx(0.198, abs=0.01)
    assert rings["diffsims_gold"]["r_factor_against_this_program"] < 0.06
    # Stated in the text: intensities do not tell the two metals apart. If they ever do, the text is wrong.
    assert abs(gold - aluminium) < 0.03


@pytest.mark.slow
def test_silicon_image(silicon):
    numbers, drawn = silicon
    assert numbers["ncc"] == pytest.approx(0.782, abs=0.005)
    assert numbers["ncc_corrected_for_noise"] == pytest.approx(0.95, abs=0.015)
    assert numbers["ncc_half_cell_right"] < -0.4
    assert numbers["cell_ncc"] > 0.975
    measured = compare.extrema("silicon", drawn["cell"], drawn["size"])["dumbbell_angstrom"]
    simulated = compare.extrema("silicon", drawn["cell_model"], drawn["size"])["dumbbell_angstrom"]
    assert (measured, simulated) == pytest.approx((1.28, 1.36), abs=0.02)


@pytest.mark.slow
def test_titanate_image_and_its_known_disagreement():
    numbers, drawn = compare.lattice_image("strontium_titanate")
    assert numbers["ncc"] == pytest.approx(0.504, abs=0.01)
    assert numbers["ncc_half_cell_right"] < 0 and numbers["ncc_half_cell_both"] < numbers["ncc"] - 0.1
    assert numbers["cell_ncc"] > 0.94
    ratio = compare.extrema("strontium_titanate", drawn["cell"], drawn["size"])["titanium_over_strontium"]
    model = compare.extrema("strontium_titanate", drawn["cell_model"], drawn["size"])["titanium_over_strontium"]
    assert (ratio, model) == pytest.approx((0.77, 0.47), abs=0.03)
