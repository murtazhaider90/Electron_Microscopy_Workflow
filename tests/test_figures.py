"""Publication figures and lossless number files."""

import importlib
import json
import re

import numpy as np
import pytest
from PIL import Image

from abtem_ase_workbench.application import figures
from abtem_ase_workbench.application.figures import FigureStyle, picture_for, save_figure, save_numbers
from abtem_ase_workbench.application.measured import Calibration, MeasuredData, SimulatedData, load_measured
from abtem_ase_workbench.core import WorkbenchError

VALUES = np.linspace(-1.5, 2.5, 60 * 80).reshape(60, 80) + 1e-9  # no symmetry, not exact in 32 bits


def simulated(unit="Å"):
    return SimulatedData(VALUES, Calibration((0.25, 0.25), unit, "from file"), "fraction of the beam", "HAADF")


@pytest.mark.parametrize("suffix", [".png", ".tif", ".pdf", ".svg"])
def test_figure_has_its_size_in_millimetres_and_its_provenance(tmp_path, suffix):
    path = save_figure(picture_for(simulated()), tmp_path / f"a{suffix}", FigureStyle(width_mm=85, dpi=300))
    record = json.loads((tmp_path / f"a{suffix}.json").read_text(encoding="utf-8"))
    assert record["kind"] == "display-normalised picture"
    assert record["display"] == {"black": pytest.approx(-1.5), "white": pytest.approx(2.5), "scale": "linear"}
    assert record["source"]["quantity"] == "fraction of the beam"
    if suffix in (".png", ".tif"):
        with Image.open(path) as image:
            assert image.width == pytest.approx(85 / 25.4 * 300, abs=1)
            assert image.info["dpi"][0] == pytest.approx(300, abs=0.5)
            text = image.info["Description"] if suffix == ".png" else image.tag_v2[270]
        assert json.loads(text)["display"]["white"] == pytest.approx(2.5)
    else:
        content = path.read_bytes().decode("latin-1")
        if suffix == ".svg":
            assert float(re.search(r'width="([\d.]+)pt"', content)[1]) == pytest.approx(85 / 25.4 * 72, abs=0.01)
            assert re.search(r">\s*5 Å\s*<", path.read_text(encoding="utf-8"))  # the scale bar label is text
            assert "fraction of the beam" in content
        else:
            box = [float(v) for v in re.search(r"/MediaBox \[([^\]]*)\]", content)[1].split()]
            assert box[2] == pytest.approx(85 / 25.4 * 72, abs=0.01)
            assert "/Type0" in content or "/TrueType" in content or "/Type42" in content  # embedded fonts, not paths


def test_scale_bar_has_the_stated_length(tmp_path):
    flat = SimulatedData(np.zeros((60, 80)), Calibration((0.25, 0.25), "Å", "from file"), "q")
    picture = picture_for(flat, 0, 1)
    style = FigureStyle(width_mm=100, dpi=600, colour_bar=False, scale_bar_length=5.0)
    with Image.open(save_figure(picture, tmp_path / "a.png", style)) as image:
        pixels = np.asarray(image.convert("L"), int)
    # The bar lies 4 % above the lower edge: count the white pixels of its middle row inside the picture.
    margin = round(1.0 / 100 * pixels.shape[1])
    inner = pixels[margin:-margin, margin:-margin]
    row = inner[round(inner.shape[0] * (1 - 0.04) - 0.006 * inner.shape[1])]
    assert np.count_nonzero(row > 128) / inner.shape[1] * 20.0 == pytest.approx(5.0, abs=0.06)


def test_figure_problems_are_explained(tmp_path):
    picture = picture_for(simulated())
    with pytest.raises(WorkbenchError, match="cannot be saved"):
        save_figure(picture, tmp_path / "a.gif")
    with pytest.raises(WorkbenchError, match="longer than the picture"):
        save_figure(picture, tmp_path / "a.png", FigureStyle(dpi=100, scale_bar_length=500))
    with pytest.raises(WorkbenchError, match="mm"):
        save_figure(picture, tmp_path / "a.png", FigureStyle(width_mm=5))


def test_npz_is_lossless_and_complete(tmp_path):
    raw = MeasuredData(np.arange(6, dtype="u2").reshape(2, 3), path="a.dm3", file_sha256="ab")
    done = raw.process().crop(0, 1, 2, 2)
    with np.load(save_numbers(done, tmp_path / "a.npz")) as stored:
        assert np.array_equal(stored["data"], done.array) and stored["data"].dtype == np.float64
        record = json.loads(str(stored["record"]))
    assert record["steps"][0]["name"] == "crop" and record["source"]["file_sha256"] == "ab"
    with np.load(save_numbers(raw, tmp_path / "b.npz")) as stored:
        assert stored["data"].dtype == np.uint16
    with np.load(save_numbers(simulated(), tmp_path / "c.npz")) as stored:
        assert np.array_equal(stored["data"], VALUES)


def test_tiff_keeps_32_bits_and_calibration(tmp_path):
    back = load_measured(save_numbers(simulated("1/Å"), tmp_path / "a.tif"))
    assert np.array_equal(back.array, VALUES.astype("f4"))
    assert back.calibration.pixel == pytest.approx((0.25, 0.25))
    assert back.calibration.unit == "1/Å"


def test_zarr_layout(tmp_path):
    import zarr  # a dependency of abTEM

    root = zarr.open_group(str(save_numbers(simulated(), tmp_path / "a.zspy")), mode="r")
    signal = root["Experiments/HAADF"]
    assert np.array_equal(signal["data"][:], VALUES)
    assert dict(signal["axis-1"].attrs)["scale"] == 0.25
    assert json.loads(signal["original_metadata"].attrs["provenance_json"])["quantity"] == "fraction of the beam"


@pytest.mark.parametrize("kind", ["hspy", "zspy"])
def test_hyperspy_files_open_in_rosettasciio(tmp_path, kind):
    pytest.importorskip("h5py")
    pytest.importorskip("rsciio")
    uneven = SimulatedData(VALUES, Calibration((0.25, 0.5), "Å", "from file"), "counts", "HAADF")
    path = save_numbers(uneven, tmp_path / f"a.{kind}")
    try:
        plugin = importlib.import_module(f"rsciio.{kind}")
    except ImportError as exc:  # RosettaSciIO 0.16 cannot read any .zspy with Zarr 3.2 and later
        assert kind == "zspy" and "zarr" in str(exc)  # noqa: PT017
        return  # test_zarr_layout has compared the content
    signal = plugin.file_reader(str(path))[0]
    assert np.array_equal(signal["data"], VALUES)
    assert [(a["name"], a["scale"], a["units"]) for a in signal["axes"]] == [("y", 0.5, "Å"), ("x", 0.25, "Å")]
    assert signal["metadata"]["General"]["title"] == "HAADF"
    if kind == "hspy":
        assert load_measured(path).calibration.pixel == (0.25, 0.5)


def test_missing_package_and_display_values(tmp_path, monkeypatch):
    def missing(name):
        raise ImportError(name)

    monkeypatch.setattr(figures.importlib, "import_module", missing)
    with pytest.raises(WorkbenchError, match="h5py") as caught:
        save_numbers(simulated(), tmp_path / "a.hspy")
    assert "pip install h5py" in caught.value.action
    with pytest.raises(WorkbenchError, match="brightness, not data"):
        save_numbers(picture_for(simulated()), tmp_path / "a.npz")
