"""Import of measured data: values, data types, calibration, limits and the processing history."""

import builtins
import json
import struct
from pathlib import Path

import numpy as np
import pytest
from PIL import Image, TiffImagePlugin

from abtem_ase_workbench.application import measured
from abtem_ase_workbench.application.measured import (
    Calibration,
    MeasuredData,
    SimulatedData,
    calibration_from_unit,
    display_picture,
    load_measured,
)
from abtem_ase_workbench.core import WorkbenchError

VALUES = np.arange(12).reshape(3, 4)  # asymmetric: rows, columns and direction all differ


def save_tiff(path, array, tags=None, **options):
    Image.fromarray(array).save(path, tiffinfo=tags or {}, **options)
    return path


@pytest.mark.parametrize("dtype", ["u1", "u2", "i4", "f4"])
def test_tiff_keeps_values_type_and_orientation(tmp_path, dtype):
    data = load_measured(save_tiff(tmp_path / "a.tif", VALUES.astype(dtype)))
    assert data.array.dtype == np.dtype(dtype)
    assert np.array_equal(data.array, VALUES)
    assert data.calibration == Calibration()
    assert len(data.file_sha256) == 64
    with pytest.raises(ValueError):
        data.array[0, 0] = 5


@pytest.mark.parametrize(
    "dtype, sample_format, values",
    [("<u4", 1, [[0, 2**31, 2**32 - 1], [5, 6, 7]]), ("<i2", 2, [[-32768, 0, 32767], [-1, 2, 3]])],
)
def test_tiff_integer_types_that_pillow_widens(tmp_path, dtype, sample_format, values):
    array = np.array(values, dtype)
    entries = [(256, 4, 1, 3), (257, 4, 1, 2), (258, 3, 1, array.itemsize * 8), (259, 3, 1, 1), (262, 3, 1, 1)]
    entries += [(273, 4, 1, 200), (277, 3, 1, 1), (278, 4, 1, 2), (279, 4, 1, array.nbytes), (339, 3, 1, sample_format)]
    directory = struct.pack("<H", len(entries)) + b"".join(struct.pack("<HHII", *e) for e in entries) + bytes(4)
    path = tmp_path / "a.tif"
    path.write_bytes((b"II*\0" + struct.pack("<I", 8) + directory).ljust(200, b"\0") + array.tobytes())
    data = load_measured(path)
    assert data.array.dtype == np.dtype(dtype)
    assert np.array_equal(data.array, array)


def test_imagej_calibration(tmp_path):
    info = TiffImagePlugin.ImageFileDirectory_v2()
    info[270] = "ImageJ=1.53t\nunit=nm\n"
    info[282], info[283] = 50.0, 25.0  # pixels per nm: 0.02 nm wide, 0.04 nm high
    data = load_measured(save_tiff(tmp_path / "a.tif", VALUES.astype("f4"), info))
    assert data.calibration.pixel == pytest.approx((0.2, 0.4))
    assert (data.calibration.unit, data.calibration.source) == ("Å", "from file")


def test_our_own_export_is_read_back_in_reciprocal_units(tmp_path):
    info = TiffImagePlugin.ImageFileDirectory_v2()
    info[270] = "ImageJ=1.53\nunit=1/Angstrom\n"
    info[282] = info[283] = 40.0
    data = load_measured(save_tiff(tmp_path / "a.tif", VALUES.astype("f4"), info))
    assert data.calibration.pixel == pytest.approx((0.025, 0.025))
    assert data.calibration.unit == "1/Å"


def test_fei_metadata(tmp_path):
    info = TiffImagePlugin.ImageFileDirectory_v2()
    info[34682] = "[Beam]\r\nHV=200000\r\n[Scan]\r\nPixelWidth=1.5e-11\r\nPixelHeight=1.5e-11\r\n"
    info.tagtype[34682] = 2
    data = load_measured(save_tiff(tmp_path / "a.tif", VALUES.astype("u2"), info))
    assert data.calibration.pixel == pytest.approx((0.15, 0.15))
    assert data.microscope.voltage_kv == 200


def test_printer_resolution_is_not_a_magnification(tmp_path):
    data = load_measured(save_tiff(tmp_path / "a.tif", VALUES.astype("u1"), dpi=(300, 300)))
    assert not data.calibration.known


@pytest.mark.parametrize(
    "scale, unit, voltage, expected",
    [
        ((0.02, 0.01), "nm", None, ((0.1, 0.2), "Å")),
        ((2e-11, 2e-11), "m", None, ((0.2, 0.2), "Å")),
        ((5, 5), "1/nm", None, ((0.5, 0.5), "1/Å")),
        ((5, 5), "nm^-1", None, ((0.5, 0.5), "1/Å")),
        ((0.1, 0.1), "n_m", None, ((1, 1), "Å")),
        ((0.02, 0.02), "µm", None, ((200, 200), "Å")),
        ((1, 1), "mrad", 200, ((1e-3 / 0.0250793, 1e-3 / 0.0250793), "1/Å")),
        ((1, 1), "mrad", None, None),
        ((8.9e6, 8.9e6), "m", None, None),
        ((0, 0), "nm", None, None),
        ((np.nan, 1), "nm", None, None),
        ((1, 1), "furlong", None, None),
        ((1, 1), "", None, None),
    ],
)
def test_units(scale, unit, voltage, expected):
    found = calibration_from_unit(scale, unit, voltage)
    if expected is None:
        assert found is None
    else:
        assert found.unit == expected[1]
        assert found.pixel == pytest.approx(expected[0], rel=1e-5)


def test_npy_stack(tmp_path):
    stack = np.arange(24, dtype=">i2").reshape(2, 3, 4)
    np.save(tmp_path / "a.npy", stack)
    first = load_measured(tmp_path / "a.npy")
    assert (first.frames, first.frame) == (2, 0)
    assert "Only the first of 2 images in the file is used." in first.notes
    second = load_measured(tmp_path / "a.npy", frame=1)
    assert np.array_equal(second.array, stack[1])
    assert second.array.dtype == np.dtype("i2")
    assert second.notes == ()
    with pytest.raises(WorkbenchError, match="has 2 images"):
        load_measured(tmp_path / "a.npy", frame=2)


def test_pickled_and_complex_arrays_are_refused(tmp_path):
    np.save(tmp_path / "object.npy", np.array([[{}, 1], [2, 3]], dtype=object), allow_pickle=True)
    np.save(tmp_path / "complex.npy", np.ones((3, 3), complex))
    for name in ("object", "complex"):
        with pytest.raises(WorkbenchError):
            load_measured(tmp_path / f"{name}.npy")


def test_size_is_checked_before_loading(tmp_path, monkeypatch):
    # A header that promises 80 GB, as in a decompression bomb, must fail without allocating.
    header = b"{'descr': '<f8', 'fortran_order': False, 'shape': (100000, 100000), }".ljust(117) + b"\n"
    (tmp_path / "bomb.npy").write_bytes(b"\x93NUMPY\x01\x00" + struct.pack("<H", len(header)) + header)
    with pytest.raises(WorkbenchError):
        load_measured(tmp_path / "bomb.npy")
    np.save(tmp_path / "a.npy", np.zeros((40, 40)))
    save_tiff(tmp_path / "a.tif", np.zeros((40, 40), "f4"))
    for name in ("a.npy", "a.tif"):
        with pytest.raises(WorkbenchError) as caught:
            load_measured(tmp_path / name, max_image_bytes=1000)
        assert caught.value.code == "image_too_large"
    monkeypatch.setattr(measured, "MAX_FILE_BYTES", 10)
    with pytest.raises(WorkbenchError, match="too large"):
        load_measured(tmp_path / "a.npy")


@pytest.mark.parametrize("name", ["a.tif", "a.npy", "a.png", "a.jpg"])
@pytest.mark.parametrize("content", [b"", b"II*\0", bytes(range(256))])
def test_damaged_files_are_explained(tmp_path, name, content):
    (tmp_path / name).write_bytes(content)
    with pytest.raises(WorkbenchError):
        load_measured(tmp_path / name)


def test_missing_and_unknown_files(tmp_path):
    with pytest.raises(WorkbenchError, match="does not exist"):
        load_measured(tmp_path / "none.tif")
    with pytest.raises(WorkbenchError, match="not a supported"):
        load_measured(tmp_path / "a.docx")


def test_invalid_pixels_stay_and_are_reported(tmp_path):
    array = VALUES.astype("f4")
    array[1, 2] = np.nan
    data = load_measured(save_tiff(tmp_path / "a.tif", array))
    assert np.isnan(data.array[1, 2])
    assert any("1 pixels have no valid value" in note for note in data.notes)


def test_missing_microscopy_package_is_explained(tmp_path, monkeypatch):
    (tmp_path / "a.dm3").write_bytes(b"x")
    original = builtins.__import__
    real = measured.importlib.import_module

    def without(name, *args, **kwargs):
        if name.startswith("rsciio"):
            raise ImportError(name)
        return real(name, *args, **kwargs)

    monkeypatch.setattr(measured.importlib, "import_module", without)
    with pytest.raises(WorkbenchError) as caught:
        load_measured(tmp_path / "a.dm3")
    assert caught.value.code == "microscopy_package_missing"
    assert "pip install" in caught.value.action
    assert builtins.__import__ is original


def write_mrc(path, stack, pixel):
    """MRC2014 header by hand; row 0 of the file is the first one stored."""
    header = bytearray(1024)
    depth, rows, columns = stack.shape
    struct.pack_into("<10i", header, 0, columns, rows, depth, 2, 0, 0, 0, columns, rows, depth)
    struct.pack_into("<6f", header, 40, columns * pixel, rows * pixel, depth * pixel, 90, 90, 90)
    struct.pack_into("<3i", header, 64, 1, 2, 3)
    header[208:212], header[212:216] = b"MAP ", b"\x44\x44\0\0"
    path.write_bytes(bytes(header) + stack.astype("<f4").tobytes())


def test_mrc_through_rosettasciio(tmp_path):
    pytest.importorskip("rsciio.mrc", exc_type=ImportError)
    stack = np.arange(24.0).reshape(2, 3, 4)
    write_mrc(tmp_path / "a.mrc", stack, 1.7)
    data = load_measured(tmp_path / "a.mrc", frame=1)
    assert np.array_equal(data.array, stack[1])
    assert data.calibration.pixel == pytest.approx((1.7, 1.7))
    assert data.frames == 2
    with pytest.raises(WorkbenchError, match="too large"):
        load_measured(tmp_path / "a.mrc", max_image_bytes=50)
    (tmp_path / "b.mrc").write_bytes(b"broken")
    with pytest.raises(WorkbenchError):
        load_measured(tmp_path / "b.mrc")


def test_history_lists_every_step_and_nothing_changes_the_source():
    raw = MeasuredData(np.arange(48, dtype="u2").reshape(6, 8), Calibration((0.5, 0.5), "Å", "entered"), path="x.tif")
    done = raw.process().crop(1, 2, 4, 6).bin(2)
    assert np.array_equal(done.array[0], [(10 + 11 + 18 + 19) / 4, (12 + 13 + 20 + 21) / 4, (14 + 15 + 22 + 23) / 4])
    assert done.calibration.pixel == (1.0, 1.0)
    lines = done.history().splitlines()
    assert lines[0].startswith("0. x.tif, frame 0, uint16")
    assert lines[1:] == ["1. crop(row=1, column=2, rows=4, columns=6)", "2. bin(factor=2)"]
    assert raw.array.dtype == np.dtype("u2") and raw.array[0, 1] == 1
    record = json.loads(json.dumps(done.record(), allow_nan=False))
    assert [s["name"] for s in record["steps"]] == ["crop", "bin"]
    assert record["source"]["kind"] == "raw measured data"
    with pytest.raises(WorkbenchError):
        raw.process().crop(0, 0, 7, 8)


def test_the_four_kinds_of_data_say_what_they_are():
    raw = MeasuredData(VALUES)
    simulated = SimulatedData(VALUES / 1e3, Calibration((0.1, 0.1), "Å", "from file"), "fraction of the beam")
    picture = display_picture(simulated, 0.001, 0.005)
    kinds = [item.record()["kind"] for item in (raw, raw.process(), simulated, picture)]
    assert kinds == [
        "raw measured data",
        "processed measured data",
        "raw simulation output",
        "display-normalised picture",
    ]
    assert picture.array[0, 0] == 0 and picture.array[-1, -1] == 1 and picture.array[0, 3] == pytest.approx(0.5)
    with pytest.raises(WorkbenchError):
        display_picture(raw, 0, 5, "logarithmic")


def test_bridge_to_the_comparison_window():
    image = MeasuredData(VALUES, Calibration((0.2, 0.2), "Å", "from file")).to_experiment_image()
    assert image.pixel_nm == pytest.approx(0.02)
    pattern = MeasuredData(VALUES, Calibration((0.02, 0.02), "1/Å", "measured")).to_experiment_image()
    assert pattern.pixel_nm == pytest.approx(0.2)  # 1/nm
    uneven = MeasuredData(VALUES, Calibration((0.2, 0.3), "Å", "from file")).to_experiment_image()
    assert uneven.pixel_nm is None and "not square" in uneven.notes[-1]


@pytest.mark.skipif(not Path("/proc/self/fd").is_dir(), reason="needs Linux")
def test_a_read_file_is_not_kept_open(tmp_path):
    """On Windows an open file cannot be moved, replaced or deleted."""
    pytest.importorskip("rsciio.hspy")
    from abtem_ase_workbench.application.figures import save_numbers

    data = SimulatedData(np.arange(72.0).reshape(8, 9), Calibration((0.1, 0.1), "Å", "from file"), "counts")
    path = save_numbers(data, tmp_path / "a.hspy")
    assert np.array_equal(load_measured(path).array, data.array)
    links = [link for link in Path("/proc/self/fd").iterdir() if link.is_symlink()]
    assert str(path) not in [str(link.readlink()) for link in links]
