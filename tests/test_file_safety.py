"""Files from strangers and files from earlier versions: refused with a reason, or opened exactly."""

import gzip
import hashlib
import io
import json
import os
import subprocess
import sys
import tempfile
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra import numpy as hnp

from abtem_ase_workbench.application import project_store as store
from abtem_ase_workbench.application.experiment import load_comparison_record
from abtem_ase_workbench.application.structure_files import FORMATS, read_structures
from abtem_ase_workbench.core import (
    SimulationRequest,
    SimulationResult,
    SpecimenSnapshot,
    ThermalSettings,
    WorkbenchError,
)

HERE = Path(__file__).parent
OLD = HERE / "reference_data" / "projects"
EXPECTED = json.loads((OLD / "expected.json").read_text(encoding="utf-8"))
GB = 1024**3


def request():
    return SimulationRequest(SpecimenSnapshot.from_atoms(bulk("Si", cubic=True), source="silicon"), np.eye(3))


def project(folder, arrays=None, metadata=None, name="p.emw"):
    result = SimulationResult(request(), np.ones((3, 4)), metadata or {}, "t", 1.0, arrays=arrays or {})
    return store.save_project(store.ProjectState(request(), [result]), folder / name)


def rewrite(path, changes=(), compression=zipfile.ZIP_DEFLATED, extra=()):
    """A copy with ``changes[name](bytes)`` applied and ``extra`` (name, bytes) entries added."""
    target = path.with_name("changed.emw")
    with warnings.catch_warnings(), zipfile.ZipFile(path) as source, zipfile.ZipFile(target, "w", compression) as out:
        warnings.simplefilter("ignore")  # duplicate names are the point of one test
        for name in source.namelist():
            data = source.read(name)
            out.writestr(name, dict(changes)[name](data) if name in dict(changes) else data)
        for name, data in extra:
            out.writestr(name, data)
    return target


def manifest(change):
    def apply(data):
        content = json.loads(data)
        change(content)
        return json.dumps(content)

    return {"manifest.json": apply}


def npy(array):
    out = io.BytesIO()
    np.save(out, array)
    return out.getvalue()


def declared(shape, kind="<f8", data=b"1" * 64):
    out = io.BytesIO()
    np.lib.format.write_array_header_1_0(out, {"descr": kind, "fortran_order": False, "shape": shape})
    return out.getvalue() + data


def refusal(path, load=store.load_project):
    with pytest.raises(WorkbenchError) as caught:
        load(path)
    return caught.value


# -- projects ---------------------------------------------------------------------
@pytest.mark.parametrize("version", sorted(EXPECTED))
@pytest.mark.parametrize("lazy", [False, True])
def test_projects_of_earlier_versions_open_exactly(version, lazy):
    """The expected digests were taken in the old version, before it saved the file."""
    expected = EXPECTED[version]
    state = store.load_project(OLD / f"v{version}.emw", lazy=lazy)
    assert state.ui == expected["ui"]
    assert state.setup.view_axes.tolist() == expected["axes"]
    assert state.setup.specimen.checksum == expected["checksum"]
    atoms = state.setup.specimen.to_atoms()
    assert atoms.arrays["site_id"].tolist() == [0, 1, 2, 3]
    # 2.0 did not store fixed atoms.
    assert [c.index.tolist() for c in atoms.constraints] == ([] if version == "2.0.0" else [[1]])
    assert len(state.results) == len(expected["results"]) > 1

    def digest(array):
        array = np.asarray(array)
        return [list(array.shape), array.dtype.str, hashlib.sha256(array.tobytes()).hexdigest()]

    for result, old in zip(state.results, expected["results"]):
        assert digest(result.image) == old["image"]
        assert json.loads(json.dumps(result.metadata)) == old["metadata"]
        assert {c.name: digest(c.array) for c in result.channels} == old["channels"]
        assert {name: digest(a) for name, a in result.arrays.items()} == old["arrays"]
        now = result.request.to_dict()
        for name in ("microscope", "numerics", "tem", "diffraction"):  # later versions only add settings
            assert {key: now[name][key] for key in old["request"][name]} == old["request"][name]
        for name in ("mode", "view_axes", "label", "request_id", "provenance"):
            assert now[name] == old["request"][name]


@pytest.mark.parametrize("version", sorted(EXPECTED))
def test_requests_of_earlier_versions_open_exactly(version):
    loaded = store.load_request(OLD / f"v{version}.emwrun")
    assert loaded.specimen.checksum == EXPECTED[version]["checksum"] and loaded.label == "Größe ü"


def test_golden_files_cover_the_raw_data_of_2_1():
    assert any(r["arrays"] for r in EXPECTED["2.1.0"]["results"]) and set(EXPECTED) == {"2.0.0", "2.1.0"}


REFUSED = {
    "not an object": {"manifest.json": lambda d: b"[1]"},
    "deep nesting": {"manifest.json": lambda d: b"[" * 200_000 + b"]" * 200_000},
    "infinity": manifest(lambda m: None) | {"manifest.json": lambda d: d.replace(b'"schema": 2', b'"schema": 1e999')},
    "NaN": {"manifest.json": lambda d: d.replace(b'"schema": 2', b'"schema": NaN')},
    "schema is text": manifest(lambda m: m.update(schema="2")),
    "request is a list": manifest(lambda m: m["setup"].update(request=[])),
    "unknown setting": manifest(lambda m: m["setup"]["request"]["numerics"].update(nonsense=1)),
    "text as angle": manifest(lambda m: m["setup"]["request"]["probe"].update(semiangle_mrad="x")),
    "text as detector": manifest(lambda m: m["setup"]["request"]["scan"].update(detectors=["HAADF"])),
    "calibration is text": manifest(lambda m: m["results"][0]["metadata"].update(actual_sampling_angstrom="ab")),
    "one picture used twice": manifest(lambda m: m["results"].append(m["results"][0])),
    "reference outside": manifest(lambda m: m["results"][0].update(image="../../etc/passwd")),
    "8 TB declared": {"results/0.npy": lambda d: declared((10**12,))},
    "overflowing shape": {"results/0.npy": lambda d: declared((2**62, 4))},
    "objects": {"specimens/0/cell.npy": lambda d: declared((3, 3), "|O")},
    "structured type": {"specimens/0/array1.npy": lambda d: npy(np.zeros(8, [("a", "f8")]))},
    "archive in array": {"specimens/0/array0.npy": lambda d: b"PK\x03\x04" + d},
    "wrong atom count": {"specimens/0/array1.npy": lambda d: npy(np.zeros((7, 3)))},
    "impossible element": {"specimens/0/array0.npy": lambda d: npy(np.full(8, 300))},
    "infinite position": {"specimens/0/array1.npy": lambda d: npy(np.full((8, 3), np.inf))},
}


@pytest.mark.parametrize("name", REFUSED)
def test_damaged_projects_are_refused_with_a_reason(tmp_path, name):
    error = refusal(rewrite(project(tmp_path), REFUSED[name]))
    assert error.code == "bad_file" and "p.emw" not in error.action
    if name not in ("deep nesting", "archive in array"):  # these come from the parsers, not from a check
        assert "Reason: " in error.action


@pytest.mark.parametrize("name", ["manifest.json", "../up.npy", "/root.npy", "C:\\x.npy", "a/../b.npy"])
def test_repeated_and_escaping_names_are_refused(tmp_path, name):
    error = refusal(rewrite(project(tmp_path), extra=[(name, b"{}")]))
    assert error.code == "bad_file" and "repeated or not allowed" in error.action


@pytest.mark.parametrize("offset, value", [(8, 1), (10, 99)])
def test_encryption_and_other_compression_are_refused(tmp_path, offset, value):
    data = bytearray(project(tmp_path).read_bytes())
    at = -1
    while (at := data.find(b"PK\x01\x02", at + 1)) >= 0:  # every entry of the directory
        data[at + offset] = value
    (tmp_path / "x.emw").write_bytes(data)
    assert refusal(tmp_path / "x.emw").code == "bad_file"


def test_a_changed_byte_is_noticed(tmp_path):
    data = np.random.default_rng(0).random((64, 64))
    path = rewrite(project(tmp_path, {"data": data}), compression=zipfile.ZIP_STORED)
    content = bytearray(path.read_bytes())
    at = content.find(data.tobytes())
    content[at + 100] ^= 1
    path.write_bytes(content)
    assert refusal(path).code == "bad_file"


def test_size_is_compared_with_free_memory_before_loading(tmp_path, monkeypatch):
    noise = np.random.default_rng(0).random((400, 400))
    path = project(tmp_path, {"data": noise})
    monkeypatch.setattr(store, "available_memory", lambda: 1_000_000)
    monkeypatch.setattr(store._Reader, "array", lambda *a: pytest.fail("an array was read"))
    error = refusal(path)
    assert error.code == "too_large" and "p.emw" in error.summary and "memory" in error.summary


def test_large_projects_have_no_fixed_limit(tmp_path, monkeypatch):
    """2.1 refused every project above 16 GB, on any computer. Only the sizes are looked at here."""
    path = project(tmp_path)
    with zipfile.ZipFile(path) as archive:
        reader = store._Reader(archive)
        reader.members["results/0.npy"].file_size = reader.members["results/0.npy"].compress_size = 40 * GB
        monkeypatch.setattr(store, "available_memory", lambda: 128 * GB)
        reader.check_memory()
        monkeypatch.setattr(store, "available_memory", lambda: 32 * GB)
        with pytest.raises(WorkbenchError, match=r"40\.0 GB of memory"):
            reader.check_memory()


def test_small_file_that_expands_is_refused(tmp_path, monkeypatch):
    path = rewrite(project(tmp_path, {"data": np.zeros((2000, 2000))}))  # compressed, as 2.1 did
    monkeypatch.setattr(store, "available_memory", lambda: GB // 10)
    assert "implausibly large" in refusal(path).action
    monkeypatch.setattr(store, "available_memory", lambda: 8 * GB)  # an empty pattern is legitimate
    assert store.load_project(path).results[0].arrays["data"].shape == (2000, 2000)


# -- large raw data ------------------------------------------------------------------
@pytest.fixture
def large(monkeypatch):
    monkeypatch.setattr(store, "LAZY_MIN_BYTES", 10_000)
    return np.random.default_rng(1).random((6, 7, 20, 21), dtype=np.float32)


def test_raw_data_stays_in_the_file_until_it_is_used(tmp_path, large):
    path = project(tmp_path, {"data_4d": large})
    stored = store.load_project(path, lazy=True).results[0].arrays["data_4d"]
    assert isinstance(stored, store.StoredArray)
    assert (stored.shape, stored.dtype, stored.ndim, stored.size, stored.nbytes, len(stored)) == (
        large.shape,
        large.dtype,
        4,
        large.size,
        large.nbytes,
        6,
    )
    np.testing.assert_array_equal(stored[2, 3], large[2, 3])
    np.testing.assert_array_equal(stored[..., 5:9, ::2], large[..., 5:9, ::2])
    np.testing.assert_array_equal(np.asarray(stored), large)
    assert isinstance(store.load_project(path).results[0].arrays["data_4d"], np.ndarray)
    with zipfile.ZipFile(path) as archive:  # an ordinary ZIP that 2.1 reads
        assert archive.testzip() is None
        np.testing.assert_array_equal(np.load(io.BytesIO(archive.read("results/0-raw0.npy"))), large)


@pytest.mark.parametrize("system", ["win32"] if sys.platform == "win32" else ["linux", "win32"])
def test_saving_over_the_open_project_keeps_the_raw_data(tmp_path, large, monkeypatch, system):
    """On Windows an open file cannot be replaced, so its handle has to be closed first."""
    path = project(tmp_path, {"data_4d": large, "wave": large[0] * 1j})
    state = store.load_project(path, lazy=True)
    monkeypatch.setattr(store.sys, "platform", system)
    replace = store.os.replace

    def checked(source, target):
        open_here = [s for s in store._Source.known if s.path == path.resolve() and not s.stream.closed]
        assert system != "win32" or not open_here
        replace(source, target)

    monkeypatch.setattr(store.os, "replace", checked)
    state.results.insert(0, SimulationResult(request(), np.ones((9, 9)), {}))  # everything moves in the file
    for _ in range(2):
        store.save_project(state, path)
        np.testing.assert_array_equal(state.results[1].arrays["data_4d"][5], large[5])
    np.testing.assert_array_equal(store.load_project(path).results[1].arrays["wave"], large[0] * 1j)


def test_failed_save_leaves_the_open_raw_data_usable(tmp_path, large, monkeypatch):
    path = project(tmp_path, {"data_4d": large})
    state = store.load_project(path, lazy=True)
    monkeypatch.setattr(store.sys, "platform", "win32")

    def refused(*_):
        raise PermissionError("in use")

    monkeypatch.setattr(store.os, "replace", refused)
    with pytest.raises(PermissionError):
        store.save_project(state, path)
    np.testing.assert_array_equal(state.results[0].arrays["data_4d"][1], large[1])
    assert [p.name for p in tmp_path.iterdir()] == ["p.emw"]


def test_damaged_raw_data_is_noticed_when_it_is_used(tmp_path, large):
    large[3, 3, 3, 3] = np.nan
    path = project(tmp_path, {"data_4d": large})
    stored = store.load_project(path, lazy=True).results[0].arrays["data_4d"]
    np.testing.assert_array_equal(stored[0], large[0])
    with pytest.raises(WorkbenchError, match="could not be opened"):
        stored[3]
    content = bytearray(path.read_bytes())
    at = content.find(large[1].tobytes())
    content[at : at + 4] = b"\0\0\0\0"
    path.write_bytes(content)
    state = store.load_project(path, lazy=True)
    with pytest.raises(WorkbenchError):
        store.save_project(state, tmp_path / "copy.emw")
    assert not (tmp_path / "copy.emw").exists()


def test_shortened_file_is_an_explained_error(tmp_path, large):
    path = project(tmp_path, {"data_4d": large})
    stored = store.load_project(path, lazy=True).results[0].arrays["data_4d"]
    with path.open("r+b") as stream:
        stream.truncate(1000)
    with pytest.raises(WorkbenchError) as caught:
        np.asarray(stored)
    assert caught.value.code == "file_changed"


@pytest.mark.skipif(sys.platform != "linux", reason="uses /proc")
def test_opening_raw_data_needs_little_memory(tmp_path):
    """A 200 MB data set opens in a process that may allocate only 60 MB more than it has."""
    path = project(tmp_path, {"data_4d": np.random.default_rng(0).random((50, 1000, 1000), dtype=np.float32)})
    code = (
        "import resource, sys\n"
        "from abtem_ase_workbench.application.project_store import load_project\n"
        "used = int(open('/proc/self/statm').read().split()[0]) * resource.getpagesize()\n"
        "resource.setrlimit(resource.RLIMIT_DATA, (used + 60 * 2**20,) * 2)\n"
        "stored = load_project(sys.argv[1], lazy=True).results[0].arrays['data_4d']\n"
        "assert stored[25].shape == (1000, 1000)\n"
        "print(next(line.split()[1] for line in open('/proc/self/status') if line.startswith('VmHWM')))"
    )
    done = subprocess.run([sys.executable, "-c", code, str(path)], capture_output=True, text=True, cwd=HERE.parent)
    assert done.returncode == 0, done.stderr[-500:]
    assert int(done.stdout) < 180_000  # kB; the data alone are 195 000


# -- any content ------------------------------------------------------------------------
@settings(max_examples=40, deadline=None)
@given(
    data=hnp.arrays(
        st.sampled_from(["<f4", "<f8", ">f8", "<c8", "<c16"]),
        hnp.array_shapes(max_dims=4, max_side=5),
        elements={"allow_nan": False, "allow_infinity": False},
    ),
    name=st.text(max_size=20).filter(lambda t: t.isprintable()),
)
def test_any_raw_array_round_trips(data, name):
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as folder:
        loaded = store.load_project(project(Path(folder), {name: data})).results[0].arrays[name]
    assert loaded.dtype == data.dtype and loaded.tobytes() == data.tobytes() and loaded.shape == data.shape


JSON = st.recursive(
    st.none() | st.booleans() | st.integers() | st.floats() | st.text(max_size=5),
    lambda inner: st.lists(inner, max_size=3) | st.dictionaries(st.text(max_size=5), inner, max_size=3),
    max_leaves=8,
)


@settings(max_examples=150, deadline=None)
@given(
    value=JSON,
    place=st.sampled_from([(), ("setup",), ("setup", "request"), ("results", 0), ("results",), ("ui",)]),
    key=st.sampled_from(["specimen", "request", "image", "metadata", "scan", "probe", "numerics", "mode", "arrays"]),
)
def test_any_json_in_a_manifest_is_opened_or_refused(value, place, key):
    def change(content):
        for step in place:
            content = content[step]
        if isinstance(content, dict):
            content[key] = value
        else:
            content.append(value)

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as folder:
        path = rewrite(project(Path(folder)), manifest(change))
        try:
            state = store.load_project(path)
        except WorkbenchError:
            return
        store.save_project(state, path)


@settings(max_examples=100, deadline=None)
@given(data=st.binary(max_size=300), ending=st.sampled_from(["a.emw", "a.xyz", "a.cif", "POSCAR", "a.json", "a.traj"]))
def test_any_bytes_are_refused_or_read(data, ending):
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as folder:
        path = Path(folder) / ending
        path.write_bytes(data)
        try:
            store.load_project(path) if ending.endswith("emw") else read_structures(path)
        except WorkbenchError:
            pass


def test_short_round_of_damaged_files(tmp_path):
    """The seeded corpus, in a process with a memory limit. A long round: tests/fuzz_files.py --minutes 30."""
    done = subprocess.run(
        [sys.executable, str(HERE / "fuzz_files.py"), "--cases", "60"],
        capture_output=True,
        text=True,
        timeout=300,
        cwd=HERE.parent,
        env={**os.environ, "PYTHONPATH": str(HERE.parent)},
    )
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-1000:]


# -- structures and comparisons ---------------------------------------------------------
def test_structure_formats_are_a_fixed_local_list():
    from ase.io.formats import ioformats

    readable = {name for name, kind in ioformats.items() if kind.can_read}
    assert not FORMATS & {"mysql", "postgresql", "bundletrajectory", "aselmdb", "py"}
    assert set(ioformats) >= FORMATS
    assert {"cif", "extxyz", "vasp", "proteindatabank", "traj", "json", "db", "xsf"} <= FORMATS & readable


def test_python_file_is_neither_read_nor_run(tmp_path):
    file = tmp_path / "structure.py"
    file.write_text(f"open({str(tmp_path / 'ran')!r}, 'w')")
    assert refusal(file, read_structures).code == "unknown_format"
    assert not (tmp_path / "ran").exists()


BOMBS = {
    "huge.xyz": b"9999999999\ncomment\nSi 0 0 0\n",  # ASE counts to ten thousand million
    "second.xyz": b"1\n\nSi 0 0 0\n9999999999\n\nSi 0 0 0\n",
    "columns.xyz": b"1\nProperties=species:S:1:pos:R:9999999999\nSi 0 0 0\n",
    "POSCAR": b"Si\n1.0\n5 0 0\n0 5 0\n0 0 5\nSi\n200000000\nDirect\n0 0 0\n",
    "huge.json": json.dumps(
        {
            "1": {
                "numbers": {"__ndarray__": [[400_000_000], "int64", [1]]},
                "positions": [[0, 0, 0]],
                "unique_id": "a",
                "ctime": 0,
                "mtime": 0,
                "user": "",
            },
            "ids": [1],
            "nextid": 2,
        }
    ).encode(),
}


@pytest.mark.parametrize("name", BOMBS)
def test_structures_that_declare_more_than_they_hold(tmp_path, name, monkeypatch):
    """Tiny files that kept ASE busy for minutes or filled the memory. ASE must not see them."""
    from abtem_ase_workbench.application import structure_files

    monkeypatch.setattr(structure_files, "read", lambda *a, **k: pytest.fail("ASE was asked"))
    (tmp_path / name).write_bytes(BOMBS[name])
    error = refusal(tmp_path / name, read_structures)
    assert error.code == "open_failed" and "Reason: " in error.action


def test_reader_that_waits_for_a_closing_line_is_stopped(tmp_path):
    """ASE's reader of GAMESS punch files looks for $END for ever if the file is cut short."""
    from abtem_ase_workbench.application.structure_files import _read

    (tmp_path / "cut.dat").write_text(" $DATA\ntitle\nC1\nSi 14.0 0.0 0.0 0.0\n $END\n $GRAD\nE= -1.0 GMAX= 0\n")
    with pytest.raises(ValueError, match="ends too early"):
        _read(str(tmp_path / "cut.dat"), "gamess-us-punch")


def test_compressed_structure_is_measured_first(tmp_path, monkeypatch):
    path = tmp_path / "a.xyz.gz"
    with gzip.open(path, "wb") as stream:
        stream.write(b"1\n" + b" " * 50 * 1024**2 + b"\nSi 0 0 0\n")
    monkeypatch.setattr(store, "available_memory", lambda: 100 * 1024**2)
    assert refusal(path, read_structures).code == "too_large"
    monkeypatch.setattr(store, "available_memory", lambda: 8 * GB)
    assert len(read_structures(path)[0]) == 1


@pytest.mark.parametrize("name", ["a.xyz", "a.cif", "POSCAR", "a.json", "a.traj", "a.db", "a.xyz.gz"])
def test_sound_structures_with_several_frames_still_open(tmp_path, name):
    from ase.io import write

    frames = [bulk("Si", cubic=True), bulk("Au", cubic=True)][: 1 if name in ("POSCAR",) else 2]
    write(tmp_path / name, frames)
    found = read_structures(tmp_path / name)
    assert [a.get_chemical_formula() for a in found] == [a.get_chemical_formula() for a in frames]


def test_deeply_nested_comparison_is_refused(tmp_path):
    (tmp_path / "c.json").write_text("[" * 200_000)
    assert refusal(tmp_path / "c.json", load_comparison_record).code == "bad_file"


def test_vibration_for_each_element_is_read_back_and_checked(tmp_path):
    """A table of amplitudes is a valid setting; a table with text in it is not."""
    atoms = Atoms("CuAu", [(1, 1, 1), (3, 3, 3)], cell=[6, 6, 6])
    request = SimulationRequest(
        SpecimenSnapshot.from_atoms(atoms), np.eye(3), thermal=ThermalSettings(8, {"Cu": 0.08, "Au": 0.09})
    )
    path = store.save_request(request, tmp_path / "a.emwrun")
    assert store.load_request(path).thermal == request.thermal
    assert store._matches({"Cu": 0.1}, float | dict[str, float])
    assert not store._matches({"Cu": "0.1"}, float | dict[str, float])
