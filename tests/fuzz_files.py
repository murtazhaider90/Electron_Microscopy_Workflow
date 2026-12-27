"""Open deliberately damaged files and check that each one ends well.

    python tests/fuzz_files.py [--cases 200] [--seed 0] [--minutes 0] [--target NAME]

Every case starts from a sound file made here, damages it in one to three ways chosen by a
seeded generator, and opens it. The only acceptable outcomes are a usable object or a
WorkbenchError, within ``SECONDS`` and ``MEMORY`` of address space. ``--minutes`` keeps going
with new seeds. A failure prints the seed that repeats it and keeps the file.
tests/test_file_safety.py runs a short round; run a long one before a release.
"""

import argparse
import faulthandler
import io
import json
import random
import shutil
import sys
import tempfile
import time
import traceback
import warnings
import zipfile
from pathlib import Path

import numpy as np

SECONDS = 20
MEMORY = 4 * 1024**3
NASTY = [None, True, -1, 0, 1e308, 2**70, "", "x" * 5000, "../../etc/passwd", [], {}, [[]], {"a": {}}, "NaN", 0.5]
NASTY_TEXT = [b"-1", b"99999999999", b"1e999", b"nan", b"\0", b"\xff\xfe", b"[" * 3000, b" ", b"\n\n", b"0", b"{}"]


def _specimen():
    from ase import Atoms
    from ase.constraints import FixAtoms

    atoms = Atoms("AuCuSi", positions=[[1, 1, 1], [3, 2, 1], [2, 4, 3]], cell=[6, 7, 8], pbc=False)
    atoms.set_array("site_id", np.arange(3))
    atoms.set_constraint(FixAtoms([1]))
    return atoms


def make_sound_files(folder):
    """One small valid file for each thing the window can open: ``{name: path}``."""
    from ase.io import write
    from PIL import Image

    from abtem_ase_workbench.application import project_store as store
    from abtem_ase_workbench.core import SimulationRequest, SimulationResult, SpecimenSnapshot
    from abtem_ase_workbench.core.models import Channel

    atoms, rng = _specimen(), np.random.default_rng(0)
    request = SimulationRequest(SpecimenSnapshot.from_atoms(atoms, source="test"), np.eye(3))
    picture = rng.random((6, 5))
    result = SimulationResult(
        request.with_changes(mode="4dstem"),
        picture,
        {"actual_sampling_angstrom": [0.1, 0.2], "engine": {"a": [1, 2]}},
        "2026-01-01T00:00:00+00:00",
        1.5,
        (Channel("a", picture.astype("f4"), (0.1, 0.2), "Å", "x"),),
        {"data_4d": rng.random((3, 4, 5, 6), dtype="f4")},
        "a",
    )
    files = {
        "project": store.save_project(store.ProjectState(request, [result], {"mode": "tem"}), folder / "s.emw"),
        "request": store.save_request(request, folder / "s.emwrun"),
    }
    record = {
        "format": "emw-comparison",
        "schema": 1,
        "transform": {"shift_right": 0.0, "shift_up": 1.0, "rotation_deg": 2.0, "mirror": False, "centre": [0, 0]},
    }
    files["comparison"] = folder / "s.json"
    files["comparison"].write_text(json.dumps(record), encoding="utf-8")
    periodic = atoms.copy()
    periodic.set_constraint()
    periodic.pbc = True
    for name in ("cif", "xyz", "pdb", "traj", "cube", "xsf", "gen"):
        files[name] = folder / f"structure.{name}"
        write(files[name], periodic)
    files["poscar"] = folder / "POSCAR"
    write(files["poscar"], periodic, format="vasp")
    files["ase-json"] = folder / "ase.json"
    write(files["ase-json"], periodic, format="json")
    for name in ("png", "tif", "jpg"):
        files[name] = folder / f"image.{name}"
        Image.fromarray((picture * 255).astype("u1")).save(files[name])
    return files


# -- ways to damage a file ------------------------------------------------------
def damage_bytes(data, rng):
    data = bytearray(data)
    kind = rng.randrange(6)
    at = rng.randrange(max(1, len(data)))
    if kind == 0:
        for _ in range(rng.randint(1, 8)):
            data[rng.randrange(len(data))] = rng.randrange(256)
    elif kind == 1:
        del data[at:]
    elif kind == 2:
        del data[at : at + rng.randint(1, 40)]
    elif kind == 3:
        data[at:at] = rng.choice(NASTY_TEXT)
    elif kind == 4:
        end = at + rng.randint(1, 200)
        data[at:at] = data[at:end] * rng.randint(1, 50)
    else:  # replace a number in text
        numbers = [i for i in range(len(data)) if data[i : i + 1].isdigit()]
        if numbers:
            start = rng.choice(numbers)
            data[start : start + rng.randint(1, 3)] = rng.choice(NASTY_TEXT)
    return bytes(data) or b"\0"


def damage_json(text, rng):
    """Replace, remove, add or repeat one node anywhere in the tree."""
    root = json.loads(text)
    places = []

    def walk(node):
        items = node.items() if isinstance(node, dict) else enumerate(node) if isinstance(node, list) else ()
        for key, value in items:
            places.append((node, key))
            walk(value)

    walk(root)
    if not places:
        return text
    node, key = rng.choice(places)
    kind = rng.randrange(4)
    if kind < 2:
        node[key] = rng.choice(NASTY)
    elif kind == 2:
        del node[key]
    elif isinstance(node, dict):
        node[rng.choice(["schema", "extra", "../x", ""])] = rng.choice(NASTY)
    else:
        node.extend([rng.choice(NASTY)] * rng.randint(1, 50))
    return json.dumps(root).encode()


def damage_array(data, rng):
    """Another type, shape or number of dimensions, or a header that does not fit the data."""
    array = np.load(io.BytesIO(data))
    out = io.BytesIO()
    kind = rng.randrange(5)
    if kind == 0:
        types = ["<f4", "<c8", "<i8", "|b1", "<U7", "<f2", "<m8[s]", ">f8", "|V8"]
        np.save(out, np.zeros(array.shape, rng.choice(types)))
    elif kind == 1:
        shapes = [(), (0,), (1,), (2, 2), (*array.shape, 1), array.shape[1:]]
        np.save(out, np.zeros(rng.choice(shapes), array.dtype))
    elif kind == 2:
        bad = np.array(array, copy=True)
        if bad.size:
            bad.flat[rng.randrange(bad.size)] = rng.choice([np.nan, np.inf]) if bad.dtype.kind in "fc" else -5
        np.save(out, bad)
    elif kind == 3:
        shape = rng.choice([(10**12,), (2**62, 4), (-1,), (10**9, 0), (3, 10**7)])
        header = {"descr": rng.choice(["<f8", "|O", "<U1000000"]), "fortran_order": False, "shape": shape}
        np.lib.format.write_array_header_1_0(out, header)
        out.write(data[-64:])
    else:
        return damage_bytes(data, rng)
    return out.getvalue()


def damage_archive(data, rng):
    if rng.random() < 0.3:
        return damage_bytes(data, rng)
    out = io.BytesIO()
    with zipfile.ZipFile(io.BytesIO(data)) as source:
        members = {name: source.read(name) for name in source.namelist()}
    victim = rng.choice(list(members))
    with zipfile.ZipFile(out, "w", rng.choice([zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED, zipfile.ZIP_BZIP2])) as target:
        for name, content in members.items():
            action = rng.randrange(8) if name == victim else 0
            if action == 1:
                continue
            if action == 2:
                name = rng.choice(["../" + name, "/" + name, "C:\\" + name, name.upper(), "a//b"])
            elif action:
                content = damage_json(content, rng) if name.endswith(".json") else damage_array(content, rng)
            target.writestr(name, content)
            if action == 7:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    target.writestr(name, content)
    return out.getvalue()


# -- opening, and using what was opened -------------------------------------------
def use_request(request, folder):
    from abtem_ase_workbench.application.project_store import save_request
    from abtem_ase_workbench.core.api import validate_request

    request.specimen.to_atoms()
    validate_request(request)
    save_request(request, folder / "again.emwrun")


def open_file(target, path, folder):
    from abtem_ase_workbench.application import experiment, project_store
    from abtem_ase_workbench.application.structure_files import read_structures

    if target == "project":
        for lazy in (False, True):
            state = project_store.load_project(path, lazy=lazy)
        use_request(state.setup, folder)
        for result in state.results:
            assert result.pixel_size is None or min(result.pixel_size) > 0
            use_request(result.request, folder)
        project_store.load_project(project_store.save_project(state, folder / "again.emw"))
    elif target == "request":
        use_request(project_store.load_request(path), folder)
    elif target == "comparison":
        experiment.load_comparison_record(path)
    elif target in ("png", "tif", "jpg"):
        assert experiment.load_experiment(path).array.ndim == 2
    else:
        for atoms in read_structures(path):
            len(atoms)


def run(targets, cases, seed, minutes=0, keep=None):
    """Returns the list of failures ``(target, seed, reason)``."""
    from abtem_ase_workbench.core.errors import WorkbenchError

    warnings.simplefilter("ignore")
    failures, counts, until = [], {}, time.monotonic() + 60 * minutes
    with tempfile.TemporaryDirectory(prefix="emw-fuzz-", ignore_cleanup_errors=True) as directory:
        folder = Path(directory)
        # After a time-out, progress.txt in this folder names the case, and the folder stays.
        print(f"Working in {folder}", file=sys.stderr, flush=True)
        sound = {name: path for name, path in make_sound_files(folder).items() if not targets or name in targets}
        content = {name: path.read_bytes() for name, path in sound.items()}
        while True:
            for name, original in content.items():
                damage = damage_archive if name in ("project", "request") else damage_bytes
                for number in range(seed, seed + cases):
                    rng = random.Random(f"{name}-{number}")
                    data = original
                    for _ in range(rng.choice([1, 1, 1, 2, 3])):
                        if name in ("comparison", "ase-json") and rng.random() < 0.6:
                            data = damage_json(original, rng)
                        else:
                            try:
                                data = damage(data, rng)
                            except Exception:  # noqa: BLE001  damaged beyond further archive-level changes
                                data = damage_bytes(data, rng)
                    # A folder for each case: on Windows a reader may still hold the previous file.
                    path = folder / f"{name}-{number}" / f"case{sound[name].suffix}"
                    if name == "poscar":
                        path = path.with_name("POSCAR")
                    path.parent.mkdir()
                    path.write_bytes(data)
                    began, outcome = time.monotonic(), "opened"
                    faulthandler.dump_traceback_later(SECONDS, exit=True)
                    (folder / "progress.txt").write_text(f"--target {name} --seed {number} --cases 1")
                    try:
                        open_file(name, path, folder)
                    except WorkbenchError:
                        outcome = "refused"
                    except BaseException as exc:  # noqa: BLE001  every kind of failure is counted
                        outcome = "failed"
                        where = traceback.extract_tb(exc.__traceback__)[-1]
                        reason = f"{type(exc).__name__}: {str(exc)[:100]} ({Path(where.filename).name}:{where.lineno})"
                        failures.append((name, number, reason))
                        if keep:
                            Path(keep).mkdir(parents=True, exist_ok=True)
                            (Path(keep) / f"{name}-{number}{path.suffix}").write_bytes(data)
                    faulthandler.cancel_dump_traceback_later()
                    shutil.rmtree(path.parent, ignore_errors=True)
                    counts.setdefault(name, {}).setdefault(outcome, 0)
                    counts[name][outcome] += 1
                    counts[name]["slowest"] = max(counts[name].get("slowest", 0), round(time.monotonic() - began, 2))
            seed += cases
            if time.monotonic() >= until:
                return failures, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cases", type=int, default=200, help="for each kind of file")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--minutes", type=float, default=0)
    parser.add_argument("--target", action="append")
    parser.add_argument("--keep", help="folder for files that failed")
    args = parser.parse_args()
    try:
        import resource

        resource.setrlimit(resource.RLIMIT_AS, (MEMORY, MEMORY))
    except ImportError:
        pass  # Windows
    failures, counts = run(args.target, args.cases, args.seed, args.minutes, args.keep)
    print(json.dumps(counts, indent=1))
    for failure in failures[:40]:
        print("FAILED target {}, seed {}: {}".format(*failure))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
