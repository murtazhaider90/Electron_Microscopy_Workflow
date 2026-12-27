"""Read structure files that may come from anybody.

ASE parses the file. What is added here: a fixed list of formats, limits that
are checked before ASE allocates or loops, and one readable error for each way
a file can be wrong. ASE's readers run in this process and none of the listed
ones executes code from the file (docs/THREAT_MODEL.md says how that was checked).
"""

import io
import json
import math
import os
import re
from itertools import islice

import numpy as np
from ase.io import read
from ase.io.formats import UnknownFileTypeError, filetype, get_compression, ioformats, open_with_compression

from ..core.errors import WorkbenchError
from .project_store import CHUNK_BYTES, require_memory

ADVICE = "Choose a structure file such as CIF, XYZ or POSCAR."
MEMORY_FACTOR = 4  # ASE's peak memory for each byte of text; 2 to 3 was measured for XYZ

# Every format that ASE 3.29 and 3.30 can read from one local file. Left out on purpose:
# database servers (mysql, postgresql), folders (bundletrajectory, eon folders), formats that need
# further packages (abinit-gsr, aselmdb, exciting) and whatever third-party ASE plugins add.
FORMATS = frozenset(
    [
        "abinit-in",
        "abinit-out",
        "acemolecule-input",
        "acemolecule-out",
        "aims",
        "aims-output",
        "castep-castep",
        "castep-cell",
        "castep-geom",
        "castep-md",
        "castep-phonon",
        "cfg",
        "cif",
        "cjson",
        "cmdft",
        "cp2k-dcd",
        "cp2k-restart",
        "crystal",
        "cube",
        "dacapo-text",
        "db",
        "dftb",
        "dlp-history",
        "dlp4",
        "dmol-arc",
        "dmol-car",
        "dmol-incoor",
        "elk",
        "eon",
        "espresso-in",
        "espresso-out",
        "extxyz",
        "gamess-us-out",
        "gamess-us-punch",
        "gaussian-in",
        "gaussian-out",
        "gen",
        "gpaw-out",
        "gpumd",
        "gpw",
        "gromacs",
        "gromos",
        "json",
        "jsv",
        "lammps-data",
        "lammps-dump-binary",
        "lammps-dump-text",
        "magres",
        "mol",
        "mustem",
        "netcdftrajectory",
        "nomad-json",
        "nwchem-in",
        "nwchem-out",
        "octopus-in",
        "onetep-in",
        "onetep-out",
        "orca-output",
        "prismatic",
        "proteindatabank",
        "qbox",
        "res",
        "rmc6f",
        "runnerdata",
        "sdf",
        "siesta-xv",
        "struct",
        "struct_out",
        "sys",
        "traj",
        "turbomole",
        "turbomole-gradient",
        "v-sim",
        "vasp",
        "vasp-out",
        "vasp-xdatcar",
        "vasp-xml",
        "wout",
        "xsd",
        "xsf",
        "xtd",
        "xyz",
    ]
)


class _Implausible(ValueError):
    """The file declares more than it holds."""


class _GuardedText(io.TextIOWrapper):
    """Text that raises when a reader keeps asking after the end.

    Several of ASE's readers wait for a closing line, or count to a declared number, and
    would go on for ever with a file that is cut short.
    """

    PATIENCE = 10_000
    empty = 0

    def readline(self, size=-1, /):
        line = super().readline(size)
        self.empty = 0 if line else self.empty + 1
        if self.empty > self.PATIENCE:
            raise _Implausible("it ends too early")
        return line


def _kind(path):
    """ASE's name of the format. ASE takes every ``.data`` file for RuNNer's; LAMMPS uses that ending too."""
    kind = filetype(path)
    if kind == "runnerdata":
        with open_with_compression(path, "rb") as stream:
            if re.search(rb"^\s*\d+\s+atoms\s*$", stream.read(4096), re.MULTILINE):
                return "lammps-data"
    return kind


def _read(path, kind):
    form = ioformats[kind]
    if not form.acceptsfd or form.isbinary:
        return read(path, index=":", format=kind)
    with _GuardedText(open_with_compression(path, "rb"), encoding=form.encoding) as stream:
        return read(stream, index=":", format=kind)


def _content_size(path):
    """Size after decompression. A small compressed file can expand a thousandfold."""
    name, size = os.path.basename(path), os.path.getsize(path)
    require_memory(size * MEMORY_FACTOR, name)
    if get_compression(path)[1] is None:
        return size
    size = 0
    with open_with_compression(path, "rb") as stream:
        while data := stream.read(CHUNK_BYTES):
            size += len(data)
            require_memory(size * MEMORY_FACTOR, name)
    return size


def _check_xyz(path, size):
    """ASE loops over the declared number of atoms and columns even after the end of the file."""
    with open_with_compression(path, "rb") as stream:
        while (line := stream.readline()).strip():
            try:
                atoms = int(line)
            except ValueError:
                return  # ASE explains it
            columns = re.search(rb"properties\s*=\s*\S+", stream.readline(), re.IGNORECASE)
            if columns and any(int(count[:20]) > size for count in re.findall(rb":(\d+)", columns[0])):
                raise _Implausible("it declares more columns than it can hold")
            if sum(1 for _ in islice(stream, min(max(atoms, 0), 2**62))) < atoms:
                raise _Implausible("it ends before the last atom")
            position = stream.tell()
            while stream.readline().lstrip().startswith(b"VEC"):  # cell vectors after the atoms
                position = stream.tell()
            stream.seek(position)


def _check_poscar(path, size):
    """The atom counts are in one of the first lines, and memory is reserved for them."""
    with open_with_compression(path, "rb") as stream:
        for line in islice(stream, 5, 8):
            words = line.split()
            if words and all(word.isdigit() for word in words) and sum(int(word[:20]) for word in words) > size:
                raise _Implausible("it declares more atoms than it can hold")


def _check_json(path):
    """ASE creates arrays of the declared shape before it looks at the numbers."""

    def check(entry):
        if "__ndarray__" in entry:
            shape, kind, data = entry["__ndarray__"]
            kind = np.dtype(kind)
            count = math.prod(shape) * (2 if kind.kind == "c" else 1)
            if kind.hasobject or kind.names or kind.itemsize > 1024 or count != len(data) or min(shape, default=0) < 0:
                raise _Implausible("an array does not have the size it declares")
        return entry

    with open(path, encoding="utf-8") as stream:
        json.load(stream, object_hook=check)


def read_structures(path):
    """All structures in a file as a list of ``Atoms``. Raises only :class:`WorkbenchError`."""
    path = os.fspath(path)
    name = os.path.basename(path)
    if not os.path.isfile(path):
        raise WorkbenchError("not_found", f"“{name}” could not be found.", "Check that the file still exists.")
    try:
        kind = _kind(path)
        if kind not in FORMATS:
            raise UnknownFileTypeError(kind)
        size = _content_size(path)
        if kind in ("extxyz", "xyz"):
            _check_xyz(path, size)
        elif kind == "vasp":
            _check_poscar(path, size)
        elif kind == "json":
            _check_json(path)
        frames = _read(path, kind)
    except WorkbenchError:
        raise
    except (UnknownFileTypeError, UnicodeDecodeError):
        raise WorkbenchError("unknown_format", f"The format of “{name}” was not recognised.", ADVICE) from None
    except PermissionError:
        raise WorkbenchError(
            "no_permission", f"“{name}” cannot be read.", "Check that you have permission to open it."
        ) from None
    except Exception as exc:  # ASE's many parsers raise every kind of error for damaged text
        detail = f" Reason: {exc}." if isinstance(exc, _Implausible) else ""
        raise WorkbenchError(
            "open_failed",
            f"“{name}” could not be read as an atomic structure.",
            f"The file may be incomplete or damaged.{detail} {ADVICE}",
        ) from exc
    return frames if isinstance(frames, list) else [frames]
