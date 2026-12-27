"""abtem_2d_database.py -- import real 2D-material structures for the ASE GUI
abTEM tool.

Front-end-agnostic (no Tk / no Qt). Turns downloaded database files into a list
of light-weight ``Entry`` objects that yield ASE ``Atoms`` on demand.

Phase 1 supports:
  * local structure files (CIF / POSCAR / CONTCAR / VASP / XYZ / extxyz / ...)
    via ``ase.io.read``,
  * 2DMatPedia-style JSON / JSONL (each record carries a pymatgen-style
    ``structure`` dict), parsed WITHOUT requiring pymatgen,
  * C2DB-style folders of downloaded structure files (indexed with ase.read).

pymatgen is optional: the standard pymatgen ``structure`` dict (lattice.matrix +
sites with abc/xyz) is parsed directly. Only if that manual parse fails do we
fall back to pymatgen, and if pymatgen is missing we raise ``PymatgenRequired``
with a clear message instead of crashing.
"""

import glob
import importlib.util
import json
import logging
import os
import re
from typing import Any

import numpy as np
from ase import Atoms
from ase.io import read as ase_read

HAVE_PYMATGEN = importlib.util.find_spec("pymatgen") is not None  # imported on use: it is slow to load

log = logging.getLogger(__name__)


class PymatgenRequired(Exception):
    """Raised when an entry can only be parsed with pymatgen installed."""


class Entry:
    """A single searchable database record."""

    def __init__(
        self,
        id: Any = None,
        formula: str | None = None,
        name: str | None = None,
        metadata: dict | None = None,
        atoms: Atoms | None = None,
        raw_structure: dict | None = None,
        source: str | None = None,
        path: str | None = None,
    ) -> None:
        self.id = id
        self.formula = formula
        self.name = name
        self.metadata = metadata or {}
        self.source = source
        self.path = path
        self._atoms = atoms
        self._raw_structure = raw_structure

    def to_atoms(self) -> Atoms:
        """Return an ASE ``Atoms`` for this entry (built on demand)."""
        if self._atoms is not None:
            return self._atoms
        if self.path is not None:
            return load_local_file(self.path)
        if self._raw_structure is not None:
            return structure_dict_to_atoms(self._raw_structure)
        raise ValueError("entry has no structure data")

    def search_text(self) -> str:
        """Lower-case text that a search looks in."""
        return " ".join(str(x) for x in (self.id, self.formula, self.name, self.source) if x is not None).lower()


# ---------------------------------------------------------------------------
# structure-dict parsing (pymatgen-style, no pymatgen required)
# ---------------------------------------------------------------------------
_ELEMENT_RE = re.compile(r"[A-Z][a-z]?")


def _clean_element(sym):
    """Extract a plain element symbol from things like 'Mo4+', 'S2-', 'Mo'."""
    if sym is None:
        raise ValueError("missing element")
    m = _ELEMENT_RE.match(str(sym))
    if not m:
        raise ValueError(f"unrecognised element {sym!r}")
    return m.group(0)


def _site_species(site):
    """``{element: occupancy}`` of one site, in the order of the file."""
    species = site.get("species")
    if not (isinstance(species, list) and species):
        return {_clean_element(species if isinstance(species, str) else site.get("label") or site.get("element")): 1.0}
    out = {}
    for item in species:
        name = item.get("element") or item.get("specie") or item.get("label") or item.get("symbol")
        element = _clean_element(name)
        out[element] = out.get(element, 0.0) + float(item.get("occu", 1.0))
    return out


def _parse_structure(s):
    species = [_site_species(site) for site in s["sites"]]
    symbols = [max(site, key=lambda element: site[element]) for site in species]  # the main element
    fractional = all(site.get("abc") is not None for site in s["sites"])
    positions = [site["abc" if fractional else "xyz"] for site in s["sites"]]
    where = {"scaled_positions" if fractional else "positions": positions}
    atoms = Atoms(symbols=symbols, cell=s["lattice"]["matrix"], pbc=True, **where)
    if any(len(site) > 1 or min(site.values()) < 1 - 1e-3 for site in species):
        # Recorded as ASE does for CIF files, so that the windows can warn about it.
        atoms.info["occupancy"] = {str(number): site for number, site in enumerate(species)}
        atoms.set_array("spacegroup_kinds", np.arange(len(atoms)))
    return atoms


def structure_dict_to_atoms(s: dict) -> Atoms:
    """Convert a pymatgen-style structure dict to ASE ``Atoms``.

    Tries a direct manual parse first (no pymatgen needed); falls back to
    pymatgen if available; otherwise raises ``PymatgenRequired``. A site shared by
    several elements becomes a full atom of the main one, with the occupancies in
    ``atoms.info["occupancy"]``.
    """
    try:
        return _parse_structure(s)
    except (AttributeError, KeyError, TypeError, ValueError) as manual_err:
        if HAVE_PYMATGEN:
            from pymatgen.core import Structure  # pyright: ignore[reportMissingImports]
            from pymatgen.io.ase import AseAtomsAdaptor  # pyright: ignore[reportMissingImports]

            try:
                return AseAtomsAdaptor.get_atoms(Structure.from_dict(s))
            except Exception as pmg_err:  # pymatgen's parsers raise many kinds; the cause is kept
                raise ValueError(f"could not parse structure: {pmg_err}") from pmg_err
        raise PymatgenRequired(
            "This database format requires pymatgen. Install with "
            f"`pip install pymatgen`.  (manual parse failed: {manual_err})"
        ) from manual_err


# ---------------------------------------------------------------------------
# loaders
# ---------------------------------------------------------------------------
def load_local_file(path: str) -> Atoms:
    """Read a single local structure file into ASE ``Atoms``: the last one, if it holds several."""
    atoms: Any = ase_read(path)
    return atoms


def _read_json_or_jsonl(path):
    """Return a list of dict records from a JSON or JSON-lines file."""
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    # Try a single JSON document first.
    try:
        obj = json.loads(text)
        if isinstance(obj, list):
            return obj
        if isinstance(obj, dict):
            # dict-of-records (id -> record) or a single record
            if "structure" in obj or "sites" in obj:
                return [obj]
            vals = list(obj.values())
            if vals and all(isinstance(v, dict) for v in vals):
                return vals
            return [obj]
    except json.JSONDecodeError:
        pass
    # Fall back to JSON-lines.
    records, skipped = [], 0
    for line in text.splitlines():
        line = line.strip().rstrip(",")
        if not line or line in "[]":
            continue
        try:
            records.append(json.loads(line))
        except json.JSONDecodeError:
            skipped += 1
    if skipped:
        log.warning("%s: %d lines are not JSON and were skipped", os.path.basename(path), skipped)
    return records


_META_KEYS = (
    "bandgap",
    "band_gap",
    "gap",
    "decomposition_energy",
    "exfoliation_energy_per_atom",
    "energy_per_atom",
    "e_above_hull",
    "total_magnetization",
    "source",
    "source_id",
    "discovery_process",
    "stability",
    "is_stable",
)


def _first(d, *keys):
    for k in keys:
        if k in d and d[k] is not None:
            return d[k]
    return None


def load_2dmatpedia(path: str) -> list[Entry]:
    """Parse a 2DMatPedia-style JSON/JSONL file into ``Entry`` objects."""
    docs = _read_json_or_jsonl(path)
    entries = []
    for d in docs:
        if not isinstance(d, dict):
            continue
        struct = d.get("structure") or d.get("final_structure")
        sid = _first(d, "material_id", "2dm_id", "id", "_id", "mp_id", "task_id")
        formula = _first(d, "formula_pretty", "pretty_formula", "formula", "reduced_formula", "chemical_formula")
        name = _first(d, "material_name", "name", "title")
        meta = {k: d[k] for k in _META_KEYS if k in d and d[k] is not None}
        entries.append(
            Entry(id=sid, formula=formula, name=name, metadata=meta, raw_structure=struct, source="2dmatpedia_json")
        )
    return entries


_STRUCT_EXTS = ("*.cif", "*.xyz", "*.extxyz", "*.json", "*.traj", "*.vasp", "POSCAR*", "CONTCAR*", "*.gen", "*.pdb")


def load_c2db_folder(path: str) -> list[Entry]:
    """Index a folder of downloaded structure files (C2DB-style)."""
    files = []
    for pattern in _STRUCT_EXTS:
        files.extend(glob.glob(os.path.join(path, "**", pattern), recursive=True))
    entries = []
    for f in sorted(set(files)):
        try:
            atoms = load_local_file(f)
        except Exception as exc:  # noqa: BLE001  ASE has a parser for each format, with errors of any kind
            log.warning("%s was skipped: %s: %s", f, type(exc).__name__, exc)
            continue
        entries.append(
            Entry(
                id=os.path.basename(f),
                formula=atoms.get_chemical_formula(),
                name=os.path.relpath(f, path),
                atoms=atoms,
                source="c2db",
                path=f,
            )
        )
    return entries


def filter_entries(entries: list[Entry], term: str | None) -> list[Entry]:
    """Case-insensitive substring filter across id/formula/name/source."""
    term = (term or "").strip().lower()
    if not term:
        return list(entries)
    return [e for e in entries if term in e.search_text()]
