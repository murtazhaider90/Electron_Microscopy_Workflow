"""2D-materials database parser gates (no abTEM, no pymatgen)."""

import json

import numpy as np
import pytest

import abtem_2d_database as db

_REC = {
    "material_id": "2dm-1",
    "formula_pretty": "MoS2",
    "material_name": "molybdenum disulfide",
    "bandgap": 1.6,
    "exfoliation_energy_per_atom": 0.03,
    "structure": {
        "lattice": {"matrix": [[3.16, 0, 0], [-1.58, 2.73, 0], [0, 0, 18.0]]},
        "sites": [
            {"species": [{"element": "Mo", "occu": 1}], "abc": [0.0, 0.0, 0.5]},
            {"species": [{"element": "S", "occu": 1}], "abc": [0.3333, 0.6667, 0.43]},
            {"species": [{"element": "S", "occu": 1}], "abc": [0.3333, 0.6667, 0.57]},
        ],
    },
}


def _write_jsonl(tmp_path):
    p = tmp_path / "db.jsonl"
    rec2 = dict(_REC, material_id="2dm-2", formula_pretty="WSe2", material_name="tungsten diselenide")
    p.write_text(json.dumps(_REC) + "\n" + json.dumps(rec2) + "\n")
    return str(p)


def test_parse_jsonl(tmp_path):
    entries = db.load_2dmatpedia(_write_jsonl(tmp_path))
    assert len(entries) == 2
    assert {e.formula for e in entries} == {"MoS2", "WSe2"}
    assert entries[0].metadata.get("bandgap") == 1.6


def test_structure_dict_without_pymatgen():
    atoms = db.structure_dict_to_atoms(_REC["structure"])
    assert atoms.get_chemical_formula() == "MoS2"
    assert np.isclose(atoms.cell[2, 2], 18.0)


def test_clean_charged_label():
    assert db._clean_element("Mo4+") == "Mo"
    assert db._clean_element("S2-") == "S"
    assert db._clean_element("Se") == "Se"


def test_search_filter(tmp_path):
    entries = db.load_2dmatpedia(_write_jsonl(tmp_path))
    assert len(db.filter_entries(entries, "WSe2")) == 1
    assert len(db.filter_entries(entries, "")) == 2
    assert len(db.filter_entries(entries, "nonsense")) == 0


def test_unsupported_format_raises():
    with pytest.raises(db.PymatgenRequired):
        db.structure_dict_to_atoms({"not": "a structure"})


def test_shared_sites_keep_the_main_element_and_their_occupancy():
    """Up to 2.1 the first element of a shared site was used, without a word."""
    from abtem_ase_workbench.core.specimen_tools import occupancy_problem

    sites = [dict(site) for site in _REC["structure"]["sites"]]
    assert occupancy_problem(db.structure_dict_to_atoms(_REC["structure"])) is None
    sites[0]["species"] = [{"element": "Mo", "occu": 0.3}, {"element": "W", "occu": 0.7}]
    atoms = db.structure_dict_to_atoms({**_REC["structure"], "sites": sites})
    assert atoms.get_chemical_symbols() == ["W", "S", "S"]
    assert atoms.info["occupancy"]["0"] == {"Mo": 0.3, "W": 0.7}
    assert "Mo/W" in occupancy_problem(atoms)


def test_cartesian_sites():
    cell = np.array(_REC["structure"]["lattice"]["matrix"])
    sites = [{"species": s["species"], "xyz": (np.array(s["abc"]) @ cell).tolist()} for s in _REC["structure"]["sites"]]
    direct = db.structure_dict_to_atoms(_REC["structure"])
    assert np.allclose(db.structure_dict_to_atoms({**_REC["structure"], "sites": sites}).positions, direct.positions)


def test_unreadable_files_and_lines_are_logged(tmp_path, caplog):
    (tmp_path / "good.xyz").write_text("1\n\nPt 0 0 0\n")
    (tmp_path / "bad.cif").write_text("not a crystal")
    assert [entry.id for entry in db.load_c2db_folder(str(tmp_path))] == ["good.xyz"]
    assert "bad.cif" in caplog.text
    (tmp_path / "db.jsonl").write_text(json.dumps(_REC) + "\n{broken\n", encoding="utf-8")
    assert len(db.load_2dmatpedia(str(tmp_path / "db.jsonl"))) == 1
    assert "1 lines are not JSON" in caplog.text
