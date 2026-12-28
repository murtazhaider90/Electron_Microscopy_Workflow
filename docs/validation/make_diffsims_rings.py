"""Kinematic powder intensities of gold and aluminium with diffsims, as an independent check.

    python docs/validation/make_diffsims_rings.py      # needs: pip install diffsims

diffsims (GPL-3.0, https://github.com/pyxem/diffsims) adds the structure factors of single scattering.
It shares neither method nor code with abTEM. The intensities are multiplicity x |F|² x exp(-B g² / 2); the
share of a whole ring in a pattern of random grains is that divided by g. Its Lobato table is that
of the same publication.
"""

import json
import warnings
from pathlib import Path

import diffsims
from diffpy.structure import Atom, Lattice, Structure
from diffsims.generators.simulation_generator import SimulationGenerator
from orix.crystal_map import Phase

CRYSTALS = {"gold": ("Au", 4.0786, 0.624), "aluminium": ("Al", 4.0495, 0.786)}  # as in simulate.py

if __name__ == "__main__":
    warnings.simplefilter("ignore")
    out = {"diffsims": diffsims.__version__, "voltage_kv": 200}
    for name, (element, a, b) in CRYSTALS.items():
        sites = [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)]
        atoms = [Atom(element, xyz) for xyz in sites]
        phase = Phase(name, space_group=225, structure=Structure(atoms, Lattice(a, a, a, 90, 90, 90)))
        generator = SimulationGenerator(200, scattering_params="lobato", minimum_intensity=1e-20)
        found = generator.calculate_diffraction1d(phase, reciprocal_radius=1.5, debye_waller_factors={element: b})
        out[name] = {
            "g_inverse_angstrom": [float(v) for v in found.reciprocal_spacing],
            "hkl": [str(v) for v in found.hkl],
            "relative_intensity": [float(v) for v in found.intensities],
        }
    path = Path(__file__).resolve().parent / "data" / "rings_diffsims.json"
    path.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(path.read_text(encoding="utf-8"))
