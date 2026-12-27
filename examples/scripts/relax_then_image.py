"""ASE: let the forces move the atoms to rest, then image the relaxed specimen.

EMT is a quick, approximate model for Al, Cu, Ag, Au, Ni, Pd and Pt that comes with ASE. For
publishable structures use a calculator that suits your material; each one is installed separately.
"""

from ase.calculators.emt import EMT
from ase.cluster import Octahedron
from ase.optimize import BFGS

from abtem_ase_workbench.core import SpecimenSnapshot
from abtem_ase_workbench.core.specimen_tools import fit_tilt_safe_box

EMT_ELEMENTS = {"Al", "Cu", "Ag", "Au", "Ni", "Pd", "Pt"}
if not len(atoms) or not set(atoms.get_chemical_symbols()) <= EMT_ELEMENTS:
    print("Using a small gold particle, because EMT does not know the open specimen.")
    atoms = Octahedron("Au", 4, 1)

atoms.calc = EMT()
before = atoms.get_potential_energy()
optimiser = BFGS(atoms, logfile=None)
converged = optimiser.run(fmax=0.02, steps=200)
print(f"energy {before:.3f} eV -> {atoms.get_potential_energy():.3f} eV, converged: {bool(converged)}")

atoms.calc = None
if not any(atoms.pbc):
    atoms = fit_tilt_safe_box(atoms, 5.0)
workbench.add(workbench.simulate(specimen=SpecimenSnapshot.from_atoms(atoms, source="relaxed")))
workbench.open_atoms(atoms, "relaxed structure")  # the window asks before it uses it
