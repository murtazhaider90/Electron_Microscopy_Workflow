# What ASE can do, and where to find it in the workbench

ASE is installed with the workbench in full. The windows offer the parts that
belong to preparing a specimen. Everything else is available from Python, or from
a script started with `emw --script file.py`. A script is not limited in any way.

The packages listed here were read from the installed ASE 3.30.0 and 3.29.0.
Their packages are the same, except that 3.29 still has placeholders for
`ase.ga`. In both versions the genetic algorithms live in a separate project,
`ase-ga`.

**How verified** uses these words:

- **Tested**: covered by an automated test in this repository
- **Ran**: run once in both versions for this page, with a plausible result
- **Loads**: only the import was checked
- **Not verified here**: present in ASE, not run

**Class** sums each line up. A feature can have several letters.

| Letter | Meaning |
|---|---|
| **G** | Available in the graphical interface |
| **S** | Available from Python |
| **T** | Independently tested here: against a formula, other software, an experiment, or arithmetic written out in the test |
| **I** | Inherited from ASE and **not validated here**. That it can be called from Python says nothing about its results |
| **R** | Restricted: the column on limits or needs says how |

**Qt** is the main window. **Legacy** is the older specimen editor. **Script**
means Python or `emw --script`.

## Building structures

| Capability | Qt | Legacy | Script | Needs | Limits | How verified | Class |
|---|---|---|---|---|---|---| --- |
| Bulk crystals (`build.bulk`) | Yes | Yes | Yes | | | Tested | G S T |
| Slabs with any Miller indices (`build.surface`) | Yes | Yes | Yes | | | Tested | G S T |
| Named slabs (`fcc111`, `bcc110`, `hcp0001` …) | Use slabs | Three of them | Yes | | | `fcc111`, `fcc100` ran | S I |
| Adsorbates (`add_adsorbate`, `molecule`) | Add single atoms | Add single atoms | Yes | | | Ran | S I |
| Graphene and MX₂ sheets | Yes | Yes | Yes | | | MX₂ tested; graphene ran | G S T |
| Nanotubes | Yes | Yes | Yes | | | Tested | G S T |
| Nanoribbons, rooted surfaces, `stack`, `cut` | No | No | Yes | | | Ran | S I |
| Supercell from a matrix | Yes | Yes | Yes | | Only fixed atoms are carried over | Tested | G S T R |
| Best supercell shape, Niggli reduction | No | No | Yes | | | Ran | S I |
| Icosahedra, decahedra, octahedra (`cluster`) | Yes | Yes | Yes | | | Tested | G S T |
| Wulff shapes, hexagonal particles | No | No | Yes | | | Ran | S I |
| Lattices with chosen directions (`lattice`) | No | No | Yes | | | Cubic and L1₂ ran | S I |
| Crystal from space group and basis (`spacegroup.crystal`) | Open a CIF | Open a CIF | Yes | | | Tested as a reference | S T |
| Find the space group of a structure | No | No | Yes | `spglib` | Not installed by default | Not verified here | S I R |

## Looking at and editing atoms

| Capability | Qt | Legacy | Script | Limits | How verified | Class |
|---|---|---|---|---|---| --- |
| Rotate the view by dragging, zone axis, plane normal, exact matrix | Yes | Yes | Yes | | Tested | G S T |
| Select by clicking, select all | Yes | Yes | Yes | | Tested | G S T |
| Invert, by element, fixed atoms | Yes | No | Yes | | Tested | G S T |
| Add, move, delete, change element | Yes | Yes | Yes | A new element resets a mass set by hand | Tested | G S T R |
| Rotate selected atoms | Yes | No | Yes | | Tested | G S T |
| Fix and release atoms | Yes | Shown, not changed | Yes | Other constraints need a script | Tested | G S T R |
| Constraints turned with an exported oriented specimen | Yes | No | Yes | Not `FixSymmetry`, parametric relations and own classes; the file format must store them | Tested | G S T R |
| Distance, angles, dihedral | Yes | No | Yes | One to four atoms | Tested | G S T R |
| Cell, boundaries, repeat, wrap, centre, vacuum | Yes | Yes | Yes | | Tested | G S T |
| Step through and play the frames of a file | Yes | Last frame only | Yes | A project stores one frame | Tested | G S T R |
| Tags, moments, charges | Read-out for one atom | No | Yes | Kept through edits and projects | Tested | G S T R |
| Forces, velocities and moments as arrows; graphs; colouring by property | No | No | `ase gui` | | Not verified here | S I |
| Cut and paste atoms, hide atoms | No | No | `ase gui` | | Not verified here | S I |
| Draw with matplotlib (`visualize.plot`) | No | No | Yes | | Ran | S I |
| POV-Ray, VMD, Avogadro and similar viewers | No | No | Yes | Those programs | Input file for POV-Ray ran | S I R |

ASE's own window remains available as `ase gui file`.

## Files

`ase.io.formats` lists 100 formats: 86 can be read, 65 written and 52 both.
Forty can hold several frames. The module behind every one of them loads in both
versions, but loading is not proof that a format works.

| Capability | Qt | Legacy | Script | Limits | How verified | Class |
|---|---|---|---|---|---| --- |
| Read a structure | Any format ASE can detect | Same | Yes | Partly occupied sites become full atoms, with a notice; a simulation can fill them at random | 14 formats written and read back | G S T R |
| Elements for the type numbers of LAMMPS files | Notice | Notice | `core.specimen_tools.assign_elements_by_type` | Needed only for files without masses | Tested | S T |
| Write a structure | Yes, with a notice of what the format loses | Yes, no such notice | Yes | [What each format keeps](../audit/ASE_LAYER_AUDIT.md#what-each-format-keeps) | 10 of them tested | G S T R |
| Pictures and scenes (PNG, EPS, X3D, HTML, POV) | Export of results | No | Yes | | Ran | G S I |
| muSTEM and Prismatic input | No | No | Yes | Needs Debye–Waller data in the atoms | Written, not read by those programs | S I R |
| Databases (`ase.db`, SQLite and JSON) | Opens as a file; 2D materials import | Opens as a file | Yes | PostgreSQL and MySQL need drivers and a server | SQLite and JSON ran | G S I R |
| Output files of simulation programs | Yes, where ASE detects them | Same | Yes | | Not verified here | G S I |

The fourteen formats are cif, xyz, extxyz, vasp, traj, json, db, pdb, xsf, cube,
cfg, res, gen and aims.

## Geometry and neighbours

| Capability | Qt | Script | How verified | Class |
|---|---|---|---| --- |
| Neighbour lists | Used to draw bonds | Yes | Ran: 12 neighbours in Al | G S I |
| Distances across boundaries | In the read-out | Yes | Tested | G S T |
| Layers, radial distribution, bond analysis, dimensionality | No | Yes | Ran | S I |
| Minkowski reduction | No | Yes | Not verified here | S I |

## Energies, relaxation and dynamics

None of this is in a window. The workbench simulates images and does not relax
structures. Relax in a script, then hand the result to the simulation.

| Capability | Needs | How verified (both versions) | Class |
|---|---|---| --- |
| Constraints: `FixAtoms` | | Tested in the workbench; held atoms moved 0.0 Å in a relaxation | S T |
| Other constraints (bond lengths, planes, springs, symmetry …) | `FixSymmetry` needs `spglib` | `FixCom` and `FixBondLength` stored only; others not verified here | S I |
| Optimisers: BFGS, LBFGS, FIRE, MDMin, GPMin | | Ran; all converged | S I |
| Cell relaxation (`FrechetCellFilter`) | | Ran: Al with EMT gives 3.994 Å | S I |
| Basin hopping | | Ran for 3 steps | S I |
| Minima hopping, preconditioned optimisers, RFO | | Not verified here | S I |
| Dynamics at constant energy (`VelocityVerlet`) | | Ran: energy changed 2e-5 eV per atom in 100 steps | S I |
| Thermostats and barostats: Langevin, Andersen, Bussi, Nosé–Hoover chain, Berendsen, MTK | | Ran for 20 steps; the target temperature was not checked | S I |
| Vibrations | | Ran: N₂ with EMT | S I |
| Phonons | | Ran: Al, 3×3×3 cell, along Γ–X | S I |
| Infrared, Raman, Franck–Condon | A suitable calculator | Not verified here | S I |
| Thermochemistry: ideal gas, harmonic | | Ran | S I |
| Reaction paths (`mep.NEB`) | | Ran: Au on Al(100), barrier 0.37 eV | S I |
| AutoNEB, dimer method | | Not verified here | S I |
| Equation of state | | Ran: Al with EMT, 39.5 GPa | S I |

EMT is a rough potential meant for testing. These numbers show that the tools
run. They are not reference data.

## Calculators

ASE names 45 calculators. Most are links to a separate program that you install
and may need a licence for.

| Group | Needs | How verified | Class |
|---|---|---| --- |
| EMT, Lennard-Jones, Morse | Nothing | Ran | S I |
| Tersoff | Parameters | Ran for Si | S I |
| EAM | A potential file | Loads | S I |
| TIP3P, force field, harmonic, mixing, QM/MM, sockets | Depends on the use | Loads | S I |
| Abinit, FHI-aims, CASTEP, CP2K, DFTB+, Quantum ESPRESSO, Gaussian, GPAW, LAMMPS, NWChem, ORCA, SIESTA, VASP and others | The program itself | Not verified here; no such program was run | S I |

## Electronic structure, thermodynamics and transport

All of these need a script.

| Capability | Needs | How verified | Class |
|---|---|---| --- |
| Bravais lattice, band path, k-point grids | | Ran | S I |
| Band structure object | A calculator | Ran with ASE's free-electron test calculator | S I |
| Density of states, band gap | A calculator | Loads | S I |
| Brillouin zone plot, STM, Wannier functions | A calculator | Not verified here | S I |
| Phase diagram | Formation energies | Ran | S I |
| Pourbaix diagram | Formation energies | Not verified here | S I |
| Electron transport | Hamiltonians | Ran: a perfect chain transmits 1.000 | S I |
| Genetic algorithms | The `ase-ga` package | Not verified here | S I |
| Command line (`ase convert`, `ase info` …) | | `convert` and `info` ran | S I |

## Example: relax a slab, then use it

```python
from ase.build import fcc111
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from ase.io import write
from ase.optimize import BFGS

slab = fcc111("Al", (2, 2, 3), vacuum=6)
slab.set_constraint(FixAtoms(mask=slab.get_tags() > 1))
slab.calc = EMT()
BFGS(slab).run(fmax=0.02)
write("slab.traj", slab)
```

Open `slab.traj` in the window. The fixed atoms carry a cross, and the stored
energy appears in the specimen summary.
