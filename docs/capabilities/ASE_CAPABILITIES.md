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

**Qt** is the main window. **Legacy** is the older specimen editor. **Script**
means Python or `emw --script`.

## Building structures

| Capability | Qt | Legacy | Script | Needs | Limits | How verified |
|---|---|---|---|---|---|---|
| Bulk crystals (`build.bulk`) | Yes | Yes | Yes | | | Tested |
| Slabs with any Miller indices (`build.surface`) | Yes | Yes | Yes | | | Tested |
| Named slabs (`fcc111`, `bcc110`, `hcp0001` …) | Use slabs | Three of them | Yes | | | `fcc111`, `fcc100` ran |
| Adsorbates (`add_adsorbate`, `molecule`) | Add single atoms | Add single atoms | Yes | | | Ran |
| Graphene and MX₂ sheets | Yes | Yes | Yes | | | MX₂ tested; graphene ran |
| Nanotubes | Yes | Yes | Yes | | | Tested |
| Nanoribbons, rooted surfaces, `stack`, `cut` | No | No | Yes | | | Ran |
| Supercell from a matrix | Yes | Yes | Yes | | Only fixed atoms are carried over | Tested |
| Best supercell shape, Niggli reduction | No | No | Yes | | | Ran |
| Icosahedra, decahedra, octahedra (`cluster`) | Yes | Yes | Yes | | | Tested |
| Wulff shapes, hexagonal particles | No | No | Yes | | | Ran |
| Lattices with chosen directions (`lattice`) | No | No | Yes | | | Cubic and L1₂ ran |
| Crystal from space group and basis (`spacegroup.crystal`) | Open a CIF | Open a CIF | Yes | | | Tested as a reference |
| Find the space group of a structure | No | No | Yes | `spglib` | Not installed by default | Not verified here |

## Looking at and editing atoms

| Capability | Qt | Legacy | Script | Limits | How verified |
|---|---|---|---|---|---|
| Rotate the view by dragging, zone axis, plane normal, exact matrix | Yes | Yes | Yes | | Tested |
| Select by clicking, select all | Yes | Yes | Yes | | Tested |
| Invert, by element, fixed atoms | Yes | No | Yes | | Tested |
| Add, move, delete, change element | Yes | Yes | Yes | A new element resets a mass set by hand | Tested |
| Rotate selected atoms | Yes | No | Yes | | Tested |
| Fix and release atoms | Yes | Shown, not changed | Yes | Other constraints need a script | Tested |
| Distance, angles, dihedral | Yes | No | Yes | One to four atoms | Tested |
| Cell, boundaries, repeat, wrap, centre, vacuum | Yes | Yes | Yes | | Tested |
| Step through and play the frames of a file | Yes | Last frame only | Yes | A project stores one frame | Tested |
| Tags, moments, charges | Read-out for one atom | No | Yes | Kept through edits and projects | Tested |
| Forces, velocities and moments as arrows; graphs; colouring by property | No | No | `ase gui` | | Not verified here |
| Cut and paste atoms, hide atoms | No | No | `ase gui` | | Not verified here |
| Draw with matplotlib (`visualize.plot`) | No | No | Yes | | Ran |
| POV-Ray, VMD, Avogadro and similar viewers | No | No | Yes | Those programs | Input file for POV-Ray ran |

ASE's own window remains available as `ase gui file`.

## Files

`ase.io.formats` lists 100 formats: 86 can be read, 65 written and 52 both.
Forty can hold several frames. The module behind every one of them loads in both
versions, but loading is not proof that a format works.

| Capability | Qt | Legacy | Script | Limits | How verified |
|---|---|---|---|---|---|
| Read a structure | Any format ASE can detect | Same | Yes | Partly occupied sites become full atoms; a notice says so | 14 formats written and read back |
| Write a structure | Yes, with a notice of what the format loses | Yes, no such notice | Yes | [What each format keeps](../audit/ASE_LAYER_AUDIT.md#what-each-format-keeps) | 10 of them tested |
| Pictures and scenes (PNG, EPS, X3D, HTML, POV) | Export of results | No | Yes | | Ran |
| muSTEM and Prismatic input | No | No | Yes | Needs Debye–Waller data in the atoms | Written, not read by those programs |
| Databases (`ase.db`, SQLite and JSON) | Opens as a file; 2D materials import | Opens as a file | Yes | PostgreSQL and MySQL need drivers and a server | SQLite and JSON ran |
| Output files of simulation programs | Yes, where ASE detects them | Same | Yes | | Not verified here |

The fourteen formats are cif, xyz, extxyz, vasp, traj, json, db, pdb, xsf, cube,
cfg, res, gen and aims.

## Geometry and neighbours

| Capability | Qt | Script | How verified |
|---|---|---|---|
| Neighbour lists | Used to draw bonds | Yes | Ran: 12 neighbours in Al |
| Distances across boundaries | In the read-out | Yes | Tested |
| Layers, radial distribution, bond analysis, dimensionality | No | Yes | Ran |
| Minkowski reduction | No | Yes | Not verified here |

## Energies, relaxation and dynamics

None of this is in a window. The workbench simulates images and does not relax
structures. Relax in a script, then hand the result to the simulation.

| Capability | Needs | How verified (both versions) |
|---|---|---|
| Constraints: `FixAtoms` | | Tested in the workbench; held atoms moved 0.0 Å in a relaxation |
| Other constraints (bond lengths, planes, springs, symmetry …) | `FixSymmetry` needs `spglib` | `FixCom` and `FixBondLength` stored only; others not verified here |
| Optimisers: BFGS, LBFGS, FIRE, MDMin, GPMin | | Ran; all converged |
| Cell relaxation (`FrechetCellFilter`) | | Ran: Al with EMT gives 3.994 Å |
| Basin hopping | | Ran for 3 steps |
| Minima hopping, preconditioned optimisers, RFO | | Not verified here |
| Dynamics at constant energy (`VelocityVerlet`) | | Ran: energy changed 2e-5 eV per atom in 100 steps |
| Thermostats and barostats: Langevin, Andersen, Bussi, Nosé–Hoover chain, Berendsen, MTK | | Ran for 20 steps; the target temperature was not checked |
| Vibrations | | Ran: N₂ with EMT |
| Phonons | | Ran: Al, 3×3×3 cell, along Γ–X |
| Infrared, Raman, Franck–Condon | A suitable calculator | Not verified here |
| Thermochemistry: ideal gas, harmonic | | Ran |
| Reaction paths (`mep.NEB`) | | Ran: Au on Al(100), barrier 0.37 eV |
| AutoNEB, dimer method | | Not verified here |
| Equation of state | | Ran: Al with EMT, 39.5 GPa |

EMT is a rough potential meant for testing. These numbers show that the tools
run. They are not reference data.

## Calculators

ASE names 45 calculators. Most are links to a separate program that you install
and may need a licence for.

| Group | Needs | How verified |
|---|---|---|
| EMT, Lennard-Jones, Morse | Nothing | Ran |
| Tersoff | Parameters | Ran for Si |
| EAM | A potential file | Loads |
| TIP3P, force field, harmonic, mixing, QM/MM, sockets | Depends on the use | Loads |
| Abinit, FHI-aims, CASTEP, CP2K, DFTB+, Quantum ESPRESSO, Gaussian, GPAW, LAMMPS, NWChem, ORCA, SIESTA, VASP and others | The program itself | Not verified here; no such program was run |

## Electronic structure, thermodynamics and transport

All of these need a script.

| Capability | Needs | How verified |
|---|---|---|
| Bravais lattice, band path, k-point grids | | Ran |
| Band structure object | A calculator | Ran with ASE's free-electron test calculator |
| Density of states, band gap | A calculator | Loads |
| Brillouin zone plot, STM, Wannier functions | A calculator | Not verified here |
| Phase diagram | Formation energies | Ran |
| Pourbaix diagram | Formation energies | Not verified here |
| Electron transport | Hamiltonians | Ran: a perfect chain transmits 1.000 |
| Genetic algorithms | The `ase-ga` package | Not verified here |
| Command line (`ase convert`, `ase info` …) | | `convert` and `info` ran |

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
