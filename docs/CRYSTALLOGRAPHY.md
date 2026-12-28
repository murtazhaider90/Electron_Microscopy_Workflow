# Crystallography and specimen preparation

This page explains how lattices, directions and planes are handled, when a crystal can be
simulated as endlessly repeating, and what is done when it cannot. It continues
[Mathematical foundations](MATHEMATICAL_FOUNDATIONS.md), whose symbols it uses: positions and
lattice vectors are **rows**, $r = sH$, and the view matrix $A$ acts from the right.

Sections 2 to 4 are standard crystallography. Sections 5 to 11 are algorithms and policies of this
project, built on ASE and abTEM; each says which part is which.

## Contents

1. [Symbols](#1-symbols)
2. [Direct and reciprocal lattice](#2-direct-and-reciprocal-lattice)
3. [Directions, planes and spacings](#3-directions-planes-and-spacings)
4. [Supercells and counting atoms](#4-supercells-and-counting-atoms)
5. [When a crystal can be simulated as repeating](#5-when-a-crystal-can-be-simulated-as-repeating)
6. [Choosing the roll](#6-choosing-the-roll)
7. [Specimens that repeat in one or two directions](#7-specimens-that-repeat-in-one-or-two-directions)
8. [Boxes for finite specimens](#8-boxes-for-finite-specimens)
9. [Cutting a finite piece](#9-cutting-a-finite-piece)
10. [Is it a particle or a crystal?](#10-is-it-a-particle-or-a-crystal)
11. [Guards against lost, doubled and phantom atoms](#11-guards-against-lost-doubled-and-phantom-atoms)
12. [Where each statement is implemented and tested](#12-where-each-statement-is-implemented-and-tested)
13. [References](#13-references)

## 1. Symbols

| Symbol | Meaning | Unit |
| --- | --- | --- |
| $H$ | Cell, rows $`a_1, a_2, a_3`$ | Å |
| $H^\ast = (H^{-1})^\mathsf{T}$ | Reciprocal cell, rows $`b_1, b_2, b_3`$ | 1/Å |
| $V = \lvert\det H\rvert$ | Volume of the cell | Å³ |
| $`[u\,v\,w]`$ | Lattice direction $`uvw\,H`$, a zone axis when the beam is along it | |
| $`(h\,k\,l)`$ | Lattice plane, with normal $`g = hkl\,H^\ast`$ | |
| $`d_{hkl} = 1/\lVert g\rVert`$ | Distance between neighbouring planes | Å |
| $P$ | Integer matrix of a supercell, $H' = PH$ | |
| $`h_k = 1/\lVert b_k\rVert`$ | Height of the cell across the plane of the other two vectors | Å |

Reciprocal vectors are defined without a factor $2\pi$, as is usual in electron microscopy and in ASE.

## 2. Direct and reciprocal lattice

**Established.** The lattice is the set of points $nH$ with integer $n$. The reciprocal vectors are
defined by

```math
a_i \cdot b_j = \delta_{ij}, \qquad\text{that is}\qquad H\,(H^\ast)^\mathsf{T} = I .
```

A plane wave with spatial frequency $g = mH^\ast$, $m$ integer, has the same value at all lattice points:
$g\cdot(nH) = m\cdot n$ is an integer. These are the positions of diffraction spots.

**Turning the crystal.** With $H \to HA$,

```math
\big((HA)^{-1}\big)^\mathsf{T} = \big(A^\mathsf{T}H^{-1}\big)^\mathsf{T} = (H^{-1})^\mathsf{T}A = H^\astA .
```

The reciprocal lattice turns with the crystal, by the same matrix. No separate rule is needed for
diffraction patterns.

**ASE** provides $H^\ast$ as `atoms.cell.reciprocal()`, in the same convention.

## 3. Directions, planes and spacings

**Established.** A **zone axis** $`[u\,v\,w]`$ is a direction in the crystal, $`uvw\,H`$. A **plane**
$`(h\,k\,l)`$ is described by its normal $`hkl\,H^\ast`$. For equal indices the two are parallel
for all $`h, k, l`$ only if $H^\ast$ is a multiple of $H$, as in a cell whose edges are the edges of a cube. In
general they differ:

![An oblique lattice in which the direction [1 1 0] and the normal of the plane (1 1 0) point in clearly different directions.](images/math_zone_and_normal.svg)

A direction lies in a plane exactly when

```math
(uvw\,H)\cdot(hkl\,H^\ast) = hu + kv + lw = 0,
```

which is the zone law. The spacing of the planes $r\cdot g = m$, with integer $m$, is $d = 1/\lVert g\rVert$.

**Examples.** Silicon ($a = 5.431$ Å): $`d_{111}`$ = 3.1356<!--=si_d111--> Å. Titanium, hexagonal with
$a = 2.951$ Å and $c = 4.684$ Å: the cell volume is 35.325<!--=ti_volume--> Å³, $`d_{101}`$ =
2.2434<!--=ti_d101--> Å and $`\lVert g_{101}\rVert`$ = 0.4457<!--=ti_g101--> 1/Å. The direction $`[1\,0\,1]`$ and
the normal of $`(1\,0\,1)`$ are 35.86<!--=ti_zone_normal-->° apart. Mistaking one for the other would show a
wrong projection, not a slightly tilted one.

**This project.** `orientation.zone_axis_direction` and `plane_normal_direction` are these two
products. The window offers both and records which one was used. Indices always refer to the cell
that is loaded. **A primitive cell has other indices than the conventional cell** for the same
direction: the usual $`[0\,0\,1]`$ of silicon is not `[0 0 1]` in its two-atom cell. Four-index
notation for hexagonal crystals is not accepted; convert $`[u\,v\,t\,w]`$ to
$`[2u{+}v,\; u{+}2v,\; w]`$, divided by the greatest common factor.

`orientation.nearest_zone_axis` names the direction with indices up to 4 that is closest to the
current beam, and gives the angle to it. It is a label. The matrix is not moved to the axis.

## 4. Supercells and counting atoms

**Established.** Every other cell of the same lattice, or of a part of it, is $H' = PH$ with an integer
matrix $P$ and $\det P \ne 0$.

**Proposition.** *A supercell $PH$ holds exactly $\lvert\det P\rvert$ times the atoms of $H$.*

*Proof.* The volume is $`\lvert\det(PH)\rvert = \lvert\det P\rvert\,V`$. Both cells tile space with the same crystal,
so both have the same number of atoms per volume. Equivalently, the lattice generated by $PH$ is a
subgroup of index $\lvert\det P\rvert$ in the lattice of $H$ [1]. ∎

The proposition gives a strict test: any other number means that atoms were lost or doubled at a
cell face.

## 5. When a crystal can be simulated as repeating

The multislice method works on a rectangular grid with periodic sides. A repeating crystal
therefore needs a rectangular box, with one edge along the beam, that is a supercell of the turned
lattice.

![Left: a rectangle whose corners are all points of a hexagonal lattice. Right: the lattice turned by 11 degrees, where the corners of the same rectangle miss the lattice points.](images/math_commensurate.svg)

### The exact condition

**Proposition.** *Let $`e_1, e_2, e_3`$ be the columns of the view matrix. A rectangular supercell with
edges along screen right, screen up and the beam exists if and only if each of the three directions
contains a lattice vector other than zero.*

*Proof.* If $`PHA = \mathrm{diag}(L_1, L_2, L_3)`$ with integer $P$, then row $k$ says that the lattice vector
$`P_kH`$ equals $`L_k e_k^\mathsf{T}`$: it lies along $`e_k`$. Conversely, let $`n_kH = L_k e_k^\mathsf{T}`$ with integer $`n_k`$ and
$`L_k > 0`$. The matrix $P$ with rows $`n_k`$ gives $`PHA = \mathrm{diag}(L_1, L_2, L_3)`$. Its determinant is
$`L_1L_2L_3/\det(HA) \ne 0`$, so $PH$ is a supercell. ∎

**Consequences.**

- The beam must be along a rational direction, a zone axis. Any other tilt of a perfect crystal has
  no exact periodic box, however large.
- A zone axis is necessary but **not sufficient**. Two more lattice vectors must be perpendicular to it
  and to each other.
- Whether they exist does not depend on the roll, but the box only closes if the roll puts them
  along the screen axes.

**For a cubic lattice every zone axis works.** For integers $`[u\,v\,w]`$, a perpendicular vector with
integer components always exists, for example $`[\bar{v}\,u\,0]`$, and the cross product of the two has
integer components as well.

**For other lattices some zone axes cannot work.** Take a tetragonal cell and the axis $`[1\,0\,1]`$. The
vector $`[0\,1\,0]`$ is perpendicular to it. The third must be $`[p\,0\,q]`$ with

```math
p\,a^2 + q\,c^2 = 0, \qquad\text{so}\qquad \frac{c^2}{a^2} = -\frac{p}{q}
```

must be a ratio of integers. A measured lattice has no reason to obey this. For rutile TiO₂,
$c^2/a^2$ = 0.4149<!--=rutile_ratio-->, and no small ratio matches. The program refuses rutile along
$`[1\,0\,1]`$ and accepts it along $`[1\,1\,0]`$ *(tested)*.

### What the engine does if it is allowed to

`abtem.orthogonalize_cell` looks for lattice vectors with coefficients from −5 to 5. For each box
axis it takes the shortest among those best aligned with that axis. By default it then applies whatever affine map
makes the crystal fit the box it found: a stretch, a shear, a turn or all three. This is reasonable for
small mismatches that the user knows about. It is not acceptable for a chosen angle. For silicon turned by
5° about the vertical axis, the best box within the search is the untilted cube, and the "correction" turns
the crystal back by 5.00<!--=forced_turn-->°. The image would show no tilt at all, without a message.

### What this project does

The program does not use that function. `backend.rectangular_supercell` finds the box from the
proposition above, axis by axis:

1. For box axis $`e_k`$, the integers must be proportional to $`e_k^\mathsf{T}(HA)^{-1}`$. This row is
   divided by its largest component.
2. It is multiplied by 1, 2, 3, … up to 100 and rounded. The first multiple whose lattice vector is
   parallel to the axis within $10^{-8}$ Å is row $k$ of $P$.
3. If an axis has none, the view is refused.

ASE's `make_supercell` then builds the atoms, which only adds lattice vectors. The program accepts the
result only if all of the following hold, and otherwise refuses with an explanation:

1. The new cell $H'$ is diagonal within $10^{-8}$ Å, with positive edges.
2. $P = H'(HA)^{-1}$ rounded to integers reproduces $H'$ within $10^{-8}$ Å.
3. The number of atoms is $\lvert\det P\rvert$ times the original number.
4. The potential object holds the same cell, elements, positions and periodicity within $10^{-8}$ Å.
5. The slices together contain every atom.

**Proposition.** *Conditions 1 and 2 exclude strain.* *Proof.* An affine change that strains the
crystal maps $HA$ to $HAS$ with $S$ not a rotation. The accepted cell is $P(HA)$ with integer $P$: its vectors
are vectors of the turned crystal itself. So $S = I$ up to the tolerance. ∎ The strain that the tolerance
could hide is below $`10^{-8}\,\text{Å}/3\,\text{Å} \approx 3\times10^{-9}`$.

Before that, every atom of the supercell is checked to differ from an original atom by a whole lattice
vector.

**Refusals can be too cautious.** The search stops at coefficients of 100, and at 500 000 atoms. A refusal with
indices that you expect to work means that the needed box is very large. The program never accepts a
wrong box to avoid this.

**Why the engine's own function is not used, even without stretching.** Before cutting a cell that is not already
rectangular, abTEM 1.1.0 moves atoms closer than 0.01 Å to a face of the original cell exactly onto it.
abTEM 1.0.10 does not. Distances then change by up to about 0.01 Å without a message *(tested)*. Its search
also stops at coefficients of 5, so it finds no box for silicon along $`[1\,3\,4]`$, which needs
$`[7\,\bar5\,2]`$ across the beam. This program finds it *(tested)*. Versions up to 2.0 used the engine's function.

**Examples.**

*Silicon along $`[1\,1\,2]`$.* The view matrix is

```math
A = \begin{bmatrix} 0.7071 & 0.5774 & 0.4082 \\ -0.7071 & 0.5774 & 0.4082 \\ 0.0000 & -0.5774 & 0.8165 \end{bmatrix}
```

and the exact box is 7.681<!--=si112_x--> × 9.407<!--=si112_y--> × 13.303<!--=si112_z--> Å with
48<!--=si112_atoms--> atoms, 6 times the 8 atoms of the cubic cell. The edges are $a\sqrt2$, $a\sqrt3$ and
$a\sqrt6$ long, and $\sqrt2\sqrt3\sqrt6 = 6$.

*Titanium along $`[0\,0\,1]`$.* The hexagonal cell is not rectangular. The box is $a \times a\sqrt3$ =
2.951 × 5.1113<!--=ti001_y--> Å, with $P$ = `[[1,0,0],[1,2,0],[0,0,1]]`, $\det P = 2$ and
4<!--=ti001_atoms--> atoms.

## 6. Choosing the roll

**This project.** `core.specimen_tools.zone_axis_view` keeps the beam direction and chooses the roll
so that a lattice vector lies along screen right. It lists the lattice vectors with indices up to 4
that are perpendicular to the beam (cosine below $10^{-7}$). For the 12 shortest lengths it takes one vector each,
the one with the largest components, and looks for the exact box of section 5. The roll with the smallest
box wins, and among equals the one with the shortest vector. If no roll has a box, the shortest vector is
used. If there is no perpendicular vector at all, `orientation.set_view_axes` decides.

**Why the shortest vector alone is not enough.** In a plane whose lattice is centred, the shortest vector can be half
a diagonal, which has no perpendicular partner, although the edges have one.

**Example.** A body-centred tetragonal crystal with $a = 4$ Å and $c = 5$ Å, given by its one-atom cell
and seen along the cubic-style direction $`[1\,1\,0]`$. In the plane across the beam, the vectors
$`[1\,\bar1\,0]`$ (5.66 Å) and $`[0\,0\,1]`$ (5 Å) are perpendicular, but $`\tfrac12[1\,\bar1\,1]`$ (3.77 Å) is shorter.
With $c$ along screen right the box closes with 4<!--=bct_atoms--> atoms, and this is the roll that the program
chooses *(tested)*. With the short vector along screen right, the smallest box has 114<!--=bct_short_atoms--> atoms.

## 7. Specimens that repeat in one or two directions

| Repeats along | Meaning | How it is simulated |
| --- | --- | --- |
| Nothing | Particle, molecule, cut piece | In its own box of vacuum, at any angle |
| One direction | Wire, nanotube | Refused by the standalone window, with advice to make it finite. The ASE window's automatic mode uses exactly the atoms shown |
| Two directions | Sheet, slab | Repeating only when seen face on, any roll that closes a box |
| Three directions | Crystal | Repeating where section 5 allows it |

For a sheet, `backend._prepare_potential` requires that the two repeating vectors lie in the plane of the
image and the third vector is along the beam. It also checks that the sheet is not thicker than its
third vector, that the vacuum direction is not repeated, and that no atom is folded through it. A
tilted sheet cannot be exact: its repeat distance along the beam is not empty space.

**Turning atoms and cell.** For a repeating specimen, atoms and lattice are multiplied by the same $A$.
Turning only the atoms would leave them in a lattice that no longer matches, and neighbours across the
boundary would be at wrong distances. The program refuses this combination. For a finite specimen the box
is only a frame of vacuum and stays as it is.

## 8. Boxes for finite specimens

**This project.** `core.specimen_tools.fit_tilt_safe_box` puts a finite specimen into a cube that holds it at
every angle. Let $c$ be the centre of the bounding box of the atoms, $`\rho = \max_i\lVert r_i - c\rVert`$, and $v$ the
wanted vacuum. The side of the cube is

```math
L = 2\rho + 2v .
```

**Proposition.** *For every rotation, the turned and centred specimen stays at least $v$ away from all
faces of the cube.*

*Proof.* All atoms lie in a ball of radius $\rho$ about $c$. The ball looks the same after any rotation, so along
each axis the turned atoms span an interval of length $w \le 2\rho$. The program centres the bounding box of the
turned atoms in the cube (`Atoms.center`), which leaves $(L - w)/2 \ge v$ on both sides. ∎

![The same particle at 0, 38 and 90 degrees inside a fixed square, always within a circle of radius R.](images/math_tilt_safe_box.svg)

**Example.** For the four-atom marker, $\rho$ = 3.356<!--=marker_radius--> Å, and with 5 Å of vacuum the side is
16.712<!--=marker_side--> Å.

The box is not the smallest possible one for a given view. It is chosen so that it need not change when
the user turns the specimen, which keeps the pixel size the same for all views.

**Why vacuum is needed at all.** The calculation is periodic at its sides even for a finite specimen, so
the wave leaving on one side enters on the other. Vacuum keeps the neighbours' contributions weak. How much
is enough depends on defocus and is a numerical question; see the [numerical methods](NUMERICS.md).

## 9. Cutting a finite piece

A crystal that cannot be tilted as a repeating specimen can be cut. `core.specimen_tools.cut_finite_specimen`
keeps all atoms within a block, disc or sphere that is aligned with the **current view**, and puts them in a
tilt-safe box.

**The algorithm.** Let $o$ be the mean position of the atoms in the wrapped cell, and $D$ the size of the cut:
width, height and thickness.

1. Form all translations $nH$ with $`\lvert n_k\rvert \le \lceil (\tfrac12\lVert D\rVert + \lVert a_1\rVert + \lVert a_2\rVert + \lVert a_3\rVert)/h_k\rceil`$ in the repeating
   directions, and $`n_k = 0`$ in the others.
2. Drop translations whose whole cell lies outside the cut.
3. Keep every atom $`r_j + nH`$ whose view coordinates $`(r_j + nH - o)A`$ lie in the shape.

**Proposition.** *No atom of the cut is missing, and none occurs twice.*

*Proof.* Let $`r = r_j + nH`$ be inside the cut, so $\lVert r - o\rVert \le \tfrac12\lVert D\rVert$ (for a block this is its half
diagonal; disc and sphere lie inside the block). Taking the scalar product with $`b_k`$,

```math
n_k = (r - o)\cdot b_k + (o - r_j)\cdot b_k .
```

The first term is at most $`\tfrac12\lVert D\rVert/h_k`$. The second is the difference of two fractional coordinates in the
wrapped cell and is below 1 in a repeating direction. Since $`h_k \le \lVert a_k\rVert`$, 1 is at most $`\lVert a_k\rVert/h_k`$.
So $`\lvert n_k\rvert`$ is within the range of step 1. Step 2 removes a cell only if its centre is further from the
cut than the farthest atom of the cell from that centre, so it removes no atom inside. Two different pairs
$(j, n)$ are the same point only if two atoms of the original cell coincide modulo the lattice, which is an
error in the input. ∎

**Example.** Gold ($a = 4.078$ Å) along $`[1\,1\,0]`$, cut to 30 × 30 × 12 Å: 658<!--=cut_atoms--> atoms. A separate count
over a much larger block gives the same number. The volume times the density is 637.0<!--=cut_density-->. The
difference is a surface effect, because a cut through a lattice cannot have a fractional atom.

**Consequences for the image.** A cut piece has edges, its diffraction spots are broadened to about
$1/D$, and its surfaces are not relaxed. Record that a cut was used. The lattice it came from is kept
with it, so zone axes can still be named.

## 10. Is it a particle or a crystal?

File formats do not say. XYZ files have no cell. CIF and POSCAR files always claim to repeat in three
directions, even for one particle in an empty box. Taken literally, such a particle could not be tilted.

**This project.** `particle.empty_gaps` measures, for each lattice direction $k$, the widest band parallel to
the plane of the other two vectors that contains no atom centre. With the fractional coordinates sorted,
$`s_{(1)} \le \dots \le s_{(N)}`$,

```math
G_k = h_k \max_i\,\big(s_{(i+1)} - s_{(i)}\big), \qquad s_{(N+1)} = s_{(1)} + 1 .
```

`particle.isolated_copy` treats the specimen as **one particle** if $`G_k \ge 5`$ Å in every repeating direction.
Nearly all bonds are shorter than that, and the gaps in layered crystals are 3 to 3.5 Å. Caesium metal, with
neighbours 5.3 Å apart, is still recognised as a crystal, because the distance between its lattice planes is what
counts, and that is below 5 Å.

**Joining.** A particle may be stored across a cell face. It is opened at the end of the widest gap:
every atom is moved by whole lattice vectors so that its fractional coordinates lie in
$`[s^\ast_k,\, s^\ast_k + 1)`$, where $`s^\ast_k`$ is the first atom after the gap. Only lattice translations are used,
so each atom stays at a position it has in the periodic structure, and the parts end up side by side,
because the empty band is now outside.

![Left: a particle stored in four pieces at the corners of its cell, with the empty band marked. Right: the same particle in one piece.](images/math_boundary_particle.svg)

**Example.** A 55-atom gold particle, 9.81<!--=split_extent--> Å wide, stored across the corners of a 25 Å cell. The
stored coordinates span 23.48<!--=split_naive--> Å. The widest gap is 15.19<!--=split_gap--> Å, and after joining the width is
9.81<!--=split_joined--> Å again.

**What happens next** in the ASE window (`particle.as_viewed`, mode *Auto*):

1. One particle: simulated alone, at any angle.
2. A crystal or sheet, and section 5 allows the angle: simulated as repeating.
3. Otherwise: exactly the atoms shown, without neighbours, and the user is told so.

The standalone window switches a loaded file to a single particle by the same rule, but does not do step 3 by
itself. It explains the problem and offers to cut a piece.

**When the rule is wrong** *(the first two are tested)*:

| Specimen | What happens | What to do |
| --- | --- | --- |
| Two separate particles in one cell, with a gap all around | Treated as one specimen. Both are simulated, in their stored arrangement | Nothing, if the arrangement is intended |
| A crystal of atoms or molecules with an empty band of 5 Å or more in every direction | Taken for a particle | Choose *Repeating crystal only* in the ASE window, or set the periodicity again |
| A particle less than 5 Å from its own copies | Taken for a crystal | Choose *Exactly the atoms shown*, or make it finite |
| A particle in an oblique cell in which no band parallel to a cell face is empty | Taken for a crystal | As above |

The rule looks only at distances. It does not know about chemistry, and it is applied only to
structures whose file claims that they repeat.

## 11. Guards against lost, doubled and phantom atoms

| Danger | Cause | Guard |
| --- | --- | --- |
| Atoms lost or doubled in a supercell | Rounding at cell faces | Atom count equals $\lvert\det P\rvert$ times the original (section 4) |
| Atom left out of the potential | abTEM 1.0.10 folds a coordinate of $-10^{-17}$ Å to the far face, which belongs to no slice | Coordinates within $10^{-9}$ Å of zero are set to zero, and the atoms in all slices are counted |
| Phantom neighbours of a particle | A finite specimen treated as repeating | `periodic=False` for finite specimens, and atoms outside the box stop the run |
| A second layer above a sheet | The vacuum direction repeated or folded | Row 3 of $P$ must be $`[0\,0\,1]`$, and the sheet must fit its cell |
| A crystal bent to fit | Automatic strain | No transformation is allowed, and the cell is checked (section 5) |
| Bonds drawn to wrong neighbours | Periodic images missed | `specimen.model.bonded_pairs` searches all images within reach, and gives the same pairs as ASE's neighbour list *(tested)* |

The bond search uses the same argument as the cut: a pair closer than the reach $\varrho$ has an image number of
at most $`\lceil\varrho/h_k\rceil`$, because its fractional coordinates differ by less than $`\varrho/h_k + 1`$. It is for display
only and has no effect on a simulation.

## 12. Where each statement is implemented and tested

| Statement | Code | Test |
| --- | --- | --- |
| Zone axes and plane normals | `orientation.zone_axis_direction`, `plane_normal_direction` | `test_orientation.py`, `test_scientific_geometry.py` |
| Exact supercells only | `backend._prepare_potential` | `test_scientific_resolution.py`, `test_scientific_pipeline.py` |
| Accepted and refused examples of section 5 and 6 | as above, `core.specimen_tools.zone_axis_view` | `test_documented_mathematics.py`, `test_core.py` |
| Atom count and determinant | `backend._prepare_potential` | `test_scientific_resolution.py`, `test_documented_mathematics.py` |
| No atom lost to rounding | `backend._prepare_potential` | `test_scientific_resolution.py` |
| Tilt-safe box | `core.specimen_tools.fit_tilt_safe_box` | `test_core.py`, `test_documented_mathematics.py` |
| Complete cuts | `core.specimen_tools.cut_finite_specimen` | `test_core.py`, `test_documented_mathematics.py` |
| Particle or crystal, joining | `particle.isolated_copy`, `as_viewed` | `test_particle.py`, `test_documented_mathematics.py` |
| Bond search | `specimen.model.bonded_pairs` | `test_specimen.py` |

Diagrams: `python docs/figures/math_figures.py`.

## 13. References

1. G. L. W. Hart and R. W. Forcade, "Algorithm for generating derivative structures", *Phys. Rev. B*
   **77**, 224115 (2008). [doi:10.1103/PhysRevB.77.224115](https://doi.org/10.1103/PhysRevB.77.224115).
   Integer matrices, supercells and their index.
2. M. I. Aroyo (ed.), *International Tables for Crystallography*, vol. A, *Space-group symmetry*, 2nd online
   edition, IUCr (2016). [doi:10.1107/97809553602060000114](https://doi.org/10.1107/97809553602060000114)
3. U. Shmueli (ed.), *International Tables for Crystallography*, vol. B, *Reciprocal space*, IUCr (2010).
   [doi:10.1107/97809553602060000108](https://doi.org/10.1107/97809553602060000108)
4. M. De Graef, *Introduction to Conventional Transmission Electron Microscopy*, Cambridge University
   Press (2003). [doi:10.1017/CBO9780511615092](https://doi.org/10.1017/CBO9780511615092).
   Crystallography for microscopists.
5. E. J. Kirkland, *Advanced Computing in Electron Microscopy*, 2nd edition, Springer (2010).
   [doi:10.1007/978-1-4419-6533-2](https://doi.org/10.1007/978-1-4419-6533-2). Periodic boxes and
   sampling in multislice calculations.
6. ASE and abTEM: references 6 and 7 of
   [Mathematical foundations](MATHEMATICAL_FOUNDATIONS.md#14-references).

What ASE and abTEM do was read from the source of the installed versions: ASE 3.29.0 and 3.30.0,
abTEM 1.0.10 and 1.1.0.
