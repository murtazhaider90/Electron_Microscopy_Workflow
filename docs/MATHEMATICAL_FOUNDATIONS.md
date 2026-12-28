# Mathematical foundations of orientation

This page derives how the workbench turns a specimen, and proves that the structure given
to the beam is the structure on screen. It covers rotations, projection and image arrays.
[Crystallography](CRYSTALLOGRAPHY.md) covers lattices, periodic boxes and specimen
preparation.

Each section separates three things: **established** mathematics, what **ASE or abTEM**
does, and what is **this project's** own algorithm or policy. Numbers in the examples are
computed by the program and checked by `tests/test_documented_mathematics.py` each time
the tests run.

## Contents

1. [Symbols and conventions](#1-symbols-and-conventions)
2. [Coordinates and frames](#2-coordinates-and-frames)
3. [Rows, columns, active and passive](#3-rows-columns-active-and-passive)
4. [Rotations](#4-rotations)
5. [Euler angles and why they are not used](#5-euler-angles-and-why-they-are-not-used)
6. [Axis, angle and Rodrigues' formula](#6-axis-angle-and-rodrigues-formula)
7. [Building a view from a beam direction](#7-building-a-view-from-a-beam-direction)
8. [Projection onto the screen](#8-projection-onto-the-screen)
9. [From the screen to the beam](#9-from-the-screen-to-the-beam)
10. [What a rotation preserves](#10-what-a-rotation-preserves)
11. [Rounding errors and their correction](#11-rounding-errors-and-their-correction)
12. [Image arrays](#12-image-arrays)
13. [Where each statement is implemented and tested](#13-where-each-statement-is-implemented-and-tested)
14. [References](#14-references)

## 1. Symbols and conventions

| Symbol | Meaning | Unit |
| --- | --- | --- |
| $r$ | Position of one atom, a **row** of three Cartesian coordinates | Å |
| $R$ | All positions, one atom in each row, $N \times 3$ | Å |
| $A$ | View matrix, $3 \times 3$. Its columns are $`e_1, e_2, e_3`$ | |
| $`e_1, e_2, e_3`$ | Screen right, screen up and the beam axis, in specimen coordinates | |
| $q = rA$ | The same atom in view coordinates: right, up, depth | Å |
| $H$ | Cell matrix. Its **rows** are the lattice vectors $`a_1, a_2, a_3`$ | Å |
| $s$ | Fractional coordinates of an atom, $r = sH$ | |
| $I$ | Identity matrix | |
| $\lVert\cdot\rVert$, $`\lVert\cdot\rVert_F`$ | Euclidean length of a vector, Frobenius norm of a matrix | |
| $u$ | Unit round-off of double precision, $2^{-53} \approx 1.1 \times 10^{-16}$ | |

Angles are in degrees where a user types them and in radians in the formulas. The
beam travels along $+z$ in the frame of the calculation.

## 2. Coordinates and frames

**Established.** A position can be written in Cartesian coordinates $r$ or in fractions of
the lattice vectors, $s$. With lattice vectors as rows of $H$,

```math
r = s H, \qquad s = r H^{-1}, \qquad \det H \neq 0 .
```

$H$ has an inverse exactly when the three vectors do not lie in one plane.

**ASE** stores Cartesian positions as rows (`atoms.positions`) and the lattice vectors as
rows (`atoms.cell`). Everything here follows that choice.

Three frames occur:

- the **specimen frame**, in which the file's coordinates are given;
- the **view frame**, spanned by screen right, screen up and the beam axis;
- the **calculation box**, whose edges are parallel to the axes of the view frame.

![Four atoms drawn in the specimen frame with axes x, y, z, and the same atoms in the view frame with axes right, up and beam axis.](images/math_frames.svg)

The running example is a deliberately lopsided group of four different atoms, so that a
mirror image or a swapped axis cannot go unnoticed:

| Atom | $x$ | $y$ | $z$ (Å) |
| --- | --- | --- | --- |
| Au | 0 | 0 | 0 |
| Cu | 2.7 | 0.6 | 1.1 |
| Si | −1.4 | 2.9 | 0.4 |
| C | 0.7 | −2.1 | 2.6 |

## 3. Rows, columns, active and passive

**Established.** Take an orthonormal right-handed set $`e_1, e_2, e_3`$. The coordinates of
$r$ along these directions are the scalar products $`r \cdot e_k`$. With the $`e_k`$ as columns
of $A$,

```math
q = r A, \qquad q_k = r \cdot e_k .
```

This one product has two readings:

- **Passive.** The atom stays where it is, and $q$ are its coordinates in the view frame.
- **Active.** The frame stays where it is, and the atom moves to $q$.

The numbers are the same. The viewer uses the passive reading to draw atoms. The simulation
uses the active reading: it moves the atoms so that the fixed beam meets them from the right
side. Because both use the same product with the same matrix, they cannot disagree
([section 9](#9-from-the-screen-to-the-beam)).

Many textbooks write positions as columns, $q^\mathsf{T} = A^\mathsf{T} r^\mathsf{T}$. The matrix of
a textbook is therefore the **transpose** of the one here. The transpose of a rotation is
its inverse, so mixing the two conventions turns the specimen the wrong way while it still
looks like a valid rotation.

![A row of x, y, z times the view matrix gives right, up and depth. The columns of the matrix are screen right, screen up and the beam axis.](images/math_view_matrix.svg)

**Rules of the row convention.**

- Successive rotations are written from left to right: first $`M_1`$, then $`M_2`$ is $`r M_1 M_2`$.
- A factor on the right turns about axes fixed **on screen**. That is what a mouse drag
  needs.
- A factor on the left turns about axes fixed **in the specimen**.

**Example.** ASE writes a view as a string. `rotate("31x,-17y,63z")` gives

```math
A = \begin{bmatrix} 0.4342 & 0.8521 & 0.2924 \\ -0.8321 & 0.2550 & 0.4925 \\ 0.3451 & -0.4571 & 0.8197 \end{bmatrix}
```

and the copper atom at $(2.7, 0.6, 1.1)$ appears 1.053<!--=cu_right--> Å to the right of the gold atom,
1.951<!--=cu_up--> Å above it and at depth 1.987<!--=cu_depth--> Å.

## 4. Rotations

**Established.** The matrices that keep all lengths and angles satisfy

```math
A^\mathsf{T} A = I .
```

They form the orthogonal group O(3). Taking determinants gives $(\det A)^2 = 1$, so
$\det A = \pm 1$. The matrices with $\det A = +1$ are the rotations. They form the special
orthogonal group **SO(3)**: the product of two rotations is a rotation, and the inverse
$A^{-1} = A^\mathsf{T}$ is one too. A matrix with $\det A = -1$ contains a mirror and turns a
right-handed crystal into a left-handed one.

In the row convention, the rotations by $\theta$ about the Cartesian axes are

```math
X(\theta) = \begin{bmatrix} 1 & 0 & 0 \\ 0 & \cos\theta & \sin\theta \\ 0 & -\sin\theta & \cos\theta \end{bmatrix},\quad
Y(\theta) = \begin{bmatrix} \cos\theta & 0 & -\sin\theta \\ 0 & 1 & 0 \\ \sin\theta & 0 & \cos\theta \end{bmatrix},\quad
Z(\theta) = \begin{bmatrix} \cos\theta & \sin\theta & 0 \\ -\sin\theta & \cos\theta & 0 \\ 0 & 0 & 1 \end{bmatrix}.
```

A positive angle about $z$ turns $x$ towards $y$: $`(1,0,0)\,Z(90°) = (0,1,0)`$.

**ASE** uses exactly these three matrices in `ase.utils.rotate`, multiplied from left to
right in the order of the string.

**This project's policy.** A view matrix is checked and never repaired.
`backend._validated_view_axes` accepts it only if it is a finite $3\times3$ matrix, all
elements of $A^\mathsf{T}A - I$ are below $10^{-6}$ and $\lvert\det A - 1\rvert$ is below $10^{-6}$. The
standalone viewer is stricter, with $10^{-10}$. A mirrored, stretched or sheared matrix stops
the run instead of producing an image.

The first bound is wide enough for matrices that a user copied with seven digits. It limits
the possible error: for a deviation of $10^{-6}$ in each element, lengths change by less than
2 parts in $10^6$, which is $10^{-4}$ Å across a 50 Å particle.

## 5. Euler angles and why they are not used

**Established.** Every rotation can be split into three rotations about given axes. The
split depends on the order, because rotations do not commute. Turning by 90° about $x$ and
then by 90° about $y$ gives a different result from the reverse order:

```math
X(90°)\,Y(90°) = \begin{bmatrix} 0 & 0 & -1 \\ 1 & 0 & 0 \\ 0 & -1 & 0 \end{bmatrix}, \qquad Y(90°)\,X(90°) = \begin{bmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ 1 & 0 & 0 \end{bmatrix} .
```

One is a full 120<!--=order_angle-->° turn away from the other.

Three angles also fail to describe some orientations uniquely. If the middle angle is 90°,
the first and the third axis coincide, and only the sum or difference of the other two
angles matters ("gimbal lock"). For example, `rotate("25x,90y,0z")` and
`rotate("0x,90y,-25z")` are the same matrix. Near such an orientation, a small change of the
view makes the angles jump.

**ASE** offers `ase.utils.irotate`, which returns $x$, $y$ and $z$ angles for a matrix. The ASE
window uses it to fill its rotation dialog.

**This project's policy.** Angles are an input and a display, never a store. A typed angle
is converted to a matrix once. From then on only the matrix is passed on, saved in projects
and used for the simulation. Two reasons:

1. **Rounding on screen.** Fields that show one decimal lose information. Passing 1000 random
   views through angles rounded to 0.1° moved atoms 50 Å from the centre by up to
   0.09<!--=round_shift--> Å. That is a noticeable fraction of an atomic distance, although no digit on
   screen looks wrong.
2. **Hidden conventions.** Order, sign and fixed or moving axes all have to match. A matrix
   carries no such choices.

`backend.apply_xyz_rotation` still accepts angles, in the fixed order $x$, $y$, $z$, for scripts
written for early versions.

## 6. Axis, angle and Rodrigues' formula

**Established.** Euler's theorem says that every rotation in three dimensions is a turn by
some angle $\theta$ about some unit axis $n$. Split a vector $p$ into its part along $n$, which stays,
and its part across, which turns in its plane:

```math
p' = p_\parallel + \cos\theta\; p_\perp + \sin\theta\; (n \times p),
\qquad p_\parallel = (p\cdot n)\,n, \quad p_\perp = p - p_\parallel .
```

Collecting terms gives Rodrigues' formula

```math
p' = \cos\theta\; p + \sin\theta\; (n \times p) + (1-\cos\theta)(p\cdot n)\,n .
```

With the matrix $K$ defined by $K p^\mathsf{T} = (n\times p)^\mathsf{T}$, the same rotation is

```math
M = I + \sin\theta\, K + (1-\cos\theta)\,K^2,
\qquad K = \begin{bmatrix} 0 & -n_3 & n_2 \\ n_3 & 0 & -n_1 \\ -n_2 & n_1 & 0 \end{bmatrix},
```

acting on columns. On rows it acts as $p' = p M^\mathsf{T}$. Since $K^\mathsf{T} = -K$, transposing $M$ is the
same as changing the sign of $\theta$ or of $n$.

**M is a rotation.** For a unit axis $K^3 = -K$. Multiplying out,
$`M^\mathsf{T}M = I - \sin^2\theta\,K^2 + 2(1-\cos\theta)K^2 + (1-\cos\theta)^2 K^4`$, and with $K^4 = -K^2$ the
factor of $K^2$ is $-\sin^2\theta + 2(1-\cos\theta) - (1-\cos\theta)^2 = 0$. So $M^\mathsf{T}M = I$. The determinant
is continuous in $\theta$ and equals 1 at $\theta = 0$, so it is 1 everywhere.

**ASE.** `Atoms.rotate(angle, axis)` evaluates the vector form on every atom, in the shape
`c*p - cross(p, s*n) + outer(dot(p, n), (1-c)*n)`. Calling it for $x$, $y$ and $z$ in turn gives the
same positions as multiplying by `ase.utils.rotate("…x,…y,…z")` *(tested)*.

**This project: dragging with the mouse.** `View.rotate(dx, dy)` receives the drag in radians,
$`d_x`$ to the right and $`d_y`$ downwards. It builds $M$ for the angle and axis

```math
\theta = \sqrt{d_x^2 + d_y^2}, \qquad n = -\frac{(d_y,\, d_x,\, 0)}{\theta},
```

and multiplies on the right: $A \leftarrow A M$. The minus sign belongs to the row convention.
Used on rows from the right, $M$ turns by $-\theta$ about $n$, which is $+\theta$ about
$`(d_y, d_x, 0)/\theta`$. A drag to the right by 0.3 rad takes the point $(0,0,1)$ facing the user to
$`(\sin 0.3, 0, \cos 0.3) = (0.2955<!--=drag_x-->, 0, 0.9553<!--=drag_z-->)`$: the near side follows the pointer. A
drag down moves the near side down. The axis always lies in the screen, so a drag never adds a roll
of its own in a single step.

ASE's window writes out the same rotation for a drag of the mouse, with 0.01 rad per pixel.
The two matrices agree to the last digits *(tested)*. `View.roll` turns clockwise about the
beam axis.

## 7. Building a view from a beam direction

**Established.** Given a direction $d$ and any vector $w$ not parallel to it, cross products
give a right-handed orthonormal set:

```math
e_3 = \frac{d}{\lVert d\rVert}, \qquad
e_1 = \frac{w \times e_3}{\lVert w \times e_3\rVert}, \qquad
e_2 = e_3 \times e_1 .
```

$`e_1`$ is perpendicular to $`e_3`$ by construction. $`e_2`$ is perpendicular to both and has length 1,
because $`e_3`$ and $`e_1`$ are perpendicular unit vectors. The set is right-handed:
$`\det A = e_1\cdot(e_2\times e_3) = e_1 \cdot e_1 = 1`$, where $`e_2\times e_3 = (e_3\times e_1)\times e_3 = e_1`$.

**This project.** `orientation.set_view_axes` uses $w = y$, so that $y$ points up on screen
wherever possible, and $w = x$ if the beam is within about 8° of $y$ ($`\lvert e_3\cdot y\rvert > 0.99`$).
The construction loses accuracy when $w$ and $d$ are nearly parallel, because
$`\lVert w\times e_3\rVert = \sin\angle(w, e_3)`$ then is a small difference of large numbers. The switch keeps
this sine above 0.14, so at most one decimal digit is lost.

The beam direction fixes only two of the three degrees of freedom. The third is the **roll**
about the beam. It does not change the physics, but it decides whether a crystal fits a
rectangular box. `core.specimen_tools.zone_axis_view` therefore picks the roll differently;
see [Crystallography](CRYSTALLOGRAPHY.md#6-choosing-the-roll).

## 8. Projection onto the screen

**Established.** An orthographic projection along $`e_3`$ keeps $`(q_1, q_2)`$ and drops the depth.
It is the limit of a perspective view from infinitely far away. Parallel lines stay parallel,
and size does not depend on depth. It is the right choice here, because the illuminating
electrons travel in parallel too.

**This project.** `View.project` puts atom $r$ at the pixel

```math
P_x = \tfrac{W}{2} + t_x + k\,(q_1 - c_1), \qquad
P_y = \tfrac{h}{2} + t_y - k\,(q_2 - c_2),
```

with the window size $W \times h$, the zoom $k$ in pixels per Å, the pan $`(t_x, t_y)`$ and the view
coordinates $c$ of the point that the view turns about. Pixel rows count downwards, hence the
minus sign. Zoom, pan and centre act **after** the rotation and never enter $A$, so they cannot
change a simulation.

ASE's window does the same with `scale * axes * (1, -1, 1)`.

**Depth.** The set right, up, $`e_3`$ is right-handed, so $`e_3`$ points **towards** the
observer. The atom with the largest $`q_3`$ is drawn in front. `View.pick` returns the atom under the
pointer whose sphere comes closest to the observer: for a sphere of radius $\rho$ pixels at
distance $\delta \le \rho$ from the pointer, that height is $`k q_3 + \sqrt{\rho^2 - \delta^2}`$.

**Which way the electrons go.** The simulation moves the wave towards larger $`q_3`$. The
electrons therefore leave the specimen on the side that faces the observer. The image is the
exit side seen from the detector, not from the electron source.

## 9. From the screen to the beam

`backend.apply_view_rotation` prepares the structure for the engine in four steps:

1. Copy the atoms. The original is never changed.
2. Replace all positions by $R A$. Fixed-atom constraints are ignored for this step, because
   they are meant for relaxations.
3. If the specimen repeats, replace the cell by $H A$. If it does not, keep its box.
4. Move all atoms by one common vector, so that they are centred in the box.

**Proposition.** *Except for one common shift, the first two coordinates of every atom in the
calculation equal its position on screen in Å.*

*Proof.* The viewer draws atom $i$ at $`(q_1, q_2)`$ of $`r_i A`$, times a zoom and plus a shift that is
the same for all atoms. The calculation uses $`r_i A + t`$ with the same $A$, bit for bit, and one
vector $t$. abTEM is called with `plane="xy"` and `origin=(0, 0, 0)`, so it adds no rotation or
shift of its own, and it moves the wave along the third axis. For every pair of atoms the difference
of the first two coordinates is therefore $`(r_i - r_j)A`$ in both cases. ∎

The common shift moves the whole image within a frame of vacuum, or, for a repeating
specimen, moves the origin within a period. Neither changes the picture of the specimen. The
argument uses no property of the elements or the arrangement, so it holds for every structure.

**The angle check outside the program.** The proposition is about formulas. That the drawn
picture and the image agree in practice was checked by reading the atom positions off ASE's own
canvas. See [Verification](VERIFICATION.md#is-it-the-angle-you-see).

**A direct product instead of angles.** The step from the viewer to the engine is a copy of nine
numbers. It has no choice of convention in it and adds no rounding beyond one matrix product.
[Section 5](#5-euler-angles-and-why-they-are-not-used) gives the size of the error that a
detour through angles can cause.

**Compared with ASE's own rotation functions:**

| | What it does | Difference from the workbench |
| --- | --- | --- |
| `ase.utils.rotate` | Angles to matrix | The ASE window's own view matrix comes from it |
| `Atoms.rotate` | One turn about one axis, on the atoms | Same result for the same rotation *(tested)*. A general view needs up to three calls or an extracted axis |
| `Atoms.rotate(..., rotate_cell=True)` | Also turns the lattice | The workbench always does this for repeating specimens, and refuses to turn the atoms of a crystal without its lattice |
| `Atoms.euler_rotate` | $z$–$x$–$z$ angles, documented as rotating the frame | Not used: sign and order differ from the view string |

## 10. What a rotation preserves

**Established.** Let $`r_i' = r_i A + t`$ with $A$ in SO(3).

*Distances.* $`\lVert r_i' - r_j'\rVert^2 = (r_i-r_j)AA^\mathsf{T}(r_i-r_j)^\mathsf{T} = \lVert r_i-r_j\rVert^2`$, since $AA^\mathsf{T} = I$.

*Angles.* Scalar products of differences are unchanged by the same step, and an angle is a
function of scalar products and lengths.

*Handedness.* For three difference vectors as rows of a matrix $D$, the signed volume is $\det D$.
After the rotation it is $`\det(DA) = \det D\,\det A = \det D`$. The sign, and so left or right, is kept.

*Conversely,* if all distances and the sign of one non-zero volume are kept, the change was a
rotation and a shift. So checking distances and one signed volume is a complete test of rigidity.
The tests do exactly that.

**Example.** After turning the four atoms by the matrix of section 3, the Au–Cu distance is
2.9766<!--=au_cu--> Å, the angle Cu–Au–Si is 99.53<!--=cu_au_si-->° and the signed volume of the three
vectors from gold is 25.979<!--=volume--> Å³, the same as before. A mirrored copy would have the
opposite sign of the volume and the same distances. For this reason the tests need an asymmetric
specimen with different elements: on a symmetric cluster a mirror would pass unnoticed.

## 11. Rounding errors and their correction

**One product.** Each coordinate of $rA$ is a sum of three products. The standard bound for its
rounding error is $`\gamma_3 \sum_k \lvert r_k\rvert\lvert A_{kj}\rvert \le \sqrt{3}\,\gamma_3 \lVert r\rVert`$ with
$`\gamma_3 = 3u/(1-3u)`$. For an atom 200 Å from the origin this is about $1.2\times10^{-13}$ Å. In 100 000
random atoms within ±200 Å, the largest error of a coordinate was below 1e-13<!--<error_position--> Å, and
no distance changed by more than 3e-13<!--<error_distance--> Å. An atom is about $10^{13}$ times larger.

**Many products.** A drag multiplies the matrix hundreds of times. The errors of the products
add up, and the matrix slowly stops being orthonormal. The specimen would be sheared by a tiny
amount, and a strict check would eventually refuse it.

**Established: the nearest rotation.** Write the singular value decomposition $B = U\Sigma V^\mathsf{T}$ with
orthogonal $U$, $V$ and non-negative $\Sigma$. For every orthogonal $Q$,

```math
\lVert B - Q\rVert_F^2 = \lVert B\rVert_F^2 + 3 - 2\,\mathrm{tr}(Q^\mathsf{T}B)
\quad\text{and}\quad
\mathrm{tr}(Q^\mathsf{T}U\Sigma V^\mathsf{T}) = \sum_k \Sigma_{kk}\,(V^\mathsf{T}Q^\mathsf{T}U)_{kk} \le \sum_k \Sigma_{kk},
```

because no element of an orthogonal matrix exceeds 1. Equality holds for $Q = UV^\mathsf{T}$. So
$UV^\mathsf{T}$, the orthogonal factor of the polar decomposition, is the orthogonal matrix closest to
$B$ [1, 2, 3]. If $\det B > 0$, it is a rotation, since $\det(UV^\mathsf{T})$ and $\det B$ have the
same sign.

**This project.** After every turn, `View._turn` replaces the product by $UV^\mathsf{T}$. Unlike
Gram–Schmidt orthogonalisation, this treats the three axes alike. For the example matrix with
random errors of about 0.001 in each element, the corrected matrix is at a distance of
2.00<!--=polar_distance--> × 10⁻³ from the disturbed one with the polar factor, and
2.40<!--=schmidt_distance--> × 10⁻³ with Gram–Schmidt.

The correction cannot hide a mistake: a product of two rotations has $\det B \approx 1$, and the
result is checked again to $10^{-10}$ before it is stored.

**Measured drift.** 100 000 random drags of about 1° each, which is far more than a session:

| | Largest element of $A^\mathsf{T}A - I$ |
| --- | --- |
| Plain products | below 1e-11<!--<drift_plain--> |
| With the correction after every step | below 1e-14<!--<drift_svd--> |

The two matrices differed by less than 1e-11<!--<drift_apart-->, so the correction does not
change the view that the user chose.

**Where the matrix is not corrected.** A matrix handed to the simulation, loaded from a project
or typed in a script is only checked. Changing it silently would break the rule that the
simulated view is the displayed one.

## 12. Image arrays

**abTEM** stores a two-dimensional field as `array[i, j]`, the value at the point

```math
(x, y) = (i\,\Delta x,\; j\,\Delta y), \qquad \Delta x = \frac{L_x}{N_x}, \quad \Delta y = \frac{L_y}{N_y},
```

for a box of $`L_x \times L_y`$ with $`N_x \times N_y`$ points. The first index runs along $x$. The samples
are at the points themselves, not at the centres of pixels: index 0 is $x = 0$, and $`x = L_x`$ is the
same point again through periodicity.

**Image files** and plotting programs store `image[row, column]`, with row 0 at the top.

**Proposition.** *The map `np.flipud(array.T)` puts screen right along increasing columns and
screen up along decreasing rows.*

*Proof.* The transpose moves $x$ to the second index: `T[j, i] = array[i, j]`. Reversing the first
index gives `S[N_y − 1 − j, i] = array[i, j]`. A larger $x$ is a larger $i$, so a larger column. A
larger $y$ is a larger $j$, so a smaller row, which is higher up. ∎

![A grid labelled with abTEM indices and the same grid labelled with image rows and columns. The point [3,2] becomes [1,3].](images/math_image_array.svg)

Shown without any change, the array appears turned clockwise by a quarter turn. A transpose alone
would put $x$ right but $y$ downwards, which is a mirror image. Transpose and flip are two
reflections, and together they make a rotation: `np.flipud(array.T)` equals `np.rot90(array)`, a
quarter turn back. No mirror remains.

**Example.** A box of 12.8 Å with 64 points has $\Delta = 0.2$ Å. An atom at $x = 3.0$ Å, $y = 7.4$ Å is at
`array[15, 37]`, and in the image at row $63 - 37 = 26$ and column 15: (26, 15) *(tested)*.

**This project.** `backend.abtem_array_to_ase_screen` applies this map, and nothing else does. It is
applied to the finished image, after all physics. Diffraction patterns use the same map, with $`k_x`$
and $`k_y`$ in place of $x$ and $y$.

**Physical aspect ratio.** The number of points is the same along both sides, so
$\Delta x \ne \Delta y$ when $`L_x \ne L_y`$. The stored array then is not a picture with square pixels. The
record holds both pixel sizes, and the result view stretches the picture to its physical size. For
finite specimens in the ASE window, `particle.as_viewed` widens the empty box to a square.

**Separation of the two kinds of change.** These change the specimen, are applied to atoms
and are recorded: the view matrix, the common shift, repeating, cutting, boxes. These change only
a picture and never reach the engine: transpose and flip, zoom, pan, brightness, colours,
compression of diffraction patterns, scale bars.

## 13. Where each statement is implemented and tested

| Statement | Code | Test |
| --- | --- | --- |
| Coordinates are $rA$; the engine gets the same matrix | `backend.apply_view_rotation`, `specimen.model.View.project` | `test_rotation_policy.py`, `test_specimen.py`, `test_scientific_geometry.py` |
| Rotations are checked, not repaired | `backend._validated_view_axes`, `specimen.model.validated_axes` | `test_scientific_geometry.py`, `test_documented_mathematics.py` |
| Same rotation as ASE | `ase.utils.rotate`, `Atoms.rotate` | `test_documented_mathematics.py`, `test_scientific_geometry.py` |
| Dragging follows the pointer and equals ASE's drag | `specimen.model.View.rotate`, `roll` | `test_documented_mathematics.py` |
| Correction to the nearest rotation | `specimen.model.View._turn` | `test_documented_mathematics.py` |
| View from a direction | `orientation.set_view_axes` | `test_orientation.py` |
| Distances and handedness are kept | `backend.apply_view_rotation` | `test_scientific_geometry.py`, `test_scientific_resolution.py` |
| Image rows and columns | `backend.abtem_array_to_ase_screen` | `test_rotation_policy.py`, `test_core.py`, `test_documented_mathematics.py` |
| The matrix survives saving and loading exactly | `application.project_store`, `core.models` | `test_core.py`, `test_application.py` |
| ASE's drawing and the micrograph agree | whole program | `test_ase_gui_end_to_end.py` |

## 14. References

1. N. J. Higham, "Computing the polar decomposition, with applications", *SIAM J. Sci. Stat.
   Comput.* **7**, 1160 (1986). [doi:10.1137/0907079](https://doi.org/10.1137/0907079)
2. P. H. Schönemann, "A generalized solution of the orthogonal Procrustes problem",
   *Psychometrika* **31**, 1 (1966). [doi:10.1007/BF02289451](https://doi.org/10.1007/BF02289451)
3. K. Fan and A. J. Hoffman, "Some metric inequalities in the space of matrices", *Proc. Am.
   Math. Soc.* **6**, 111 (1955).
   [doi:10.1090/S0002-9939-1955-0067841-7](https://doi.org/10.1090/S0002-9939-1955-0067841-7)
4. W. Kabsch, "A solution for the best rotation to relate two sets of vectors", *Acta Cryst.* A
   **32**, 922 (1976). [doi:10.1107/S0567739476001873](https://doi.org/10.1107/S0567739476001873).
   The same mathematics, for comparing two structures.
5. D. Goldberg, "What every computer scientist should know about floating-point arithmetic",
   *ACM Comput. Surv.* **23**, 5 (1991).
   [doi:10.1145/103162.103163](https://doi.org/10.1145/103162.103163)
6. A. H. Larsen *et al.*, "The atomic simulation environment", *J. Phys.: Condens. Matter* **29**,
   273002 (2017). [doi:10.1088/1361-648X/aa680e](https://doi.org/10.1088/1361-648X/aa680e)
7. J. Madsen and T. Susi, "The abTEM code: transmission electron microscopy from first
   principles", *Open Res. Europe* **1**, 24 (2021).
   [doi:10.12688/openreseurope.13015.2](https://doi.org/10.12688/openreseurope.13015.2)

What ASE and abTEM do was read from the source of the installed versions: ASE 3.29.0 and 3.30.0,
abTEM 1.0.10 and 1.1.0.
