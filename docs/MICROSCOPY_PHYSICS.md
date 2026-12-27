# Physics of the simulated microscope

This page derives the equations behind every image, pattern and scan, from the electron's wave
equation to the numbers in a result. Orientation and lattices have their own pages:
[Mathematical foundations](MATHEMATICAL_FOUNDATIONS.md) and
[Crystallography](CRYSTALLOGRAPHY.md).

Each section separates **established** physics, what **abTEM** calculates, what **ASE**
provides, and what **this project** adds. The scattering calculation is abTEM's. This project
chooses the box, converts units, moves the focus reference, checks limits and labels the
results.

Numbers in the examples, and the formulas compared with abTEM, are recomputed by
`tests/test_documented_physics.py`. Numbers marked *(measured)* come from longer runs that are
named beside them.

## Contents

1. [Symbols and units](#1-symbols-and-units)
2. [Fast electrons](#2-fast-electrons)
3. [The potential of the specimen](#3-the-potential-of-the-specimen)
4. [Multislice](#4-multislice)
5. [The exit wave](#5-the-exit-wave)
6. [The lens](#6-the-lens)
7. [Partial coherence](#7-partial-coherence)
8. [Image, dose and noise](#8-image-dose-and-noise)
9. [Diffraction with a parallel beam](#9-diffraction-with-a-parallel-beam)
10. [The focused probe](#10-the-focused-probe)
11. [STEM](#11-stem)
12. [4D-STEM, centre of mass and DPC](#12-4d-stem-centre-of-mass-and-dpc)
13. [PRISM](#13-prism)
14. [Thermal vibration](#14-thermal-vibration)
15. [Beam tilt and thickness series](#15-beam-tilt-and-thickness-series)
16. [What is not included](#16-what-is-not-included)
17. [Where each statement is implemented and
    tested](#17-where-each-statement-is-implemented-and-tested)
18. [References](#18-references)

## 1. Symbols and units

| Symbol | Meaning | Unit here |
| --- | --- | --- |
| $E$ | Kinetic energy of the electrons: accelerating voltage times $e$ | eV |
| $\lambda$, $\sigma$ | Wavelength, interaction constant | Å, rad/(V Å) |
| $\gamma$, $\beta$ | Relativistic mass over rest mass, speed over speed of light | |
| $V$, $v$ | Electrostatic potential, its projection along the beam | V, V Å |
| $r$, $z$ | Position across the beam (screen right, screen up), depth along it | Å |
| $k$ | Spatial frequency across the beam, $\lvert k\rvert = 1/d$ | 1/Å |
| $\alpha = \lambda\lvert k\rvert$, $\phi$ | Scattering angle and its direction, from screen right towards screen up | rad |
| $\Delta f$ | Defocus, **positive for underfocus** | Å |
| $`C_{nm}, \phi_{nm}`$ | Aberration coefficients and their directions | Å, rad |
| $\Delta$, $`\alpha_s`$ | Focus spread, angular spread of the illumination, both 1/e half-widths | Å, rad |
| $`\alpha_0`$ | Semi-angle of the probe | rad |
| $D$ | Dose | e⁻/Å² |
| $u$ | Root mean square displacement of an atom along **one** axis | Å |

Fourier transforms use $`\exp(-2\pi i\,k\cdot r)`$ forwards, without other factors of $2\pi$. A
plane wave moving along $+z$ is $`\exp(2\pi i z/\lambda)`$. With this sign, a positive
potential advances the phase.

The core API takes kV, Å, mrad and degrees. abTEM takes eV, Å, mrad and radians.
`SimulationRequest.to_backend_kwargs` and `engine.options_from` convert them. The [science
notes](SCIENCE_NOTES.md#signs-and-units) list the units shown in the window.

**ASE** provides the atoms, and its table of constants (`ase.units`) from which both abTEM and
this project compute $\lambda$. ASE simulates no microscope.

## 2. Fast electrons

**Established.** An electron accelerated through 200 kV moves at 0.695<!--=beta200--> of the speed of light,
so its momentum has to be relativistic. With $E$ here in joules, the energy–momentum relation
$`(E + m_0c^2)^2 = p^2c^2 + m_0^2c^4`$ and $\lambda = h/p$ give

```math
\lambda = \frac{h}{\sqrt{2 m_0 E\left(1 + \dfrac{E}{2 m_0 c^2}\right)}} .
```

**The wave equation.** Spin has little effect at these energies and small angles, so the
Klein–Gordon equation is enough [1]. For a stationary state of total energy
$`W = E + m_0c^2 = \gamma m_0c^2`$ in a potential $V$,

```math
\nabla^2\Psi + \frac{(W + eV)^2 - m_0^2c^4}{\hbar^2c^2}\,\Psi = 0 .
```

Expand the square. The part without $V$ is $(2\pi/\lambda)^2$. The part linear in $V$ is
$`2WeV/\hbar^2c^2 = 2meV/\hbar^2`$, with $`m = \gamma m_0`$. The part $(eV)^2$ is dropped.
Relative to the linear part it is $eV/2W$, which is 0.07<!--=dropped--> % at 1000 V and 200 kV. What remains
has the form of the Schrödinger equation with a relativistic mass and wavelength:

```math
\nabla^2\Psi + \left[\left(\frac{2\pi}{\lambda}\right)^2 + \frac{2me}{\hbar^2}V\right]\Psi = 0 .
```

**Paraxial equation.** Write $`\Psi = \psi(r,z)\,\exp(2\pi i z/\lambda)`$. The fast oscillation
is now separate, and $\psi$ changes slowly with $z$. Neglect $`\partial^2\psi/\partial z^2`$,
which also drops electrons scattered backwards:

```math
\frac{\partial\psi}{\partial z} = \left[\frac{i\lambda}{4\pi}\nabla_{\!\perp}^2 + i\sigma V\right]\psi,
\qquad
\sigma = \frac{2\pi m e\lambda}{h^2} .
```

So $\sigma$ is the phase gained per volt and Å. As a check, the wave number inside a constant
potential follows directly from the energy–momentum relation. Its change times $2\pi$ equals
$\sigma V$ for small $V$ (`test_interaction_constant_is_the_relativistic_phase`).

| $E$ | $\beta$ | $\lambda$ (Å) | $\sigma$ (10⁻³ rad/(V Å)) |
| --- | --- | --- | --- |
| 60 keV | 0.446<!--=beta60--> | 0.04866<!--=lambda60--> | 1.1357<!--=sigma60--> |
| 80 keV | 0.502<!--=beta80--> | 0.04176<!--=lambda80--> | 1.0087<!--=sigma80--> |
| 200 keV | 0.695<!--=beta200--> | 0.02508<!--=lambda200--> | 0.7288<!--=sigma200--> |
| 300 keV | 0.777<!--=beta300--> | 0.01969<!--=lambda300--> | 0.6526<!--=sigma300--> |

**abTEM** uses these two formulas (`energy2wavelength`, `energy2sigma`). **This project** has
its own copy of the wavelength, `engine.electron_wavelength`, for scan steps and angle limits.

**Where it fails.** Between 20 and 1500 kV, the accepted range, the wave equation holds. The
paraxial step weakens at large angles. [Section 4](#4-multislice) says how large that error is.

## 3. The potential of the specimen

### Scattering factors

**Established.** In the first Born approximation an atom scatters with the amplitude
$`\gamma f_e(g)`$, where $`g = 1/d`$ and

```math
f_e(g) = \frac{2\pi m_0 e}{h^2}\int V(\mathbf r)\,e^{-2\pi i\,\mathbf g\cdot\mathbf r}\,d^3r .
```

Read backwards, the potential is the transform of $`f_e`$ times $`h^2/(2\pi m_0 e) =`$ 47.878<!--=volts--> V
Å².

Poisson's equation connects the potential to the charge: the nucleus $Z$ minus the electron
cloud, whose transform is the X-ray scattering factor $`f_x`$. This gives the **Mott–Bethe
formula**

```math
f_e(g) = \frac{1}{2\pi^2 a_0}\,\frac{Z - f_x(g)}{g^2},
\qquad \frac{1}{2\pi^2a_0} = 0.0957\ \text{Å}^{-1},
```

with the Bohr radius $`a_0`$ (0.0957<!--=mott--> with $g$ in 1/Å). Tables that use $s = g/2$ have a quarter
of this factor. At large angles $`f_x`$ vanishes and $`f_e \propto Z/g^2`$: electrons see the
bare nucleus.

**Parametrizations.** $`f_e`$ is tabulated from calculations of free atoms and fitted with a
short formula. Three fits can be chosen:

| Name | Form | Remark |
| --- | --- | --- |
| `lobato` (default) [2] | $`\sum_{i=1}^5 a_i\,(2 + b_i g^2)/(1 + b_i g^2)^2`$ | Fulfils the Mott–Bethe formula by construction, so it has the correct limit at large $g$ |
| `kirkland` [3] | 3 Lorentzians and 3 Gaussians | Correct power law at large $g$ |
| `peng` [4] | 5 Gaussians | Falls too fast beyond the fitted range. Avoid it for high-angle detectors |

### Independent atoms

**Established.** The *independent-atom model* (IAM) adds up free, neutral, spherical atoms:
$`V(\mathbf r) = \sum_j V_j(\mathbf r - \mathbf r_j)`$. Bonds and charge transfer are missing.

**Mean inner potential.** The average of $V$ over a crystal is the transform at $g = 0$:

```math
V_0 = \frac{h^2}{2\pi m_0 e}\,\frac{1}{\Omega}\sum_j f_{e,j}(0),
\qquad f_e(0) = \frac{1}{3a_0}\int \rho(r)\,r^2\,d^3r .
```

The second equation follows from expanding $`f_x`$ in the Mott–Bethe formula to order $g^2$.
Here $\rho$ is the electron density of the atom and $\Omega$ the cell volume. The factor $r^2$
gives the outermost electrons the largest weight. Those are the ones that bonding rearranges.
Therefore the IAM can be good for diffracted beams and poor for $`V_0`$.

*Example.* For silicon $`f_e(0) =`$ 5.836<!--=si_f0--> Å. Eight atoms in a cube of 5.431 Å give $`V_0 =`$
13.95<!--=si_v0--> V, or a phase of 1.02<!--=si_phase--> rad for 100 Å at 200 kV. Holography measures about 9.3 V.
[Verification](VERIFICATION.md#strength-of-the-potential) compares five crystals. Do not derive
thickness from the phase between a specimen and vacuum.

This is a limit of the model, not of the program. Mizzi and Marks [22] add up published factors of
neutral atoms and get 13.8 V for silicon and 18.4 V for MgO, against 13.95 V and 18.55 V here. Factors
of Mg²⁺ and O²⁻ ions give them 12.6 V, close to the measured 13.0 V: MgO is wrong here because
its charge transfer is missing. O'Keeffe and Spence [23] explain why this number depends so much on
the outermost electrons. *(*`test_mean_inner_potential_is_a_sum_over_free_atoms`*)*

### Projection and slices

**Established.** A thin layer only needs the potential integrated through it,
$`v(r) = \int V\,dz`$. By the projection theorem, the transform of the full projection of an
atom is $`(h^2/2\pi m_0e)\,f_e(k)`$, evaluated in the plane across the beam.

**abTEM** offers two ways to cut atoms into slices:

- **Infinite projection** (default). The whole atom, projected from $-\infty$ to $\infty$, goes
  into the slice that holds its centre. It is computed with FFTs directly from $`f_e`$.
- **Finite projection.** Each slice gets the part of the atom inside it. This is closer to the
  truth for thin slices and slower. The potential is cut off smoothly at a finite radius, which
  loses a little of its total.

Slices are at most the requested thickness, 1 Å by default. abTEM 1.0.10 cuts the box into
equal parts. abTEM 1.1.0 moves the cuts between atomic planes, so slices are often thinner than
requested, with half slices at both ends of a crystal. The record holds the list
(`slice_thickness_angstrom`).

**Two consequences of the grid** that are easy to miss:

- *Atoms between grid points are blurred.* With infinite projection abTEM spreads each atom
  over the four nearest points, bilinearly. An atom half a pixel away from the grid along $x$
  scatters with the factor $`\cos(\pi k_x\Delta x)`$, apart from a correction of at most 2 %.
  Low angles hardly notice. High angles do: a single carbon atom under a 20 mrad probe at 200
  kV loses 43<!--=between256--> % of its signal between 80 and 135 mrad when it lies between the points of a
  0.059 Å grid, and 13<!--=between512--> % with 0.029 Å. Equal atoms can therefore differ in a dark-field image
  for no physical reason. The setting `projection="infinite_exact"` removes this error, see
  [Numerics](NUMERICS.md#atoms-between-grid-points).
- *The box wraps sideways.* All FFTs are periodic across the beam. For a finite specimen
  `periodic=False` stops atoms from being repeated, but the tail of an atom at the edge of the
  box still appears on the other side, and so does the wave. Vacuum around the specimen is the
  remedy.

**This project** passes only atoms that it has checked: exact boxes, no strain, and as many
atoms in the slices as in the specimen. See
[Crystallography](CRYSTALLOGRAPHY.md#11-guards-against-lost-doubled-and-phantom-atoms).

**Checked by** `test_mott_bethe_links_the_two_scattering_factors`,
`test_projected_potential_is_the_transform_of_the_scattering_factor`,
`test_mean_inner_potential_is_the_scattering_factor_at_zero`,
`test_infinite_and_finite_projection`, `test_the_box_wraps_sideways_even_for_a_finite_specimen`
and, against experiment, `test_silicon_111_scattering_factor`.

## 4. Multislice

**Established** [5, 6]. The paraxial equation has the form $`\partial_z\psi = (A + B)\psi`$
with free propagation $`A = (i\lambda/4\pi)\nabla_{\!\perp}^2`$ and the specimen
$B = i\sigma V$. Over a slice of thickness $\delta z$ the exact solution is an exponential of
the sum. It is split into a product:

```math
\psi(z+\delta z) = e^{\int(A+B)dz}\,\psi(z) \approx e^{A\,\delta z}\,e^{\int B\,dz}\,\psi(z) .
```

$A$ and $B$ do not commute, so one step has an error of order $`\delta z^2`$, and the whole
specimen one of order $\delta z$. Putting half of $A$ before and half after makes the error of
the whole one order better. This is Strang's splitting [7]. In a chain of equal slices the half
steps join, so the plain chain differs from it only at the two ends.

Each factor is simple in one of the two spaces.

**Transmission.** In real space the specimen multiplies the wave by a phase factor:

```math
t_n(r) = \exp\!\left[\,i\sigma v_n(r)\right] .
```

**Propagation.** In Fourier space $`\nabla_{\!\perp}^2`$ becomes $`-4\pi^2k^2`$, so free space
multiplies each component by the **Fresnel propagator**

```math
P(k) = \exp\!\left(-i\pi\lambda k^2\,\delta z\right) .
```

One step costs two FFTs:

```math
\psi_{n+1} = \mathcal F^{-1}\Bigl\{P\cdot\mathcal F\bigl[t_n\,\psi_n\bigr]\Bigr\} .
```

![A box cut into four slices. At the start of each slice the wave is multiplied by the transmission function t, then it propagates by the slice thickness. A plane wave or a probe enters and the exit wave leaves.](images/physics_multislice.svg)

**Beyond Fresnel.** Without the paraxial approximation a plane wave advances in free space by

```math
P_\text{exact}(k) = \exp\!\left[\frac{2\pi i\,\delta z}{\lambda}\left(\sqrt{1-\lambda^2k^2} - 1\right)\right] .
```

The first term of the root is the Fresnel propagator. The next one is a phase of
$`-(2\pi/\lambda)\,\delta z\,\alpha^4/8`$, the same as a spherical aberration of half the
distance. Over 100 Å at 200 kV it is 0.020<!--=kerr50--> rad at 50 mrad and 0.31<!--=kerr100--> rad at 100 mrad.

**abTEM 1.1.0 uses the exact form, abTEM 1.0.10 the Fresnel form.** Images hardly differ.
Signals at high angles from thick specimens can.

**Anti-aliasing.** A grid with pixel $p$ holds frequencies up to $`K = 1/2p`$. The product
$`t_n\psi_n`$ contains sums of frequencies. If both factors reach $`k_c`$, the product reaches
$`2k_c`$, and whatever lies beyond $K$ is folded back to $`2K - 2k_c`$ or higher. It misses the
used range if $`2K - 2k_c \ge k_c`$, that is

```math
k_c \le \tfrac{2}{3}K .
```

**abTEM** therefore removes everything outside a circle of radius $2K/3$ from $`t_n`$ and in
every propagation step. A cosine edge covers the last 3 % inside the circle. Oblong boxes have
different pixels along $x$ and $y$, and the coarser one sets the circle.

*Example.* A box of 18 Å with 512 points holds angles up to 238<!--=cutoff--> mrad at 200 kV.

**This project** refuses detectors that reach beyond this limit (`engine.largest_angle`, error
`detector_too_wide`). abTEM itself accepts them and returns too few electrons.

**Electrons are conserved** by both factors, since $\lvert t\rvert = \lvert P\rvert = 1$. Only
the filter removes some. Their number is the part of the beam scattered beyond the grid's
limit. It is a numerical loss and not absorption.

**Accuracy** *(measured with `python tests/convergence_check.py`)*. Two tilted particles were
imaged without noise at 200 kV with a corrected lens, and compared with 1536 points and slices
of 0.5 Å. The table gives the root mean square difference over the standard deviation of the
image.

| Quality | Pixel | Gold, 561 atoms | Silicon, 3.6 nm sphere |
| --- | --- | --- | --- |
| Quick look (256) | 0.15 to 0.17 Å | 14 % | 6.6 % |
| Standard (512) | 0.08 to 0.09 Å | 5.8 % | 2.6 % |
| Fine (1024) | 0.04 Å | 3.4 % | 1.9 % |

About 3 % for gold and 2 % for silicon come from the slices. The pixel size counts, not the
number of points. `tests/convergence_modes.py` does the same for scans.

**Checked by** `test_multislice_written_by_hand_gives_abtems_exit_wave`: a few lines of NumPy
with the formulas above reproduce abTEM's exit wave of four different atoms to 2 × 10⁻⁵, which
is single precision. The test also tells the two propagators apart. Bloch waves, an independent
method, are compared in `test_diffraction_references.py`.

**Where it fails.** Thick slices with heavy atoms, coarse grids, and energies so low that
electrons turn back.

## 5. The exit wave

**Established.** For a very thin specimen of light atoms the product of all slices is nearly
one phase factor, $`\psi = \exp(i\sigma v)`$. Such a *phase object* changes the phase of the
wave and not its amplitude, so an ideal microscope in focus shows nothing. Expanding further,
$`\psi \approx 1 + i\sigma v`$, is the *weak phase object*. Propagation between slices turns
phase into amplitude, so real specimens show both.

**This project.** The exit-wave mode returns

- the complex wave with incident amplitude 1, as abTEM's `[x, y]` array
  (`arrays["exit_wave"]`);
- **Phase**, $`\arg\psi`$ between $-\pi$ and $\pi$, in radians. It is not unwrapped, so jumps
  of $2\pi$ are to be expected in thick or heavy specimens;
- **Amplitude**, $`\lvert\psi\rvert`$.

It is the wave at the **exit face of the box**, not at the last atom. Vacuum below the specimen
has already spread it. No lens acts on it. Vibrating specimens are refused here, because
averaging waves would describe only the coherent part ([section 14](#14-thermal-vibration)).

**Checked by** `test_exit_wave_equals_native_abtem`.

## 6. The lens

### Transfer function

**Established.** A lens multiplies each Fourier component of the exit wave by a phase factor.
What arrives in the image plane is

```math
\psi_\text{image} = \mathcal F^{-1}\Bigl\{\mathcal F[\psi]\;A(\alpha)\;e^{-i\chi(\alpha,\phi)}\Bigr\} .
```

$A$ is the aperture, 1 inside and 0 outside.

**abTEM** writes the aberration function in polar coefficients $`C_{nm}`$, with $n$ the order
and $m$ the symmetry about the axis:

```math
\chi(\alpha,\phi) = \frac{2\pi}{\lambda}\sum_{n,m}\frac{\alpha^{n+1}}{n+1}\,C_{nm}\cos\bigl[m(\phi-\phi_{nm})\bigr] .
```

| Name here | abTEM | Term in the sum | Effect |
| --- | --- | --- | --- |
| Defocus $\Delta f$ | $`C_{10} = -\Delta f`$ | $`-\tfrac12\Delta f\,\alpha^2`$ | Fresnel fringes; contrast changes sign |
| Twofold astigmatism | $`C_{12}, \phi_{12}`$ | $`\tfrac12 C_{12}\alpha^2\cos 2(\phi-\phi_{12})`$ | Focus differs between two perpendicular directions |
| Axial coma | $`C_{21}, \phi_{21}`$ | $`\tfrac13 C_{21}\alpha^3\cos(\phi-\phi_{21})`$ | One-sided tails, and image shifts that depend on spacing |
| Threefold astigmatism | $`C_{23}, \phi_{23}`$ | $`\tfrac13 C_{23}\alpha^3\cos 3(\phi-\phi_{23})`$ | Triangular distortion |
| Spherical aberration $`C_s`$ | $`C_{30}`$ | $`\tfrac14 C_s\alpha^4`$ | Beams at larger angles are focused too strongly |
| Star, fourfold | $`C_{32}`$, $`C_{34}`$ | $`\tfrac14\alpha^4(\dots)`$ | Limits correctors after lower orders are removed |
| Fourth order | $`C_{41}, C_{43}, C_{45}`$ | $`\tfrac15\alpha^5(\dots)`$ | As above |
| Fifth order $`C_5`$ and others | $`C_{50}`$, $`C_{52}, C_{54}, C_{56}`$ | $`\tfrac16\alpha^6(\dots)`$ | As above |

Books differ in the sign of $\chi$, in what they call the coefficient of coma (here with the
factor 1/3), and in the reference of $`\phi`$. Convert before copying numbers, as follows.

### Other notations for aberrations

`core.aberrations` converts between three notations. All give the same path difference
$`W = \lambda\chi/2\pi`$. Write $`\omega = \alpha e^{i\phi}`$, with $`\phi`$ counted from screen
right to screen up.

- **Krivanek** [10] uses two components for each term instead of a size and a direction:
  $`W = \sum \frac{\alpha^{n+1}}{n+1}\,(C_{nm,a}\cos m\phi + C_{nm,b}\sin m\phi)`$. So
  $`C_{nm,a} = C_{nm}\cos m\phi_{nm}`$ and $`C_{nm,b} = C_{nm}\sin m\phi_{nm}`$.
- **Uhlemann and Haider** [24] use complex coefficients. In the form given by Erni [25] and in the
  review [26], eq. 5, $W$ is the real part of

```math
\begin{aligned}
&\tfrac12C_1\omega\bar\omega+\tfrac12A_1\bar\omega^2+B_2\omega^2\bar\omega+\tfrac13A_2\bar\omega^3
+\tfrac14C_3(\omega\bar\omega)^2+S_3\omega^3\bar\omega+\tfrac14A_3\bar\omega^4
+B_4\omega^3\bar\omega^2+D_4\omega^4\bar\omega+\tfrac15A_4\bar\omega^5\\
&+\tfrac16C_5(\omega\bar\omega)^3+S_5\omega^4\bar\omega^2+R_5\omega^5\bar\omega+\tfrac16A_5\bar\omega^6 .
\end{aligned}
```

| Aberration | abTEM | Uhlemann, Haider | $`C_{nm}`$ = | $`\phi_{nm}`$ = |
| --- | --- | --- | --- | --- |
| Defocus | C10 = −defocus | $`C_1`$ | $`C_1`$ | |
| Twofold astigmatism | C12 | $`A_1`$ | $`\lvert A_1\rvert`$ | $`+\arg(A_1)/2`$ |
| Axial coma | C21 | $`B_2`$ | $`3\lvert B_2\rvert`$ | $`-\arg B_2`$ |
| Threefold astigmatism | C23 | $`A_2`$ | $`\lvert A_2\rvert`$ | $`+\arg(A_2)/3`$ |
| Spherical, third order | C30 | $`C_3`$ | $`C_3`$ | |
| Star | C32 | $`S_3`$ | $`4\lvert S_3\rvert`$ | $`-\arg(S_3)/2`$ |
| Fourfold astigmatism | C34 | $`A_3`$ | $`\lvert A_3\rvert`$ | $`+\arg(A_3)/4`$ |
| Fourth-order coma | C41 | $`B_4`$ | $`5\lvert B_4\rvert`$ | $`-\arg B_4`$ |
| Three-lobe | C43 | $`D_4`$ | $`5\lvert D_4\rvert`$ | $`-\arg(D_4)/3`$ |
| Fivefold astigmatism | C45 | $`A_4`$ | $`\lvert A_4\rvert`$ | $`+\arg(A_4)/5`$ |
| Spherical, fifth order | C50 | $`C_5`$ | $`C_5`$ | |
| Fifth-order star | C52 | $`S_5`$ | $`6\lvert S_5\rvert`$ | $`-\arg(S_5)/2`$ |
| Fifth-order rosette | C54 | $`R_5`$ | $`6\lvert R_5\rvert`$ | $`-\arg(R_5)/4`$ |
| Sixfold astigmatism | C56 | $`A_5`$ | $`\lvert A_5\rvert`$ | $`+\arg(A_5)/6`$ |

The factors follow by comparing both sums term by term. The minus signs appear where $\omega$ has the
higher power. Some published tables and programs give 1/4 in place of 1/5 for $`B_4`$ and $`D_4`$.
That does not follow from the formula above; ask which formula your program uses.

```python
from abtem_ase_workbench.core.aberrations import from_haider, microscope_settings

report = {"C1": -40.0, "A1": (25.0, 23.0), "B2": (300.0, -63.0)}  # Å, phase in degrees
lens = MicroscopeSettings(voltage_kv=300, **microscope_settings(from_haider(report)))
```

**What this cannot settle.** The direction in which *your* corrector program counts $\phi$, how the
picture is turned against the lens, and the sign of its defocus. Record a tableau with one strong,
known aberration and compare. No report of a real corrector was available here.

*Weak phase object.* With $`\psi = 1 + i\sigma v`$ and an even $\chi$, the image intensity to
first order is

```math
I \approx 1 + 2\,\mathcal F^{-1}\bigl\{\mathcal F[\sigma v]\,\sin\chi\bigr\} .
```

So $\sin\chi$ is the contrast transfer function. Where it is negative, atoms look dark.

### Where defocus is measured from

**Established.** In vacuum the wave picks up $`\exp(-i\pi\lambda k^2 d)`$ over a distance $d$.
Defocus $\Delta f$ contributes $`\exp(-i\chi) = \exp(+i\pi\lambda k^2\Delta f)`$. So a lens
with $\Delta f = d$ undoes the way over $d$: it looks at the plane a distance $d$ **before**
the one where the wave is given. Positive defocus, underfocus, looks towards the source.

**abTEM** gives the wave at the exit face of the box. Its defocus counts from there, and
changes its meaning when vacuum is added.

**This project** measures defocus from the **middle of the specimen**, half way between the
first and the last atom along the beam. For images the distance to the exit face is added:

```math
\Delta f_\text{engine} = \Delta f + d_{\text{middle}\to\text{exit}} .
```

For probes the aberrations act on the incoming wave at the entrance face, and propagation then
brings it to its focus after the distance $`\Delta f_\text{engine}`$. The distance to add is
the one from the entrance face to the middle:

```math
\Delta f_\text{engine} = \Delta f + d_{\text{entrance}\to\text{middle}} .
```

![Left: for an image, the plane in focus lies before the middle of the specimen for positive defocus, and the distance from the middle to the exit face is added. Right: a probe with positive defocus has its focus behind the middle, and the distance from the entrance face to the middle is added.](images/physics_defocus.svg)

So a positive value places the plane in focus *before* the middle for an image, and the focus
of a probe *behind* the middle. Both are underfocus: a weaker lens. The record keeps both
values. The older functions in `backend` keep abTEM's reference unless
`defocus_reference="specimen_centre"` is given.

abTEM 1.1.0 propagates exactly while defocus is paraxial. The way to the exit face is therefore
undone except for a spherical aberration of $d/2$, for example 50 Å for $d$ = 100 Å. That
matters for no real lens.

### Aperture

`objective_aperture_mrad` (off by default) removes all components beyond an angle. abTEM
softens the edge over about one pixel in Fourier space. The image then holds no detail finer
than $\lambda/2\alpha$. STEM and CBED ignore this setting; they have the probe's own aperture.

### Example: Scherzer defocus

**Established** [8]. With $`C_s > 0`$ alone, $\sin\chi$ cannot be −1 everywhere. A good
compromise makes $\chi$ flat in the middle of the band. The minimum of $\chi$ lies at
$`\alpha^2 = \Delta f/C_s`$ and has the value $`-\pi\Delta f^2/2\lambda C_s`$. Setting it to
$-3\pi/4$, where $`\sin\chi = -0.71`$, gives

```math
\Delta f_\text{Scherzer} = \sqrt{\tfrac32\,C_s\lambda} .
```

$\chi$ returns to zero at $`\alpha^2 = 2\Delta f/C_s`$. This angle defines the point resolution

```math
d = \frac{\lambda}{\alpha} = \left(\frac{C_s\lambda^3}{6}\right)^{1/4} .
```

For 300 kV and $`C_s`$ = 1.2 mm these are 595<!--=scherzer--> Å and 1.98<!--=point--> Å, reached at 9.96<!--=crossover--> mrad. Some
laboratories use $`1.2\sqrt{C_s\lambda}`$. That is 583<!--=extended--> Å, the value in the preset *Conventional
300 kV*, with a point resolution of 2.00<!--=point_extended--> Å.

![Transfer function of this lens. sin chi is negative up to the point resolution at 1/(1.98 Å) and then oscillates. The focus-spread envelope stays near 1; the angular-spread envelope falls to zero near 0.7 per Å and ends the transfer.](images/physics_transfer.svg)

**Checked by** `test_aberration_function_is_abtems` (all 14 magnitudes with their angles),
`test_scherzer_condition`, `test_scherzer_values_are_abtems`,
`test_defocus_undoes_the_way_to_the_exit_face`,
`test_probe_comes_to_its_focus_where_the_settings_say` and
`test_aperture_and_higher_aberrations_reach_the_engine`.

## 7. Partial coherence

**Established.** Real beams have an energy spread, which chromatic aberration and unstable lens
currents turn into a spread of focus (*temporal* coherence). They also come from a range of
directions (*spatial* coherence). A recorded image is the sum of the **intensities** for every
focus and direction.

### Envelopes

For a weak specimen the image is linear in the scattered wave. Averaging the image is then the
same as averaging $`\exp(-i\chi)`$.

*Focus.* Take the distribution $`p(\delta) = \exp(-\delta^2/\Delta^2)/(\sqrt\pi\Delta)`$. A
focus change $\delta$ multiplies by $`\exp(i\pi\delta\alpha^2/\lambda)`$. The average is the
transform of a Gaussian:

```math
E_t(\alpha) = \exp\left[-\left(\frac{\pi\Delta\,\alpha^2}{2\lambda}\right)^2\right] .
```

*Direction.* Take $`p(\theta) = \exp(-\theta^2/\alpha_s^2)/(\pi\alpha_s^2)`$. A small tilt
$\theta$ of the beam changes $\chi$ by $`\theta\cdot\nabla\chi`$, which gives

```math
E_s(\alpha,\phi) = \exp\left[-\left(\frac{\alpha_s}{2}\right)^2\lvert\nabla\chi\rvert^2\right],
\qquad
\lvert\nabla\chi\rvert^2 = \left(\frac{\partial\chi}{\partial\alpha}\right)^2 + \left(\frac1\alpha\frac{\partial\chi}{\partial\phi}\right)^2 .
```

**Widths.** $\Delta$ and $`\alpha_s`$ are the half-widths at which the *distributions* fall to
1/e. The standard deviations are $`\Delta/\sqrt2`$ and, along each axis, $`\alpha_s/\sqrt2`$.
The full width at half maximum is $`1.665\,\Delta`$. The two effects are treated as
independent.

*Example.* The lens above, with the preset's $\Delta$ = 8 Å and $`\alpha_s`$ = 0.5 mrad. At the
point resolution $`E_t =`$ 0.996<!--=et_point--> and $`E_s =`$ 0.80<!--=es_point-->. At 1 Å, $`E_s`$ is below 1e-17<!--<es_angstrom-->. The slope
of $\chi$ from $`C_s`$ destroys the transfer there. The focus spread alone would allow 0.50<!--=et_limit--> Å,
where $`E_t`$ = 1/e. In a corrected lens the slope is small and the focus spread is the limit.

**abTEM** uses exactly these formulas, with $`\alpha_s`$ in mrad. Its documentation calls
$`\alpha_s`$ a standard deviation in version 1.0.10 and a 1/e width in 1.1.0; the formula is
the same, and only the second name fits it.

### Quasi-coherent approximation

The envelopes multiply the **wave**. This is right for the interference of a diffracted beam
with the undiffracted one. For two diffracted beams at angles $`\alpha`$ and $`\alpha'`$ the
correct factor for focus spread is [9]

```math
\exp\left[-\left(\frac{\pi\Delta\,(\alpha^2-\alpha'^2)}{2\lambda}\right)^2\right],
```

but the envelopes give $`E_t(\alpha)E_t(\alpha')`$. For equal angles the correct factor is 1,
while the envelopes damp. They therefore remove electrons that are really there. The error is
small when most of the beam is undiffracted, and grows with thickness and atomic number.

**This project** can average explicitly. With `numerics.focal_samples` = $N$ (at least 3),
`backend.focal_distribution` takes $N$ focus values from $`-3`$ to $3$ standard deviations with
Gaussian weights that add up to 1. Complete images are calculated for each and their
intensities added. No $`E_t`$ is applied. The multislice part runs once. $N$ must be large
enough that $`\pi\,\delta\!f\,\alpha^2/\lambda`$ changes by clearly less than $\pi$ between two
values.

The angular spread always uses the envelope, also in this mode. The offsets act on defocus, so
each image has the $`E_s`$ of its own focus.

**Probe modes have no envelopes.** Focus spread is ignored there unless `focal_samples` is set,
and the program warns. The spatial coherence of a probe is described by the [source
size](#11-stem). The angular spread of the TEM illumination is not used.

**Checked by** `test_envelopes_are_gaussian_averages_with_these_widths`,
`test_envelope_formulas_are_abtems`,
`test_envelope_loses_electrons_that_a_focus_average_keeps`,
`test_focus_average_agrees_with_the_envelope_for_a_weak_object` and
`test_angular_spread_radians_reach_abtem_as_milliradians`.

## 8. Image, dose and noise

**Established.** The camera records $`I(r) = \lvert\psi_\text{image}(r)\rvert^2`$, with $I = 1$
where there is no specimen. In a pixel of area $a$ the expected number of electrons is

```math
N = I\,D\,a .
```

Electrons arrive independently, so the count follows a Poisson distribution with this mean. Its
standard deviation is $\sqrt N$, and the relative noise $1/\sqrt N$.

*Example.* The default dose of 5 × 10⁴ e⁻/Å² and a pixel of 18 Å / 512 give 61.8<!--=counts--> electrons per
pixel and 12.7<!--=noise--> % noise. The pixel is the pixel of the *calculation*. A finer grid spreads the
same electrons over more pixels, so noise per pixel grows although the information stays the
same. Bin the counts to the pixel size of your camera before comparing noise.

**This project** draws the noise itself (`backend.poisson_noise`), from the seed in the record.
A TEM result holds three things:

| Stored | Content |
| --- | --- |
| **Counts** | Electrons per pixel, with noise |
| **No noise** | $I$, relative to the incident intensity |
| The picture (`image`) | Counts scaled so that the darkest pixel is 0 and the brightest 1. For display only |

The detector is otherwise perfect: no blur (MTF), no gain variation, no readout noise, and
every electron counted once. Real cameras are worse, above all for fine detail. No inelastic
background is added.

**Checked by** `test_tem_image_equals_native_abtem` and
`test_noise_is_poisson_counts_of_the_native_intensity`.

## 9. Diffraction with a parallel beam

**Established.** Far behind the specimen, or in the back focal plane of the lens, the intensity
is

```math
P(k) = \left\lvert\frac{1}{N_xN_y}\sum_r \psi(r)\,e^{-2\pi i\,k\cdot r}\right\rvert^2 .
```

With this normalisation the pattern of the incident wave adds up to 1, so each pixel holds a
**fraction of the beam**. The sum over a pattern falls below 1 only by what the anti-aliasing
filter or a chosen largest angle removed. Lens aberrations are pure phases in this plane and
have no effect.

**Sampling.** A box with sides $`L_x, L_y`$ gives $`\Delta k = 1/L`$, or an angle of
$\lambda/L$: 1.39<!--=angle_pixel--> mrad for 18 Å at 200 kV. A finer real-space grid extends the pattern to
larger angles and does not resolve it better. Only a larger box does that.

- **Repeating crystal.** The wave has the period of the box. Each reflection is one pixel, and
  everything between is zero without vibration. The spot intensity is the pixel's value.
- **Finite particle.** The pattern is continuous. A spot has the width of about 1/(particle
  size) and the shape given by the particle's outline. The box samples it at steps of $1/L$, so
  the vacuum decides how finely it is drawn. Integrate over the spot to compare intensities.

**Kinematic limit.** For one thin layer with $\psi \approx 1 + i\sigma v$ and cell area $S$, a
reflection with structure factor $`F_g = \sum_j f_{e,j}\,e^{-2\pi i\,g\cdot r_j}`$ has

```math
I_g = \left\lvert\frac{\gamma\lambda F_g}{S}\right\rvert^2 .
```

A first-order spot of graphene at 80 kV should hold 1.33 × 10⁻⁴ of the beam (0.133<!--=graphene--> ‰). abTEM's
multislice agrees within 3 % (`test_one_sheet_scatters_as_the_kinematic_formula_says`). For
thicker specimens intensities oscillate with thickness and the formula fails; multislice
contains all of this *dynamical* scattering.

**This project.** The raw channel **Intensity** always contains the direct beam.
`block_direct_beam` removes the single pixel at $k = 0$ from the *picture* only. Patterns have
no noise. The old `log_scale` option stores $\ln(1 + P)$ in the picture and hardly compresses
it, because $P \ll 1$.

**Checked by** `test_diffraction_equals_native_abtem` and, against experiment,
`test_graphene_spot_intensities` and `test_bilayer_spots_vanish_at_the_published_tilt`.

## 10. The focused probe

**Established.** An aperture of semi-angle $`\alpha_0`$ is filled coherently and focused on the
point $`r_0`$:

```math
\psi_0(r) = \frac1{\sqrt{n}}\sum_{\lambda\lvert k\rvert\le\alpha_0} e^{-i\chi(k)}\,e^{2\pi i\,k\cdot(r-r_0)} .
```

abTEM normalises it so that its pattern adds up to 1 ($n$ is the number of components, counted
with the soft edge of the aperture).

**Size.** Without aberrations the intensity is an Airy pattern. Its first zero is at

```math
r_1 = 0.61\,\lambda/\alpha_0,
\qquad\text{and its full width at half maximum is } 0.51\,\lambda/\alpha_0 .
```

At 200 kV and 20 mrad: 0.765<!--=airy--> Å and 0.645<!--=probe_width--> Å.

**Depth of focus.** On the axis the intensity follows $`\operatorname{sinc}^2`$ with its first
zeros at $`\pm2\lambda/\alpha_0^2`$ and a full width at half maximum of

```math
1.77\,\lambda/\alpha_0^2 ,
```

here 111<!--=depth--> Å. Resolution improves with $`1/\alpha_0`$, but depth shrinks with $`1/\alpha_0^2`$.
For large angles, or thick specimens, the depth of the focus matters. It is set by defocus,
measured from the middle of the specimen ([section 6](#6-the-lens)).

**Aberrations** act as in section 6. Here they shape the probe. They limit the useful
$`\alpha_0`$: beyond some angle $\chi$ varies by more than about $\pi/2$, and more aperture
adds tails instead of resolution. Correctors [10] move that angle outwards.

**The probe box.** The box repeats the probe with period $L$. The copies must not overlap
inside the specimen.

- A probe spreads to a radius of about $`\alpha_0\lvert z\rvert`$ at a distance $z$ from its
  focus. Aberrations and strong scattering add tails.
- The box also samples the aperture in steps of $\lambda/L$.

**This project** repeats a crystal's box until it is at least `minimum_box_angstrom` wide, 15 Å
by default. Whole repeats leave the crystal unchanged. For finite specimens it warns if the box
is smaller. 15 Å suits thin specimens near focus. Increase it for thick ones, strong defocus or
small $`\alpha_0`$, and compare.

### Convergent-beam patterns (CBED)

**Established.** Every direction inside the aperture makes its own diffraction pattern. Spots
become discs of radius $`\alpha_0`$ at distances $`\lambda g`$. They overlap if

```math
\alpha_0 > \lambda g/2 .
```

*Example.* Si (220) at 200 kV lies at 13.06<!--=si220--> mrad. Discs overlap above half of that. In an
overlap two directions interfere, and the intensity depends on the probe position. These
interferences carry the image in STEM. Without overlap, moving the probe changes nothing, and
there is no lattice contrast.

**This project** places the probe at `position_angstrom` = (right, up) from the middle of the
specimen's outline on screen. Pixel values are fractions of the beam.

**Checked by** `test_size_and_depth_of_an_ideal_probe`, `test_cbed_equals_native_abtem`,
`test_repeating_the_probe_box_changes_nothing` and
`test_scan_area_and_probe_are_placed_on_the_chosen_atom`.

## 11. STEM

**Established.** The probe visits a grid of positions $`r_0`$. At each one a detector adds up
part of the pattern:

```math
I_\text{det}(r_0) = \sum_k W_\text{det}(k)\;P(k; r_0) .
```

**Reciprocity** [11]. For elastic scattering, source and detector can be exchanged. A scan with
a small detector on the axis gives the same image as TEM with parallel light and the same lens,
if the specimen is passed in the opposite direction. The hand-written multislice shows this to
nine digits (`test_reciprocity_of_tem_and_stem`). Bright-field STEM therefore shows phase
contrast that depends on focus and thickness, like TEM. A detector of finite size corresponds
to TEM with that illumination angle.

**Incoherent imaging** [12]. A large annular detector outside the bright disc adds many
interferences with different phases. What survives is close to

```math
I(r_0) \approx \lvert\psi_0\rvert^2 * O ,
```

a convolution of the probe's **intensity** with an object that has a peak at each atom.
Contrast then does not reverse with focus. Vibration makes the approximation better, since it
destroys interference between atoms at high angles. It is worst for low inner angles. In thick
crystals, electrons channel along columns, and the signal is not proportional to thickness.

**Z contrast.** At high angles the scattering approaches that of the bare nucleus, with
$`f_e \propto Z`$, so a signal $\propto Z^2$. Screening lowers the exponent. For single atoms
at 200 kV, integrating $`\gamma^2\lambda^2f_e^2`$ over the detector and comparing carbon with
gold gives

| Detector (default angles) | Exponent |
| --- | --- |
| HAADF, 80–150 mrad | 1.90<!--=z_haadf--> |
| ADF, 30–80 mrad | 1.76<!--=z_adf--> |

This is the Born approximation for resting, isolated atoms. The exponent in a real specimen
depends on thickness, alignment and vibration. Annular images of single layers show this
contrast atom by atom [13].

**Default detectors.** BF 0–10 mrad, ADF 30–80, HAADF 80–150. They are independent of
$`\alpha_0`$. An annular dark-field detector should start outside the bright disc, so check
them after changing $`\alpha_0`$. The outer angle is limited by the grid (section 4).
`outer_mrad=None` means *up to that limit*.

**Scan step.** The image is built from interferences between pairs of directions inside the
aperture. Two directions differ by at most $`2\alpha_0/\lambda`$, so no image, on any detector,
holds higher frequencies. Sampling theory then allows a step of

```math
s \le \frac{\lambda}{4\alpha_0} .
```

At 200 kV and 20 mrad this is 0.313<!--=nyquist--> Å. The program's automatic step is 0.9 of it, 0.282<!--=step--> Å,
reduced so that a whole number fits the area. The area
is divided into whole pixels, and **the probe stands in the middle of each**, at
$`x_k = x_0 + (k + \tfrac12)\,s_x`$. So the picture, its scale and the chosen area show true positions, and the
picture of a crystal is exactly one repeat. Until version 2.1 the probe stood at the left and lower
edge of its pixel, which displaced every scan by half a step to the right and up. A coarser step may hide detail or produce moiré patterns with
the lattice.

**Source size.** The electron source has a finite image on the specimen. Its points are
mutually incoherent, so the scan is blurred by its shape. `source_size_angstrom` is the **full
width at half maximum** $w$ of a Gaussian, with $`\sigma_w = w/2.355`$. A period $d$ keeps the
fraction $`\exp(-2\pi^2\sigma_w^2/d^2)`$ of its contrast. A source of 0.8 Å leaves a fraction
of 0.29<!--=source--> of the contrast at 1.36 Å, the silicon dumbbell. Measured images have much less
contrast than simulations without it. A full scan of a crystal is blurred periodically; at the
edge of a chosen area the last value is repeated.

**Dose.** Each position receives $D$ times the step area. The expected count is
$`I_\text{det}\,D\,s_x s_y`$, with Poisson noise. A detector that collects 2 % of the beam
counts 15.9<!--=stem_counts--> electrons per position at 10⁴ e⁻/Å² and the step above. The result then holds both
the counts and the *(no noise)* version. Blurring comes first, noise second. Noise is applied
to annular detectors only, not to quadrants or 4D-STEM data.

**Checked by** `test_stem_equals_native_abtem`,
`test_scan_images_hold_nothing_finer_than_the_nyquist_step_allows`,
`test_detectors_beyond_the_calculated_angles_are_refused` and
`test_scan_shows_atoms_where_the_viewer_does`.

## 12. 4D-STEM, centre of mass and DPC

The 4D-STEM mode keeps the whole pattern for every position. The array has the axes scan right,
scan up, $k$ right, $k$ up. Patterns reach twice $`\alpha_0`$ unless `max_angle_mrad` says
otherwise. **Virtual detectors** are sums over parts of the pattern afterwards. The program
shows the bright field (inside $`\alpha_0`$), the dark field (everything recorded outside it),
and the centre of mass.

**Centre of mass: established** [14]. The mean transverse frequency of a wave is
$`\langle k\rangle = \frac{1}{2\pi}\int \operatorname{Im}(\psi^*\nabla\psi)\,d^2r`$ for a
normalised wave. Behind a thin specimen $`\psi = \psi_0\,e^{i\sigma v}`$. The phase adds
$\sigma\nabla v$, and for a probe whose own mean is zero

```math
\langle k\rangle(r_0) = \frac{\sigma}{2\pi}\int \lvert\psi_0(r - r_0)\rvert^2\;\nabla v(r)\,d^2r .
```

The electric field is $`\mathbf E = -\nabla V`$, so this is $-\sigma/2\pi$ times the field,
projected along the beam and averaged over the probe. In other words, electrons are pulled
towards larger potential, that is towards atoms. The mean angle is $`\lambda\langle k\rangle`$.
A projected gradient of 100 V deflects by 0.29<!--=deflection--> mrad at 200 kV.

**Signs here.** Positive *right* means that the pattern has moved to the right. With the probe
to the left of an atom the value is positive.

**DPC.** A detector with four quadrants needs no camera. The program forms

```math
\frac{(Q_1+Q_4)-(Q_2+Q_3)}{Q_1+Q_2+Q_3+Q_4}
\quad\text{(right − left)},\qquad
\frac{(Q_1+Q_2)-(Q_3+Q_4)}{Q_1+Q_2+Q_3+Q_4}
\quad\text{(top − bottom)},
```

with $`Q_1`$ from screen right to screen up and the others following anticlockwise. If a disc
of uniform brightness shifts by a small angle $\theta$ as a whole, and the detector covers it,
the result is $`4\theta/(\pi\alpha_0)`$. Atoms are smaller than most probes. They then
redistribute intensity inside the disc instead of shifting it, and DPC is only an approximation
of the centre of mass. Integrated DPC [15] is not calculated here, but the stored channels
allow it.

**Where it fails.** The link to the field needs a thin specimen. Already a few nanometres of
heavy material break it, because the probe changes its shape inside. The recorded angle must
contain all scattered electrons, otherwise the centre of mass comes out too small. The field is
that of independent neutral atoms: no charge transfer, no bonds, no ferroelectric or built-in
fields.

**This project** divides by the recorded intensity at each position. abTEM's `center_of_mass`
does not. Source size blurs the derived images; the stored 4D array stays unblurred. Data above
1 GB are refused in the window.

**Checked by** `test_centre_of_mass_is_the_blurred_gradient_of_the_potential`,
`test_quadrants_measure_a_shift_of_the_disc`, `test_4dstem_equals_native_abtem_and_adds_up` and
`test_electrons_are_deflected_towards_an_atom`.

## 13. PRISM

**Established** [16]. Multislice is linear in the incoming wave. A probe is a sum of plane
waves inside the aperture, so it is enough to send each *plane wave* through the specimen once.
The exit waves $`S_k(r)`$ form the scattering matrix. The exit wave of any probe follows by
adding up:

```math
\psi(r; r_0) = \frac1{\sqrt n}\sum_{\lambda\lvert k\rvert\le\alpha_0} e^{-i\chi(k)}\,e^{-2\pi i\,k\cdot r_0}\;S_k(r) .
```

Position, focus and aberrations enter only in this last, cheap sum. PRISM pays when there are
more positions than plane waves.

**Interpolation.** With a factor $f$ only one plane wave in $f$ along each direction is used,
$f^2$ times fewer. A coarser aperture means a smaller period, $L/f$, and the probe is cut out
of a window of that size. $f = 1$ is exact. For $f > 1$ the probe has to fit into the window, so the
program repeats a crystal until its box is $f$ times the smallest box that you set. The grid is
not enlarged: raise it by $f$ to keep the pixel. [Numerics](NUMERICS.md#prism) has measured errors.

**Limits here.** PRISM is refused

- with beam tilt, which abTEM's scattering matrix cannot include;
- on abTEM below 1.1. Version 1.0.10 returned more electrons than the beam contains as soon as
  there was any defocus or aberration.

A warning appears for $f > 1$: compare one scan with the exact method.

**Checked by** `test_prism_without_interpolation_equals_multislice` and
`test_prism_interpolation_shrinks_the_window_of_the_probe`.

## 14. Thermal vibration

**Established.** Atoms vibrate with periods near 10⁻¹³ s. A fast electron passes the specimen
in less than 10⁻¹⁶ s for every 100 Å, so it meets atoms that stand still, away from their
sites. The next electron meets another arrangement. The recorded signal is the average over
arrangements of the **intensities**. This is the frozen-phonon method [17].

**Debye–Waller factor.** Let each atom move independently, with a Gaussian of standard
deviation $u$ along each axis. The mean *amplitude* of a reflection $g$ falls by

```math
\left\langle e^{-2\pi i\,g\cdot\delta}\right\rangle = e^{-2\pi^2u^2g^2} = e^{-Bg^2/4},
\qquad B = 8\pi^2u^2 ,
```

and its intensity by the square, $`\exp(-4\pi^2u^2g^2)`$. $B$ is the temperature factor of
crystallography, with $s = g/2$ in the usual form $`e^{-Bs^2}`$.

**Thermal diffuse scattering.** The electrons missing from the reflections are still scattered,
into the space between them:

```math
\underbrace{\langle\lvert\psi\rvert^2\rangle}_{\text{total}} = \underbrace{\lvert\langle\psi\rangle\rvert^2}_{\text{reflections}} + \underbrace{\langle\lvert\psi-\langle\psi\rangle\rvert^2\rangle}_{\text{diffuse}} .
```

Averaging waves keeps only the first part and loses these electrons. So does damping $`f_e`$
with a Debye–Waller factor. That is why the program averages intensities.

*Example.* Silicon at room temperature has $`\langle u^2\rangle`$ = 0.0058 Å², so $u$ = 0.076<!--=u_si--> Å
and $B$ = 0.46<!--=b_si--> Å². At 80 mrad and 200 kV only 9.7<!--=dw_80--> % of the intensity of a reflection is left.
HAADF images are made mostly of diffuse scattering. A calculation without vibration is not
adequate for them.

**Which number to enter.** $u$ is the displacement along **one** axis. The total displacement
is $\sqrt3$ times larger. From a structure file: $`u = \sqrt{B/8\pi^2}`$ or
$`u = \sqrt{U_\text{iso}}`$. The program's default, 0.08 Å, corresponds to $B$ = 0.51<!--=b_default--> Å². It is
a starting value and not a property of your material.

**abTEM** displaces every atom along $x$, $y$ and $z$ with independent Gaussian numbers.
**ASE** holds the structure, but gives no vibration amplitude.

**This project** averages images, patterns and detector signals over the copies with equal
weight. It refuses a run if a displaced atom leaves the box, asks for an amplitude for every
element, records the seed, and warns below 8 copies. The random error falls as one over the
square root of the number of copies. Weak diffuse detail in single patterns needs many more
copies than an integrated detector signal.

**Approximations.** Real atoms do not move independently (this is the *Einstein model*).
Neighbours move together, which gives the diffuse background streaks and bands. Totals over
large detectors change little. The method returns the sum of elastic and phonon scattering,
without separating their energies. That its average equals the quantum-mechanical result has
been discussed in detail [18]. Zero-point motion is included if the measured $u$ is used.
Anisotropic amplitudes are not available in the window.

**Checked by** `test_vibration_weakens_spots_by_the_debye_waller_factor`,
`test_vibration_amplitude_is_per_axis_and_independent` and
`test_vibration_equals_native_frozen_phonons`.

### Partly occupied sites

The same average describes a random alloy. With `occupancy.configurations` above 0, every copy fills
each shared or partly empty site at random, with the fractions of the file, after the crystal has been
repeated to the size of the box. Averaged intensities then hold

```math
\underbrace{\Bigl\lvert\sum_j \bar f_j\,e^{-2\pi i g\cdot r_j}\Bigr\rvert^2}_{\text{spots of the mean crystal}}
+ \underbrace{\sum_j \overline{\lvert f_j - \bar f_j\rvert^2}}_{\text{between the spots}},
\qquad \overline{\lvert f-\bar f\rvert^2} = c(1-c)\,\lvert f_A - f_B\rvert^2
```

for one thin layer, where $c$ is the fraction of element $A$. The second part is the monotonic
scattering of Laue. *A virtual crystal*, one averaged potential on every site, gives only the first part:
too little signal at high angles, for the reason given above for $`f_e`$ with a Debye–Waller factor.
abTEM has no setting for it. A script can add the arrays of two potentials.

**Assumptions.** Sites are independent: no ordering, no clusters, no neighbours that avoid each other.
Atoms stay on the average site although their sizes differ. The box repeats sideways, so correlations
over the length of the box exist. Copies are few compared with the columns of a real specimen.

**Checked by** `test_random_alloy_has_the_mean_spots_and_laue_diffuse_scattering`: both parts agree
within three standard errors of 2 % for a layer of Cu₀.₆C₀.₄, with values from pure elements.

## 15. Beam tilt and thickness series

**Beam tilt.** A plane wave tilted by $\tau$ shifts sideways by $\delta z\tan\tau$ in each
slice. This is an additional factor $`\exp(-2\pi i\,\delta z\,k\cdot\tan\tau)`$ in the
propagator. abTEM 1.0.10 uses it as it stands; 1.1.0 uses the exact form for tilted waves. A
tilt of 10 mrad moves the beam by 1.00<!--=tilt_shift--> Å over 100 Å.

With a **positive tilt to the right the electrons travel towards the right**. This equals
turning the specimen so that its exit side moves to the left. *Up* works in the same way.

The wave is stored relative to the tilted beam. The direct beam stays in the middle of the
pattern, and the lens stays centred on it. **So this setting behaves like a small tilt of the
specimen.** It does not include the coma that a real microscope shows when the beam is tilted
away from the axis of the objective lens.

The advantage over turning a crystal is that a tilt needs no new box. The limit is 50 mrad.
Beyond it, the picture of a sheared column becomes a bad approximation of a tilted crystal;
turn the specimen instead.

**Thickness series.** The wave at each depth inside a crystal is the exit wave of a thinner
one. One run therefore gives images, patterns or exit waves for many thicknesses. Images
exist only at slice boundaries, so each multiple of the step is replaced by the nearest boundary,
at most half a slice away. The label and the record state the true depth. The last plane is always
the exit face. **Checked by** `test_thickness_series_keeps_the_requested_step`.

For images, defocus refers to the middle of the atoms *above each plane*, so every image has
the same focus relative to its own specimen. Two limits: a plane may cut through an atomic
layer, and the surface that it creates is not relaxed. The series is not available for probe
modes.

**Checked by** `test_positive_beam_tilt_sends_electrons_to_the_right`,
`test_a_tilted_beam_stays_in_the_middle_of_the_pattern`,
`test_thickness_series_equals_separate_thinner_crystals` and
`test_thickness_series_focuses_on_the_middle_of_what_was_passed`.

## 16. What is not included

Inelastic scattering by plasmons and inner shells, absorption, bonding and charge transfer,
magnetic fields, spin, backscattering, correlated vibration, beam damage, and every property of
a real detector except counting noise. [Limitations](LIMITATIONS.md) explains what each
omission does to a comparison with experiment.

Agreement between a simulation and an image does not prove a structure. Other thicknesses,
focus values or structures may agree as well.

## 17. Where each statement is implemented and tested

Tests without a file name are in `test_documented_physics.py` or `test_audit_abtem_layer.py`.

| Statement | Code | Test |
| --- | --- | --- |
| Wavelength, interaction constant | `engine.electron_wavelength`; `abtem.core.energy` | `test_wavelength_is_the_published_one`, `test_wavelength_and_interaction_constant_in_abtem` |
| Potential from scattering factors | `backend._prepare_potential`; `abtem.Potential` | `test_projected_potential_is_the_transform_of_the_scattering_factor`, `test_potential_choices_reach_the_engine` |
| Mean inner potential and its error | as above | `test_mean_inner_potential_is_the_scattering_factor_at_zero`, `test_mean_inner_potential_error_is_as_documented` |
| Transmission, propagation, filter | `abtem.multislice` | `test_multislice_written_by_hand_gives_abtems_exit_wave`, `test_multislice_keeps_the_electrons_until_the_filter` |
| Limit of detector angles | `engine.largest_angle`, `engine._check_angles` | `test_detectors_beyond_the_calculated_angles_are_refused` |
| Exit wave | `engine.run_exit_wave` | `test_exit_wave_equals_native_abtem` |
| Aberration function and its signs | `backend.simulate_tem_from_atoms`, `engine._probe_parameters`; `abtem.CTF` | `test_aberration_function_is_abtems` |
| Defocus from the middle of the specimen | `backend._prepare_potential`, `engine._probe_parameters` | `test_tem_image_equals_native_abtem`, `test_probe_comes_to_its_focus_where_the_settings_say` |
| Envelopes and their widths | `backend.angular_spread_to_engine`; `abtem.CTF` | `test_envelope_formulas_are_abtems`, `test_ctf_units.py` |
| Average over focus | `backend.focal_distribution`, `backend._image_intensity` | `test_focus_average_agrees_with_the_envelope_for_a_weak_object` |
| Counts and noise | `backend.poisson_noise` | `test_noise_is_poisson_counts_of_the_native_intensity` |
| Diffraction as fractions of the beam | `backend.simulate_diffraction_from_atoms` | `test_diffraction_equals_native_abtem`, `test_diffraction_references.py` |
| Probe and its box | `engine.build_native` | `test_cbed_equals_native_abtem`, `test_repeating_the_probe_box_changes_nothing` |
| Detectors, scan step, scan area | `engine._detectors`, `engine.scan_step`, `engine.scan_region` | `test_stem_equals_native_abtem`, `test_scan_area_and_probe_are_placed_on_the_chosen_atom` |
| Centre of mass, quadrants | `engine.run_4dstem`, `engine._dpc` | `test_4dstem_equals_native_abtem_and_adds_up`, `test_electrons_are_deflected_towards_an_atom` |
| PRISM and its refusals | `engine._scan`, `core.api.validate_request` | `test_prism_without_interpolation_equals_multislice`, `test_impossible_settings_are_explained` |
| Vibration | `backend._add_vibration` | `test_vibration_weakens_spots_by_the_debye_waller_factor` |
| Notations of aberrations | `core.aberrations` | `test_aberration_notation.py` |
| Partly occupied sites | `specimen_tools.occupied_copies`, `backend._add_arrangements` | `test_random_copies.py` |
| Atoms placed exactly | `core.placement` | `test_atom_placement.py` |
| Beam tilt, thickness | `backend._plane_wave`, `backend._thickness_planes` | `test_positive_beam_tilt_sends_electrons_to_the_right`, `test_thickness_series_equals_separate_thinner_crystals` |

Run them with
`pytest --run-slow tests/test_documented_physics.py tests/test_audit_abtem_layer.py`. Diagrams:
`python docs/figures/physics_figures.py`.

**Records.** Every result carries the view matrix, all settings with units, the box, grid and
slices that were used, the engine's defocus, the noise seed and the versions of ASE and abTEM.

## 18. References

1. E. J. Kirkland, *Advanced Computing in Electron Microscopy*, 3rd edition, Springer (2020).
   [doi:10.1007/978-3-030-33260-0](https://doi.org/10.1007/978-3-030-33260-0). Covers most of
   this page.
2. I. Lobato and D. Van Dyck, "An accurate parameterization for scattering factors, electron
   densities and electrostatic potentials for neutral atoms that obey all physical
   constraints", *Acta Cryst.* A **70**, 636 (2014).
   [doi:10.1107/S205327331401643X](https://doi.org/10.1107/S205327331401643X)
3. The `kirkland` table: reference 1. abTEM cites the 2nd edition (2010).
4. L.-M. Peng, G. Ren, S. L. Dudarev and M. J. Whelan, "Robust parameterization of elastic and
   absorptive electron atomic scattering factors", *Acta Cryst.* A **52**, 257 (1996).
   [doi:10.1107/S0108767395014371](https://doi.org/10.1107/S0108767395014371)
5. J. M. Cowley and A. F. Moodie, "The scattering of electrons by atoms and crystals. I. A new
   theoretical approach", *Acta Cryst.* **10**, 609 (1957).
   [doi:10.1107/S0365110X57002194](https://doi.org/10.1107/S0365110X57002194)
6. P. Goodman and A. F. Moodie, "Numerical evaluations of N-beam wave functions in electron
   scattering by the multi-slice method", *Acta Cryst.* A **30**, 280 (1974).
   [doi:10.1107/S056773947400057X](https://doi.org/10.1107/S056773947400057X)
7. G. Strang, "On the construction and comparison of difference schemes", *SIAM J. Numer.
   Anal.* **5**, 506 (1968). [doi:10.1137/0705041](https://doi.org/10.1137/0705041)
8. O. Scherzer, "The theoretical resolution limit of the electron microscope", *J. Appl. Phys.*
   **20**, 20 (1949). [doi:10.1063/1.1698233](https://doi.org/10.1063/1.1698233)
9. K. Ishizuka, "Contrast transfer of crystal images in TEM", *Ultramicroscopy* **5**, 55
   (1980). [doi:10.1016/0304-3991(80)90011-X](https://doi.org/10.1016/0304-3991%2880%2990011-X)
10. O. L. Krivanek, N. Dellby and A. R. Lupini, "Towards sub-Å electron beams",
    *Ultramicroscopy* **78**, 1 (1999).
    [doi:10.1016/S0304-3991(99)00013-3](https://doi.org/10.1016/S0304-3991%2899%2900013-3)
11. A. P. Pogany and P. S. Turner, "Reciprocity in electron diffraction and microscopy", *Acta
    Cryst.* A **24**, 103 (1968).
    [doi:10.1107/S0567739468000136](https://doi.org/10.1107/S0567739468000136)
12. P. D. Nellist and S. J. Pennycook, "Incoherent imaging using dynamically scattered coherent
    electrons", *Ultramicroscopy* **78**, 111 (1999).
    [doi:10.1016/S0304-3991(99)00017-0](https://doi.org/10.1016/S0304-3991%2899%2900017-0)
13. O. L. Krivanek *et al.*, "Atom-by-atom structural and chemical analysis by annular
    dark-field electron microscopy", *Nature* **464**, 571 (2010).
    [doi:10.1038/nature08879](https://doi.org/10.1038/nature08879)
14. K. Müller *et al.*, "Atomic electric fields revealed by a quantum mechanical approach to
    electron picodiffraction", *Nat. Commun.* **5**, 5653 (2014).
    [doi:10.1038/ncomms6653](https://doi.org/10.1038/ncomms6653)
15. I. Lazić, E. G. T. Bosch and S. Lazar, "Phase contrast STEM for thin samples: Integrated
    differential phase contrast", *Ultramicroscopy* **160**, 265 (2016).
    [doi:10.1016/j.ultramic.2015.10.011](https://doi.org/10.1016/j.ultramic.2015.10.011)
16. C. Ophus, "A fast image simulation algorithm for scanning transmission electron
    microscopy", *Adv. Struct. Chem. Imaging* **3**, 13 (2017).
    [doi:10.1186/s40679-017-0046-1](https://doi.org/10.1186/s40679-017-0046-1)
17. R. F. Loane, P. Xu and J. Silcox, "Thermal vibrations in convergent-beam electron
    diffraction", *Acta Cryst.* A **47**, 267 (1991).
    [doi:10.1107/S0108767391000375](https://doi.org/10.1107/S0108767391000375)
18. D. Van Dyck, "Is the frozen phonon model adequate to describe inelastic phonon
    scattering?", *Ultramicroscopy* **109**, 677 (2009).
    [doi:10.1016/j.ultramic.2009.01.001](https://doi.org/10.1016/j.ultramic.2009.01.001)
19. M. De Graef, *Introduction to Conventional Transmission Electron Microscopy*, Cambridge
    University Press (2003).
    [doi:10.1017/CBO9780511615092](https://doi.org/10.1017/CBO9780511615092). Textbook for
    sections 2, 6 and 9.
20. J. Madsen and T. Susi, "The abTEM code: transmission electron microscopy from first
    principles", *Open Res. Europe* **1**, 24 (2021).
    [doi:10.12688/openreseurope.13015.2](https://doi.org/10.12688/openreseurope.13015.2)
21. A. H. Larsen *et al.*, "The atomic simulation environment—a Python library for working with
    atoms", *J. Phys.: Condens. Matter* **29**, 273002 (2017).
    [doi:10.1088/1361-648X/aa680e](https://doi.org/10.1088/1361-648X/aa680e)

22. C. A. Mizzi and L. D. Marks, "The role of surfaces in flexoelectricity", *J. Appl. Phys.* **129**,
    224102 (2021). [doi:10.1063/5.0048920](https://doi.org/10.1063/5.0048920)
23. M. O'Keeffe and J. C. H. Spence, "On the average Coulomb potential (Φ₀) and constraints on the
    electron density in crystals", *Acta Cryst.* A **50**, 33 (1994).
    [doi:10.1107/S010876739300474X](https://doi.org/10.1107/S010876739300474X). Abstract read
24. S. Uhlemann and M. Haider, "Residual wave aberrations in the first spherical aberration corrected
    transmission electron microscope", *Ultramicroscopy* **72**, 109 (1998).
    [doi:10.1016/S0304-3991(97)00102-2](https://doi.org/10.1016/S0304-3991%2897%2900102-2). Not
    read here; the formula was taken from 26
25. R. Erni, *Aberration-Corrected Imaging in Transmission Electron Microscopy*, Imperial
    College Press (2015). [doi:10.1142/p960](https://doi.org/10.1142/p960). Cited through 26
26. R. Datta, S. Kobri M. and S. Mahato, "Fundamentals and applications of aberration corrected high
    resolution transmission electron microscopy in materials science",
    [arXiv:2603.23958](https://arxiv.org/abs/2603.23958)

What abTEM does was read from the source of versions 1.1.0 and 1.0.10. Both were run by the
tests.
