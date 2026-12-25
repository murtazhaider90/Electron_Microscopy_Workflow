# Methods

What is calculated, with the equations. The numerical work is done by
[abTEM](https://doi.org/10.12688/openreseurope.13015.2) and
[ASE](https://doi.org/10.1088/1361-648X/aa680e). This page describes the part of
them that the workbench uses and what it adds. For units in the window and for
conventions, see the [science notes](SCIENCE_NOTES.md); for evidence, see
[verification](VERIFICATION.md).

## Symbols

| Symbol | Meaning | Unit |
| --- | --- | --- |
| *E* | Accelerating voltage times the electron charge | eV |
| λ, σ | Electron wavelength, interaction constant | Å, 1/(V Å) |
| *V* | Electrostatic potential of the specimen | V |
| **k**, α = λ\|**k**\| | Spatial frequency, scattering angle | 1/Å, rad |
| Δf, *C*s, *C*5 | Defocus (positive: underfocus), spherical aberrations | Å |
| Δ, α_s | Focus spread, beam angular spread (1/e widths) | Å, rad |
| *D* | Electron dose | e⁻/Å² |

## 1. Orientation

The orientation is a rotation matrix *A*, whose columns are screen right, screen up
and the beam direction in specimen coordinates. Atom positions as row vectors become

    r' = r A

and lattice vectors transform the same way. Relative positions change by the
rotation only. Translation is free, and the specimen is centred in its box.

The engine needs a rectangular box. For a finite particle this is a box of vacuum
that contains every atom. For a repeating specimen, the program looks for a
supercell of the turned lattice whose vectors lie along the box axes to within
10⁻⁸ Å. If there is none, it stops. It never strains the lattice.

## 2. Potential

The potential is the sum of the potentials of isolated, neutral atoms at rest (the
*independent-atom model*), from the scattering factors of
[Lobato and Van Dyck](https://doi.org/10.1107/S205327331401643X). It is cut into
slices of about 1 Å across the beam. Each atom's full projected potential goes into
the slice that holds its centre.

## 3. Scattering

A plane wave of intensity 1 enters along the beam. It passes the slices by the
multislice method: slice *n* changes the phase, and free space follows,

    ψ(n+1) = F⁻¹{ exp(−iπλk²δz) · F[ ψ(n) exp(iσ v_n) ] }

where v_n is the projected potential of the slice and δz its thickness. The constants
are relativistic:

    λ = h / √(2 m₀E (1 + E / 2m₀c²)),    σ = 2π m e λ / h²

with *m* the relativistic mass. Spatial frequencies above two thirds of the grid's
limit are removed, which prevents aliasing. All elastic multiple scattering in this
potential is included. There is no absorption.

## 4. Image

The exit wave is multiplied by the transfer function of the lens and squared:

    I(r) = | F⁻¹{ F[ψ] · exp(−iχ) · E_t · E_s } |²

    χ(α)   = (2π/λ) ( −½ Δf α² + ¼ Cs α⁴ + ⅙ C5 α⁶ )      + astigmatism and coma
    E_t(α) = exp[ −( π Δ α² / 2λ )² ]                       focus spread
    E_s(α) = exp[ −( α_s / 2 )² |∂χ/∂α|² ]                  beam angular spread

Multiplying the wave by E_t and E_s is the *quasi-coherent approximation*. It is good
for thin specimens, where the undiffracted beam dominates, and less good for thick or
strongly scattering ones.

Defocus is measured from the middle of the specimen. The engine measures it from the
face where the beam leaves the box, so the distance between the two is added first.

There is no objective aperture.

## 5. Dose

The expected number of electrons in a pixel of area *a* is

    N = I · D · a

The recorded number is drawn from a Poisson distribution with that mean, using the
noise seed in the record. The detector is otherwise perfect. The image is then scaled
so that its darkest pixel is 0 and its brightest is 1.

## 6. Diffraction

The pattern is |F[ψ]|² of the exit wave: fractions of the incident beam, for parallel
illumination, without noise. Lattice spacings are d = 1/|**k**|. For a repeating
crystal each spot is one pixel. For a finite particle, spots have the width and
shape given by the particle's size.

## 7. Numerical accuracy

The grid (**Quality**) and the slices of 1 Å are approximations. Two tilted particles
were imaged without noise at 200 kV with a corrected lens, and compared with a finer
calculation (1536 points, 0.5 Å slices). The table gives the root mean square
difference divided by the standard deviation of the image.

| Quality | Pixel in these boxes | Gold, 561 atoms | Silicon, 3.6 nm sphere |
| --- | --- | --- | --- |
| Quick look (256) | 0.15 to 0.17 Å | 14 % | 6.6 % |
| Standard (512) | 0.08 to 0.09 Å | 5.8 % | 2.6 % |
| Fine (1024) | 0.04 Å | 3.4 % | 1.9 % |

About 3 % for gold and 2 % for silicon comes from the slices and does not shrink with
a finer grid. The pixel size counts, not the number of points: a larger box needs more
points for the same accuracy. Repeat an important result at the next quality.

`python tests/convergence_check.py` reproduces the table.

## 8. Records

Every result carries the view matrix, all settings with units, the box and grid that
were used, the noise seed, and the versions of the workbench's engines. A replay folder
repeats a run from a script.
