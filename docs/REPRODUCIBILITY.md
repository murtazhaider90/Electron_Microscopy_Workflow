# Reproducing and publishing a result

What makes a simulation repeatable, how far, and what to write in a paper.

## What is recorded

Every result carries, without any action on your part:

- the specimen: elements, positions, cell and boundaries in full precision, with a SHA-256
  checksum of the geometry
- the 3×3 view matrix in full precision
- every setting with its unit, including random seeds
- the box, grid, slices, scattering factors and number of atoms that the engine really used
- the focus value passed to abTEM, next to the one you set
- the versions of abTEM and ASE

Look under **Details**, or press **Copy all metadata**. **Export** writes it as JSON.

## Repeat a run

| You have | Do this |
| --- | --- |
| An `.emw` project | Open it, select the result, **Use these settings**, **Simulate** |
| A replay folder | `python replay.py` |
| Only the JSON record | Everything is there except the atoms, which the specimen file must supply. Compare the checksum |

## How exactly does it repeat?

| Same | Expect |
| --- | --- |
| Computer, versions and seeds | Equal, apart from rounding that can move a few noise counts |
| Versions, another computer | Differences near 1 part in 10⁵ or 10⁶, the precision of 32-bit numbers |
| abTEM 1.0.10 instead of 1.1.0 | Small physical differences: 1.1.0 uses half-thickness slices at both ends. A thickness series of 20 Å steps differed by up to 0.5 % |
| This program before 2.2, scans only | The probe stands half a step further to the right and up. A scan of 2.1 repeated here gives other numbers at each point. The record of 2.2 says `scan_points: pixel_centres` |
| Another program | Per cent, more for heavy and thick specimens. See [Verification](VERIFICATION.md) |

Noise, vibration and their seeds: the same seed gives the same random numbers in both supported
abTEM versions.

## Processor against graphics card

No card was available to the developers, so this comparison is open. If you have an NVIDIA card:

1. Install the CuPy package that fits your CUDA version, and check
   `python -c "import cupy; print(cupy.cuda.runtime.getDeviceCount())"`.
2. In a copy of this repository run `python tests/gpu_consistency.py results.json`. It calculates every
   simulation type on both devices, with all three projections, vibrating copies, mixed sites and PRISM.
3. Read the last word: code 0 means that all intensities agree within 10⁻⁴ of the largest value, 1 that one
   does not, 2 that no card was found and **nothing was compared**. The file explains the limit.
4. Please report `results.json` with an issue, whatever the result. It names the card and all versions.

Until then, repeat one of your own runs on the processor before you use results from a card.

## Fix the versions

```sh
pip freeze > environment.txt       # keep this with your data
```

[`packaging/windows/constraints.txt`](../packaging/windows/constraints.txt) lists the exact
versions in the Windows installer. Every release of the installer has a checksum.

## Before you publish

- [ ] **Converged?** Repeat the final image with twice the grid and half the slice thickness.
      With vibration, also with twice the copies. State the change. [Numerics](NUMERICS.md) has
      typical values.
- [ ] **Limits stated?** At least: independent neutral atoms, elastic scattering only, detector
      not modelled. See [Limitations](LIMITATIONS.md).
- [ ] **Alternatives tried?** See [For experimentalists](EXPERIMENTALISTS.md#a-comparison-that-holds-up).
- [ ] **Sign conventions stated?** Defocus positive for underfocus, from the middle of the specimen.
- [ ] **Data attached?** The `.emw` project, or replay folder. For scripts, the script file and
      its checksum from the record.
- [ ] **Software cited?** abTEM and ASE, with versions, and the source of the scattering factors.
      See [Cite](../README.md#cite) and the [bibliography](BIBLIOGRAPHY.md).

A text for the methods section is in [For experimentalists](EXPERIMENTALISTS.md#reporting-it).

## Repeat the evidence for this program

```sh
pytest --run-slow                                      # physics and comparisons
python tests/published_experiments.py                  # values against published measurements
python tests/convergence_check.py                      # accuracy of images
python tests/convergence_modes.py                      # accuracy of scans, vibration and PRISM
python tests/convergence_materials.py                  # the same for silicon and gold, with statistical errors
python tests/reference_data/make_bloch_references.py   # reference values, needs py4DSTEM
python tests/reference_data/make_cbed_references.py    # the same for convergent beams
```

The stored reference values were made with py4DSTEM 0.14.18, which is not needed to run the tests.
