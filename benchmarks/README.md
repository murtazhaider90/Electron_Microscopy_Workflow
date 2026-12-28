# Benchmarks

`python benchmarks/run.py results.json [--source FOLDER]` measures one checkout. Both files here are from the
same computer on 28 December 2026: two shared CPU cores, 8 GB of memory, no graphics card, OpenGL in software. Median of three
runs; memory is the largest size of the process.

| Case | 2.1 | 2.2 |
| --- | --- | --- |
| Window ready | 0.81 s, 283 MB | 0.80 s, 302 MB |
| Show 50 000 atoms | 0.86 s | 0.65 s |
| Turn 50 000 atoms, one frame | 0.38 s | 0.49 s, because the picture is 1.5 times larger; at equal size 0.39 and 0.41 s |
| TEM image, silicon, 512 points | 2.1 s | 2.1 s |
| STEM, one cell, 256 points | 15.7 s | 15.7 s |
| Save a project of 100 MB | 2.04 s, 459 MB | 0.07 s, 196 MB |
| Open a project of 100 MB | 0.60 s, 469 MB | 0.08 s, 297 MB |

Turning is slow here because the processor draws the atoms. Times with a graphics card were not measured. Exact
placement of atoms takes about as long as abTEM's own ([Numerics](../docs/NUMERICS.md#atoms-between-grid-points)).
