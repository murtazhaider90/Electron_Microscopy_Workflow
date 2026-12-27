# Third-party notices

The source code of the workbench is under the [MIT licence](LICENSE). It needs the packages below,
which are not part of this repository. The licence is what each package states in its own metadata.
The version is the one in Windows releases (`packaging/windows/constraints.txt`).

| Package | Version | Licence |
| --- | --- | --- |
| ase | 3.30.0 | LGPL-2.1-or-later |
| abTEM | 1.1.0 | GPL-3.0-or-later |
| numpy | 2.4.6 | BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0 |
| scipy | 1.17.1 | BSD License |
| pillow | 13.0.0 | MIT-CMU |
| matplotlib | 3.11.2 | Python Software Foundation License |
| platformdirs | 4.15.1 | MIT |
| PySide6 | 6.12.1 | LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only |
| vispy | 0.17.0 | BSD-3-Clause |
| rosettasciio | 0.16.0 | GPL-3.0-or-later |
| h5py | 3.16.0 | BSD-3-Clause |

A Windows release contains these packages and everything that they need. Its folder has
`THIRD_PARTY_NOTICES.txt` with the licence texts of every bundled package, and a CycloneDX list of
them (`.cdx.json`) is published next to the installer. Because abTEM is under the GPL, the bundle as
a whole is distributed under GPL-3.0-or-later; see
[Windows distribution](docs/WINDOWS_DISTRIBUTION.md#licences).

This file is generated: `python packaging/windows/inventory.py > THIRD_PARTY_NOTICES.md`
