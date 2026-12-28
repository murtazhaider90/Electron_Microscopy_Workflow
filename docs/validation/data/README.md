# Data of the validation cases

Measured files are cut-outs made by [`extract.py`](../extract.py). Their values are not scaled.

| File | Contents | Source | Licence |
| --- | --- | --- | --- |
| `gold_rings_measured.npz` | Ring pattern, added up over 4 × 4 pixels | `example_data/GOLD-NP-DIFF.dm3` of [pyTEMlib](https://github.com/pycroscopy/pyTEMlib/tree/ea470b6a9f540fe38f08eef132a2c38e59a04963), commit `ea470b6` | MIT, text below |
| `openncem/silicon_110_measured.npz` | First 384 × 384 pixels of scans 1 and 2 | `ncempy/data/01_Si110_5images_1.ser` and `.emi` of [openNCEM](https://github.com/ercius/openNCEM/tree/8f4827adb4c3f7965171ac4bb9f1c3881767cb38), commit `8f4827a` | GPL-3.0-or-later, [text](openncem/COPYING) |
| `openncem/titanate_001_measured.npz` | First 384 × 384 pixels | `ncempy/data/Acquisition_18.emd`, same commit | GPL-3.0-or-later, [text](openncem/COPYING) |
| `*_simulated.npz` | Simulations | [`simulate.py`](../simulate.py) | As this program |
| `rings_diffsims.json` | Single-scattering intensities | [`make_diffsims_rings.py`](../make_diffsims_rings.py), diffsims 0.7.0 | As this program |
| `results_*.json` | Every number of the comparison | [`compare.py`](../compare.py) | As this program |

Neither repository states a separate licence for its data files, so the licence of the repository is
taken to cover them. The openNCEM files are kept apart in their own folder because their licence differs
from that of this program. They are not part of the Python package, the source archive or the installer.

Each measured file stores the SHA-256 checksum of its original and the metadata that the original holds.
Names of people in the originals were left out.

## Licence of pyTEMlib

> MIT License
>
> Copyright (c) 2024, Gerd
>
> Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
> associated documentation files (the "Software"), to deal in the Software without restriction, including
> without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
> copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the
> following conditions:
>
> The above copyright notice and this permission notice shall be included in all copies or substantial
> portions of the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT
> LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO
> EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER
> IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR
> THE USE OR OTHER DEALINGS IN THE SOFTWARE.
