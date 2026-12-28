# 2. Crystals get exact integer supercells, or are refused

**Status:** in force since 1.4; own supercells instead of abTEM's since 2.1.

**Context.** abTEM needs a rectangular box. For a crystal at a general angle no small one exists.
abTEM can strain the crystal to fit, and its `orthogonalize_cell` moves atoms near a face by up to
0.01 Å.

**Decision.** `cells.py` searches for whole lattice vectors along the box axes, with indices up to
100, and accepts them only if they are parallel to 1e-8 Å. Otherwise the run is refused with advice:
choose a zone axis, or cut a finite specimen. Nothing is strained or approximated.

**Consequences.** Some orientations that other programs accept are refused here. A finite piece
can be tilted freely, at the cost of edges in the picture. The box can be large, so it is limited to
500,000 atoms.

**Checked by** `test_supercell_is_the_smallest_rectangle`,
`test_supercell_search_ends_at_index_one_hundred`,
`test_inexact_periodic_orientation_rejected_before_potential`; mathematics in
[Crystallography](../CRYSTALLOGRAPHY.md).
