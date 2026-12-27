# 1. The orientation is one 3×3 matrix, passed on unchanged

**Status:** in force since 1.4.

**Context.** The person turns the specimen on screen, and the simulation must see exactly that
view. Angles depend on the order of the axes and are rounded for display. A crystal turned back
from rounded angles no longer lines up with the beam, so it cannot be simulated as repeating.

**Decision.** The viewer's matrix (`positions @ view_axes`) goes into the request in double
precision and is applied once, to a copy of the atoms. Angles are only shown and typed; a typed
angle makes a new matrix. A matrix that is not a proper rotation to 1e-6 is refused, never repaired.

**Consequences.** Viewer, record and calculation agree to rounding. Every front end must carry
nine numbers. `apply_xyz_rotation` remains for scripts written for version 1.

**Checked by** `test_exact_matrix_geometry_and_handedness`,
`test_matrix_tolerance_is_one_in_a_million`; derivation in
[Mathematical foundations](../MATHEMATICAL_FOUNDATIONS.md).
