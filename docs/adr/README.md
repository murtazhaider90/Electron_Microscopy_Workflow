# Decision records

Why the program is built as it is. One page for each decision that is expensive to change. A
record is not rewritten when a decision changes: a new one replaces it and says so.

| Record | Decision |
| --- | --- |
| [1](0001-exact-view-matrix.md) | The orientation is one 3×3 matrix, passed on unchanged |
| [2](0002-integer-supercells.md) | Crystals get exact integer supercells, or are refused |
| [3](0003-worker-process.md) | Simulations run in a separate process |
| [4](0004-backend-surface.md) | `backend` stays the stable import surface |
| [5](0005-scripts-without-sandbox.md) | Scripts run without a sandbox |
| [6](0006-static-checks.md) | Ruff and Pyright, extended module by module |

New record: copy the headings of an existing one, take the next number, and add a line here.
