# 6. Ruff and Pyright, extended module by module

**Status:** in force since 2.2.

**Context.** Until 2.1 only syntax errors and unused names were checked. Broad `except` blocks
hid two controls of the ASE plugin that had never worked. Neither ASE nor abTEM has complete
annotations, so a strict type check of everything reports mostly their gaps.

**Decision.** Ruff formats and checks style, imports, likely bugs, security, broad handlers and
complexity (at most 15). Pyright checks `core`, `application` and the modules that scripts import,
in standard mode, without errors. Native abTEM objects are typed `Any`. The lists of exceptions in
`pyproject.toml` are explicit and may only get shorter. mypy was not chosen: Pyright infers types
in functions without annotations, which most of this code has.

**Consequences.** Every broad handler carries `noqa: BLE001` and a reason. Windows are not type
checked yet.
