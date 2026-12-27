# 4. `backend` stays the stable import surface

**Status:** in force since 2.2.

**Context.** `backend.py` had grown to 1,250 lines with functions of 200 lines. Scripts, the
plugin, `core/engine.py` and the tests import from it, also under the name `abtem_tem_backend`.
Some set `backend.HAVE_ABTEM` or replace `backend._load_abtem`.

**Decision.** The parts moved to `orientation`, `cells`, `preparation`, `imaging` and `pictures`,
by topic. `backend` keeps the two entry points and the loading of abTEM, because that state must
stay where it is replaced, and imports the rest under the old names, also those with an underscore.

**Consequences.** Old imports work. Replacing a *function* of `backend` that moved, or one of the
two `MAX_` limits, affects only callers that look it up in `backend`; `core/engine.py` does. New
code inside the package imports from the module that defines a name.

**Checked by** `test_backend_keeps_every_name_of_version_2_1`. Arrays and records of 57 requests
were byte for byte the same before and after, with abTEM 1.0.10 and 1.1.0.
