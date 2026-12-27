# 5. Scripts run without a sandbox

**Status:** in force since 2.1.

**Context.** The window covers common work; research needs the rest of ASE and abTEM. A sandbox
for Python that still allows compiled libraries, files and external calculators does not protect
reliably, and one that protects would forbid what scripts are for.

**Decision.** A script is ordinary Python with the rights of the person. It runs only when that
person starts it, in its own process. Opening a specimen, project or result never runs code, and
project files hold no pickled objects. The window says before a run that there is no protection.

**Consequences.** The person must trust the script. The boundary to defend is the file formats, not
the scripts; see [Scripts](../SCRIPTING.md) and [Security](../../SECURITY.md).

**Checked by** `test_script_window_runs_only_when_asked`, `test_project_files_cannot_execute_code`.
