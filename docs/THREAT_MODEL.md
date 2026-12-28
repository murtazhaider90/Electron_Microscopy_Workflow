# Threat model

For version 2.2. It says what is protected, against whom, by what, and what remains. Findings of the
audit that led to it are at the end. How to report a problem: [SECURITY.md](../SECURITY.md).

## What is worth protecting

| Asset | Why |
| --- | --- |
| The user's computer and files | The workbench runs with all the rights of the user |
| Specimens, projects and results | Unpublished research. A silent change would falsify a result |
| The user's trust in a release | Someone who replaces the installer reaches every user |
| The repository and its release credentials | They decide what the next release contains |

## Who might attack

| Actor | Can do |
| --- | --- |
| Author of a file | Sends a structure, project, image or script, or puts it on a web site |
| Somebody who controls a package or an action | Publishes a harmful version |
| Author of a pull request | Runs code in the continuous integration of a fork |

Not considered: somebody who already has the user's account or administrator rights. Such a person
can change the program, its settings, its environment variables and the Numba cache.

## Trust boundaries

| Boundary | Trusted side | Untrusted side |
| --- | --- | --- |
| Opening a file | The program | Every structure, `.emw`, `.emwrun`, comparison and image file |
| Running a script | The person who presses **Run**, and the script | Nothing. **There is no boundary between a script and the computer** |
| Window and worker | Both | None. The separate process gives responsiveness and survives crashes; it does not confine |
| Release build | Repository, lockfile, GitHub's runner | Package index, actions, pull requests |

The application opens no network connection and has no server, updater, telemetry or macros in its
files. Opening a project never runs a script, not even one named in it
(`test_scripting.py`, `test_project_files_cannot_execute_code`).

## Files

`application/project_store.py` and `application/structure_files.py` do the checks. Tests are in
`tests/test_file_safety.py` unless another file is named.

| Threat | Protection | Test |
| --- | --- | --- |
| Code in a file | Arrays are read without pickle, and object and structured types are refused. Structures: a fixed list of ASE formats, none of which runs code (see below) | `test_damaged_projects_are_refused_with_a_reason`, `test_python_file_is_neither_read_nor_run` |
| Decompression bomb | Declared sizes are compared with free memory before anything is read. Content more than 100 times larger than the file is refused if it needs over a quarter of the free memory | `test_small_file_that_expands_is_refused`, `test_compressed_structure_is_measured_first` |
| Array header that claims terabytes | Shape × item size must equal the stored bytes before memory is reserved | cases `8 TB declared`, `overflowing shape` |
| One array named many times | Every entry may be used once | case `one picture used twice` |
| Repeated, absolute or `..` names, encryption, unusual compression | Refused. Nothing is ever unpacked to disk, so names and links in an archive cannot reach other files | `test_repeated_and_escaping_names_are_refused` |
| Wrong types, unknown settings, non-finite numbers, deep nesting | Checked against the settings classes; the message names the place | `test_damaged_projects_are_refused_with_a_reason` |
| Changed bytes | ZIP checksums and the specimen's SHA-256. Neither is a signature: an attacker can recompute them | `test_a_changed_byte_is_noticed` |
| Structure that claims more atoms, columns or numbers than it holds | Counted before ASE sees the file (XYZ, POSCAR, ASE JSON) | `test_structures_that_declare_more_than_they_hold` |
| Text reader that waits for a line that never comes | Stopped soon after the end of the file | `test_reader_that_waits_for_a_closing_line_is_stopped` |
| Anything else | Damaged files from a seeded generator and Hypothesis, with limits on time and memory | `tests/fuzz_files.py` |

**Size limits.** There is no fixed limit any more (2.1: 16 GiB). A project opens if it fits into free
memory, less 256 MB. In the window, raw arrays of 16 MB or more stay in the project file and are read
in parts when needed. They are stored uncompressed for that, and version 2.1 can still read them. The
project file is kept open meanwhile. On Windows other programs then cannot delete or replace it.
Checksums and finiteness of such an array are checked when it is used.

| 1 GB 4D data set (128⁴, random `float32`) | 2.1.0 | 2.2 |
| --- | --- | --- |
| Save: time, peak memory (data: 1.1 GB) | 32 s, 4.0 GB | 0.9 s, 1.1 GB |
| Open in the window | 9.8 s, 3.0 GB | 0.04 s, 0.08 GB |
| Open completely, as scripts do | 9.8 s, 3.0 GB | 1.0 s, 1.1 GB |
| Open a file written by 2.1 | 9.8 s, 3.0 GB | 8.6 s, 1.1 GB |
| Read one pattern afterwards | – | 0.9 ms |
| File size | 915 MB | 1024 MB |

One run each on two shared Linux cores with a warm disk cache. A slower disk makes saving slower.

**ASE's readers.** `ase/io`, `ase/db` and `ase/constraints` of ASE 3.29.0 and 3.30.0 were searched for
`eval`, `exec`, `pickle` and process creation. The only reader that unpickles
(`ase.io.pickletrajectory`) is not registered as a format, and old pickle trajectories are refused.
Processes are started only by the POV-Ray writer and the GAMESS calculator, never by a reader.
Not on the list: database servers, folders, formats that need more packages, and formats added by
other ASE plugins. This is a review of those two versions, not a proof about later ones.

## Scripts and processes

A script is a program. It can read, change, delete and send everything that the user can. The window
says so beside the **Run** button. A script starts only after somebody chose it and pressed **Run**, or
typed `emw --script`.

| Threat | Protection | Test (`tests/test_processes.py`) |
| --- | --- | --- |
| Python module or DLL planted in the folder where the program starts | Helpers leave the working folder out of their search (`PYTHONSAFEPATH`, `SetDllDirectory`). The packaged program ignores Python's variables | `test_modules_in_the_working_folder_are_not_imported_by_helpers` |
| Calculation that goes on after the window died | Worker and script watch their parent. On Windows a job object also ends what they started | `test_worker_and_its_children_end_when_the_window_is_killed` |
| Processes left by a cancelled calculation | The whole process group is ended | `test_cancelling_ends_what_the_calculation_started` |
| Private data in temporary folders | Created for the user only. Removed on exit, and after a crash at the next start once 7 days old | `test_leftovers_of_a_crash_are_removed` |

The Windows branches (job object, `SetDllDirectory`) were written on Linux and have not run on Windows yet.
The tests above run there in the Windows workflow.

A script's own folder does come first in its module search, as in ordinary Python. Do not run a
script from a folder with files from strangers.

**Could scripts be confined?** Considered and not done:

| Option | Why not |
| --- | --- |
| Limiting Python (removing builtins, import filters) | Not a boundary: Python offers many ways around it |
| Windows AppContainer or low integrity, Linux bubblewrap or Landlock | Real boundaries, but each needs its own launcher and rules for files, fonts, caches and libraries, and would stop scripts from reading the user's data, which is their purpose |
| Container or virtual machine | Real, but needs software that a normal user does not have |
| WebAssembly | Numba, FFTW and abTEM do not run there |

Use a virtual machine or a separate account for a script that you do not trust.

## Releases

| Threat | Protection | Where |
| --- | --- | --- |
| Replaced or hijacked package | Exact versions and SHA-256 hashes, binary wheels only | `packaging/windows/requirements.lock` |
| Hijacked action | Full commit SHAs, checked against the tags; a week's delay before updates | `.github/workflows`, `.github/dependabot.yml` |
| Known vulnerability | pip-audit weekly and for every change, dependency review for pull requests | `security.yml` |
| Fault in our code | CodeQL, fuzzing | `security.yml`, `tests/fuzz_files.py` |
| Code in a pull request | Read-only token, no secrets, no `pull_request_target`. Write permissions only in jobs that install no packages | `tests/test_supply_chain.py` |
| Exchanged download | `SHA256SUMS.txt`, and a statement signed by GitHub about commit and workflow | `windows-distribution.yml` |
| Unknown content | CycloneDX list and licence texts of the packages in the bundle | `packaging/windows/inventory.py` |

## What remains

| Risk | Severity | State |
| --- | --- | --- |
| Installer is not signed | Medium | Needs a certificate from the owner. The scripts are ready ([how](WINDOWS_DISTRIBUTION.md#signing)) |
| ASE, Pillow, NumPy, SQLite and Qt parse files inside the window's process. A fault in their native code could be exploited | Medium | Updates and audits. Parsing in a confined process would be the next step |
| A structure in one of the rarer formats, or a binary one, may still take long or much memory. The window does not answer meanwhile, and unsaved work can be lost | Low | Same next step |
| A project with very many small results takes long to check | Low | Up to 100 000 entries are allowed |
| CVE-2026-137940: crash in `ImageMath` of Pillow 13.0.0 | Low | No fixed version on 27 December 2026. The workbench does not use `ImageMath`. Accepted in `security.yml` until there is one |
| Processes that a script started survive **Stop** on Linux | Low | On Windows the job object ends them |
| Signing, once enabled, happens in the job that also runs the build packages | Medium | A cloud signing service with approval is better than a certificate file |
| Inno Setup comes from the runner image, or unpinned from Chocolatey if missing | Low | Accepted |

## Findings of the 2.2 audit

"Confirmed" was reproduced with 2.1.0. "Potential" was found by reading.

| Id | Finding in 2.1.0 | Severity | Kind | State |
| --- | --- | --- | --- | --- |
| S1 | A 28-byte XYZ file blocks the window without end; 51 bytes of POSCAR or 239 bytes of JSON ask for gigabytes of memory | Medium | Confirmed | Fixed |
| S2 | Damaged projects raise six kinds of raw Python error (`AttributeError`, `RecursionError`, `zlib.error`, `MemoryError`, `NotImplementedError`, `RuntimeError`) instead of an explanation | Low | Confirmed | Fixed |
| S3 | Repeated entries, infinite numbers, text as settings and an unusable calibration are accepted | Low | Confirmed | Fixed |
| S4 | A project can name one array any number of times and fill the memory from a small file (5.5 kB gave 100 MB) | Medium | Confirmed | Fixed |
| S5 | A 1 GB data set needs three to four times its size in memory to open or save | Low | Confirmed | Fixed |
| S6 | A running calculation, and what it started, goes on after the window was killed | Medium | Confirmed | Fixed |
| S7 | Helpers started from source import modules from the working folder, for example a download folder | Medium | Confirmed | Fixed. The packaged program was not affected |
| S8 | Temporary folders stay for ever after a crash | Low | Potential | Fixed |
| S9 | A deeply nested comparison file raises a raw error | Low | Confirmed | Fixed |
| S10 | Release packages were pinned without hashes, actions only by movable tags | Medium | Confirmed | Fixed |

## Settings that only the owner can switch on

On GitHub, in the repository. Names as in GitHub's documentation in late 2026.

| Setting | Where |
| --- | --- |
| Private vulnerability reporting | Settings → Advanced Security → Private vulnerability reporting → Enable |
| Dependency graph (dependency review needs it) | Settings → Advanced Security → Dependency graph → Enable. Then Settings → Secrets and variables → Actions → Variables: `DEPENDENCY_REVIEW` = `true`. Until then the review is skipped, not passed |
| Dependabot alerts, then security updates | Settings → Advanced Security → Dependabot alerts / Dependabot security updates → Enable |
| Secret scanning and push protection | Settings → Advanced Security → Secret Protection → Enable, then Push protection → Enable |
| CodeQL | Nothing to do: `security.yml` runs it. Leave the *default setup* off, because both cannot be used together |
| Protection of `main`: pull request, passing checks, no force pushes | Settings → Rules → Rulesets → New branch ruleset |
| Protection of tags `v*` | Settings → Rules → Rulesets → New tag ruleset |
| Read-only token by default | Settings → Actions → General → Workflow permissions → Read repository contents |
| Only actions pinned to a full SHA | Settings → Actions → General → Actions permissions → Require actions to be pinned to a full-length commit SHA |
| Approval for forks | Settings → Actions → General → Approval for running fork pull request workflows |
| Signing secrets | Settings → Secrets and variables → Actions |
