# Compatibility and deprecation

What stays the same between versions, and how something is removed. Version numbers are
MAJOR.MINOR.PATCH.

## What is promised

| Part | Promise |
| --- | --- |
| Project files `.emw` and requests `.emwrun` | Every later version opens them. Projects have schema 2; 1 and 2 are read. Requests that use random fillings or exact placement have schema 3, which version 2.1 refuses with a message; all others stay at 2. A file from a newer version is refused with a message, never read in part |
| Python names marked *Stable* in [the interface page](API.md) | Not removed or changed in meaning within a major version. New arguments get defaults that keep the old behaviour |
| Names marked *Version 1*, `abtem_tem`, `abtem_tem_backend`, `abtem_2d_database`, `run_gui` | Kept through version 2, without new features |
| Options of `emw`, and the commands `abtem-ase-gui`, `abtem-specimen` | As for stable names |
| Error codes (`WorkbenchError.code`) | Stable. The sentences may improve |
| Keys of a result's record | Not renamed or removed within a major version. New ones may appear |
| Numbers | The same request, on the same versions of ASE, abTEM and NumPy, gives the same result to rounding, unless the release notes name a correction |

Not promised: names that begin with an underscore, modules that are not on the interface page, the
layout of the window, and the exact pixels of a saved picture.

## Correcting a scientific error

Correct numbers go before unchanged numbers. A correction is made in the next release, listed in
[Corrections](audit/CORRECTIONS.md) with the results that it affects, and named in the changelog.
Old results in project files keep their numbers and the version that made them.

## Removing something

1. The release notes and the documentation name the replacement.
2. For at least one minor release the old name still works and gives a `DeprecationWarning` that
   names the replacement and the version of the removal.
3. It is removed in the next major version.

Nothing is deprecated at present.

## Supported versions

| Software | Versions |
| --- | --- |
| Python | 3.11 to 3.13 |
| ASE | 3.29 or later; the tests run on 3.29 and 3.30 |
| abTEM | 1.0.10 or later; the tests run on 1.0.10 and 1.1.0. PRISM needs 1.1 |

The lower limit rises only in a minor or major release. A newer ASE or abTEM may be installed
before it was tested; the program compares the engine's geometry with its own before each run and
stops if they differ.

## Removed in 2.2

| Removed | Reason | Instead |
| --- | --- | --- |
| `gui.py.patch` | A patch for the source of one old ASE version | `abtem-ase-gui`, or `install.py`, which makes the same change |
| Fallbacks of the ASE plugin for a missing matplotlib, and for backend copies inside `ase.gui` | matplotlib is required since 2.0, and the copies made by `install.py` need the package anyway | Nothing to do |
| Second start attempt in `abtem-ase-gui` after an error | ASE reports its errors itself; the second attempt hid the traceback that `-T` asks for | Nothing to do |
| Library names that `backend` had imported for itself (`inspect`, `asdict`, `dataclass`, `field`) | Never part of the interface | Import them from Python |
