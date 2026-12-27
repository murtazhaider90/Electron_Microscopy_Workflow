# Windows distribution

How the Windows installer is built and checked. People who only want to use the
workbench need the [README](../README.md) instead.

**Status.** The `Windows distribution` workflow passed on GitHub's Windows Server
runner on 26 December 2026 (commit `858d6f9` on `feat/full-engine-access`).
It built the bundle and installer, ran the packaged smoke test (real TEM and
diffraction simulations in a spawned worker, and a script that calculates a CBED pattern, with
software OpenGL), started the ASE
window, then installed, checked and uninstalled the product. **The changes made for 2.2 to the
workflow and to `packaging/windows` have not run on Windows yet**: hashed installation, comparison of
numbers, upgrade check, inventory, signing. It has not been tried
on a physical Windows 10 or 11 desktop. Publish an installer only from a commit
where that workflow passed.

## What users get

`ElectronMicroscopyWorkbench-Setup.exe` installs for the current user, without
administrator rights, to
`%LOCALAPPDATA%\Programs\ElectronMicroscopyWorkbench`. It adds a Start Menu entry,
an optional Desktop shortcut and an uninstall entry. Python, pip and a terminal
are not needed. The target is 64-bit Windows 10 or 11 on an Intel or AMD
processor. Calculations use the processor, not the graphics card.

## How it is built

PyInstaller collects the application into one folder, and Inno Setup wraps that
folder in an installer. A folder is used instead of a single executable because
a single executable would unpack the whole scientific stack at every start.

| File | Purpose |
| --- | --- |
| `windows_app.py` | Entry point of the executable |
| `ElectronMicroscopyWorkbench.spec` | What is collected |
| `packaging/windows/constraints.txt` | Exact versions |
| `packaging/windows/requirements.lock` | The same versions with SHA-256 hashes; releases install from this |
| `packaging/windows/build.py` | Build, checks, installer, checksums |
| `packaging/windows/installer.iss` | Installer script |
| `packaging/windows/installer_smoke.py` | Installs, upgrades, checks, uninstalls |
| `packaging/windows/smoke_reference.json` | Stored numbers for the scientific check |
| `packaging/windows/inventory.py` | Bill of materials and licence texts |
| `packaging/windows/sign.py` | Code signing, if there is a certificate |
| `packaging/make_icon.py` | Draws the icon |

Two points that are easy to break:

- Simulations run in a spawned copy of the executable. `windows_app.py` must call
  `multiprocessing.freeze_support()` before anything else.
- VisPy finds its Qt backend by name and reads shaders and fonts from files, which
  PyInstaller cannot see by itself.

### Versions

`constraints.txt` pins every package for CPython 3.11 on Windows x64. ASE, abTEM,
Numba, Matplotlib, PySide6 and VisPy are the versions the test suite runs on under
Linux. NumPy, SciPy and Zarr are the newest releases that support Python 3.11. The
command that produced each file is at its top. The application version comes from
`pyproject.toml`, and a release tag must match it.

## Build with GitHub Actions

The `Windows distribution` workflow runs when application or packaging files
change in a pull request, for tags that start with `v`, and by hand. It installs
the pinned versions, runs the scientific tests, builds the bundle, runs the checks
below and uploads `release/`. For a tag it also creates a **draft** release,
and publishing it is a manual step. Except for pull requests, GitHub also signs a statement
(attestation) about the origin of the files and their bill of materials. If a release for the tag exists, it is completed
with the notes in `docs/releases/` and the files.

## Build on your own computer

These commands need Windows. The workflow runs the same build script. Use a
disposable Windows account: the build installs and uninstalls the product, and
stops if it is already installed. Install Inno Setup 6 first.

```bat
py -3.11 -m venv .build-venv
.build-venv\Scripts\python -m pip install --require-hashes --only-binary :all: -r packaging/windows/requirements.lock
.build-venv\Scripts\python -m pip install --no-deps --no-build-isolation .
.build-venv\Scripts\python packaging/windows/build.py
```

`build_windows_exe.bat` builds only the portable folder, without an installer or
checks.

## What the build checks

The bundle, and then the installed copy, run

```bat
ElectronMicroscopyWorkbench.exe --software-opengl --smoke-test report.json
```

from outside the source folder. This opens the real window, loads an asymmetric
particle, runs a 64-point TEM image and a diffraction pattern in the worker
process, saves and reloads a project and compares it exactly. The report states
`status`, versions and image sizes. The exit code is nonzero on failure, and
`reason` says why. The same command works from source: `emw --smoke-test
report.json`.

`--software-opengl` is used because build servers have no graphics driver. Qt
ships the software renderer.

The report also holds 8×8 block means of the raw TEM, diffraction and CBED signals. `build.py`
compares them with `smoke_reference.json`, made from source on Linux with ASE 3.30.0 and abTEM 1.1.0.
They may differ by 2·10⁻⁵ of the maximum. abTEM 1.0.10 differs by 7·10⁻⁶, and a turned or mirrored
pattern by far more (`tests/test_supply_chain.py`).

The build also opens the legacy ASE plugin once, installs to a path with spaces, and
checks shortcuts and registration. A second round installs over a small stand-in for an earlier
version, 0.0.1, and checks that its libraries are gone. After each uninstall, no file may be
left in the program folder, and user data must be kept. An upgrade from a real earlier release is
part of the check by hand.

## Check by hand before publishing

On a clean Windows 10 or 11 computer without Python:

1. Install, and start from the Start Menu.
2. Work through [SIMPLE_TEST_CHECKLIST.md](../SIMPLE_TEST_CHECKLIST.md).
3. Repeat with a user name that contains non-English letters, at 150 % display
   scaling, and without a network connection.
4. Install over an earlier version, then open an earlier project.
5. Uninstall.

## Where data is kept

Folders are under `%LOCALAPPDATA%\ElectronMicroscopyWorkbench`:

- `Logs\workbench-PID.log`, one for each process, with the 20 newest kept, and
  `Logs\crash.log` for crashes in native code

Numba keeps compiled code for faster starts in `%LOCALAPPDATA%\numba\Cache`. It is
safe to delete. (From source, it is kept in the workbench's own cache folder.)

Window settings and your own microscope presets are stored by Qt in the registry
under `HKEY_CURRENT_USER\Software\ElectronMicroscopyWorkbench`. Uninstalling keeps
all of this. Logs can contain file names and folder paths.

## Signing

**Outstanding: there is no certificate, so no release is signed.** `signature.txt` in the build output
says which case applies. The build never claims a signature that Windows itself does not accept:
`signtool verify` must pass, or the build stops.

The owner needs a code-signing certificate from a certificate authority. Then either

- store it as the repository secrets `WINDOWS_CERTIFICATE_PFX_BASE64` and `WINDOWS_CERTIFICATE_PASSWORD`
  (Settings → Secrets and variables → Actions). The workflow imports it for the build and removes it
  afterwards. Pull requests never receive it; or
- on a computer with a token or cloud signing driver, set `EMW_SIGN_THUMBPRINT` to the certificate's
  thumbprint and run `build.py`. Certificate authorities now usually keep the key in such a device
  and give no PFX file.

This signs the executable, the installer and the uninstaller, with a time stamp. Never put a
certificate or password in the repository.

## Licences

The source code of the workbench is MIT. The bundle is a different matter: it
contains abTEM, which is licensed under GPL-3.0-or-later. Distribute the
installer and the portable folder under the terms of the GPL, version 3 or later.
In practice:

- publish each installer next to the source of the same version, and keep the
  source of the bundled packages available as the GPL requires
- do not remove `THIRD_PARTY_NOTICES.txt` and the licence files from the bundle
- PySide6 and ASE are LGPL, which is compatible with this

This is a summary, not legal advice.

## Known gaps

- The executable and installer are not signed, so Windows SmartScreen warns on
  first start. See [Signing](#signing).
- `.emw` files are not associated with the application. Open them from the window
  or drop them onto it.
- There is no automatic update.
