"""PyInstaller recipe: a one-folder bundle of the Qt workbench.

Release builds are made on Windows x64 in a clean environment that holds the
versions in packaging/windows/constraints.txt. The same recipe also runs on
Linux, which is useful for checking collection and the frozen worker process,
but a Linux bundle is not a release artifact.
"""

from pathlib import Path
import sys
import tomllib
from PyInstaller.utils.hooks import collect_all, collect_data_files, collect_submodules, copy_metadata

root = Path(SPECPATH)
version = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
icon = root / "packaging/windows/app.ico"
info = None
if sys.platform == "win32":
    from PyInstaller.utils.win32.versioninfo import (
        FixedFileInfo,
        StringFileInfo,
        StringStruct,
        StringTable,
        VarFileInfo,
        VarStruct,
        VSVersionInfo,
    )

    version_tuple = tuple(int(part) for part in version.split(".")) + (0,)
    info = VSVersionInfo(
        ffi=FixedFileInfo(
            filevers=version_tuple,
            prodvers=version_tuple,
            mask=0x3F,
            flags=0,
            OS=0x40004,
            fileType=1,
            subtype=0,
            date=(0, 0),
        ),
        kids=[
            StringFileInfo(
                [
                    StringTable(
                        "040904B0",
                        [
                            StringStruct("CompanyName", "Electron Microscopy Workbench contributors"),
                            StringStruct("FileDescription", "Electron Microscopy Workbench"),
                            StringStruct("FileVersion", version),
                            StringStruct("ProductVersion", version),
                            StringStruct("ProductName", "Electron Microscopy Workbench"),
                            StringStruct(
                                "LegalCopyright",
                                "Workbench source: MIT. This bundle contains abTEM and is distributed under GPL-3.0-or-later.",
                            ),
                            StringStruct("OriginalFilename", "ElectronMicroscopyWorkbench.exe"),
                        ],
                    )
                ]
            ),
            VarFileInfo([VarStruct("Translation", [1033, 1200])]),
        ],
    )

datas, binaries, hiddenimports = [], [], []


# The engines import modules and read parameter tables dynamically, so they are
# collected whole, without their test suites.
def without_tests(name):
    return not {"test", "tests"} & set(name.split("."))


for package in ("ase", "abtem", "dask", "distributed", "zarr", "numba", "llvmlite", "pyfftw", "rsciio", "h5py"):
    data, binary, hidden = collect_all(
        package, filter_submodules=without_tests, exclude_datas=["**/test/**", "**/tests/**"]
    )
    datas += data
    binaries += binary
    hiddenimports += hidden
# Package metadata supplies the version numbers recorded in every result, and
# the licence texts of everything in the bundle.
for distribution in ("abtem-ase-tem-tool", "PySide6", "vispy", "rosettasciio", "h5py"):
    datas += copy_metadata(distribution, recursive=True)
# The workbench itself: lazily imported modules, icon and other resources.
hiddenimports += collect_submodules("abtem_ase_workbench")
datas += collect_data_files("abtem_ase_workbench")
datas += [(str(root / "LICENSE"), ".")]
# VisPy chooses its backend by name and reads shaders and fonts from files.
datas += collect_data_files("vispy")
hiddenimports += [
    "vispy.app.backends._pyside6",
    "vispy.glsl",
    "PySide6.QtCore",
    "PySide6.QtGui",
    "PySide6.QtWidgets",
    "PySide6.QtOpenGL",
    "PySide6.QtOpenGLWidgets",
]
# Scripts (--script) may import any part of Python's standard library, not only what the workbench uses.
hiddenimports += sorted(
    name
    for name in sys.stdlib_module_names
    if not name.startswith("_")
    and name not in {"antigravity", "this", "idlelib", "turtledemo", "ensurepip", "lib2to3", "venv"}
)
# The legacy ASE plugin (--ase-workbench) needs Tk. Pillow loads its part by name.
hiddenimports += ["matplotlib.backends.backend_pdf", "matplotlib.backends.backend_svg"]  # figures for print
hiddenimports += ["tkinter", "tkinter.ttk", "matplotlib.backends.backend_tkagg", "PIL.ImageTk", "PIL._tkinter_finder"]

a = Analysis(
    [str(root / "windows_app.py")],
    pathex=[str(root)],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={"matplotlib": {"backends": ["TkAgg", "Agg", "Pdf", "Svg"]}},
    runtime_hooks=[],
    # One Qt binding only, and none of the parts of Qt we never use.
    excludes=[
        "PyQt5",
        "PyQt6",
        "PySide2",
        "pytest",
        "pytestqt",
        "pytest_cov",
        "coverage",
        "hypothesis",
        "PySide6.QtWebEngineCore",
        "PySide6.QtWebEngineWidgets",
        "PySide6.QtWebEngineQuick",
        "PySide6.QtQml",
        "PySide6.QtQuick",
        "PySide6.QtQuick3D",
        "PySide6.QtMultimedia",
        "PySide6.Qt3DCore",
        "PySide6.QtCharts",
        "PySide6.QtDataVisualization",
    ],
    noarchive=False,
)
pyz = PYZ(a.pure)
exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="ElectronMicroscopyWorkbench",
    console=False,
    debug=False,
    strip=False,
    upx=False,
    disable_windowed_traceback=True,
    version=info,
    icon=str(icon),
)
coll = COLLECT(exe, a.binaries, a.datas, strip=False, upx=False, name="ElectronMicroscopyWorkbench")
