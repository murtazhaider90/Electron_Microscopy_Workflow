"""Which part of the program may import which. docs/ARCHITECTURE.md explains the layers.

The source is read, not imported, so imports inside functions count too.
"""

import ast
import subprocess
import sys
from graphlib import TopologicalSorter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = "abtem_ase_workbench"

# Layers from the bottom up. A part may import its own layer and those below it.
LAYERS = [
    {"runtime"},  # emworkbench/runtime.py: user folders, log, how to start a child process
    {"cells", "orientation", "occupancy", "placement", "preparation", "imaging", "pictures", "backend", "presets"},
    {"core"},
    {"application", "particle", "specimen", "database_2d", "export", "validators"},
    {"scripting"},
    {"gui_qt", "gui", "gui_database", "widgets", "launcher"},
    {"desktop"},  # the rest of emworkbench, and python -m abtem_ase_workbench.gui_qt
]
WINDOWS = {"PySide6", "vispy", "tkinter", "OpenGL"}
NEEDS_ABTEM = {f"{PACKAGE}.placement"}  # extends a class of abTEM; loaded with the first simulation that uses it
WITHOUT_WINDOW = {part for layer in LAYERS[:5] for part in layer} - {"specimen", "runtime"}
# (module, what it imports): the one import that goes up. The window asks how this
# program starts itself; child_command belongs in emworkbench/runtime.py.
EXCEPTIONS = {(f"{PACKAGE}.gui_qt.main_window", "emworkbench.desktop")}


def modules():
    """``{dotted name: path}`` of the package and of the program around it."""
    found = {}
    for folder in (PACKAGE, "emworkbench"):
        for path in (ROOT / folder).rglob("*.py"):
            parts = path.relative_to(ROOT).with_suffix("").parts
            found[".".join(parts[:-1] if parts[-1] == "__init__" else parts)] = path
    return found


MODULES = modules()


def imports(name, inside_functions=True):
    """Absolute names that a module imports. Of ``from x import y``, both ``x`` and ``x.y``."""
    tree = ast.parse(MODULES[name].read_text(encoding="utf-8"))
    nodes = ast.walk(tree) if inside_functions else tree.body
    package = name if MODULES[name].name == "__init__.py" else name.rpartition(".")[0]
    for node in nodes:
        if isinstance(node, ast.Import):
            yield from (alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            base = node.module or ""
            if node.level:
                parents = package.split(".")[: len(package.split(".")) - node.level + 1]
                base = ".".join([*parents, base] if base else parents)
            if base != PACKAGE:  # "from . import x" needs x, not the package's own list of names
                yield base
            yield from (f"{base}.{alias.name}" for alias in node.names)


def inside(name, inside_functions=True):
    """What a module imports from this program, without the exceptions."""
    found = {other for other in imports(name, inside_functions) if other in MODULES and other != name}
    return {other for other in found if (name, other) not in EXCEPTIONS}


def part(name):
    if name == "emworkbench.runtime":
        return "runtime"
    if name.startswith("emworkbench") or name == f"{PACKAGE}.gui_qt.__main__":
        return "desktop"
    return name.split(".")[1] if "." in name else name


def test_every_module_belongs_to_a_layer():
    assert {part(name) for name in MODULES} - {PACKAGE} == set().union(*LAYERS)


@pytest.mark.parametrize("name", sorted(set(MODULES) - {PACKAGE}))
def test_modules_import_only_their_own_layer_and_those_below(name):
    height = {item: number for number, layer in enumerate(LAYERS) for item in layer}
    used = {part(other) for other in inside(name)} - {PACKAGE}
    assert not [other for other in used if height[other] > height[part(name)]]


def test_exceptions_are_still_needed():
    assert all(other in set(imports(name)) for name, other in EXCEPTIONS)


def test_there_are_no_import_cycles():
    """Neither between modules when they load, nor between the parts at any time."""
    TopologicalSorter({name: inside(name, False) for name in MODULES}).prepare()
    parts = {}
    for name in MODULES:
        if name != PACKAGE:
            used = {part(other) for other in inside(name)}
            parts.setdefault(part(name), set()).update(used - {part(name), PACKAGE})
    TopologicalSorter(parts).prepare()


@pytest.mark.parametrize("name", sorted(name for name in MODULES if part(name) in WITHOUT_WINDOW))
def test_science_and_services_name_no_window_toolkit(name):
    used = set(imports(name))
    assert not {other.split(".")[0] for other in used} & WINDOWS
    assert not any(other.startswith("ase.gui") for other in used)


def test_loading_everything_without_a_window_loads_no_toolkit_and_not_abtem():
    """The same for what those modules load in turn. abTEM waits for the first simulation."""
    names = sorted(name for name in MODULES if part(name) in WITHOUT_WINDOW and name not in NEEDS_ABTEM)
    code = (
        f"import importlib, sys\nfor name in {names!r}: importlib.import_module(name)\n"
        f"bad = {{m.split('.')[0] for m in sys.modules}} & {WINDOWS | {'abtem'}!r}\n"
        "assert not bad and 'ase.gui' not in sys.modules, bad"
    )
    subprocess.run([sys.executable, "-c", code], check=True, cwd=ROOT)
