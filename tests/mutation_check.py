"""Do the tests notice small mistakes in the mathematics that decides orientation, box, defocus and limits?

    python tests/mutation_check.py                 # every group; about half an hour on two cores
    python tests/mutation_check.py cells -v        # one group, and list each mutant

Each mutant is one changed operator or number in one function, made in memory: the
files are not touched. It runs in a forked process, so this needs Linux or macOS. A
mutant is killed if a test fails (or runs into the time limit). Survivors are listed.
A survivor is either a gap in the tests or a change without an effect ("equivalent");
EQUIVALENT below holds those that were judged, with the reason.
"""

import argparse
import ast
import contextlib
import copy
import importlib
import inspect
import os
import signal
import sys
import time
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TESTS = ROOT / "tests"
PACKAGE = "abtem_ase_workbench"

# group: (tests, {module: functions}). The tests that decide most come first.
GROUPS = {
    "orientation": (
        ["test_critical_math.py", "test_orientation.py", "test_scientific_geometry.py", "test_rotation_policy.py"],
        {
            "orientation": [
                "_norm",
                "set_view_axes",
                "zone_axis_direction",
                "plane_normal_direction",
                "_reduced_triples",
                "nearest_zone_axis",
                "validated_view_axes",
                "resolve_rotate_cell",
                "apply_view_rotation",
                "apply_xyz_rotation",
            ],
            "pictures": ["abtem_array_to_ase_screen"],
        },
    ),
    "cells": (
        ["test_critical_math.py", "test_scientific_geometry.py", "test_scientific_resolution.py"],
        {
            "cells": [
                "check_finite_box",
                "check_slab",
                "rectangular_supercell",
                "exact_supercell",
                "rectangular_repeat",
            ]
        },
    ),
    "defocus": (
        ["test_critical_math.py", "test_core.py"],
        {
            "backend": ["_centre_to_plane", "simulate_tem_from_atoms"],
            "preparation": ["prepare_potential", "_planes_nearest", "thickness_planes"],
            "imaging": ["angular_spread_to_engine", "focal_distribution"],
        },
    ),
    "validation": (
        ["test_validation.py", "test_core.py"],
        {
            "core.validation": [
                "_within",
                "validate_request",
                "_check_atoms",
                "_check_boundaries",
                "_check_sheet",
                "_check_grid",
                "_check_dose_and_range",
                "_check_slices_and_potential",
                "_check_device_and_focus",
                "_check_vibration",
                "_check_thickness_series",
                "_check_probe",
                "_check_scan_area",
                "_check_scan_noise",
                "_check_prism",
                "_check_detectors",
            ],
            "core.models": ["is_number", "MicroscopeSettings.problems"],
        },
    ),
}

# Judged by hand: "function: old -> new" and why no result can change.
EQUIVALENT = {}

COMPARISONS = {
    ast.Lt: ast.LtE,
    ast.LtE: ast.Lt,
    ast.Gt: ast.GtE,
    ast.GtE: ast.Gt,
    ast.Eq: ast.NotEq,
    ast.NotEq: ast.Eq,
    ast.In: ast.NotIn,
    ast.NotIn: ast.In,
    ast.Is: ast.IsNot,
    ast.IsNot: ast.Is,
}
OPERATORS = {
    ast.Add: ast.Sub,
    ast.Sub: ast.Add,
    ast.Mult: ast.Div,
    ast.Div: ast.Mult,
    ast.Pow: ast.Mult,
    ast.FloorDiv: ast.Mult,
}


def changes(node):
    """Changed copies of one syntax node."""
    if isinstance(node, ast.Compare):
        for index, operator in enumerate(node.ops):
            new = copy.deepcopy(node)
            new.ops[index] = COMPARISONS[type(operator)]()
            yield new
    elif isinstance(node, ast.BinOp):
        new = copy.deepcopy(node)
        if type(node.op) in OPERATORS:
            new.op = OPERATORS[type(node.op)]()
            yield new
        elif isinstance(node.op, ast.MatMult):  # the wrong side: rows for columns
            new.left, new.right = new.right, new.left
            yield new
    elif isinstance(node, ast.BoolOp):
        new = copy.deepcopy(node)
        new.op = ast.Or() if isinstance(node.op, ast.And) else ast.And()
        yield new
    elif isinstance(node, ast.UnaryOp):
        yield copy.deepcopy(node.operand)
    elif isinstance(node, ast.Constant) and isinstance(node.value, bool):
        yield ast.Constant(not node.value)
    elif isinstance(node, ast.Constant) and isinstance(node.value, int):
        yield ast.Constant(node.value + 1)
    elif isinstance(node, ast.Constant) and isinstance(node.value, float):
        yield ast.Constant(node.value * 10 if node.value else 1.0)


def is_text(node):
    """Messages, annotations and documentation do not decide anything."""
    if isinstance(node, (ast.Raise, ast.JoinedStr, ast.arg)):
        return True
    return isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr in ("error", "warn")


def mutants(function):
    """``(line, description, changed copy of the function)`` for each possible change."""

    def places(node, path):
        for field, value in ast.iter_fields(node):
            if isinstance(node, ast.FunctionDef) and field in ("returns", "decorator_list"):
                continue
            for index, child in enumerate(value) if isinstance(value, list) else [(None, value)]:
                if isinstance(child, ast.AST) and not is_text(child):
                    here = [*path, (field, index)]
                    yield child, here
                    yield from places(child, here)

    for node, path in places(function, []):
        for new in changes(node):
            tree = copy.deepcopy(function)
            parent = tree
            for field, index in path[:-1]:
                parent = getattr(parent, field) if index is None else getattr(parent, field)[index]
            field, index = path[-1]
            if index is None:
                setattr(parent, field, new)
            else:
                getattr(parent, field)[index] = new
            yield node.lineno, f"{ast.unparse(node)} -> {ast.unparse(new)}", ast.fix_missing_locations(tree)


def find(tree, name):
    for piece in name.split("."):
        tree = next(n for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and n.name == piece)
    return tree


def compiled(tree, module):
    """Code object of the changed function, with the names of its module."""
    tree = copy.deepcopy(tree)
    tree.decorator_list = []
    space = dict(vars(module))
    exec(compile(ast.Module([tree], []), module.__file__, "exec"), space)
    return space[tree.name].__code__


def tests_fail(files, target, code, limit):
    """Run the tests in a copy of this process, in which ``target`` has other code."""
    child = os.fork()
    if not child:
        with open(os.devnull, "w") as quiet, contextlib.redirect_stdout(quiet), contextlib.redirect_stderr(quiet):
            target.__code__ = code
            signal.alarm(int(limit))
            result = pytest.main([*files, "-x", "-q", "--run-slow", "-p", "no:cacheprovider"])
        os._exit(int(result != 0))
    return os.waitpid(child, 0)[1] != 0


def check(group, verbose):
    names, modules = GROUPS[group]
    files = [str(TESTS / name) for name in names]
    started = time.monotonic()
    if tests_fail(files, check, check.__code__, 900):
        sys.exit(f"{group}: the tests fail without any change")
    limit = 10 * (time.monotonic() - started) + 10
    killed, equivalent, survivors = 0, 0, []
    for module_name, functions in modules.items():
        module = importlib.import_module(f"{PACKAGE}.{module_name}")
        tree = ast.parse(Path(module.__file__).read_text(encoding="utf-8"))
        for name in functions:
            target = module
            for piece in name.split("."):
                target = getattr(target, piece)
            target = inspect.unwrap(target)
            for line, text, changed in mutants(find(tree, name)):
                if f"{name}: {text}" in EQUIVALENT:
                    equivalent += 1
                    continue
                dead = tests_fail(files, target, compiled(changed, module), limit)
                killed += dead
                if not dead:
                    survivors.append(f"{module_name}.py:{line} {name}: {text}")
                if verbose or not dead:
                    print("killed  " if dead else "SURVIVED", f"{module_name}.py:{line} {name}: {text}", flush=True)
    total = killed + len(survivors)
    print(f"{group}: {killed} of {total} killed ({100 * killed / total:.0f} %), {equivalent} equivalent left out")
    return survivors


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("groups", nargs="*", help=f"any of {', '.join(GROUPS)}")
    parser.add_argument("-v", "--verbose", action="store_true")
    options = parser.parse_args()
    sys.path[:0] = [str(ROOT), str(TESTS)]
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    for name in ("scipy.optimize", "ase.build", "ase.cluster", "ase.io", "abtem", "matplotlib.image"):
        importlib.import_module(name)  # once here instead of in every copy
    survivors = [item for group in options.groups or GROUPS for item in check(group, options.verbose)]
    return int(bool(survivors))


if __name__ == "__main__":
    raise SystemExit(main())
