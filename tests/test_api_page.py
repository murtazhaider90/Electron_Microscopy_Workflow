"""docs/API.md lists every public name, and its examples run."""

import inspect
import re
from pathlib import Path

import pytest

from abtem_ase_workbench import backend, core, scripting
from abtem_ase_workbench.core import api

PAGE = (Path(__file__).parents[1] / "docs" / "API.md").read_text(encoding="utf-8")
EXAMPLES = re.findall(r"```python\n(.*?)```", PAGE, re.S)
PUBLIC = {
    "core": core.__all__,
    "core.api": api.__all__,
    "backend": backend.__all__,
    "scripting": [
        name
        for name, value in vars(scripting).items()
        if getattr(value, "__module__", "") == scripting.__name__ and name[0] != "_"
    ],
}


@pytest.mark.parametrize("module, example", list(zip(PUBLIC, EXAMPLES, strict=True)))
def test_every_public_name_is_listed_and_used(module, example):
    section = next(part for part in PAGE.split("\n## ") if example in part)
    listed = set(re.findall(r"`(\w+)`", " ".join(re.findall(r"^\| (`.*?) \|", section, re.M))))
    assert listed == set(PUBLIC[module])
    assert not [name for name in listed if len(re.findall(rf"\b{name}\b", example)) < 2]  # imported and used


@pytest.mark.parametrize("module", [core, api, backend, scripting])
def test_public_functions_are_documented(module):
    names = getattr(module, "__all__", None) or PUBLIC["scripting"]
    objects = {name: getattr(module, name) for name in names}
    assert not [name for name, value in objects.items() if inspect.isroutine(value) and not value.__doc__]


@pytest.mark.slow
def test_the_examples_run(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    names = {"__name__": "example"}
    for example in EXAMPLES:
        exec(compile(example, "docs/API.md", "exec"), names)
    assert {path.name for path in tmp_path.iterdir()} >= {"silicon.png", "from_file.png", "from_file.json", "output"}
