"""Inputs of presets, pairs and planetary sets are documented where IDEs find them.

On hover, an IDE shows the docstring under a dataclass field. For a preset, which has an
`__init__`, it shows the docstring of the class.
"""

import ast
import inspect
import re
import runpy
import textwrap
from dataclasses import fields, is_dataclass
from pathlib import Path
from typing import get_args

import pytest

from py_gearworks import pairs, presets
from py_gearworks.mesh.backlash import InvoluteBacklash

PRESETS = [
    cls
    for cls in (getattr(presets, name) for name in presets.__all__)
    if issubclass(cls, presets.PresetGear) and cls is not presets.PresetGear
]
PARAMETER_CLASSES = [
    cls
    for module in (presets, pairs)
    for cls in (getattr(module, name) for name in module.__all__)
    # gears are dataclasses too, but made from the parameters above
    if is_dataclass(cls) and not issubclass(cls, presets.PresetGear)
]


def field_docs(cls) -> dict[str, str]:
    """Docstrings under the fields that the class itself defines, "" without one."""
    body = ast.parse(textwrap.dedent(inspect.getsource(cls))).body[0].body
    docs = {}
    for node, after in zip(body, [*body[1:], None], strict=True):
        if isinstance(node, ast.AnnAssign):
            found = isinstance(after, ast.Expr) and isinstance(
                after.value, ast.Constant
            )
            docs[node.target.id] = after.value.value if found else ""
    return docs


@pytest.mark.parametrize("cls", PRESETS, ids=lambda cls: cls.__name__)
def test_preset_parameters(cls):
    section = inspect.getdoc(cls).split("Parameters\n----------\n")[1]
    section = section.split("\n\n")[0]
    documented = re.findall(r"^(\w+) : .+\n    \S", section, re.MULTILINE)
    assert documented == list(inspect.signature(cls).parameters)


@pytest.mark.parametrize("cls", PARAMETER_CLASSES, ids=lambda cls: cls.__name__)
def test_fields(cls):
    for f in fields(cls):
        # the definition an IDE goes to
        docs = next(
            docs
            for docs in (field_docs(c) for c in cls.__mro__ if is_dataclass(c))
            if f.name in docs
        )
        assert docs[f.name].strip(), f"{cls.__name__}.{f.name} has no docstring"


UNIT = re.compile(
    r"\bmm\b|module coefficient|radians|tooth pitches|no unit|-1 to 1|0 to 1",
    re.IGNORECASE,
)


@pytest.mark.parametrize("cls", PRESETS, ids=lambda cls: cls.__name__)
def test_preset_units(cls):
    """Every number says what it is measured in, CODING_CONVENTIONS 5.4."""
    section = inspect.getdoc(cls).split("Parameters\n----------\n")[1]
    section = section.split("\n\n")[0]
    for name, doc in re.findall(r"^(\w+) : float.*\n((?: .+\n?)+)", section, re.M):
        assert UNIT.search(" ".join(doc.split())), f"{cls.__name__}.{name}: no unit"


@pytest.mark.parametrize("cls", PARAMETER_CLASSES, ids=lambda cls: cls.__name__)
def test_field_units(cls):
    """The targets have it in the first sentence, which is shown on hover."""
    first_only = issubclass(cls, pairs.GearParameters)
    for c in cls.__mro__:
        if not is_dataclass(c):
            continue
        for name, doc in field_docs(c).items():
            if "float" not in str(c.__annotations__[name]):
                continue
            text = doc.split("\n\n")[0] if first_only else doc
            assert UNIT.search(" ".join(text.split())), f"{c.__name__}.{name}: no unit"


def test_backlash_types():
    types = get_args(pairs.BacklashType)
    assert set(types) == set(InvoluteBacklash.TYPES)
    # the docstring explains all of them
    doc = field_docs(pairs.GearParameters)["backlash_type"]
    assert re.findall(r'^ *- "(\w+)":', doc, re.M) == list(types)


def test_parameters_sections_are_in_sync():
    """The pairs list the docstrings of the fields, see scripts/sync_parameter_docs."""
    script = Path(__file__).parents[1] / "scripts" / "sync_parameter_docs.py"
    updated_files = runpy.run_path(str(script))["updated_files"]
    for path, (text, updated) in updated_files().items():
        assert text == updated, (
            f"{path.name} is out of date, run `python scripts/sync_parameter_docs.py`"
        )
