"""Inputs of presets, pairs and planetary sets are documented where IDEs find them.

On hover, an IDE shows the docstring under a dataclass field. For a preset, which has an
`__init__`, it shows the docstring of the class.
"""

import ast
import inspect
import re
import textwrap
from dataclasses import fields, is_dataclass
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


def test_backlash_types():
    assert set(get_args(pairs.BacklashType)) == set(InvoluteBacklash.TYPES)
