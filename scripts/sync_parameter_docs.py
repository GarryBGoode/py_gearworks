# Copyright 2026 Gergely Bencsik
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#     http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Write the `Parameters` sections of the pairs and planetary sets.

The inputs are described once, under the fields of the targets classes. Those are spread
over several base classes, so this script collects them into the docstrings of

- the pair or set, in full: what you see after jumping to its definition,
- its targets class, the first sentence of each: IDEs show this one when hovering over
  a call of the pair.

Run with no arguments to rewrite the files in place, after changing a field or its
docstring. Run with --check to verify that they are up to date (tests/test_24 does the
same); the exit status is non-zero if they are not.
"""

import argparse
import ast
import inspect
import re
import sys
import textwrap
from dataclasses import fields, is_dataclass
from pathlib import Path

from py_gearworks import pairs

WIDTH = 88
INDENT = " " * 4
SECTION = re.compile(r"^ *(\w[\w ]*)\n *-{3,}$", re.MULTILINE)


def stages() -> list[type]:
    """Pairs and sets that can be made, not the base classes."""
    classes = (getattr(pairs, name) for name in pairs.__all__)
    return [
        cls
        for cls in classes
        if isinstance(cls, type)
        and issubclass(cls, pairs.GearStage)
        and "TARGETS" in vars(cls)
    ]


def own_fields(cls: type) -> dict[str, tuple[ast.AnnAssign, str]]:
    """Definition and docstring of the fields that the class itself defines."""
    body = ast.parse(textwrap.dedent(inspect.getsource(cls))).body[0].body
    return {
        node.target.id: (node, inspect.cleandoc(after.value.value))
        for node, after in zip(body, body[1:], strict=False)
        if isinstance(node, ast.AnnAssign)
        and isinstance(after, ast.Expr)
        and isinstance(after.value, ast.Constant)
    }


def type_text(node: ast.expr) -> str:
    """Type annotation in numpydoc style."""
    if isinstance(node, ast.BinOp):
        return f"{type_text(node.left)} or {type_text(node.right)}"
    if isinstance(node, ast.Subscript):
        if ast.unparse(node.value) == "PerGear":
            return f"{type_text(node.slice)}, or one for each gear"
        if ast.unparse(node.value) == "Literal":
            return "{" + ", ".join(f'"{e.value}"' for e in node.slice.elts) + "}"
    return ast.unparse(node)


def default_text(node: ast.expr | None, value) -> str:
    """Default of a field as text, "" without one. `value` is what it evaluates to."""
    if node is None or ast.unparse(node) == "PerGear()":
        return ""
    if isinstance(node, ast.Call) and ast.unparse(node.func) == "PerGear":
        node = node.args[0]
    elif isinstance(node, ast.Call) and ast.unparse(node.func) == "field":
        # field(default_factory=RIGHT.copy)
        factory = next(k.value for k in node.keywords if k.arg == "default_factory")
        node = factory.value if isinstance(factory, ast.Attribute) else factory
    elif isinstance(node, ast.Name):
        return f", default {value!r}"
    return ", default " + ast.unparse(node).replace("'", '"')


def parameters_section(targets: type, full: bool) -> str:
    """Section with all inputs, in the order of the signature, not indented."""
    lines = ["Parameters", "----------"]
    for f in fields(targets):
        node, doc = next(
            own[f.name]
            for own in (own_fields(c) for c in targets.__mro__ if is_dataclass(c))
            if f.name in own
        )
        default = default_text(node.value, f.default)
        lines.append(f"{f.name} : {type_text(node.annotation)}{default}")
        paragraphs = doc.split("\n\n")
        for i, paragraph in enumerate(paragraphs if full else paragraphs[:1]):
            # no empty line after the first sentence, to keep it compact
            lines += [""] if i > 1 else []
            for item in re.split(r"\n(?=- )", paragraph):
                lines += textwrap.wrap(
                    " ".join(item.split()),
                    WIDTH - len(INDENT),
                    initial_indent=INDENT,
                    subsequent_indent=INDENT + "  " * item.startswith("- "),
                    break_on_hyphens=False,
                )
    return "\n".join(lines)


def with_section(docstring: str, section: str) -> str:
    """Source of a class docstring with its Parameters section added or replaced."""
    section = textwrap.indent(section, INDENT) + "\n"
    headers = list(SECTION.finditer(docstring))
    for i, header in enumerate(headers):
        if header[1] == "Parameters":
            following = headers[i + 1 :]
            break
    else:
        header, following = None, headers
    end = following[0].start() if following else docstring.rindex('"""')
    start = header.start() if header else end
    head = docstring[:start].rstrip() + "\n\n"
    tail = docstring[end:]
    if following:
        return head + section + "\n" + tail
    return head + section + INDENT + tail.lstrip()


def updated_files() -> dict[Path, tuple[str, str]]:
    """Text of the files with pairs and sets, as it is and as it should be."""
    sections: dict[Path, dict[str, str]] = {}
    for stage in stages():
        for cls, full in ((stage, True), (stage.TARGETS, False)):
            path = Path(inspect.getsourcefile(cls))
            sections.setdefault(path, {})[cls.__name__] = parameters_section(
                stage.TARGETS, full
            )
    result = {}
    for path, by_class in sections.items():
        old = path.read_text(encoding="utf-8")
        lines = old.splitlines(keepends=True)
        # from the bottom, so the line numbers stay valid
        for node in reversed(ast.parse(old).body):
            if isinstance(node, ast.ClassDef) and node.name in by_class:
                doc = node.body[0]
                where = slice(doc.lineno - 1, doc.end_lineno)
                new = with_section("".join(lines[where]), by_class[node.name])
                lines[where] = [new]
        result[path] = old, "".join(lines)
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="verify that the docstrings are up to date instead of rewriting them",
    )
    args = parser.parse_args()

    outdated = {p: new for p, (old, new) in updated_files().items() if old != new}
    if args.check and outdated:
        print(
            f"Parameters sections are out of date in {', '.join(map(str, outdated))}. "
            "Run `python scripts/sync_parameter_docs.py` to fix.",
            file=sys.stderr,
        )
        return 1
    for path, new in outdated.items():
        newline = "\r\n" if b"\r\n" in path.read_bytes() else "\n"
        path.write_text(new, encoding="utf-8", newline=newline)
        print(f"{path} updated.")
    if not outdated:
        print("Parameters sections are up to date.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
