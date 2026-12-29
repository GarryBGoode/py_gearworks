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

import tomllib
from pathlib import Path


def test_valid_apache_classifier():
    pyproject_path = Path(__file__).resolve().parents[1] / "pyproject.toml"
    pyproject = tomllib.loads(pyproject_path.read_text(encoding="utf-8"))
    classifiers = pyproject["project"]["classifiers"]

    assert "License :: OSI Approved :: Apache Software License" in classifiers
    assert "License :: OSI Approved :: Apache-2.0" not in classifiers


def test_subpackages_are_packaged():
    """The wheel gets every package under src. An explicit list misses new ones, and an
    editable install hides that."""
    root = Path(__file__).resolve().parents[1]
    pyproject = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))
    assert pyproject["tool"]["setuptools"]["packages"] == {"find": {"where": ["src"]}}

    package = root / "src" / "py_gearworks"
    folders = {file.parent for file in package.rglob("*.py")}
    assert len(folders) > 1
    assert [f for f in folders if not (f / "__init__.py").exists()] == []
