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

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
import os
import glob
import runpy
import inspect

import pytest


def _example_functions():
    """Return all functions defined in examples/examples.py."""
    examples_dir = os.path.join(os.path.dirname(__file__), "..", "examples")
    sys.path.append(examples_dir)

    import examples

    return [
        func
        for name, func in inspect.getmembers(examples, inspect.isfunction)
        if func.__module__ == "examples"
    ]


@pytest.mark.parametrize("func", _example_functions(), ids=lambda f: f.__name__)
def test_example(func):
    """Test each example in the examples.py file. Can't make a passing assertion,
    except that there should not be any errors when running the example."""
    try:
        func()
    finally:
        plt.close("all")

# cut_sim.py still imports from the old engine, until its rework
SKIPPED_SCRIPTS = ("examples.py", "cut_sim.py")


def _example_scripts():
    """Return all standalone example scripts. Not examples.py, which is exercised by
    test_example above, nor cut_sim.py."""
    examples_dir = os.path.join(os.path.dirname(__file__), "..", "examples")
    scripts = sorted(
        glob.glob(os.path.join(examples_dir, "*.py"))
        + glob.glob(os.path.join(examples_dir, "guide", "*.py"))
        + glob.glob(os.path.join(examples_dir, "quick_reference", "*.py"))
    )
    return [s for s in scripts if os.path.basename(s) not in SKIPPED_SCRIPTS]


@pytest.mark.parametrize(
    "script", _example_scripts(), ids=lambda s: os.path.basename(s)
)
def test_example_2(script):
    """Every script under examples/ (but SKIPPED_SCRIPTS) must run without error."""
    cwd = os.getcwd()
    try:
        os.chdir(os.path.dirname(script))
        runpy.run_path(script, run_name="__main__")
    finally:
        os.chdir(cwd)
        plt.close("all")



if __name__ == "__main__":
    for func in _example_functions():
        print(f"Running {func.__name__}...")
        test_example(func)
