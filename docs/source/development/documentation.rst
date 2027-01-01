Documentation
=================

Py_gearworks documentation uses Sphinx and the Read the Docs theme.

Building the documentation
--------------------------

Run the following commands from the repository root. A virtual environment is
recommended:

.. code-block:: powershell

	python -m venv venv
	.\venv\Scripts\Activate.ps1
	python -m pip install --upgrade pip
	python -m pip install -e ".[docs]"

Build the HTML documentation from the ``docs`` directory:

.. code-block:: powershell

	cd docs
	.\make.bat html

On Linux and macOS, activate the environment with
``source venv/bin/activate`` and run ``make html`` instead.

The generated site is written to ``docs/build/html/index.html``. Open that
file in a browser to review the result.

Math and plots
--------------

Formulas use the ``.. math::`` directive and are rendered by MathJax. Figures in
``curves.rst`` come from scripts under ``docs/source/plots/`` and are drawn at build
time by matplotlib's ``.. plot::`` directive, so they always show the current code.
Each script also runs on its own (``python docs/source/plots/curves/involute.py``).
Closed forms written on the curve page are checked by tests in
``tests/test_01_curve.py`` (``test_involute_doc_formulas``). Change the page and the
test together.

Cleaning a build
----------------

Remove generated documentation before a fresh build with:

.. code-block:: powershell

	cd docs
	.\make.bat clean
	.\make.bat html

Generating API documentation
----------------------------

This command scans the source code and generates API documentation in the ``docs/source/gendocs`` directory. The generated files are included in the Sphinx build.

.. code-block:: powershell

    cd docs
    python -m sphinx.ext.apidoc -f -e -T --remove-old -o source/gendocs ../src/py_gearworks

Run it after adding, renaming or removing a module. ``--remove-old`` deletes the pages of
modules that are gone. Changed docstrings only need a new build.

Guide
-----

The pages under ``docs/source/guide/`` include the scripts in ``examples/guide/``, which
``tests/test_02_misc_doc.py`` runs. The printed output on the pages is copied by hand.

The readers may be mechanical engineers rather than programmers. So the scripts spell out
every gear, with only the parameters that matter for the lesson. Loops and unpacked
dictionaries are for examples about iterating over designs.

Profile figures are drawn at build time from ``docs/source/plots/guide/``. The 3D images
are what the scripts ``show()``, they are committed and made with:

.. code-block:: powershell

    python scripts/make_guide_images.py

It also draws the gear pump of the build123d examples.

Quick reference
---------------

``docs/source/quick_reference.rst`` has one minimal script for each type of gear, from
``examples/quick_reference/``. They are tested and drawn the same way. Explanations belong
in the guide.
