# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------
import os
import sys
from importlib.metadata import PackageNotFoundError, version as _get_version

sys.path.insert(0, os.path.abspath("../../src"))
sys.path.insert(0, os.path.abspath("../../src/py_gearworks"))


# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = "py_gearworks"
copyright = "2026, Gergely Bencsik"
author = "Gergely Bencsik"

try:
    # Full version string, e.g. "0.1.0" or "0.1.1.dev3+g1a2b3c4"
    release = _get_version("py_gearworks")
except PackageNotFoundError:
    release = "0.0.0"
# Short X.Y version
version = ".".join(release.split(".")[:2])

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.intersphinx",
    "sphinx.ext.mathjax",
    "sphinx.ext.doctest",
    "sphinx.ext.viewcode",
    "sphinx.ext.napoleon",
    "matplotlib.sphinxext.plot_directive",
]

# Plot directive: figures are rendered from scripts under plots/ at build time.
plot_formats = [("svg", 100)]
plot_html_show_formats = False
plot_html_show_source_link = False
plot_rcparams = {"savefig.bbox": "tight"}

# Example intersphinx mapping
intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    # other mappings
}

templates_path = ["_templates"]
exclude_patterns = []


autodoc_default_options = {
    "members": True,
    "undoc-members": False,
    "show-inheritance": True,
    "inherited-members": True,
    "exclude-members": "__weakref__",
    # packages re-export with __all__: document everything only where it is defined
    "ignore-module-all": True,
}

autodoc_member_order = "bysource"
autodoc_typehints = "description"


# Napoleon settings
napoleon_google_docstring = False
napoleon_numpy_docstring = True
# attributes as fields of the class: autodoc documents them on their own already
napoleon_use_ivar = True

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]

html_theme_options = {
    "navigation_depth": 6,
}
