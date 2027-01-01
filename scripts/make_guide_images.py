"""Draw the 3D images of the guide: what the scripts in examples/guide/ show().

The scripts run with `show` of ocp_vscode replaced, so the images always have the parts
of the example. They are written to docs/source/assets/guide/<script name>.svg. Without
names, only the images that a page of the guide uses are drawn.

Usage: python scripts/make_guide_images.py [name ...], e.g. 02_first_pair
"""

import argparse
import contextlib
import runpy
import tempfile
from pathlib import Path

import ocp_vscode
from build123d import Compound, ExportSVG

REPO_ROOT = Path(__file__).resolve().parent.parent
EXAMPLES = REPO_ROOT / "examples" / "guide"
PAGES = REPO_ROOT / "docs" / "source" / "guide"
IMAGES = REPO_ROOT / "docs" / "source" / "assets" / "guide"
SIZE = 150  # largest dimension of the drawing
VIEW = (0, -40, 70)  # direction to look from


def shown_parts(script: Path) -> list:
    """Run an example and return what it passes to show()."""
    shown = []
    original = ocp_vscode.show
    ocp_vscode.show = lambda *parts, **options: shown.extend(parts)
    try:
        # some examples export files to the current folder
        with tempfile.TemporaryDirectory() as folder, contextlib.chdir(folder):
            runpy.run_path(str(script), run_name="__main__")
    finally:
        ocp_vscode.show = original
    return shown


def write_svg(parts: list, path: Path) -> None:
    """Draw the visible edges of the parts."""
    box = Compound(parts).bounding_box()
    center = box.center()
    # from far away, so that the perspective of the viewpoint doesn't matter
    visible, _ = Compound(parts).drawing_view(
        tuple(c + 100 * v for c, v in zip(center, VIEW, strict=True)),
        look_at=center,
    )
    size = max(*Compound(children=visible).bounding_box().size)
    exporter = ExportSVG(scale=SIZE / size)
    exporter.add_layer("Visible")
    exporter.add_shape(visible, layer="Visible")
    exporter.write(str(path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*", help="scripts, without .py")
    names = parser.parse_args().names
    IMAGES.mkdir(parents=True, exist_ok=True)
    pages = "".join(page.read_text(encoding="utf-8") for page in PAGES.glob("*.rst"))
    for script in sorted(EXAMPLES.glob("*.py")):
        if script.stem in names or (not names and f"{script.stem}.svg" in pages):
            write_svg(shown_parts(script), IMAGES / f"{script.stem}.svg")
