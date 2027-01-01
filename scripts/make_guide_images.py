"""Draw the 3D images of the guide and the quick reference: what their scripts show().

The scripts run with `show` of ocp_vscode replaced, so the images always have the parts
of the example. Those of examples/guide/ are written to
docs/source/assets/guide/<script name>.svg, those of examples/quick_reference/ to
docs/source/assets/quick_reference/. Without names, only the images that a page of the
docs uses are drawn.

The gear pump of examples/build123d_crescent_gearpump.py is drawn open, to
docs/source/assets/gearpump.svg.

Usage: python scripts/make_guide_images.py [name ...], e.g. 02_first_pair or gearpump
"""

import argparse
import contextlib
import runpy
import tempfile
from pathlib import Path
from unittest import mock

from build123d import Axis, Compound, ExportSVG, Pos

REPO_ROOT = Path(__file__).resolve().parent.parent
EXAMPLES = REPO_ROOT / "examples"
DOCS = REPO_ROOT / "docs" / "source"
FOLDERS = ("guide", "quick_reference")  # of the scripts, and of their images
SIZE = 150  # largest dimension of the drawing
VIEW = (0, -40, 70)  # direction to look from


def shown_parts(script: Path) -> list:
    """Run an example and return what it passes to show()."""
    shown = []
    with (
        mock.patch("ocp_vscode.show", lambda *parts, **options: shown.extend(parts)),
        mock.patch("py_gearworks.output.animation.animate_gears"),
        # some examples export files to the current folder
        tempfile.TemporaryDirectory() as folder,
        contextlib.chdir(folder),
    ):
        runpy.run_path(str(script), run_name="__main__")
    return shown


def open_gear_pump() -> list:
    """Parts of the gear pump example, with the cover turned over next to the body."""
    shown = shown_parts(EXAMPLES / "build123d_crescent_gearpump.py")
    parts = {part.label: part for part in shown}
    body, cover = parts["body"], parts["cover"]
    size = body.bounding_box().size.X
    cover = cover.rotate(Axis.Y, 180)
    top = body.bounding_box().max.Z
    cover = Pos(1.1 * size, 0, top - cover.bounding_box().max.Z) * cover
    return [parts["gear1"], parts["gear2"], parts["crescent"], body, cover]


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
    pages = [*DOCS.glob("*.rst"), *(DOCS / "guide").glob("*.rst")]
    text = "".join(page.read_text(encoding="utf-8") for page in pages)
    if "gearpump" in names or not names:
        write_svg(open_gear_pump(), DOCS / "assets" / "gearpump.svg")
    for folder in FOLDERS:
        images = DOCS / "assets" / folder
        images.mkdir(parents=True, exist_ok=True)
        for script in sorted((EXAMPLES / folder).glob("*.py")):
            used = f"{folder}/{script.stem}.svg" in text
            if script.stem in names or (not names and used):
                write_svg(shown_parts(script), images / f"{script.stem}.svg")
