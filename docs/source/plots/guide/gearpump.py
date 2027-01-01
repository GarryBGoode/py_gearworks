"""Shapes that the gear pump example makes from the gears."""

import runpy
import sys
from pathlib import Path
from unittest import mock

import gear_plot
import matplotlib.pyplot as plt
import numpy as np
from gear_plot import COLORS, INK, frame, outline

# the docs build runs this without a __file__
EXAMPLES = Path(gear_plot.__file__).resolve().parents[4] / "examples"
RED = "#c22f2f"
GREEN = "#3f9a5f"
VIOLET = "#7d6bc4"

# The example shows the pump in ocp_vscode, which the docs build doesn't install
sys.modules["ocp_vscode"] = mock.MagicMock()
with mock.patch("py_gearworks.output.animation.animate_gears"):
    pump = runpy.run_path(str(EXAMPLES / "build123d_crescent_gearpump.py"))


def fill(ax, sketch, **style):
    """Fill the faces of a build123d sketch."""
    for face in sketch.faces():
        edges = face.outer_wire().order_edges()
        points = [edge @ t for edge in edges for t in np.linspace(0, 1, 60)]
        ax.fill([p.X for p in points], [p.Y for p in points], **style)
        style.pop("label", None)


def draw(ax):
    """Draw the gears and everything that is made from them."""
    fill(ax, pump["pockets"], color=GREEN, alpha=0.3, lw=0, label="inlet and outlet")
    fill(ax, pump["crescent"], color=VIOLET, alpha=0.6, lw=0, label="crescent")
    for gear, color in zip((pump["pinion"], pump["ring"]), COLORS, strict=True):
        ax.plot(*outline(gear).T, color=color, lw=1.2)
        tip = gear.circles(0).tip(np.linspace(0, 1, 300))
        ax.plot(tip[:, 0], tip[:, 1], "--", color=color, lw=0.8)
    for y in (-pump["land_width"] / 2, pump["land_width"] / 2):
        ax.plot([pump["center_distance"], 24], [y, y], color=INK, lw=0.8)
    # the sides of the teeth that touch when the pinion drives
    path = pump["pair"].contact.path(0)[1](np.array([0.0, 1.0]))
    ax.plot(path[:, 0], path[:, 1], color=RED, lw=2.5, label="path of contact")
    points = pump["pair"].contact.points(0).secondary
    ax.plot(points[:, 0], points[:, 1], "o", color=INK, ms=6, zorder=3, label="contact point")


fig, axes = plt.subplots(1, 2, figsize=(10, 5.6))
for ax in axes:
    draw(ax)
frame(axes[0], "Crescent, inlet and outlet", (-26, 26), (-26, 26))
frame(axes[1], "The land between them", (13.5, 25.5), (-6, 6))
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncols=4, frameon=False)
fig.tight_layout(rect=(0, 0.06, 1, 1))
