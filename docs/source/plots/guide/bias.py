"""Backlash and bias, with the normal backlash drawn where it is measured."""

import matplotlib.pyplot as plt
import numpy as np
from gear_plot import COLORS, INK, crossings, draw_gear, frame, outline

from py_gearworks import SpurGearPair

BACKLASH = 0.5  # mm, more than in the example to make it visible


def gap(pair, line):
    """End points of the gap at tooth 0 along a line of action, one on each gear."""
    start, end = line(0.0)[:2], line(1.0)[:2]
    direction = (end - start) / np.linalg.norm(end - start)
    on1, on2 = (crossings(outline(g), start, direction) for g in pair.gears())
    pairs = [
        (p, q)
        for p in on1
        for q in on2
        if np.linalg.norm(p - q) < 1.02 * BACKLASH and p[0] > 9
    ]
    return min(pairs, key=lambda ends: abs(ends[0][1]))


fig, axes = plt.subplots(1, 3, figsize=(10, 3.8))
for ax, bias in zip(axes, (-1, 0, 1), strict=True):
    pair = SpurGearPair(
        (12, 24),
        module=2,
        profile_shift=(0.4, 0),
        thinning=0,
        backlash=BACKLASH,
        backlash_type="normal",
        bias=bias,
    )
    for gear, color in zip(pair.gears(), COLORS, strict=True):
        draw_gear(ax, gear, color)
    for line in pair.contact.line_of_action(0):
        p, q = gap(pair, line)
        size = np.linalg.norm(p - q)
        if size < 0.01:
            ax.plot(*p, "o", color=INK, ms=5)
            label = "contact"
        else:
            ax.plot(*np.array([p, q]).T, color=INK, lw=2.5, solid_capstyle="butt")
            label = f"{size:.2f} mm"
        above = p[1] > 0
        ax.annotate(
            label,
            (p + q) / 2,
            (10.2, 2.9 if above else -2.9),
            va="center",
            ha="center",
            fontsize=9,
            color=INK,
            bbox={"fc": "white", "ec": "none", "pad": 1.5},
            arrowprops={"arrowstyle": "-", "color": INK, "lw": 0.8},
        )
    frame(ax, f"bias={bias}", (9, 16), (-3.5, 3.5))
fig.tight_layout()
