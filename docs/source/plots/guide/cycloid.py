"""Rolling circles and path of contact of the pairs in
examples/guide/12_cycloid_gears.py."""

import matplotlib.pyplot as plt
import numpy as np
from gear_plot import COLORS, GRAY, INK, draw_gear, frame

from py_gearworks import CycloidGearPair


def circle(x, r):
    """Points of a circle around (x, 0)."""
    angle = np.linspace(0, 2 * np.pi, 400)
    return x + r * np.cos(angle), r * np.sin(angle)


pairs = {
    "rolling_radius=2 (default)": CycloidGearPair((12, 24), module=2),
    "rolling_radius=(3, 6)": CycloidGearPair((12, 24), module=2, rolling_radius=(3, 6)),
}
fig, axes = plt.subplots(1, 2, figsize=(10, 6))
for ax, (title, pair) in zip(axes, pairs.items(), strict=True):
    gear1, gear2 = pair.gears()
    draw_gear(ax, gear1, COLORS[0])
    draw_gear(ax, gear2, COLORS[1])
    r1, r2 = gear1.pitch_radius(), gear2.pitch_radius()
    ax.plot(*circle(0, r1), "--", color=GRAY, lw=1)
    ax.plot(*circle(r1 + r2, r2), "--", color=GRAY, lw=1)
    rolling1, rolling2 = (2 * radius for radius in pair.targets.rolling_radius)
    ax.plot(*circle(r1 - rolling1, rolling1), color=INK, lw=1)
    ax.plot(*circle(r1 + rolling2, rolling2), color=INK, lw=1)
    path = pair.contact.path(0)[0](np.linspace(0, 1, 200))[:, :2]
    ax.plot(*path.T, color="#c22f2f", lw=3.5, solid_capstyle="butt")
    frame(ax, title, (2, 22), (-10, 10))
ax.plot([], [], "--", color=GRAY, lw=1, label="pitch circles")
ax.plot([], [], color=INK, lw=1, label="rolling circles")
ax.plot([], [], color="#c22f2f", lw=3.5, label="path of contact")
fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncols=3, frameon=False)
fig.tight_layout(rect=(0, 0.06, 1, 1))
