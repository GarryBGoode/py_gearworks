"""The teeth of the gears in examples/guide/06_finishing_teeth.py."""

import matplotlib.pyplot as plt
import numpy as np
from gear_plot import COLORS, GRAY, draw_gear, frame, outline

from py_gearworks import SpurGear

plain = SpurGear(12, width=4)
tip_fillet = SpurGear(12, width=4, tip_fillet=0.2)
tip_chamfer = SpurGear(12, width=4, tip_chamfer=0.2)
plain_8 = SpurGear(8, width=4)
root_fillet = SpurGear(8, width=4, root_fillet=0.3)
crowned = SpurGear(12, width=4, crowning=0.2)


def flank_y(gear, w):
    """Distance of a flank from the middle of the tooth on the X axis, at the pitch
    circle, in mm."""
    x, y = outline(gear, w, points=40000).T
    side = (x > 0) & (y > 0) & (y < 0.25 * np.pi) & (np.hypot(x, y) > 5.6)
    order = np.argsort(np.hypot(x, y)[side])
    r = gear.pitch_radius()
    return np.interp(r, np.hypot(x, y)[side][order], y[side][order])


fig, axes = plt.subplots(1, 4, figsize=(11, 3.4))
y_range = (-1.45, 1.45)
for ax, gear, dashed, title, x_range in (
    (axes[0], tip_fillet, plain, "tip_fillet=0.2", (4.4, 7.3)),
    (axes[1], tip_chamfer, plain, "tip_chamfer=0.2", (4.4, 7.3)),
    (axes[2], root_fillet, plain_8, "root_fillet=0.3, 8 teeth", (2.4, 5.3)),
):
    draw_gear(ax, gear)
    ax.plot(*outline(dashed).T, "--", color=GRAY, lw=1)
    frame(ax, title, x_range, y_range)

w = np.linspace(0, 1, 21)
middle = flank_y(plain, 0.5)
recede = [middle - flank_y(crowned, wi) for wi in w]
ax = axes[3]
ax.plot(w * crowned.width, recede, color=COLORS[0], lw=1.5)
ax.axhline(0, ls="--", color=GRAY, lw=1)
ax.invert_yaxis()
ax.set_title("crowning=0.2", fontsize=10)
ax.set_xlabel("along the width [mm]")
ax.set_ylabel("flank moved inwards [mm]")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
