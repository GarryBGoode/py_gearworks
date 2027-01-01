"""The teeth of the gears in examples/guide/05_profile_shift.py."""

import matplotlib.pyplot as plt
import numpy as np
from gear_plot import GRAY, draw_gear, frame

from py_gearworks import SpurGear

gears = {
    "no shift": SpurGear(8),
    "profile_shift=0.3": SpurGear(8, profile_shift=0.3),
    "profile_shift=0.6": SpurGear(8, profile_shift=0.6),
    "profile_shift=0.6\ntip_reduction=0.3": SpurGear(
        8, profile_shift=0.6, tip_reduction=0.3
    ),
}
fig, axes = plt.subplots(1, 4, figsize=(10, 3.2))
angle = np.linspace(-0.6, 0.6, 50)
for ax, (title, gear) in zip(axes, gears.items(), strict=True):
    draw_gear(ax, gear)
    r = gear.pitch_radius()
    ax.plot(r * np.cos(angle), r * np.sin(angle), "--", color=GRAY, lw=1)
    frame(ax, title, (2.3, 5.8), (-1.9, 1.9))
fig.tight_layout()
