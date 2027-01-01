"""Gears at the start of the path of contact: one or two pairs of teeth touch.

The first two pairs in examples/guide/08_contact_ratio.py. The teeth of gear 2 are
thinner here, so that only one side of the teeth touches. That leaves the contact ratio
as it is.
"""

import matplotlib.pyplot as plt
import numpy as np
from gear_plot import COLORS, GRAY, INK, draw_gear, frame

from py_gearworks import SpurGearPair

BACKLASH = 0.4  # mm, large to make it visible
RED = "#c22f2f"


def make_pair(profile_shift):
    """A pair with backlash, at the center distance it has without backlash."""
    tight = SpurGearPair(
        (8, 24), module=2, profile_shift=profile_shift, thinning=0, backlash=0
    )
    return SpurGearPair(
        (8, 24),
        module=2,
        profile_shift=profile_shift,
        center_distance=tight.center_distance,
        thinning=(0, None),
        backlash=BACKLASH,
        backlash_type="normal",
        bias=1,
    )


def contact_path(pair):
    """Start, direction and length of the path where the teeth touch."""
    start, end = pair.contact.path(0)[0](np.array([0.0, 1.0]))[:, :2]
    length = np.linalg.norm(end - start)
    return start, (end - start) / length, length


def pair_at_start(profile_shift):
    """The pair, turned until one contact is at the start of the path."""
    pair = make_pair(profile_shift)
    start, _ = pair.contact.phase_range(0).primary
    crossing_side = pair.contact.crossings(0).primary
    turn = (start + crossing_side.phase_offset) * crossing_side.turn_per_phase
    return pair.turned(turn)


def label(ax, text, point, position):
    """Text with a line to a point."""
    ax.annotate(
        text,
        point,
        position,
        va="center",
        ha="center",
        fontsize=9,
        color=INK,
        bbox={"fc": "white", "ec": "none", "pad": 1.5},
        arrowprops={"arrowstyle": "-", "color": INK, "lw": 0.8},
    )


shifts = {"no shift": (0, 0), "profile_shift=(0.5, 0)": (0.5, 0)}
fig, axes = plt.subplots(1, 2, figsize=(10, 5.6))
for ax, (title, profile_shift) in zip(axes, shifts.items(), strict=True):
    pair = pair_at_start(profile_shift)
    for gear, color in zip(pair.gears(), COLORS, strict=True):
        draw_gear(ax, gear, color)
    line = pair.contact.line_of_action(0)[0](np.array([0.0, 1.0]))
    ax.plot(line[:, 0], line[:, 1], "--", color=GRAY, lw=1)
    start, direction, length = contact_path(pair)
    end = start + length * direction
    ax.plot(*np.array([start, end]).T, color=RED, lw=3, solid_capstyle="butt")
    ratio = pair.contact.transverse_ratio()
    points = pair.contact.points(0).primary[:, :2]
    ax.plot(*points.T, "o", color=INK, ms=7, zorder=3)
    for point in points:
        label(ax, "contact", point, point + (-2.2, 0.9))
    if len(points) == 1:
        # the next teeth would touch one base pitch from the first ones, past the end
        gap = (end + start + length / ratio * direction) / 2
        label(ax, "no contact", gap, gap + (2.4, 1.3))
    frame(ax, f"{title}\ncontact ratio {ratio:.2f}", (4, 14), (-5, 5))
ax.plot([], [], color=RED, lw=3, label="path of contact")
ax.plot([], [], "--", color=GRAY, lw=1, label="line of action")
ax.plot([], [], "o", color=INK, ms=7, label="contact point")
fig.legend(loc="lower center", ncols=3, frameon=False)
fig.tight_layout(rect=(0, 0.06, 1, 1))

# if __name__ == "__main__":
#     plt.show()
