"""InvoluteCurve with v_offs: trochoids of the rolling line.

Rendered by matplotlib's plot directive in docs/source/curves.rst. Runs standalone
too. Same base circle and roll angle range for every curve, only the normal offset
h = v_offs[0] of the traced point changes.
"""

import matplotlib.pyplot as plt
import numpy as np

import py_gearworks.curves as crv
from py_gearworks.defs import RIGHT

COLORS = ["#2a78d6", "#eb6834", "#1baf7a"]
CONSTRUCTION = "#8a8980"
INK = "#3d3d3a"

r = 1.0
t0, t1 = -1.3, 1.3
offsets = [-0.3, 0.0, 0.3]

fig, ax = plt.subplots(figsize=(6, 5))

w = np.linspace(0, 2 * np.pi, 361)
ax.plot(r * np.cos(w), r * np.sin(w), color=CONSTRUCTION, lw=1)
ax.plot(0, 0, "+", color=CONSTRUCTION, ms=8)
# generating line at t = 0
ax.plot([r, r], [-1.3, 1.3], color=CONSTRUCTION, lw=1, ls="--")

for h, color in zip(offsets, COLORS):
    curve = crv.InvoluteCurve(r=r, t0=t0, t1=t1, v_offs=h * RIGHT)
    pts = curve(np.linspace(0, 1, 300))
    label = "plain involute, $h=0$" if h == 0 else f"$h={h:+.1f}$"
    ax.plot(pts[:, 0], pts[:, 1], color=color, lw=2, label=label)
    # traced point at t = 0, on the generating line's normal through the pitch point
    ax.plot(*curve.function(0.0)[:2], "o", color=color, ms=7,
            mec="white", mew=1.5, zorder=3)

ax.annotate("generating line at $t=0$", (r + 0.04, 1.15), color=CONSTRUCTION)
ax.annotate("base circle $r$", (-0.65, -0.85), color=CONSTRUCTION)

ax.set_aspect("equal")
ax.set_xlim(-1.2, 2.2)
ax.set_ylim(-1.5, 1.5)
ax.grid(color="#e5e4df", lw=0.5)
ax.legend(loc="upper left", frameon=False)
ax.set_title(r"$r=1,\ t\in[-1.3,1.3],\ \mathbf{v}=(h,0,0)$", color=INK)
fig.tight_layout()

if __name__ == "__main__":
    plt.show()
