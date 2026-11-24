"""InvoluteCurve: the plain involute and its construction.

Rendered by matplotlib's plot directive in docs/source/curves.rst. Runs standalone
too. The curve is drawn from InvoluteCurve; the markers are the explicit formula
of the docs page, evaluated independently, so the two are checked against each
other by eye.
"""

import matplotlib.pyplot as plt
import numpy as np

import py_gearworks.curves as crv

CURVE = "#2a78d6"
ACCENT = "#eb6834"
CONSTRUCTION = "#8a8980"
INK = "#3d3d3a"

r, phi = 1.0, 0.0
t_end = 1.6
curve = crv.InvoluteCurve(r=r, angle=phi, t0=0, t1=t_end)

fig, ax = plt.subplots(figsize=(6, 5))

# base circle
w = np.linspace(0, 2 * np.pi, 361)
ax.plot(r * np.cos(w), r * np.sin(w), color=CONSTRUCTION, lw=1)
ax.plot(0, 0, "+", color=CONSTRUCTION, ms=8)

# the curve, from the class (length-proportional parameter s in [0, 1])
pts = curve(np.linspace(0, 1, 200))
ax.plot(pts[:, 0], pts[:, 1], color=CURVE, lw=2, label="InvoluteCurve")

# the documented formula, evaluated independently
t = np.linspace(0, t_end, 12)
th = t + phi
x = r * (np.cos(th) + t * np.sin(th))
y = r * (np.sin(th) - t * np.cos(th))
ax.plot(x, y, "o", mfc="none", mec=INK, ms=6, label="formula")

# construction at one roll angle t1
t1 = 1.0
th1 = t1 + phi
tangent_pt = r * np.array([np.cos(th1), np.sin(th1)])
p1 = curve.function(t1)[:2]
ax.plot([0, tangent_pt[0]], [0, tangent_pt[1]], color=CONSTRUCTION, lw=1, ls="--")
# generating line: tangent to the base circle, extended past the curve point
d = np.array([np.sin(th1), -np.cos(th1)])
line = np.array([tangent_pt - 0.4 * d, tangent_pt + 1.6 * d])
ax.plot(line[:, 0], line[:, 1], color=ACCENT, lw=1)
ax.plot(*tangent_pt, "o", color=ACCENT, ms=6)
ax.plot(*p1, "o", color=CURVE, ms=8)

# roll angle arc
a = np.linspace(phi, th1, 40)
ax.plot(0.35 * np.cos(a), 0.35 * np.sin(a), color=INK, lw=1)
ax.annotate(r"$t+\varphi$", (0.42 * np.cos(th1 / 2), 0.42 * np.sin(th1 / 2)),
            color=INK)

ax.annotate(r"$r\,t$", (tangent_pt + p1) / 2 + np.array([0.06, 0.06]), color=ACCENT)
ax.annotate(r"$\mathbf{p}(t)$", p1 + np.array([0.08, -0.05]), color=INK)
ax.annotate("base circle $r$", (-0.65, -0.85), color=CONSTRUCTION)
ax.annotate("generating line", line[1] + np.array([-0.3, -0.15]), color=ACCENT)

ax.set_aspect("equal")
ax.set_xlim(-1.2, 2.6)
ax.set_ylim(-1.2, 1.4)
ax.grid(color="#e5e4df", lw=0.5)
ax.legend(loc="upper left", frameon=False)
ax.set_title(r"$r=1,\ \varphi=0,\ t\in[0,1.6]$", color=INK)
fig.tight_layout()

if __name__ == "__main__":
    plt.show()
