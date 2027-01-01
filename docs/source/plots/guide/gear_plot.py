"""Shared by the figures of the guide: draws gear outlines."""

import numpy as np

COLORS = ("#2a78d6", "#eb6834")
GRAY = "#8a8980"
INK = "#3d3d3a"


def outline(gear, w=0.0, points=6000):
    """Points on the section of an external gear at w, world frame. Shape (N, 2)."""
    return gear.boundary_at(w)[0](np.linspace(0, 1, points))[:, :2]


def crossings(points, start, direction):
    """Where an outline crosses a line. Points of shape (N, 2)."""
    x, y = (points - start).T
    side = direction[0] * y - direction[1] * x
    i = np.flatnonzero(side[:-1] * side[1:] < 0)
    t = (side[i] / (side[i] - side[i + 1]))[:, None]
    return points[i] + t * (points[i + 1] - points[i])


def draw_gear(ax, gear, color=COLORS[0]):
    """Fill the section of an external gear."""
    points = outline(gear)
    ax.fill(*points.T, color=color, alpha=0.25, lw=0)
    ax.plot(*points.T, color=color, lw=1.2)


def frame(ax, title, x, y):
    """Set the visible range and hide the axes."""
    ax.set_title(title, fontsize=10)
    ax.set_xlim(*x)
    ax.set_ylim(*y)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
