"""Common items of the tooth side generators, and the simplest one, a line."""

from dataclasses import dataclass

import numpy as np

import py_gearworks.curves as crv
from py_gearworks.defs import DOWN, ORIGIN, RIGHT, UP
from py_gearworks.engine.domain import GearDomain
from py_gearworks.engine.profile import ToothSideGen


def side_h_range(domain: GearDomain) -> tuple[float, float]:
    """Return the h range a side should cover: the limits and a bit beyond.

    Reaching beyond the limits means trim never relies on extrapolation.
    """
    limits = domain.h_limits
    margin = 0.05 * (limits.h_a - limits.h_d)
    h_low = max(limits.h_d - margin, (limits.h_d + limits.h_o) / 2)
    return h_low, limits.h_a + margin


def secondary_from_primary(side: crv.CurveChain) -> crv.CurveChain:
    """Return the secondary side (addendum to dedendum) matching a primary side.

    Same convention as MirrorToothSideGen.
    """
    return side.mirrored(plane_normal=UP, center=ORIGIN).reversed()


@dataclass
class LinearToothSide(ToothSideGen):
    """Generator class for a tooth side that's just a line.

    Used for testing, mostly. Plane only.
    """

    angle: float = np.deg2rad(20)
    offset: float = np.pi / 4

    def gen_tooth_curve(
        self, domain: GearDomain | None = None
    ) -> crv.Curve | crv.CurveChain:
        """Generate the linear tooth side curve in unit frame."""
        if domain is not None and domain.gamma != 0:
            raise NotImplementedError("LinearToothSide has no spherical version.")
        sa = np.sin(self.angle)
        ca = np.cos(self.angle)
        p1 = RIGHT * ca + UP * sa
        p0 = -p1
        return crv.LineCurve(p0=p0 + self.offset * DOWN, p1=p1 + self.offset * DOWN)
