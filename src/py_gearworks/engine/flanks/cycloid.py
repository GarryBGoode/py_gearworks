"""Cycloid tooth sides."""

import warnings
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

import py_gearworks.curves as crv
from py_gearworks.defs import LABEL_CYCLOID_FLANK, PI
from py_gearworks.engine.domain import GearDomain
from py_gearworks.engine.flanks.base import secondary_from_primary, side_h_range
from py_gearworks.engine.profile import DomainToothSideGen


@dataclass(frozen=True)
class CycloidToothSide(DomainToothSideGen):
    """Cycloid tooth side: two cycloids that meet on the pitch curve.

    A point of a circle that rolls on the pitch curve draws the side: above the pitch
    curve (h > 0, addendum) the circle rolls on the +h side, below it (h < 0,
    dedendum) on the -h side.

    - Plane: epicycloid and hypocycloid on an external gear, the other way around on
      an inside ring (kappa < 0), ordinary cycloids of a line on a rack.
    - Sphere (0 < |gamma| <= pi/2): conic cycloids, the rolling circle is the base of
      a cone with the same apex, its radius measured like the pitch radius
      (perpendicular to the cone's own axis). gamma = pi/2 is the crown gear.

    Both cycloids start perpendicular to the pitch curve, so the side is smooth there
    and its pressure angle is 0 at h = 0.

    Meshing: the path of contact runs along the two rolling circles, so the mate's
    dedendum circle has to be this gear's addendum circle and vice versa,
    a.rolling_radius_a == b.rolling_radius_d and a.rolling_radius_d ==
    b.rolling_radius_a. This holds for gears, inside rings and racks alike, on a
    plane or on a common sphere. With both radii equal in a set, every gear of the set
    runs with every other. The center distance has to be exact.

    A cycloid ends after half a turn of its circle, on a plane at |h| = 2 rolling
    radius, where it is tangent to the line of constant h. A limit beyond that is
    reached by a 45 deg line in (h, p), towards the tooth center at the tip and the
    gap center at the root. If the cycloid ends at that center (Roots-type lobes,
    rolling radius 1/4) the line only makes the two sides cross there, so that trim
    ends the tooth or gap at the meeting point. If it ends short of it, the line is
    part of the tooth, with a warning.

    A dedendum circle of half the pitch radius gives a straight radial line on an
    external gear; a larger one makes the tooth narrower towards the root.

    |gamma| > pi/2 raises NotImplementedError.

    Attributes
    ----------
    rolling_radius_a : float
        Radius of the rolling circle that draws the addendum (h > 0), at unit module.
    rolling_radius_d : float
        Radius of the rolling circle that draws the dedendum (h < 0), at unit module.
        The circle that rolls inside the pitch circle (dedendum of an external gear,
        addendum of an inside ring) has to be smaller than the pitch circle.
    half_thickness : float
        Distance in p from the tooth center (p = 0) to the side, on the pitch curve
        (h = 0). PI / 4 is half of a standard tooth at unit module.
    primary : bool
        True: the primary side (below the X axis, from dedendum to addendum).
        False: the secondary side (above the X axis, from addendum to dedendum).
    """

    rolling_radius_a: float = 2.0
    rolling_radius_d: float = 2.0
    half_thickness: float = PI / 4
    primary: bool = True

    def gen_on_domain(self, domain: GearDomain) -> crv.CurveChain:
        """Generate the tooth side on the domain, in unit frame."""
        side = self._primary_side(domain)
        if self.primary:
            return side
        return secondary_from_primary(side)

    def _primary_side(self, domain: GearDomain) -> crv.CurveChain:
        """Build the primary side: p = -half_thickness at h = 0."""
        if abs(domain.gamma) > PI / 2:
            raise NotImplementedError(
                "CycloidToothSide supports |gamma| <= pi/2 only, got "
                f"gamma={domain.gamma}."
            )
        h_low, h_high = side_h_range(domain)
        curves: list[crv.Curve] = []
        if h_low < 0:
            curves += self._half_side(domain, -1, h_low, min(h_high, 0.0))
        if h_high > 0:
            curves += self._half_side(domain, 1, max(h_low, 0.0), h_high)
        return crv.CurveChain(*curves)

    def _half_side(
        self, domain: GearDomain, side: int, h_start: float, h_end: float
    ) -> list[crv.Curve]:
        """Addendum (side = 1) or dedendum (side = -1) part, from low to high h.

        The cycloid between h_start and h_end, and the line beyond its end if a limit
        of the domain lies there.
        """
        cycloid, t_per_roll = self._cycloid(domain, side)

        def h_of_roll(roll):
            """Return h at a rolling angle in [0, pi], where it is monotone."""
            point = cycloid.cycloid_func(roll * t_per_roll)
            return float(domain.xyz_to_hpv_center(point)[0])

        h_apex = h_of_roll(PI)

        def roll_at_h(h):
            if side * h <= 0:
                return 0.0
            if side * h >= side * h_apex:
                return PI
            return float(brentq(lambda x: h_of_roll(x) - h, 0.0, PI, xtol=1e-15))

        cycloid.t_0 = roll_at_h(h_start) * t_per_roll
        cycloid.t_1 = roll_at_h(h_end) * t_per_roll
        cycloid.update_lengths()
        cycloid.label = LABEL_CYCLOID_FLANK
        flank = cycloid.transformed(
            domain.bend.transform_to_unit().to_affine_transform()
        )

        limits = domain.h_limits
        h_limit, h_far = (limits.h_a, h_end) if side > 0 else (limits.h_d, h_start)
        if side * (h_limit - h_apex) <= 1e-12:  # the tolerance of GearDomain.s_at_h
            return [flank]

        apex = flank(1 if side > 0 else 0)
        h, p, v = domain.xyz_to_hpv_unit(apex)
        # distance in p still missing to the tooth center or the gap center
        center = 0.0 if side > 0 else -PI / 2
        if side * (center - p) > 1e-9:
            name = "addendum" if side > 0 else "dedendum"
            radius = self.rolling_radius_a if side > 0 else self.rolling_radius_d
            warnings.warn(
                f"The cycloid of the {name} (rolling radius {radius}) ends at "
                f"h={h_apex:.4f}, before the {name} limit h={h_limit}. The side "
                "continues with a line there, it is not a cycloid.",
                stacklevel=5,
            )
        far_point = domain.hpv_to_xyz_unit(np.array([h_far, p + h_far - h, v]))
        if side > 0:
            return [flank, _surface_line(domain, apex, far_point)]
        return [_surface_line(domain, far_point, apex), flank]

    def _cycloid(
        self, domain: GearDomain, side: int
    ) -> tuple[crv.CycloidCurve | crv.CycloidConicCurve | crv.CycloidLineCurve, float]:
        """Cycloid on one side of the pitch curve, center frame, untrimmed.

        Returns
        -------
        cycloid : Curve
            Starts at t = 0 on the pitch curve, at p = -half_thickness.
        t_per_roll : float
            t for a unit rolling angle of the circle, signed so that a positive angle
            goes away from the root (+p) on the addendum and the other way (-p) on the
            dedendum.
        """
        radius = self.rolling_radius_a if side > 0 else self.rolling_radius_d
        if radius <= 0:
            raise ValueError(f"A rolling radius has to be positive, got {radius}.")
        kappa = domain.bend.kappa
        if kappa == 0:
            cycloid = crv.CycloidLineCurve(
                rc=side * radius, y_offs=-self.half_thickness
            )
            return cycloid, 1.0

        r_pitch = abs(domain.r)
        # +h points to the outside of the pitch circle on an external gear, to the
        # inside on a ring
        rc = side * np.sign(kappa) * radius
        if rc < 0 and radius >= r_pitch:
            raise ValueError(
                f"The rolling circle (radius {radius}) has to be smaller than the "
                f"pitch circle (radius {r_pitch}) it rolls in."
            )
        start = domain.hpv_to_xyz_center(np.array([0.0, -self.half_thickness, 0.0]))
        angle = np.arctan2(start[1], start[0])
        # the circle rolls towards +p on the addendum, towards -p on the dedendum; +p
        # is clockwise on a ring
        t_per_roll = side * np.sign(kappa) * radius / r_pitch
        if domain.gamma == 0:
            return crv.CycloidCurve(rb=r_pitch, rc=rc, angle=angle), t_per_roll
        big_r = abs(domain.R)
        if radius >= big_r:
            raise ValueError(
                f"The rolling circle (radius {radius}) does not fit on the sphere of "
                f"the bevel gear (radius {big_r:.4f})."
            )
        cycloid = crv.CycloidConicCurve(
            rb=r_pitch, rc=rc, C=np.sign(domain.apex_height) / big_r, angle=angle
        )
        return cycloid, t_per_roll


def _surface_line(domain: GearDomain, p0: np.ndarray, p1: np.ndarray) -> crv.Curve:
    """Shortest line between two points of the carrier surface, unit frame."""
    if domain.bend.kappa == 0 or domain.gamma == 0:
        return crv.LineCurve(p0, p1)
    return crv.ArcCurve.from_2_point_center(p0=p0, p1=p1, center=domain.center_sphere)
