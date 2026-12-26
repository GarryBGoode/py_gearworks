"""Involute tooth sides: involute, octoid, and both with a generated root (undercut)."""

import warnings
from collections.abc import Callable
from dataclasses import dataclass, replace
from typing import ClassVar

import numpy as np
from scipy.optimize import brentq, minimize_scalar

import py_gearworks.curves as crv
import py_gearworks.functions as fn
from py_gearworks.defs import (
    LABEL_INVOLUTE_FLANK,
    LABEL_OCTOID_FLANK,
    LABEL_UNDERCUT,
    ORIGIN,
    OUT,
    PI,
    UP,
)
from py_gearworks.engine.domain import Bend, GearDomain, HLimits, Placement
from py_gearworks.engine.flanks.base import secondary_from_primary, side_h_range
from py_gearworks.engine.profile import DomainToothSideGen, first_crossing_h


@dataclass(frozen=True)
class InvoluteToothSide(DomainToothSideGen):
    """Involute tooth side, without undercut.

    On a plane the involute of the base circle, on a sphere (bevel) the spherical
    involute of the base cone, on a rack a straight line at the pressure angle.
    Works for external gears, inside rings (kappa < 0) and racks, on a plane
    (gamma = 0) or a sphere (0 < |gamma| <= pi/2). At gamma = pi/2 it is the crown
    gear of spherical involute bevels, base cone pi/2 - alpha
    (see SphericalInvoluteCurve.crown_rack_flank).

    Beyond the base circle (below it on an external gear, above it on an inside
    ring) the involute is continued by a line of constant p, which keeps the side
    monotone in h. On an inside ring that reaches up to the addendum, with a
    warning: the gear won't work there, but the geometry is still built.

    Attributes
    ----------
    pressure_angle : float
        Pressure angle at the pitch curve, in radians. On a sphere it is measured in
        the tangent plane of the sphere, so the base circle radius is r cos(alpha)
        for every gamma: sin(gamma_base) = sin(gamma) cos(alpha).
    half_thickness : float
        Distance in p from the tooth center (p = 0) to the side, on the pitch curve
        (h = 0). PI / 4 is half of a standard tooth at unit module.
    primary : bool
        True: the primary side (below the X axis, from dedendum to addendum).
        False: the secondary side (above the X axis, from addendum to dedendum).
    """

    pressure_angle: float = np.deg2rad(20)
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
                "InvoluteToothSide supports |gamma| <= pi/2 only, got "
                f"gamma={domain.gamma}."
            )
        h_low, h_high = side_h_range(domain)
        if domain.bend.kappa == 0:
            return self._rack_side(h_low, h_high)
        return self._involute_side(domain, h_low, h_high)

    def _rack_side(self, h_low: float, h_high: float) -> crv.CurveChain:
        """Straight rack flank: through (0, -half_thickness) at the pressure angle."""
        slope = np.tan(self.pressure_angle)
        p_pitch = -self.half_thickness
        line = crv.LineCurve(
            p0=np.array([h_low, p_pitch + h_low * slope, 0.0]),
            p1=np.array([h_high, p_pitch + h_high * slope, 0.0]),
        )
        line.label = LABEL_INVOLUTE_FLANK
        return crv.CurveChain(line)

    def _involute_side(
        self, domain: GearDomain, h_low: float, h_high: float
    ) -> crv.CurveChain:
        """Involute of the base circle (plane) or the base cone (sphere).

        Built in the center frame, rotated about the gear axis to put the pitch
        crossing at p = -half_thickness, then moved to the unit frame.
        """
        r_base = abs(domain.r) * np.cos(self.pressure_angle)
        if domain.gamma == 0:
            involute = crv.InvoluteCurve(r=r_base)
        else:
            # The base circle lies on the sphere around the apex (0, 0, z_apex),
            # on the far side of the pitch circle (z = 0) from the apex.
            z_apex = domain.apex_height
            big_r = abs(domain.R)
            z_base = z_apex - np.sign(z_apex) * np.sqrt(big_r**2 - r_base**2)
            involute = crv.SphericalInvoluteCurve(
                r=r_base, c_sphere=np.sign(z_apex) / big_r, z_offs=z_base
            )

        def h_of_t(t):
            return float(domain.xyz_to_hpv_center(involute.function(t))[0])

        def t_at_h(h):
            """Roll angle where the involute reaches h. h(t) is monotone in t."""
            f0 = h_of_t(0.0) - h
            t1 = 0.5
            for _ in range(20):
                if f0 * (h_of_t(t1) - h) <= 0:
                    return float(brentq(lambda t: h_of_t(t) - h, 0.0, t1))
                t1 *= 2
            raise ValueError(f"The involute does not reach h={h}.")

        # the base circle is the lowest point of an external gear's involute and the
        # highest point of an inside ring's one
        h_base = h_of_t(0.0)
        external = domain.bend.kappa > 0
        if not external and domain.h_limits.h_a >= h_base:
            warnings.warn(
                f"The addendum of the inside ring (h_a={domain.h_limits.h_a}) reaches "
                f"its base circle (h={h_base:.4f}). The flank continues with a line "
                "of constant p there, it is not an involute.",
                stacklevel=5,
            )

        # rotate about the gear axis: pitch crossing to p = -half_thickness
        target = domain.hpv_to_xyz_center(np.array([0.0, -self.half_thickness, 0.0]))
        current = involute.function(t_at_h(0.0))
        involute.angle = np.arctan2(target[1], target[0]) - np.arctan2(
            current[1], current[0]
        )

        # h of the far end of the side, which is cut at the base circle if it is
        # beyond it, and continued by a line of constant p
        h_far = h_low if external else h_high
        past_base = h_far <= h_base if external else h_far >= h_base
        t_base_end = 0.0 if past_base else t_at_h(h_far)
        t_other_end = t_at_h(h_high if external else h_low)
        involute.t_0, involute.t_1 = t_base_end, t_other_end
        if not external:
            # radius shrinks as h grows: the involute runs from h_high down to h_low
            involute.reverse()
        involute.update_lengths()
        involute.label = LABEL_INVOLUTE_FLANK

        to_unit = domain.bend.transform_to_unit().to_affine_transform()
        flank = involute.transformed(to_unit)
        if not past_base:
            return crv.CurveChain(flank)

        # constant-p continuation beyond the base circle, tangent at the cusp
        if external:
            base_point = flank(0)
            far_point = domain.move_to_h_unit(base_point, h_far)
            return crv.CurveChain(domain.p_curve_unit(far_point, base_point), flank)
        base_point = flank(1)
        far_point = domain.move_to_h_unit(base_point, h_far)
        return crv.CurveChain(flank, domain.p_curve_unit(base_point, far_point))


@dataclass(frozen=True)
class OctoidToothSide(DomainToothSideGen):
    """Octoidal tooth side: the bevel flank generated by a crown gear with plane flanks.

    The crown gear's flank is a plane through the apex (a great circle on the
    sphere), at the pressure angle at its pitch circle. The bevel flank it generates
    is the octoid (OctoidCurve), not the spherical involute; the two agree to first
    order at the pitch circle and part towards the root.

    - Sphere (0 < |gamma| < pi/2), external gear: OctoidCurve, rotated to cross the
      pitch circle at p = -half_thickness. gamma < 0 is the mirror image in z.
    - Plane (gamma = 0) or rack (kappa = 0): the involute (the octoid's limit), from
      InvoluteToothSide.
    - Crown gear (|gamma| = pi/2): the crown's own plane flank, a great circle arc.
    - Inside ring (kappa < 0): the complement external gear's side (same pitch circle
      and apex: -kappa, -gamma; tooth half thickness PI/2 - half_thickness), turned
      about the gear axis by half a turn plus half a pitch, as in
      InvoluteUndercutToothSide.

    The octoid's lower end is the first turning point in h below the pitch circle: a
    cusp, like the involute's base circle, up to gamma ~ 0.85 (alpha = 20 deg), and
    a smooth turn far below the root beyond that. Past it the side continues with a
    line of constant p; at a smooth turn that is a corner, with a warning. On an
    inside ring the same happens at the tip.

    Attributes
    ----------
    pressure_angle : float
        Pressure angle of the crown gear's plane flank, at the pitch circle, radians.
    half_thickness : float
        Distance in p from the tooth center (p = 0) to the side, on the pitch curve
        (h = 0). PI / 4 is half of a standard tooth at unit module.
    primary : bool
        True: the primary side (below the X axis, from dedendum to addendum).
        False: the secondary side (above the X axis, from addendum to dedendum).
    """

    pressure_angle: float = np.deg2rad(20)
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
                "OctoidToothSide supports |gamma| <= pi/2 only, got "
                f"gamma={domain.gamma}."
            )
        kappa = domain.bend.kappa
        if kappa == 0 or domain.gamma == 0:
            side = InvoluteToothSide(
                self.pressure_angle, self.half_thickness
            ).gen_on_domain(domain)
            for member in side:
                if member.label == LABEL_INVOLUTE_FLANK:
                    member.label = LABEL_OCTOID_FLANK
            return side

        h_low, h_high = side_h_range(domain)
        if kappa > 0:
            curves, smooth_end = self._external_side(
                domain, self.half_thickness, h_low, h_high
            )
            if smooth_end:
                warnings.warn(
                    f"The octoid turns back above h={h_low:.4f}, the side continues "
                    "with a line of constant p from its lowest point, with a corner.",
                    stacklevel=5,
                )
            return crv.CurveChain(*curves)

        # inside ring: the complement external gear's side; its h is the ring's -h
        complement = domain.inside_out()
        curves, smooth_end = self._external_side(
            complement, PI / 2 - self.half_thickness, -h_high, -h_low
        )
        if len(curves) > 1:
            # the octoid's end, in the ring's h
            h_end = -complement.h_of_s(curves[-1], 0.0)
            if h_end <= domain.h_limits.h_a:
                warnings.warn(
                    f"The addendum of the inside ring (h_a={domain.h_limits.h_a}) "
                    f"reaches the end of its octoid (h={h_end:.4f}). The flank "
                    "continues with a line of constant p there, it is not an octoid.",
                    stacklevel=5,
                )
        to_ring = (
            domain.bend.transform_to_unit()
            * Placement(yaw=PI + PI / (2 * abs(domain.r)))
            * complement.bend.transform_to_center()
        ).to_affine_transform()
        chain = crv.CurveChain(*(curve.transformed(to_ring) for curve in curves))
        return chain.reversed()

    def _external_side(
        self, domain: GearDomain, half_thickness: float, h_low: float, h_high: float
    ) -> tuple[list[crv.Curve], bool]:
        """Primary side of an external bevel (kappa > 0), unit frame, h up.

        Returns
        -------
        curves : list of Curve
            [extension,] flank; from low to high h.
        smooth_end : bool
            Whether the extension starts at a smooth turning point (a corner).
        """
        mirror = domain.gamma < 0
        if mirror:
            domain = replace(domain, gamma=-domain.gamma)
        if domain.gamma == PI / 2:
            curves, smooth_end = (
                [self._crown_flank(domain, half_thickness, h_low, h_high)],
                False,
            )
        else:
            curves, smooth_end = self._octoid_flank(
                domain, half_thickness, h_low, h_high
            )
        if mirror:
            curves = [
                curve.mirrored(plane_normal=OUT, center=ORIGIN) for curve in curves
            ]
        return curves, smooth_end

    def _octoid_flank(
        self, domain: GearDomain, half_thickness: float, h_low: float, h_high: float
    ) -> tuple[list[crv.Curve], bool]:
        """Octoid of an external bevel with gamma > 0, unit frame, h up."""
        r = domain.r
        big_r = abs(domain.R)
        # t = 0 is the pitch circle crossing, at p = -half_thickness
        octoid = crv.OctoidCurve(
            r=r,
            c_sphere=1 / big_r,
            alpha=self.pressure_angle,
            angle=-half_thickness / r,
        )

        def h_of_t(t):
            return float(domain.xyz_to_hpv_center(octoid.octoid_func(t))[0])

        # upper end: h grows with t from the pitch circle
        width = 0.5
        for _ in range(8):
            if h_of_t(width) >= h_high:
                t_high = float(brentq(lambda t: h_of_t(t) - h_high, 0.0, width))
                break
            width *= 2
        else:
            raise ValueError(f"The octoid does not reach h={h_high}.")

        # lower end: down from the pitch circle, to h_low or the first turning point
        ts = -np.linspace(0, PI, 129)
        h_prev = h_of_t(0.0)
        t_low, turned = None, False
        for i in range(1, len(ts)):
            h_i = h_of_t(ts[i])
            if h_i <= h_low:
                t_low = float(brentq(lambda t: h_of_t(t) - h_low, ts[i], ts[i - 1]))
                break
            if h_i > h_prev:
                # the turning point lies between the samples before and after i - 1
                res = minimize_scalar(
                    h_of_t,
                    bounds=(ts[i], ts[max(i - 2, 0)]),
                    method="bounded",
                    options={"xatol": 1e-13},
                )
                if res.fun <= h_low:
                    t_low = float(brentq(lambda t: h_of_t(t) - h_low, res.x, ts[i - 1]))
                else:
                    t_low, turned = float(res.x), True
                break
            h_prev = h_i
        if t_low is None:
            raise ValueError(f"The octoid does not reach h={h_low}.")

        octoid.t_0, octoid.t_1 = t_low, t_high
        octoid.update_lengths()
        octoid.label = LABEL_OCTOID_FLANK
        flank = octoid.transformed(
            domain.bend.transform_to_unit().to_affine_transform()
        )
        if not turned:
            return [flank], False
        end_point = flank(0)
        speed = np.linalg.norm(octoid.natural_derivative(t_low))
        if speed > 1e-6 * big_r:
            # smooth turning point: tangent along p, nothing tangent goes down
            far_point = domain.move_to_h_unit(end_point, h_low)
            return [domain.p_curve_unit(far_point, end_point), flank], True
        # cusp: continue along the great circle tangent to the octoid there. The cusp
        # tangent is the second derivative; not along a line of constant p, as at the
        # involute's base circle, but up to ~8 deg off it.
        direction = -octoid.natural_derivative(t_low, n=2)
        extension = _great_circle_to_h(domain, end_point, direction, h_low)
        return [extension.reversed(), flank], False

    def _crown_flank(
        self, domain: GearDomain, half_thickness: float, h_low: float, h_high: float
    ) -> crv.Curve:
        """Plane flank of a crown gear (gamma = pi/2): a great circle arc, unit frame.

        Through the pitch circle point p = -half_thickness, at the pressure angle to
        the meridian there.
        """
        center = domain.center_sphere
        big_r = abs(domain.R)
        pitch_point = domain.hpv_to_xyz_unit(np.array([0.0, -half_thickness, 0.0]))
        n = (pitch_point - center) / big_r
        p_dir = fn.normalize_vector(np.cross(OUT, n))
        h_dir = np.cross(n, p_dir)
        w = np.cos(self.pressure_angle) * h_dir + np.sin(self.pressure_angle) * p_dir

        def point(s):
            return center + big_r * (np.cos(s) * n + np.sin(s) * w)

        def h_of_s(s):
            return float(domain.xyz_to_hpv_unit(point(s))[0])

        s_low = float(brentq(lambda s: h_of_s(s) - h_low, -PI / 2, 0.0))
        s_high = float(brentq(lambda s: h_of_s(s) - h_high, 0.0, PI / 2))
        arc = crv.ArcCurve.from_point_center_angle(
            p0=point(s_low), center=center, angle=s_high - s_low, axis=np.cross(n, w)
        )
        arc.label = LABEL_OCTOID_FLANK
        return arc


def _great_circle_to_h(
    domain: GearDomain, start: np.ndarray, direction: np.ndarray, h_end: float
) -> crv.ArcCurve:
    """Great circle arc on the domain's sphere from start, along direction, to h_end.

    direction is projected onto the sphere's tangent plane at start. Unit frame.
    """
    center = domain.center_sphere
    big_r = abs(domain.R)
    n = (start - center) / big_r
    w = fn.normalize_vector(direction - np.dot(direction, n) * n)

    def h_of_s(s):
        return float(
            domain.xyz_to_hpv_unit(center + big_r * (np.cos(s) * n + np.sin(s) * w))[0]
        )

    # bracket from the arc length the height difference needs, growing; a quarter
    # circle may pass h_end and come back
    s_hi = 1.2 * abs(h_of_s(0.0) - h_end) / big_r
    while (h_of_s(s_hi) - h_end) * (h_of_s(0.0) - h_end) > 0:
        s_hi *= 1.5
        if s_hi > PI / 2:
            raise ValueError(f"The great circle does not reach h={h_end}.")
    s_end = float(brentq(lambda s: h_of_s(s) - h_end, 0.0, s_hi))
    return crv.ArcCurve.from_point_center_angle(
        p0=start, center=center, angle=s_end, axis=np.cross(n, w)
    )


def _first_sign_change(
    f: Callable[[float], float], x0: float, x1: float, n_samples: int = 32
) -> float | None:
    """First root of f from x0 towards x1, by sampling and brentq. None if none."""
    xs = np.linspace(x0, x1, n_samples + 1)
    f_prev = f(xs[0])
    for x_prev, x in zip(xs[:-1], xs[1:], strict=True):
        f_x = f(x)
        if f_prev == 0:
            return float(x_prev)
        if f_prev * f_x < 0:
            return float(brentq(f, x_prev, x, xtol=1e-15))
        f_prev = f_x
    return None


@dataclass(frozen=True)
class _CrownGeneratedSide(DomainToothSideGen):
    """Tooth side cut by a sharp-cornered generating rack: flank plus root trochoid.

    Mechanism shared by InvoluteUndercutToothSide and OctoidUndercutToothSide; a
    subclass names its flank generator (`_flank_gen`), which also gives the cutter:
    the generating rack is that generator's side on a rack (plane) or on the crown
    gear of the same sphere (gamma = pi/2), as the bevel flank is its side on the
    domain.

    The trochoid is the path of the cutter's tip corner (h = cutter_tip_h on the
    cutter flank) as the cutter rolls on the pitch circle. It starts at its turning
    point, at h = cutter_tip_h, and runs into the tooth up to the join:

    - undercut, if the trochoid passes the flank's lower end (base circle, cusp) on
      the tooth side: the crossing of trochoid and flank above it;
    - otherwise the form point, where the corner is in contact: the corner's
      velocity relative to the gear lies in the cutter flank's tangent plane (the
      meshing condition), and the trochoid touches the flank.

    See InvoluteUndercutToothSide for the parameters and the cases.
    """

    pressure_angle: float = np.deg2rad(20)
    half_thickness: float = PI / 4
    cutter_tip_h: float = -1.25
    primary: bool = True

    _flank_label: ClassVar[str] = LABEL_INVOLUTE_FLANK

    def _flank_gen(self, half_thickness: float) -> DomainToothSideGen:
        """Return the flank generator for a tooth half thickness."""
        raise NotImplementedError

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
                f"{type(self).__name__} supports |gamma| <= pi/2 only, got "
                f"gamma={domain.gamma}."
            )
        kappa = domain.bend.kappa
        if kappa == 0 or abs(domain.gamma) == PI / 2:
            # a rack or crown gear, generated by its own kind: the corner traces no
            # curve
            return self._flank_gen(self.half_thickness).gen_on_domain(domain)

        h_low, h_high = side_h_range(domain)
        limits = domain.h_limits
        if kappa > 0:
            curves, extended = self._external_side(
                domain,
                self.half_thickness,
                self.cutter_tip_h,
                limits.h_d,
                h_low,
                h_high,
            )
            if extended:
                warnings.warn(
                    f"The cutter tip (h={self.cutter_tip_h}) is above the dedendum "
                    f"(h_d={limits.h_d}). The side continues below it with a line "
                    "of constant p, it is not cut there.",
                    stacklevel=5,
                )
            return crv.CurveChain(*curves)

        # inside ring: the complement external gear's side; its h is the ring's -h
        complement = domain.inside_out()
        curves, extended = self._external_side(
            complement,
            PI / 2 - self.half_thickness,
            -self.cutter_tip_h,
            -limits.h_a,
            -h_high,
            -h_low,
        )
        if extended:
            warnings.warn(
                f"The trochoid's turning point (cutter_tip_h={self.cutter_tip_h}) is "
                f"below the addendum of the inside ring (h_a={limits.h_a}). The side "
                "continues above it with a line of constant p, it is not cut there.",
                stacklevel=5,
            )
        # half a turn puts the complement's tooth 0 in the ring's gap at p = 0, half a
        # pitch moves it to the gap at p = -PI/2, next to the ring's primary side
        to_ring = (
            domain.bend.transform_to_unit()
            * Placement(yaw=PI + PI / (2 * abs(domain.r)))
            * complement.bend.transform_to_center()
        ).to_affine_transform()
        chain = crv.CurveChain(*(curve.transformed(to_ring) for curve in curves))
        # the complement side runs outwards (its h up), the ring's h runs inwards
        return chain.reversed()

    def _external_side(
        self,
        domain: GearDomain,
        half_thickness: float,
        h_tip: float,
        h_reach: float,
        h_low: float,
        h_high: float,
    ) -> tuple[list[crv.Curve], bool]:
        """Primary side of an external gear (kappa > 0), unit frame, h up.

        Parameters
        ----------
        domain : GearDomain
            The external gear's domain. Its h_limits are not used.
        half_thickness, h_tip : float
            As the attributes, for this external gear.
        h_reach : float
            h the side has to reach downwards (the dedendum).
        h_low, h_high : float
            Lower end of the constant-p extension, upper end of the flank.

        Returns
        -------
        curves : list of Curve
            [extension,] trochoid, flank; from low to high h.
        extended : bool
            Whether the trochoid starts above h_reach and is continued down to h_low
            by a line of constant p.
        """
        if domain.gamma == 0:
            trochoid, flank = self._plane_curves(domain, half_thickness, h_tip, h_high)
        else:
            trochoid, flank = self._sphere_curves(domain, half_thickness, h_tip, h_high)
        trochoid.label = LABEL_UNDERCUT
        flank.label = self._flank_label
        curves = [trochoid, flank]
        extended = h_tip > h_reach
        if extended:
            bottom = trochoid(0)
            far_point = domain.move_to_h_unit(bottom, h_low)
            curves.insert(0, domain.p_curve_unit(far_point, bottom))
        return curves, extended

    def _plane_curves(
        self, domain: GearDomain, half_thickness: float, h_tip: float, h_high: float
    ) -> tuple[crv.Curve, crv.Curve]:
        """Trochoid and involute on a plane, closed form; unit frame.

        On a plane every flank family here is the involute, cut by a straight rack.
        """
        alpha = self.pressure_angle
        r = domain.r
        r_base = r * np.cos(alpha)
        if r + h_tip <= 0:
            raise ValueError(
                f"The cutter tip (h={h_tip}) reaches the gear center (r={r})."
            )

        # center frame. Rack corner, (h, p) relative to the pitch point.
        corner = np.array([h_tip, -half_thickness + h_tip * np.tan(alpha), 0.0])
        # involute start on the base circle, so that it crosses the pitch circle at
        # p = -half_thickness
        inv_angle = -half_thickness / r - fn.involute_function(alpha)

        def t_trochoid(h):
            # the branch that runs into the tooth (+p) from the lowest point
            return float(fn.involute_circle_roll_at_radius(r + h, r, corner, branch=-1))

        def t_involute(h):
            return float(fn.involute_circle_roll_at_radius(r + h, r_base))

        def p_gap(h):
            """Return p of the trochoid minus p of the involute at h (>0: undercut)."""
            p_tro = fn.involute_circle(t_trochoid(h), r, v_offs=corner)
            p_inv = fn.involute_circle(t_involute(h), r_base, angle=inv_angle)
            return r * (np.arctan2(p_tro[1], p_tro[0]) - np.arctan2(p_inv[1], p_inv[0]))

        if h_tip >= -r * np.sin(alpha) ** 2:
            # no undercut: the trochoid touches the involute at the form point, the
            # point of the line of action at rack height h_tip
            h_join = np.sqrt(r**2 + 2 * r * h_tip + (h_tip / np.sin(alpha)) ** 2) - r
        else:
            h_join = first_crossing_h(p_gap, r_base - r, h_high)
            if h_join is None:
                raise ValueError(
                    f"The undercut trochoid (cutter tip h={h_tip}) does not cross the "
                    f"involute below h={h_high}."
                )

        trochoid = crv.InvoluteCurve(
            r=r, v_offs=corner, t0=corner[1] / r, t1=t_trochoid(h_join)
        )
        involute = crv.InvoluteCurve(
            r=r_base, angle=inv_angle, t0=t_involute(h_join), t1=t_involute(h_high)
        )
        to_unit = domain.bend.transform_to_unit().to_affine_transform()
        return trochoid.transformed(to_unit), involute.transformed(to_unit)

    def _crown_corner(
        self, domain: GearDomain, half_thickness: float, h_tip: float
    ) -> tuple[np.ndarray, np.ndarray]:
        """Tip corner of the generating crown gear and the flank tangent there.

        The crown gear shares the sphere, the pitch point and the pitch direction.
        Its flank is the flank generator's side on a crown domain, turned about the
        Y axis (through the pitch point) so that the two spheres coincide. Unit frame
        of the domain.
        """
        big_r = abs(domain.R)
        h_d = h_tip - 0.1
        crown = GearDomain(
            domain.range,
            Bend(1 / big_r),
            np.sign(domain.gamma) * PI / 2,
            HLimits(h_a=0.5, h_d=h_d, h_o=h_d - 1.0),
        )
        side = self._flank_gen(half_thickness).gen_tooth_curve(crown)
        flank = side[-1]
        if len(side) > 1:
            h_end = crown.h_of_s(flank, 0.0)
            if h_tip <= h_end:
                raise ValueError(
                    f"The cutter tip (h={h_tip}) is at or below the cusp of the "
                    f"crown gear flank (h={h_end:.4f}, |R|={big_r:.4f}): the "
                    "generating crown gear has no flank there."
                )
        s_tip = crown.s_at_h(flank, h_tip)
        c_crown, c_gear = crown.center_sphere, domain.center_sphere
        angle = np.arctan2(c_gear[0], c_gear[2]) - np.arctan2(c_crown[0], c_crown[2])
        turn = fn.rotation_matrix_axis_angle(angle, UP)
        return turn @ flank(s_tip), turn @ flank.derivative(s_tip)

    def _sphere_curves(
        self, domain: GearDomain, half_thickness: float, h_tip: float, h_high: float
    ) -> tuple[crv.Curve, crv.Curve]:
        """Trochoid and flank on a sphere; unit frame."""
        r = domain.r
        big_r = abs(domain.R)
        if h_tip <= -big_r * abs(domain.gamma):
            raise ValueError(
                f"The cutter tip (h={h_tip}) reaches the gear axis "
                f"(h={-big_r * abs(domain.gamma):.4f})."
            )
        corner, corner_tangent = self._crown_corner(domain, half_thickness, h_tip)

        # the flank, long enough at both ends; cut to the join below
        h_d = h_tip - 0.1
        flank_domain = replace(
            domain, h_limits=HLimits(h_a=h_high, h_d=h_d, h_o=h_d - 1.0)
        )
        with warnings.catch_warnings():
            # a smooth octoid turn below h_d is no concern: the join is above it
            warnings.simplefilter("ignore")
            side = self._flank_gen(half_thickness).gen_tooth_curve(flank_domain)
        flank = side[-1]
        # the flank's lower end (base circle, cusp), below which it is not generated
        h_end = domain.h_of_s(flank, 0.0) if len(side) > 1 else -np.inf

        def p_flank(h):
            return domain.p_of_s(flank, domain.s_at_h(flank, h))

        # trochoid: the corner rolled with the crown gear, center frame
        c_sphere = np.sign(domain.apex_height) / big_r
        apex = domain.bend.u2c(domain.center_sphere)
        v_offs = fn.involute_sphere_offset(domain.bend.u2c(corner), r, c_sphere)
        # the flank tangent at the corner, as a vector from the apex, rolled alike
        v_tangent = fn.involute_sphere_offset(apex + corner_tangent, r, c_sphere)
        t_turn = fn.involute_sphere_turning_roll(r, c_sphere, v_offs)

        def trochoid_point(t):
            return fn.involute_sphere(t, r, c_sphere, v_offs=v_offs)

        def hp_trochoid(t):
            return domain.xyz_to_hpv_center(trochoid_point(t))

        # the branch that runs into the tooth (+p) from the turning point
        e = 1e-4
        branch = (
            1.0 if hp_trochoid(t_turn + e)[1] > hp_trochoid(t_turn - e)[1] else -1.0
        )

        def h_on_branch(w):
            return hp_trochoid(t_turn + branch * w)[0]

        # end of the search: where the branch reaches h_high, or its highest point
        # (on a sphere the trochoid may turn back below h_high)
        w_prev, w = 0.0, 0.25
        h_prev = h_on_branch(0.0)
        for _ in range(12):
            h_w = h_on_branch(w)
            if h_w >= h_high:
                w_end = brentq(lambda x: h_on_branch(x) - h_high, w_prev, w, xtol=1e-15)
                break
            if h_w < h_prev:
                res = minimize_scalar(
                    lambda x: -h_on_branch(x),
                    bounds=(w_prev / 2, w),
                    method="bounded",
                    options={"xatol": 1e-12},
                )
                w_end = float(res.x)
                break
            w_prev, h_prev, w = w, h_w, 2 * w
        else:
            raise ValueError("The undercut trochoid does not turn back or reach h_a.")
        t_end = t_turn + branch * w_end

        def t_at_h(h):
            return float(
                brentq(lambda t: hp_trochoid(t)[0] - h, t_turn, t_end, xtol=1e-15)
            )

        def p_gap(t):
            """Return p of the trochoid minus p of the flank (>0: undercut)."""
            h, p, _ = hp_trochoid(t)
            return p - p_flank(h)

        def meshing(t):
            """Cutter flank normal at the corner, dotted with the corner's velocity.

            Zero where the corner is a contact point: the form point.
            """
            radial = trochoid_point(t) - apex
            tangent = fn.involute_sphere(t, r, c_sphere, v_offs=v_tangent) - apex
            velocity = fn.involute_sphere_derivative(t, r, c_sphere, v_offs=v_offs)
            normal = np.cross(radial, tangent)
            return float(normal @ velocity / np.linalg.norm(normal))

        if h_tip < h_end and p_gap(t_at_h(h_end)) > 0:
            # undercut: the trochoid crosses the flank above its lower end
            t_join = first_crossing_h(p_gap, t_at_h(h_end), t_end)
        else:
            t_join = _first_sign_change(meshing, t_turn, t_end)
        if t_join is None:
            raise ValueError(
                f"The undercut trochoid (cutter tip h={h_tip}) does not meet the "
                f"flank below h={h_high}."
            )

        h_join = hp_trochoid(t_join)[0]
        trochoid = crv.SphericalInvoluteCurve(
            r=r, c_sphere=c_sphere, v_offs=v_offs, t0=t_turn, t1=t_join
        )
        flank = flank.copy()
        flank.set_start_and_end_on(
            domain.s_at_h(flank, h_join), domain.s_at_h(flank, h_high)
        )
        to_unit = domain.bend.transform_to_unit().to_affine_transform()
        return trochoid.transformed(to_unit), flank


@dataclass(frozen=True)
class InvoluteUndercutToothSide(_CrownGeneratedSide):
    """Involute tooth side with the root trochoid (undercut) of a rack cutter.

    The side a sharp-cornered rack cutter cuts: the involute, which is the envelope
    of the rack flank, and the trochoid that the rack's tip corner traces as the rack
    rolls on the pitch circle. The rack flank is the involute's own rack line (see
    InvoluteToothSide): through p = -half_thickness at h = 0, at the pressure angle.
    The tip corner is where that line reaches h = cutter_tip_h.

    On a sphere (bevel) the rack is the crown gear (gamma = pi/2) of the same
    sphere, its flank the spherical involute of the crown's base cone pi/2 - alpha
    (InvoluteToothSide on the crown), and the trochoid the path of its corner as the
    crown rolls on the pitch cone (SphericalInvoluteCurve with an offset). The crown
    flank ends in a cusp at its base circle, h = -|R| alpha: a cutter tip at or
    below it raises ValueError.

    - Corner below the interference point: undercut. The trochoid cuts into the
      involute, the two cross above the base circle. On a plane that is
      cutter_tip_h < -r sin^2(alpha); on a sphere it is decided by where the
      trochoid passes the base circle (the virtual gear z / cos(gamma) is only an
      approximation of the limit).
    - Otherwise the trochoid touches the involute tangentially at the form point,
      where the corner is in contact (on the line of action). It is the generated
      root transition then.

    Either way the side is the trochoid from its lowest point (h = cutter_tip_h,
    tangent to the line of constant h there) up to the join, then the involute. The
    other branch of the trochoid and its part beyond the crossing are not built, so
    the side stays monotone in h.

    The cutter is a parameter of the curve, independent of the domain:
    cutter_tip_h doesn't have to match h_d. A cutter tip below h_d is cut off by
    trim at h_d. A cutter tip above h_d leaves the side short of h_d; it is then
    continued by a line of constant p, with a warning. A cutter tooth narrower than
    the gap (corner beyond the middle of the gap) is left to trim as well: the two
    sides' trochoids cross, which gives a sharp root. Real cutters have rounded or
    chamfered tips, exact root transitions are for the cut simulation.

    An inside ring (kappa < 0) gets the same shape as an external gear, cut from a
    ring instead of filled: its side is the side of the complement external gear
    (same pitch circle and apex: -kappa, -gamma; tooth half thickness
    PI/2 - half_thickness, the ring's gap), turned about the gear axis by half a
    turn plus half a pitch. h flips with it, so the trochoid is at the tip of the
    ring's tooth: the turning point is at h = cutter_tip_h > 0 there (1.25 for the
    standard cutter), and a turning point below h_a is continued up to it by a line
    of constant p, with a warning.

    A rack (kappa = 0) or a crown gear (|gamma| = pi/2) gets the plain flank: a
    cutter generating its own kind moves with it, its corner traces no curve.
    |gamma| > pi/2 raises NotImplementedError.

    Attributes
    ----------
    pressure_angle : float
        Pressure angle at the pitch curve, in radians.
    half_thickness : float
        Distance in p from the tooth center (p = 0) to the side, on the pitch curve
        (h = 0). PI / 4 is half of a standard tooth at unit module.
    cutter_tip_h : float
        h of the cutter's tip corner, which is the trochoid's turning point, in the
        side's own unit frame. External gear: -1.25 is the tip of the standard rack
        cutter without profile shift, -1.25 + x with a profile shift x. Inside ring:
        the turning point is at the tooth tip, +1.25 for the standard cutter.
    primary : bool
        True: the primary side (below the X axis, from dedendum to addendum).
        False: the secondary side (above the X axis, from addendum to dedendum).
    """

    _flank_label: ClassVar[str] = LABEL_INVOLUTE_FLANK

    def _flank_gen(self, half_thickness: float) -> DomainToothSideGen:
        return InvoluteToothSide(self.pressure_angle, half_thickness)


@dataclass(frozen=True)
class OctoidUndercutToothSide(_CrownGeneratedSide):
    """Octoidal tooth side with the root trochoid (undercut) of a crown cutter.

    As InvoluteUndercutToothSide, with the octoid (OctoidToothSide) in place of the
    involute: on a sphere the cutter is the crown gear with plane flanks (a great
    circle through the apex, OctoidToothSide on the crown), its tip corner where
    that flank reaches h = cutter_tip_h. The flat crown flank has no cusp, so the
    cutter depth is only limited by the gear axis.

    The undercut test uses the octoid's lower end: its cusp up to gamma ~ 0.85
    (alpha = 20 deg). Beyond that the octoid has no cusp near the root, and the
    trochoid only touches it (form point), there is no undercut.

    On a plane (gamma = 0) the octoid is the involute: the same side as
    InvoluteUndercutToothSide, labelled as an octoid flank. Racks and crown gears get
    the plain OctoidToothSide; inside rings the complement external gear's side.

    Attributes
    ----------
    pressure_angle : float
        Pressure angle of the crown gear's plane flank, at the pitch circle, radians.
    half_thickness : float
        Distance in p from the tooth center (p = 0) to the side, on the pitch curve
        (h = 0). PI / 4 is half of a standard tooth at unit module.
    cutter_tip_h : float
        h of the cutter's tip corner, which is the trochoid's turning point, in the
        side's own unit frame. External gear: -1.25 for the standard cutter, inside
        ring: +1.25.
    primary : bool
        True: the primary side (below the X axis, from dedendum to addendum).
        False: the secondary side (above the X axis, from addendum to dedendum).
    """

    _flank_label: ClassVar[str] = LABEL_OCTOID_FLANK

    def _flank_gen(self, half_thickness: float) -> DomainToothSideGen:
        return OctoidToothSide(self.pressure_angle, half_thickness)
