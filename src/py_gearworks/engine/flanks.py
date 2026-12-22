"""Tooth side generators (flanks) for the engine.

Each generator implements the ToothSideGen protocol of profile.py: it returns one
tooth side in the unit frame, monotone in h, reaching at least from h_d to h_a.
"""

import warnings
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

import py_gearworks.curves as crv
from py_gearworks.defs import DOWN, LABEL_INVOLUTE_FLANK, ORIGIN, PI, RIGHT, UP
from py_gearworks.engine.domain import GearDomain
from py_gearworks.engine.profile import DomainToothSideGen, ToothSideGen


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
        # same convention as MirrorToothSideGen
        return side.mirrored(plane_normal=UP, center=ORIGIN).reversed()

    def _primary_side(self, domain: GearDomain) -> crv.CurveChain:
        """Build the primary side: p = -half_thickness at h = 0."""
        if abs(domain.gamma) > PI / 2:
            raise NotImplementedError(
                "InvoluteToothSide supports |gamma| <= pi/2 only, got "
                f"gamma={domain.gamma}."
            )
        limits = domain.h_limits
        # reach a bit beyond the limits, so trim never relies on extrapolation
        margin = 0.05 * (limits.h_a - limits.h_d)
        h_low = max(limits.h_d - margin, (limits.h_d + limits.h_o) / 2)
        h_high = limits.h_a + margin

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
