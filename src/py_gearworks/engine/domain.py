"""Where a gear lives: placement, tooth range, heights, bend, carrier surface.

GearDomain answers the geometric questions of one section at unit module that don't
depend on the tooth shape: hpv coordinates, phases, lines of constant h or p.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq, minimize_scalar

import py_gearworks.curves as crv
import py_gearworks.functions as fn
from py_gearworks.defs import DELTA, ORIGIN, OUT, PI


@dataclass(frozen=True)
class Placement:
    """Rotation, then translation. Float fields, so a WidthLaw can vary them by path.

    Rotation order: yaw first, around the object's own Z axis (for a gear, its
    rotation angle), then pitch and roll orient that axis:
    R = R_x(roll) @ R_y(pitch) @ R_z(yaw). This is the extrinsic convention of
    fn.rotation_matrix_from_euler(), the same as ArcCurve's.
    """

    x: float = 0.0
    y: float = 0.0
    z: float = 0.0
    roll: float = 0.0
    pitch: float = 0.0
    yaw: float = 0.0

    @property
    def translation(self) -> np.ndarray:
        return np.array([self.x, self.y, self.z])

    def rotation_matrix(self) -> np.ndarray:
        """R_x(roll) @ R_y(pitch) @ R_z(yaw), see fn.rotation_matrix_from_euler()."""
        return fn.rotation_matrix_from_euler(
            self.yaw, self.pitch, self.roll, extrinsic=True
        )

    def transformation_matrix(self) -> np.ndarray:
        T = np.eye(4)
        T[:3, :3] = self.rotation_matrix()
        T[:3, 3] = self.translation
        return T

    def Tm(self) -> np.ndarray:
        return self.transformation_matrix()

    @property
    def affine_matrix(self) -> np.ndarray:
        """(4, 4) homogeneous matrix; makes crv.AffineTransform.coerce() accept it."""
        return self.transformation_matrix()

    def to_affine_transform(self) -> crv.AffineTransform:
        """Return the placement as a curves AffineTransform."""
        return crv.AffineTransform(
            linear=self.rotation_matrix(), offset=self.translation
        )

    def T(self, np_point: np.ndarray) -> np.ndarray:
        points = np.asarray(np_point)
        return points @ self.rotation_matrix().T + self.translation

    @classmethod
    def from_rotation_matrix(
        cls, translation: np.ndarray, R: np.ndarray
    ) -> "Placement":
        """Build a Placement from a translation and a rotation matrix.

        R is expected as R_x(roll) @ R_y(pitch) @ R_z(yaw). At gimbal lock
        (pitch = +-pi/2, gear axis along X) roll is set to 0 and the rotation goes
        into yaw, see fn.euler_from_rotation_matrix().
        """
        yaw, pitch, roll = fn.euler_from_rotation_matrix(R, extrinsic=True)
        x, y, z = translation
        return cls(x, y, z, roll, pitch, yaw)

    def invert(self) -> "Placement":
        # R^-1 = R_z(-yaw) @ R_y(-pitch) @ R_x(-roll): the order is reversed,
        # so negating the angles is not the inverse.
        # Re-extract the angles from the transposed matrix instead.
        R_inv = self.rotation_matrix().T
        t_inv = -R_inv @ self.translation
        return Placement.from_rotation_matrix(t_inv, R_inv)

    def __call__(self, np_point: np.ndarray) -> np.ndarray:
        return self.T(np_point)

    def __mul__(self, other: "Placement") -> "Placement":
        T_result = self.transformation_matrix() @ other.transformation_matrix()
        return Placement.from_rotation_matrix(T_result[:3, 3], T_result[:3, :3])


@dataclass(frozen=True)
class ToothRange:
    """Which teeth exist, in phase units: 1 is one tooth, tooth k is centered on k."""

    start: float
    span: float | int

    def __post_init__(self):
        if self.span <= 0:
            raise ValueError(f"A ToothRange needs a positive span, got {self}.")
        halves = 2 * np.array([self.start, self.end])
        if np.any(np.abs(halves - np.round(halves)) > DELTA):
            raise NotImplementedError(
                "A ToothRange can only start and end at whole or half phases for now, "
                f"got {self}."
            )

    @property
    def end(self) -> float:
        return self.start + self.span

    def half_phases(self) -> tuple[int, int]:
        """Start and end, counted in half phases: tooth middles even, gaps odd."""
        return int(round(2 * self.start)), int(round(2 * self.end))


@dataclass(frozen=True)
class Closure:
    """Toothless parts before and after the ToothRange, in phase units.

    They continue at the height where the teeth end: root level if the range ends in
    a gap, tip level if it ends on a tooth. Any length is allowed.
    """

    before: float
    after: float

    def __post_init__(self):
        if self.before < 0 or self.after < 0:
            raise ValueError(f"Closure lengths can't be negative: {self}.")


@dataclass(frozen=True)
class HLimits:
    """Signed heights of the addendum, dedendum and outside lines, h_o < h_d < h_a.

    A standard tooth has h_d < 0. The GearDomain checks that they stay on the near
    side of the gear axis.
    """

    h_a: float
    h_d: float
    h_o: float

    def __post_init__(self):
        if not self.h_o < self.h_d < self.h_a:
            raise ValueError(f"HLimits need h_o < h_d < h_a, got {self}.")


@dataclass(frozen=True)
class Bend:
    curvature: float

    @property
    def radius(self) -> float:
        return 1 / self.curvature if self.curvature != 0 else float("inf")

    @property
    def r(self) -> float:
        # shorthand
        return self.radius

    @property
    def kappa(self) -> float:
        # shorthand for curvature
        return self.curvature

    @property
    def z_equiv(self) -> float:
        """Equivalent tooth count, signed, may be non-integer. Infinite for a rack."""
        return 2 / self.curvature if self.curvature != 0 else float("inf")

    @property
    def pitch_angle(self) -> float:
        return PI * self.curvature

    @property
    def center(self) -> np.ndarray:
        if self.curvature == 0:
            return np.array([0.0, 0.0, 0.0])
        return np.array([-self.radius, 0.0, 0.0])

    def transform_to_unit(self) -> Placement:
        return Placement(x=self.center[0])

    def transform_to_center(self) -> Placement:
        return Placement(x=-self.center[0])

    def c2u(self, points: np.ndarray) -> np.ndarray:
        """Transform points from center frame to unit frame."""
        T = self.transform_to_unit()
        return T(points)

    def u2c(self, points: np.ndarray) -> np.ndarray:
        """Transform points from unit frame to center frame."""
        T = self.transform_to_center()
        return T(points)

    def motion(self, phase: float) -> Placement:
        if self.curvature == 0:
            return Placement(y=phase * PI)
        # rotate around center
        angle = self.pitch_angle * phase
        return Placement(x=self.center[0], yaw=angle) * self.transform_to_center()

    def motion_center(self, phase: float) -> Placement:
        if self.curvature == 0:
            return Placement(y=phase * PI)
        # rotate around center (origin)
        angle = self.pitch_angle * phase
        return Placement(yaw=angle)


def default_h_o(z: int, h_d: float) -> float:
    """Default outside limit h_o of an external gear, below the dedendum h_d.

    At h = -2, or 0.5 below a deeper dedendum. On small gears halfway between the
    dedendum and the axis.
    """
    radius = z / 2
    h_o = min(h_d - 0.5, -2.0)
    if h_d <= -radius:
        # no room above the axis: left to GearDomain, which raises
        return h_o
    return max(h_o, (h_d - radius) / 2)


@dataclass(frozen=True)
class GearDomain:
    """Bend, tooth range, limits and gamma of one section, at unit module.

    Checked on construction: every limit stays on the near side of the gear axis
    (1 + kappa h > 0 on a plane), and teeth and closure fit on the gear.
    """

    range: ToothRange
    bend: Bend
    gamma: float
    h_limits: HLimits
    closure: Closure | None = None
    """None: fill up the circle, half before and half after. Nothing for a rack."""

    def __post_init__(self):
        if self.bend.kappa != 0:
            limits = self.h_limits
            for name in ("h_a", "h_d", "h_o"):
                h = getattr(limits, name)
                if self.axis_distance(h) <= DELTA:
                    raise ValueError(
                        f"{name}={h} reaches or passes the gear axis "
                        f"(pitch radius {self.r}, gamma {self.gamma})."
                    )
        closure = self.resolved_closure()
        total = closure.before + self.range.span + closure.after
        z = abs(self.bend.z_equiv)
        if total > z + DELTA:
            raise ValueError(
                f"Teeth and closure take up {total} tooth pitches, but only {z} fit "
                "on the gear."
            )

    @classmethod
    def create_external(
        cls,
        z: int,
        gamma: float = 0.0,
        h_a: float = 1.0,
        h_d: float = -1.2,
        h_o: float | None = None,
    ) -> "GearDomain":
        """Create the domain of a complete external gear.

        Parameters
        ----------
        z : int
            Number of teeth.
        gamma : float
            Half-cone angle.
        h_a, h_d : float
            Addendum and dedendum limits, signed heights at unit module.
        h_o : float or None
            Outside limit, None: see `default_h_o`.
        """
        return cls(
            range=ToothRange(-0.5, z),
            bend=Bend(2 / z),
            gamma=gamma,
            h_limits=HLimits(
                h_a=h_a, h_d=h_d, h_o=default_h_o(z, h_d) if h_o is None else h_o
            ),
        )

    def inside_out(self) -> "GearDomain":
        """Return the complement: the domain whose teeth are this one's gaps.

        An external gear becomes an inside ring and vice versa: kappa and gamma
        change sign (same pitch circle, the cone mirrored in z), and so does h, so
        the addendum and dedendum swap, h_a' = -h_d and h_d' = -h_a. The outside line
        has no counterpart (it would land above the new addendum); h_o' keeps its
        distance below the dedendum, h_d' - h_o' = h_d - h_o.

        Tooth range and closure are copied unchanged. The complement's tooth k is at
        this domain's gap, half a turn and half a pitch away, see the inside ring
        sides in flanks/involute.py.
        """
        limits = self.h_limits
        h_d = -limits.h_a
        return GearDomain(
            range=self.range,
            bend=Bend(-self.bend.kappa),
            gamma=-self.gamma,
            h_limits=HLimits(
                h_a=-limits.h_d, h_d=h_d, h_o=h_d - (limits.h_d - limits.h_o)
            ),
            closure=self.closure,
        )

    def axis_distance(self, h: float) -> float:
        """Distance of the point (h, 0, 0) from the gear axis, measured towards +h.

        Positive on the near side of the axis, where the hpv map is valid: on a plane
        that is 1 + kappa h > 0. Infinite for a rack.
        """
        if self.bend.kappa == 0:
            return float("inf")
        x = self.hpv_to_xyz_unit(np.array([h, 0.0, 0.0]))[0]
        return float(np.sign(self.r) * (x + self.r))

    def resolved_closure(self) -> Closure:
        """Return the closure, with the default worked out."""
        if self.closure is not None:
            return self.closure
        if self.bend.kappa == 0:
            return Closure(0.0, 0.0)
        # overlapping teeth are rejected in __post_init__
        rest = max(abs(self.bend.z_equiv) - self.range.span, 0.0)
        return Closure(rest / 2, rest / 2)

    def is_complete(self) -> bool:
        """Return True if teeth and closure together go around the full circle."""
        closure = self.resolved_closure()
        total = closure.before + self.range.span + closure.after
        return bool(total > abs(self.bend.z_equiv) - DELTA)

    @property
    def radius_sphere(self) -> float:
        if self.bend.curvature == 0:
            return float("inf")
        elif self.gamma == 0:
            return float("inf")
        else:
            return self.bend.radius / np.sin(self.gamma)

    @property
    def R(self) -> float:
        return self.radius_sphere

    @property
    def apex_height(self) -> float:
        if self.bend.kappa != 0 and self.gamma != 0:
            return self.R * np.cos(self.gamma)
        return float("inf")

    @property
    def r(self) -> float:
        return self.bend.radius

    @property
    def center_sphere(self) -> np.ndarray:
        if self.bend.kappa == 0:
            return np.array([0.0, 0.0, 0.0])
        if self.gamma == 0:
            return np.array([-self.r, 0.0, 0.0])
        return np.array([-self.r, 0.0, +self.apex_height])

    def xyz_to_hpv_unit(self, points: np.ndarray) -> np.ndarray:
        """hpv coordinates of unit-frame points, shape (3,) or (N, 3).

        See fn.xyz_to_hpv().
        """
        return fn.xyz_to_hpv(points, self.bend.kappa, self.gamma)

    def hpv_to_xyz_unit(self, hpv: np.ndarray) -> np.ndarray:
        """Inverse of `xyz_to_hpv_unit`: unit-frame points from hpv coordinates.

        Shape (3,) or (N, 3). p is not wrapped, so p -> p + 2*PI*|r| returns
        the same point. See fn.hpv_to_xyz().
        """
        return fn.hpv_to_xyz(hpv, self.bend.kappa, self.gamma)

    def hpv_to_xyz_center(self, hpv: np.ndarray) -> np.ndarray:
        """Inverse of `xyz_to_hpv_center`: center-frame points from hpv coordinates.

        Shape (3,) or (N, 3). p is not wrapped, so p -> p + 2*PI*|r| returns
        the same point.
        """
        return self.bend.u2c(self.hpv_to_xyz_unit(hpv))

    def xyz_to_hpv_center(self, points: np.ndarray) -> np.ndarray:
        """Center-frame points to hpv coordinates.

        Shape (3,) or (N, 3). p is not wrapped, so p -> p + 2*PI*|r| returns
        the same point.
        """
        return self.xyz_to_hpv_unit(self.bend.c2u(points))

    def phase_unit(self, points: np.ndarray) -> float | np.ndarray:
        """Compute the phase of a points defined in unit frame.

        The phase is the pitch coordinate in tooth units, p / PI (p is arc length).
        Returned modulo one tooth, in [0, 1).
        """
        t = self.xyz_to_hpv_unit(points)[..., 1] / PI
        ph = t - np.floor(t)
        return ph

    def phase_center(self, points: np.ndarray) -> float | np.ndarray:
        """Compute the phase of a points defined in center frame.

        See `phase_unit()`.
        """
        return self.phase_unit(self.bend.c2u(points))

    def h_of_s(self, curve: crv.Curve, s: float | np.ndarray) -> float | np.ndarray:
        """Height h of a unit-frame curve at parameter(s) s (may be outside [0, 1])."""
        h = self.xyz_to_hpv_unit(curve(s))[..., 0]
        return float(h) if h.ndim == 0 else h

    def p_of_s(self, curve: crv.Curve, s: float | np.ndarray) -> float | np.ndarray:
        """Pitch coordinate p of a unit-frame curve at s (may be outside [0, 1])."""
        p = self.xyz_to_hpv_unit(curve(s))[..., 1]
        return float(p) if p.ndim == 0 else p

    def s_at_h(
        self, curve: crv.Curve, h: float | np.ndarray, max_expand: int = 10
    ) -> float | np.ndarray:
        """Curve parameter s where a unit-frame curve reaches height h.

        The curve is assumed monotone in h. If h is beyond the curve's ends, the
        bracket grows past [0, 1] and the result is an extension (s < 0 or s > 1),
        using the curve's own extrapolation. If the extension turns back before the
        bracket closes (an involute at its base circle), the part up to the turning
        point is searched.

        An end within `end_tol` of h counts as reaching it. A curve that ends at an h
        extremum (a trochoid at its lowest point) can't be extrapolated beyond it,
        it turns back.

        An (N,) array of h gives an (N,) array, solved together: much faster than N
        calls. It raises if any of the heights can't be reached.
        """
        end_tol = 1e-12
        if np.ndim(h) > 0:
            return self._s_at_h_array(curve, np.asarray(h), max_expand, end_tol)

        def f(s):
            return self.h_of_s(curve, s) - h

        a, b = 0.0, 1.0
        fa, fb = f(a), f(b)
        if abs(fa) <= end_tol:
            return a
        if abs(fb) <= end_tol:
            return b
        width = 1.0
        for _ in range(max_expand):
            if fa * fb <= 0:
                return float(brentq(f, a, b))
            # monotone: the target lies past the end that is closer to it
            if abs(fa) < abs(fb):
                a -= width
                f_old, fa = fa, f(a)
                turned, outer, inner = abs(fa) > abs(f_old), a, 0.0
            else:
                b += width
                f_old, fb = fb, f(b)
                turned, outer, inner = abs(fb) > abs(f_old), b, 1.0
            if turned and fa * fb > 0:
                # it went away again: there is a turning point in between
                s_turn = _turning_point(f, inner, outer)
                if f(s_turn) * f(inner) <= 0:
                    return float(brentq(f, *sorted((s_turn, inner))))
                break
            width *= 2
        raise ValueError(f"Tooth side does not reach h={h} within its extrapolation.")

    def _s_at_h_array(
        self, curve: crv.Curve, h: np.ndarray, max_expand: int, end_tol: float
    ) -> np.ndarray:
        """Array form of `s_at_h`, the same steps for every element."""

        def f(s):
            return self.h_of_s(curve, s) - h

        h_ends = self.h_of_s(curve, np.array([0.0, 1.0]))
        a, b = np.zeros(h.shape), np.ones(h.shape)
        fa, fb = h_ends[0] - h, h_ends[1] - h
        # a hit on an end is a root there
        fa[np.abs(fa) <= end_tol] = 0.0
        fb[np.abs(fb) <= end_tol] = 0.0
        width = 1.0
        for _ in range(max_expand):
            is_open = ~(fa * fb <= 0)
            if not np.any(is_open):
                return fn.bracketed_roots(f, a, b, fa, fb)
            # monotone: the target lies past the end that is closer to it
            down = is_open & (np.abs(fa) < np.abs(fb))
            up = is_open & ~down
            a[down] -= width
            b[up] += width
            f_old = np.where(down, fa, fb)
            f_new = f(np.where(down, a, b))
            if np.any(is_open & (f_new * f_old > 0) & (np.abs(f_new) > np.abs(f_old))):
                # turned back, the scalar search handles that
                return np.array([self.s_at_h(curve, x, max_expand) for x in h])
            fa[down], fb[up] = f_new[down], f_new[up]
            width *= 2
        raise ValueError(
            f"Tooth side does not reach h={h[~(fa * fb <= 0)]} within its "
            "extrapolation."
        )

    def move_to_h_unit(self, point: np.ndarray, h: float) -> np.ndarray:
        """Return the unit-frame point moved to height h, keeping p and v."""
        hpv = self.xyz_to_hpv_unit(point)
        hpv[0] = h
        return self.hpv_to_xyz_unit(hpv)

    def h_curve_unit(self, p0: np.ndarray, p1: np.ndarray) -> crv.Curve:
        """Line of constant h from p0 to p1 in +p direction, unit frame.

        p0 and p1 are expected at the same h, on the carrier surface. On a plane or
        a sphere that is a circle around the gear axis at the points' height (z),
        on a rack a straight line.
        The curve always runs towards +p (the direction teeth are counted in): if p1
        is behind p0, it goes the long way around. A rack has no way around, that
        raises an error. Coinciding points give an inactive, zero-length line.
        """
        p0 = np.asarray(p0, dtype=float)
        p1 = np.asarray(p1, dtype=float)
        if np.linalg.norm(p1 - p0) < DELTA:
            return crv.LineCurve(p0, p0, active=False)
        dp = self.xyz_to_hpv_unit(p1)[1] - self.xyz_to_hpv_unit(p0)[1]
        if self.bend.kappa == 0:
            if dp < 0:
                raise ValueError("On a rack, p1 has to be ahead of p0 (+p direction).")
            return crv.LineCurve(p0, p1)
        return self._h_arc_unit(p0, (dp / abs(self.r)) % (2 * PI))

    def h_circle_unit(self, h: float) -> crv.Curve:
        """Full circle of constant h in +p direction, starting at p = 0, unit frame."""
        if self.bend.kappa == 0:
            raise ValueError("A rack has no full circle.")
        return self._h_arc_unit(self.move_to_h_unit(ORIGIN, h), 2 * PI)

    def _h_arc_unit(self, p0: np.ndarray, angle: float) -> crv.ArcCurve:
        """Arc of constant h from p0, in +p direction for a positive angle."""
        return crv.ArcCurve.from_point_center_angle(
            p0=p0,
            center=np.array([-self.r, 0.0, p0[2]]),
            angle=angle,
            axis=OUT * np.sign(self.r),  # +p is clockwise for an inside ring
        )

    def p_curve_unit(self, p0: np.ndarray, p1: np.ndarray) -> crv.Curve:
        """Line of constant p from p0 to p1, unit frame.

        p0 and p1 are expected at the same p, on the carrier surface. A straight line
        on a plane, an arc around the cone apex on a sphere.
        Coinciding points give an inactive, zero-length line.
        """
        if np.linalg.norm(p1 - p0) < DELTA:
            return crv.LineCurve(p0, p0, active=False)
        if self.bend.kappa == 0 or self.gamma == 0:
            return crv.LineCurve(p0, p1)
        return crv.ArcCurve.from_2_point_center(p0=p0, p1=p1, center=self.center_sphere)


def _turning_point(f, start, end) -> float:
    """Where f gets closest to zero, or furthest past it, between start and end.

    For an f that goes towards zero from start and turns back once. Good to about 1e-8,
    the limit of a minimum search.
    """
    sign = 1 if f(start) > 0 else -1
    result = minimize_scalar(
        lambda s: sign * f(s),
        bounds=sorted((start, end)),
        method="bounded",
        options={"xatol": 1e-10},
    )
    return float(result.x)
