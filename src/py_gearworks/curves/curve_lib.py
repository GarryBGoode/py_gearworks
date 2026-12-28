# Copyright 2026 Gergely Bencsik
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#     http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Curve library: concrete Curve and CurveChain implementations."""

import copy

import numpy as np

import py_gearworks.functions as fg
from py_gearworks.curves.curve_base import (
    AffineTransform,
    AnalyticCurve,
    Curve,
    CurveChain,
    CurveLenMap,
    PointTransform,
)
from py_gearworks.defs import DELTA, ORIGIN, OUT, PI, RIGHT, UP

__all__ = [
    "LineCurve",
    "PolyLineCurve",
    "ArcCurve",
    "InvoluteCurve",
    "SphericalInvoluteCurve",
    "OctoidCurve",
    "OctoidLineOfContactCurve",
    "RationalBezier",
    "RationalBezierChain",
    "CycloidCurve",
    "CycloidConicCurve",
    "CycloidLineCurve",
]


class LineCurve(Curve):
    """Class to represent a line as a Curve."""

    def __init__(self, p0=ORIGIN, p1=ORIGIN, active=True, enable_vectorize=False):
        # own copies: callers pass constants (UP, ORIGIN, ...) and trims / in-place
        # moves of the end points must not write through to them
        self.p0 = np.array(p0, dtype=float)
        self.p1 = np.array(p1, dtype=float)
        super().__init__(
            self.line_func,
            active,
            t0=0,
            t1=1,
            enable_vectorize=enable_vectorize,
        )

    def line_func(self, t):
        """Evaluate the line at parameter(s) t."""
        if isinstance(t, np.ndarray):
            return (1 - t)[:, np.newaxis] * self.p0[np.newaxis, :] + t[
                :, np.newaxis
            ] * self.p1[np.newaxis, :]
        else:
            return self.p0 * (1 - t) + self.p1 * t

    def _compute_lengths(self):
        """Return the exact length and the linear length map."""
        length = np.linalg.norm(self.p1 - self.p0) * np.abs(self.t_1 - self.t_0)
        return length, CurveLenMap(
            t=np.array([self.t_0, self.t_1]), s=np.array([0.0, 1.0])
        )

    def derivative(self, t, direction=0, n=1, delta=DELTA):
        """Exact derivative in s: p1 - p0 for n = 1, zero for higher orders."""
        d = (self.p1 - self.p0) * (self.t_1 - self.t_0) if n == 1 else np.zeros(3)
        return np.broadcast_to(d, np.shape(t) + (3,)).copy()

    def reverse(self):
        """Reverse the line in place by swapping its end points.

        LineCurve trims by moving p0 and p1 (see set_start_on), which assumes p0 is
        the start. Swapping t_0 and t_1 instead would break that.
        """
        self.p0, self.p1 = self.p1, self.p0
        self.update_lengths()

    def transformed(self, transform: PointTransform) -> Curve:
        """Transform the curve, returning an exact LineCurve."""
        affine = AffineTransform.coerce(transform)
        if affine is None:
            return super().transformed(transform)
        new_line = LineCurve(affine(self(0)), affine(self(1)), active=self.active)
        new_line.label = self.label
        return new_line

    def set_start_and_end_on(self, s0, s1):
        """Trim or extend the curve according to curve parameter s0 and s1."""
        self.p0, self.p1 = self(s0), self(s1)
        self.update_lengths()

    def set_start_on(self, s0):
        """Set the start point of the line based on the curve parameter s0."""
        self.p0 = self(s0)
        self.update_lengths()

    def set_end_on(self, s1):
        """Set the end point of the line based on the curve parameter s1."""
        self.p1 = self(s1)
        self.update_lengths()


class PolyLineCurve(CurveChain):
    """Class to represent a polyline as a Curve."""

    def __init__(self, points=None, active=True, enable_vectorize=False):
        if points is None:
            points = []
        lines = [LineCurve(points[i], points[i + 1]) for i in range(len(points) - 1)]
        super().__init__(*lines, active=active)


class ArcCurve(Curve):
    """Class to represent an arc as a Curve."""

    def __init__(
        self,
        radius=1.0,
        angle=PI / 2,
        center=ORIGIN,
        yaw=0.0,
        pitch=0.0,
        roll=0.0,
        active=True,
    ):
        self._radius = radius
        self._angle = angle
        self._center = center
        self._yaw = yaw
        self._pitch = pitch
        self._roll = roll
        self._rotmat = self.gen_rotmat()
        super().__init__(self.arcfunc, active=active, enable_vectorize=False)

    def gen_rotmat(self):
        """Generate the rotation matrix from yaw, pitch, and roll.

        Extrinsic convention, R = Rx(roll) @ Ry(pitch) @ Rz(yaw), see
        fg.rotation_matrix_from_euler(). Yaw turns the arc within its own plane.
        """
        return fg.rotation_matrix_from_euler(
            self._yaw, self._pitch, self._roll, extrinsic=True
        )

    def _circle_vector(self, phase):
        """Radius vector at angle(s) phase in the arc's own frame, rotated to world."""
        phase = np.asarray(phase)
        local = self._radius * np.stack(
            (np.cos(phase), np.sin(phase), np.zeros_like(phase)), axis=-1
        )
        return local @ self._rotmat.T

    def arcfunc(self, t):
        """Compute the point on the arc corresponding to the parameter t."""
        return self._circle_vector(self._angle * np.asarray(t)) + self._center

    def _compute_lengths(self):
        """Return the exact length and the linear length map."""
        length = np.abs(self._radius * self._angle * (self.t_1 - self.t_0))
        return length, CurveLenMap(
            t=np.array([self.t_0, self.t_1]), s=np.array([0.0, 1.0])
        )

    def derivative(self, t, direction=0, n=1, delta=DELTA):
        """Exact n-th derivative in s.

        With t = t_0 + s (t_1 - t_0), each derivative scales by the swept angle
        and turns the radius vector by 90 degrees.
        """
        sweep = self._angle * (self.t_1 - self.t_0)
        phase = self._angle * self.s2t(t) + n * PI / 2
        return sweep**n * self._circle_vector(phase)

    @property
    def radius(self):
        """Get the radius of the arc."""
        return self._radius

    @radius.setter
    def radius(self, value):
        self._radius = value
        if self.active:
            self.update_lengths()

    @property
    def r(self):
        """Alias for the radius of the arc."""
        return self._radius

    @property
    def angle(self):
        """Get the angle of the arc."""
        return self._angle

    @property
    def center(self):
        """Get the center of the arc."""
        return self._center

    @center.setter
    def center(self, value):
        """Set the center of the arc."""
        self._center = value

    @property
    def p0(self):
        """Get the start point of the arc."""
        return self(0)

    @property
    def p1(self):
        """Get the end point of the arc."""
        return self(1)

    @property
    def curvature(self):
        """Get the curvature of the arc."""
        return 1 / self._radius

    @property
    def revolutions(self):
        """Get the number of full revolutions of the arc."""
        return self._angle // (PI * 2)

    @property
    def axis(self):
        """Get the axis of the arc."""
        return self._rotmat @ OUT

    @property
    def roll(self):
        """Get the roll angle of the arc."""
        return self._roll

    @property
    def pitch(self):
        """Get the pitch angle of the arc."""
        return self._pitch

    @property
    def yaw(self):
        """Get the yaw angle of the arc."""
        return self._yaw

    @property
    def rotmat(self):
        """Get the rotation matrix of the arc."""
        return self._rotmat

    @rotmat.setter
    def rotmat(self, R):
        """Set the rotation matrix of the arc and update the corresponding Euler angles."""  # noqa: E501
        yaw, pitch, roll = fg.euler_from_rotation_matrix(R, extrinsic=True)
        self._rotmat = R
        self._yaw = yaw
        self._pitch = pitch
        self._roll = roll

    def gen_rotation_angles(self):
        """Generate the Euler angles (yaw, pitch, roll) from rot-matrix of the arc."""
        return np.array(fg.euler_from_rotation_matrix(self._rotmat, extrinsic=True))

    @classmethod
    def from_frame(cls, frame, radius=1.0, angle=PI / 2, center=ORIGIN, active=True):
        """Create an arc from its frame, a rotation matrix.

        The frame's columns are the directions x (center to the start point), y and
        z (the rotation axis), see fg.orthonormal_frame().
        """
        yaw, pitch, roll = fg.euler_from_rotation_matrix(frame, extrinsic=True)
        return cls(
            radius=radius,
            angle=angle,
            center=center,
            yaw=yaw,
            pitch=pitch,
            roll=roll,
            active=active,
        )

    @classmethod
    def from_2_point_center(
        cls, p0=RIGHT, p1=UP, center=ORIGIN, revolutions=0, active=True
    ):
        """Create an arc from two points and the center."""
        return cls.from_frame(
            fg.orthonormal_frame(p0 - center, np.cross(p0 - center, p1 - center)),
            radius=np.linalg.norm(p0 - center),
            angle=fg.angle_between_vectors(p0 - center, p1 - center)
            + revolutions * PI * 2,
            center=center,
            active=active,
        )

    @classmethod
    def from_2_point_curvature(
        cls, p0=RIGHT, p1=UP, curvature=1, axis=OUT, revolutions=0, active=True
    ):
        """Create an arc from two points and the curvature.

        See fg.arc_center_from_2_point_curvature() for the center.
        """
        center = fg.arc_center_from_2_point_curvature(p0, p1, curvature, axis)
        return cls.from_2_point_center(
            p0=p0, p1=p1, center=center, revolutions=revolutions, active=active
        )

    @classmethod
    def from_point_center_angle(
        cls, p0=RIGHT, center=ORIGIN, angle=PI / 2, axis=OUT, active=True
    ):
        """Create an arc from a point, the center, and the angle."""
        return cls.from_frame(
            fg.orthonormal_frame(p0 - center, axis),
            radius=np.linalg.norm(p0 - center),
            angle=angle,
            center=center,
            active=active,
        )

    @classmethod
    def from_radius_center_angle(
        cls,
        radius=1,
        center=ORIGIN,
        angle_start=0.0,
        angle_end=PI / 2,
        axis=OUT,
        active=True,
    ):
        """Create an arc from the radius, center, and start/end angles."""
        x = np.cross(UP, axis)
        if np.linalg.norm(x) == 0:
            x = OUT
        # in theory this should not return any yaw value
        _, pitch, roll = fg.euler_from_rotation_matrix(
            fg.orthonormal_frame(x, axis), extrinsic=True
        )
        return cls(
            radius=radius,
            angle=angle_end - angle_start,
            center=center,
            yaw=angle_start,
            pitch=pitch,
            roll=roll,
            active=active,
        )

    def transformed(self, transform: PointTransform) -> Curve:
        """Transform a copy. Exact ArcCurve for similarity transforms.

        The new arc covers the visible part only: it starts at the current start
        point and sweeps the current (trimmed, possibly reversed) angle, with t
        from 0 to 1. Under a reflection the rotation axis flips (pseudovector).
        """
        affine = AffineTransform.coerce(transform)
        if affine is None or not affine.is_similarity:
            return super().transformed(transform)
        sweep = self._angle * (self.t_1 - self.t_0)
        axis = affine.map_axis(self.axis)
        if sweep < 0:
            sweep, axis = -sweep, -axis
        new_arc = ArcCurve.from_point_center_angle(
            p0=affine(self(0)),
            center=affine(self._center),
            angle=sweep,
            axis=axis,
            active=self.active,
        )
        new_arc.label = self.label
        return new_arc


class InvoluteCurve(AnalyticCurve):
    """Involute of a circle, or Involute-trochoid."""

    def __init__(
        self,
        r=1,
        t0=0,
        t1=1,
        angle=0,
        v_offs=ORIGIN,
        z_offs=0,
        active=True,
        enable_vectorize=False,
    ):
        self.r = r
        self.angle = angle
        self.v_offs = v_offs
        self.z_offs = z_offs
        super().__init__(
            self.involute_func,
            active=active,
            t0=t0,
            t1=t1,
            enable_vectorize=enable_vectorize,
        )

    def involute_func(self, t):
        """Evaluate the involute curve at parameter t."""
        return fg.involute_circle(
            t, r=self.r, angle=self.angle, v_offs=self.v_offs, z_offs=self.z_offs
        )

    def natural_derivative(self, t, n=1):
        """Evaluate the n-th natural derivative of the involute curve at parameter t."""
        return fg.involute_circle_derivative(
            t, r=self.r, angle=self.angle, v_offs=self.v_offs, n=n
        )

    def speed(self, t):
        """Evaluate the speed of the involute curve at parameter t."""
        return fg.involute_circle_speed(t, r=self.r, v_offs=self.v_offs)

    def arc_length_at(self, t):
        """Evaluate the arc length of the involute curve at parameter t."""
        return fg.involute_circle_arc_length(t, r=self.r, v_offs=self.v_offs)

    def natural_from_arc_length(self, f, guess=None):
        """Evaluate the natural parameter t from the arc length f."""
        return fg.involute_circle_arc_length_inverse(
            f, r=self.r, v_offs=self.v_offs, guess=guess
        )

    @property
    def base_radius(self):
        """Return the base radius of the involute curve."""
        return self.r


class SphericalInvoluteCurve(AnalyticCurve):
    """Spherical involute (bevel flank), or spherical trochoid."""

    def __init__(
        self,
        r: float = 1,
        t0: float = 0,
        t1: float = 1,
        angle: float = 0,
        c_sphere: float = 1,
        v_offs: np.ndarray = ORIGIN,
        z_offs: float = 0,
        active: bool = True,
        enable_vectorize: bool = False,
    ):
        self.r = r
        self.angle = angle
        self.c_sphere = c_sphere
        self.v_offs = v_offs
        self.z_offs = z_offs
        super().__init__(
            self.involute_func,
            active,
            t0,
            t1,
            enable_vectorize=enable_vectorize,
        )

    @classmethod
    def crown_rack_flank(
        cls,
        sphere_radius: float,
        pressure_angle: float,
        angle: float = 0.0,
        t0: float = -1.0,
        t1: float = 1.0,
        active=True,
    ) -> "SphericalInvoluteCurve":
        """Make the tooth flank of the spherical involute crown gear.

        The crown gear is the reference rack of spherical involute bevel gears.
        The sphere is centered at the origin, the crown gear's pitch circle is the
        equator (XY plane). The crown gear's base cone has half-angle
        pi/2 - pressure_angle (sin(base) = sin(pi/2) cos(alpha)), so its base circle
        has radius R cos(alpha) in the plane z = -R sin(alpha). The flank is the
        spherical involute of that circle, the curved counterpart of the straight
        rack flank (a great circle would give the octoid instead).

        The rack parameter t keeps the convention of the original rack function:
        the great-circle plane rolls by t around Z and the point moves along it by
        t cos(alpha), with the pitch point at t = 0, at azimuth `angle`. The
        involute's own roll angle is t - t_c, t_c = -pi / (2 cos(alpha)), where the
        point reaches the base circle.

        Parameters
        ----------
        sphere_radius : float
            Sphere radius R (crown gear pitch radius).
        pressure_angle : float
            Pressure angle alpha.
        angle : float
            Azimuth of the pitch point (t = 0).
        t0, t1 : float
            Range of the rack parameter t.
        """
        R, alpha = sphere_radius, pressure_angle
        t_cusp = -PI / (2 * np.cos(alpha))
        return cls(
            r=R * np.cos(alpha),
            t0=t0 - t_cusp,
            t1=t1 - t_cusp,
            angle=angle + PI / 2 + t_cusp,
            c_sphere=1 / R,
            z_offs=-R * np.sin(alpha),
            active=active,
        )

    def involute_func(self, t):
        """Evaluate the spherical involute at natural parameter(s) t."""
        return fg.involute_sphere(
            t,
            r=self.r,
            C=self.c_sphere,
            angle=self.angle,
            v_offs=self.v_offs,
            z_offs=self.z_offs,
        )

    def natural_derivative(self, t, n=1):
        """Return the exact n-th derivative in natural parameter t."""
        return fg.involute_sphere_derivative(
            t, r=self.r, C=self.c_sphere, angle=self.angle, v_offs=self.v_offs, n=n
        )

    def speed(self, t):
        """Return the exact speed ``|dp/dt|`` at natural parameter(s) t."""
        return fg.involute_sphere_speed(
            t, r=self.r, C=self.c_sphere, v_offs=self.v_offs
        )

    def arc_length_at(self, t):
        """Return the exact arc length antiderivative F(t)."""
        return fg.involute_sphere_arc_length(
            t, r=self.r, C=self.c_sphere, v_offs=self.v_offs
        )

    def natural_from_arc_length(self, f, guess=None):
        """Return the natural parameter t where arc_length_at(t) == f.

        Closed-form inverse. With v_offs normal to the rolling plane there is none,
        and it falls back to the Newton solver of AnalyticCurve.
        """
        try:
            return fg.involute_sphere_arc_length_inverse(
                f, r=self.r, C=self.c_sphere, v_offs=self.v_offs
            )
        except ValueError:
            # offset normal to the rolling plane: no closed form
            return super().natural_from_arc_length(f, guess)

    @property
    def center(self):
        """Center of the sphere the curve lies on, on the Z axis."""
        return (
            np.sqrt(self.R**2 - self.r**2) * np.sign(self.c_sphere) + self.z_offs
        ) * OUT

    @property
    def center_sphere(self):
        """Alias of center."""
        return self.center

    @property
    def R(self):
        """Sphere radius, 1 / c_sphere."""
        return 1 / self.c_sphere

    @property
    def base_radius(self):
        """Radius of the base circle, r."""
        return self.r


class OctoidCurve(AnalyticCurve):
    """Octoidal bevel flank.

    Analytic derivatives. The arc length has no closed form, so the sampled length
    map is used.
    """

    def __init__(
        self,
        r=1.0,
        t0=0.0,
        t1=1.0,
        angle=0.0,
        c_sphere=1.0,
        alpha=20 * PI / 180,
        v_offs=ORIGIN,
        z_offs=0.0,
        active=True,
        enable_vectorize=False,
    ):
        self.r = r
        self.angle = angle
        self.c_sphere = c_sphere
        self.v_offs = v_offs
        self.z_offs = z_offs
        self.alpha = alpha
        super().__init__(
            self.octoid_func,
            active,
            t0,
            t1,
            enable_vectorize=enable_vectorize,
        )

    def octoid_func(self, t):
        """Evaluate the octoid at rolling parameter(s) t."""
        return fg.octoid(
            t,
            base_rad=self.r,
            sphere_rad=1 / self.c_sphere,
            alpha=self.alpha,
            angle=self.angle,
            v_offs=self.v_offs,
            z_offs=self.z_offs,
        )

    def has_exact_length(self) -> bool:
        """Return False: the octoid has no closed-form arc length."""
        return False

    def natural_derivative(self, t, n=1):
        """Return the exact n-th derivative in rolling parameter t."""
        return fg.octoid_derivative(
            t,
            base_rad=self.r,
            sphere_rad=1 / self.c_sphere,
            alpha=self.alpha,
            angle=self.angle,
            n=n,
        )

    @property
    def center(self):
        """Center of the sphere the curve lies on, on the Z axis."""
        return (
            np.sqrt(self.R**2 - self.r**2) * np.sign(self.c_sphere) + self.z_offs
        ) * OUT

    @property
    def center_sphere(self):
        """Alias of center."""
        return self.center

    @property
    def R(self):
        """Sphere radius, 1 / c_sphere."""
        return 1 / self.c_sphere

    @property
    def base_radius(self):
        """Radius of the base circle, r."""
        return self.r


class OctoidLineOfContactCurve(AnalyticCurve):
    """Line of contact (path of contact) of octoidal bevel gears.

    The figure-eight path on the sphere. Analytic derivatives. The arc length is an
    elliptic integral of the third kind (see octoid_line_of_contact_derivative()),
    so the sampled length map is used.

    Parameters match OctoidCurve: r base radius, c_sphere = 1 / sphere radius,
    alpha pressure angle, angle rotation around Z, t0, t1 range of the rolling
    parameter.
    """

    def __init__(
        self,
        r=1.0,
        t0=-0.5,
        t1=0.5,
        angle=0.0,
        c_sphere=1.0,
        alpha=20 * PI / 180,
        active=True,
    ):
        self.r = r
        self.angle = angle
        self.c_sphere = c_sphere
        self.alpha = alpha
        super().__init__(self.contact_func, active, t0, t1, enable_vectorize=False)

    def contact_func(self, t):
        """Evaluate the line of contact at rolling parameter(s) t."""
        return fg.octoid_line_of_contact(
            t,
            base_rad=self.r,
            sphere_rad=1 / self.c_sphere,
            alpha=self.alpha,
            angle=self.angle,
        )

    def has_exact_length(self) -> bool:
        """Return False: the arc length has no closed form."""
        return False

    def natural_derivative(self, t, n=1):
        """Return the exact n-th derivative in rolling parameter t."""
        return fg.octoid_line_of_contact_derivative(
            t,
            base_rad=self.r,
            sphere_rad=1 / self.c_sphere,
            alpha=self.alpha,
            angle=self.angle,
            n=n,
        )

    @property
    def R(self):
        """Sphere radius, 1 / c_sphere."""
        return 1 / self.c_sphere

    @property
    def center(self):
        """Center of the sphere the curve lies on, on the Z axis."""
        return np.sqrt(self.R**2 - self.r**2) * OUT


class RationalBezier(Curve):
    """A single rational Bézier segment (Bézier curve with weights).

    Chains of segments are RationalBezierChain.

    Parameters
    ----------
    points : np.ndarray
        Control points, shape (n, 3). The degree is n - 1.
    weights : np.ndarray
        Weights of the control points, shape (n,).
    active : bool
        False marks a degenerate (e.g. zero-length) curve.
    """

    def __init__(self, points, weights, active=True):
        self.points = points
        self.weights = weights
        super().__init__(self.function, active, t0=0, t1=1, enable_vectorize=False)

    def function(self, t):
        """Evaluate the rational Bézier at natural parameter(s) t in [0, 1]."""
        return fg.ratbezier(t, self.points, self.weights)

    def reverse(self):
        """Reverse the curve in place by flipping the control points and weights.

        Flipping maps the natural parameter t to 1 - t, so the trim range and the
        length map are mapped the same way.
        """
        self.points = np.flip(self.points, axis=0)
        self.weights = np.flip(self.weights, axis=0)
        self.t_0, self.t_1 = 1 - self.t_1, 1 - self.t_0
        if self._len_map is not None:
            self._len_map = CurveLenMap(
                t=1 - self._len_map.t[::-1], s=1 - self._len_map.s[::-1]
            )

    def reversed(self) -> "RationalBezier":
        """Return a new curve that is the reverse of this one."""
        new_curve = copy.deepcopy(self)
        new_curve.reverse()
        return new_curve

    @property
    def n_points(self):
        """Number of control points, degree + 1."""
        return self.points.shape[0]

    def transform(self, transform):
        """Transform the control points in place.

        transform maps an (n, 3) array of points. The weights stay, which is exact
        for affine transforms.
        """
        self.points = transform(self.points)
        if self.active:
            self.update_lengths()

    def transformed(self, transform: PointTransform) -> Curve:
        """Return a transformed copy.

        Exact RationalBezier for any affine transform: the control points are
        transformed, the weights stay.
        """
        affine = AffineTransform.coerce(transform)
        if affine is None:
            return super().transformed(transform)
        new_curve = copy.deepcopy(self)
        new_curve.points = affine(self.points)
        if new_curve.active:
            new_curve.update_lengths()
        return new_curve


class RationalBezierChain(CurveChain):
    """A CurveChain of RationalBezier segments.

    Equivalent to a B-spline with internal knots of full multiplicity, but stored as
    segments, and the degree can change from segment to segment. Neighbouring
    segments share their end control point, which appears once in points and
    weights.
    """

    def __init__(self, *curves: "RationalBezier", active=True, periodic=False):
        super().__init__(*curves, active=active, periodic=periodic)
        self.curves: list[RationalBezier]

    @property
    def n_points(self):
        """Sum of the segments' control point counts (shared points counted twice).

        This is larger than len(points) by the number of segments - 1.
        """
        return sum([curve.n_points for curve in self.curves])

    @property
    def points(self):
        """Control points of the chain, shared segment end points once, (N, 3).

        Setting it needs an array of the same shape and writes into the segments.
        """
        out_arr = np.concatenate([curve.points[:-1] for curve in self.curves])
        out_arr = np.append(out_arr, self.curves[-1].points[-1, np.newaxis], axis=0)
        return out_arr

    @points.setter
    def points(self, newpoints):
        if newpoints.shape != self.points.shape:
            raise ValueError("New points shape must match the old one")
        for k, curve in enumerate(self.curves):
            # break points start with 0 which is the first point
            idx = self.segment_breaks[k]
            curve.points = newpoints[idx : idx + curve.n_points]
            if curve.active:
                curve.update_lengths()

    @property
    def weights(self):
        """Weights of the chain, matching points, shape (N,)."""
        out_arr = np.concatenate([curve.weights[:-1] for curve in self.curves])
        out_arr = np.append(out_arr, self.curves[-1].weights[-1, np.newaxis], axis=0)
        return out_arr

    @property
    def segment_breaks(self):
        """Index into points where each segment starts, plus the last index.

        Segment k uses points[segment_breaks[k] : segment_breaks[k + 1] + 1].
        """
        out_arr = np.array([0])
        for curve in self.curves:
            out_arr = np.append(out_arr, curve.n_points - 1 + out_arr[-1])
        return out_arr

    def enforce_continuity(self):
        """Make neighbouring segments share their joining point and weight, in place.

        Each joint gets the average of the two segments' end values. A closed chain
        also joins its last segment to the first.
        """
        for curve1, curve2 in zip(self.curves[:-1], self.curves[1:], strict=True):
            midpoints = (curve1.points[-1] + curve2.points[0]) / 2
            midweights = (curve1.weights[-1] + curve2.weights[0]) / 2
            curve1.points[-1] = midpoints
            curve2.points[0] = midpoints
            curve1.weights[-1] = midweights
            curve2.weights[0] = midweights
        if self.is_closed:
            midpoints = (self.curves[-1].points[-1] + self.curves[0].points[0]) / 2
            midweights = (self.curves[-1].weights[-1] + self.curves[0].weights[0]) / 2
            self.curves[-1].points[-1] = midpoints
            self.curves[0].points[0] = midpoints
            self.curves[-1].weights[-1] = midweights
            self.curves[0].weights[0] = midweights

    def update_inactive_continuity(self):
        """Collapse each inactive segment onto its start point, in place.

        All control points of an inactive (degenerate) segment are set to the
        chain's point at that segment's start, so it stays a zero-length piece
        connected to its neighbours.
        """
        for k in range(len(self.curves)):
            if not self.curves[k].active:
                p = self(self.get_s_for_index(k)[0])
                for j in range(self.curves[k].points.shape[0]):
                    self.curves[k].points[j] = p

    @classmethod
    def from_points(cls, points, segment_breaks, weights=None, active=True):
        """Make a chain from shared control points and segment breaks.

        Parameters
        ----------
        points : np.ndarray
            Control points of the whole chain, shape (N, 3), shared segment end
            points once.
        segment_breaks : array_like of int
            Index into points where each segment starts, plus the last index (see
            the segment_breaks property).
        weights : np.ndarray, optional
            Weights, shape (N,). Default: all 1 (non-rational).
        active : bool
            Passed to the chain and every segment.
        """
        if weights is None:
            weights = np.ones(points.shape[0])
        curves = []
        for k in range(len(segment_breaks) - 1):
            curves.append(
                RationalBezier(
                    points[segment_breaks[k] : segment_breaks[k + 1] + 1],
                    weights[segment_breaks[k] : segment_breaks[k + 1] + 1],
                    active=active,
                )
            )
        return cls(*curves, active=active)

    def transform(self, transform):
        """Transform every segment in place.

        See RationalBezier.transform().
        """
        for curve in self.curves:
            curve.transform(transform)

    def transformed(self, transform):
        """Return a new chain with every segment transformed."""
        copy = self.copy()
        copy.transform(transform)
        return copy

    @classmethod
    def from_curve_chain(cls, curve_chain: CurveChain):
        """Make a chain from a CurveChain whose segments are all RationalBezier.

        The segments are used as they are, not copied.

        Raises
        ------
        ValueError
            If a segment is not a RationalBezier.
        """
        check = all(
            [isinstance(curve, RationalBezier) for curve in curve_chain.get_segments()]
        )
        if not check:
            raise ValueError("All curves of chain must be RationalBezier curves")
        else:
            return cls(*curve_chain.get_segments(), active=curve_chain.active)


class CycloidCurve(AnalyticCurve):
    """Epicycloid (rc > 0) or hypocycloid (rc < 0) of a circle rolling on a circle.

    A circle of radius rc rolls on a base circle of radius rb. With v_offs, the curve
    is the trochoid of a point attached to the rolling circle. Exact arc length and
    derivatives.
    """

    def __init__(
        self,
        rb: float = 1,
        rc: float = 1,
        angle: float = 0,
        v_offs=ORIGIN,
        z_offs: float = 0,
        t0=0,
        t1=1,
        active=True,
        enable_vectorize=False,
    ):
        self.rb = rb
        self.rc = rc
        self.angle = angle
        self.v_offs = v_offs
        self.z_offs = z_offs

        super().__init__(
            self.cycloid_func,
            active=active,
            t0=t0,
            t1=t1,
            enable_vectorize=enable_vectorize,
        )

    def cycloid_func(self, t):
        """Evaluate the cycloid at rolling angle(s) t."""
        return fg.cycloid_circle(
            t,
            rb=self.rb,
            rc=self.rc,
            angle=self.angle,
            v_offs=self.v_offs,
            z_offs=self.z_offs,
        )

    def natural_derivative(self, t, n=1):
        """Return the exact n-th derivative in rolling angle t."""
        return fg.cycloid_circle_derivative(
            t, rb=self.rb, rc=self.rc, angle=self.angle, v_offs=self.v_offs, n=n
        )

    def speed(self, t):
        """Return the exact speed ``|dp/dt|`` at rolling angle(s) t."""
        return fg.cycloid_circle_speed(t, rb=self.rb, rc=self.rc, v_offs=self.v_offs)

    def arc_length_at(self, t):
        """Return the exact arc length antiderivative F(t)."""
        return fg.cycloid_circle_arc_length(
            t, rb=self.rb, rc=self.rc, v_offs=self.v_offs
        )


class CycloidConicCurve(AnalyticCurve):
    """Conic (spherical) cycloid of a cone rolling on a base cone.

    Analytic derivatives. The arc length is exact without v_offs; with it the
    sampled length map is used (the arc length of the trochoid is a general elliptic
    integral).
    """

    def __init__(
        self,
        rb: float = 1,
        rc: float = 1,
        angle: float = 0,
        C: float = 0.5,
        v_offs=ORIGIN,
        z_offs: float = 0,
        t0=0,
        t1=1,
        active=True,
        enable_vectorize=False,
    ):
        self.rb = rb
        self.rc = rc
        self.angle = angle
        self.v_offs = v_offs
        self.z_offs = z_offs
        self.C = C

        super().__init__(
            self.cycloid_func,
            active=active,
            t0=t0,
            t1=t1,
            enable_vectorize=enable_vectorize,
        )

    @property
    def R(self):
        """Sphere radius, 1 / C."""
        return 1 / self.C

    def cycloid_func(self, t):
        """Evaluate the conic cycloid at rolling angle(s) t."""
        return fg.cycloid_cone(
            t,
            rb=self.rb,
            rc=self.rc,
            C=self.C,
            angle=self.angle,
            v_offs=self.v_offs,
            z_offs=self.z_offs,
        )

    def has_exact_length(self) -> bool:
        """Return True if v_offs has no x or y component (true cycloid)."""
        return not np.any(np.asarray(self.v_offs)[:2] != 0)

    def natural_derivative(self, t, n=1):
        """Return the exact n-th derivative in rolling angle t."""
        return fg.cycloid_cone_derivative(
            t,
            rb=self.rb,
            rc=self.rc,
            C=self.C,
            angle=self.angle,
            v_offs=self.v_offs,
            n=n,
        )

    def speed(self, t):
        """Return the exact speed ``|dp/dt|`` at rolling angle(s) t."""
        return fg.cycloid_cone_speed(
            t, rb=self.rb, rc=self.rc, C=self.C, v_offs=self.v_offs
        )

    def arc_length_at(self, t):
        """Return the exact arc length antiderivative F(t), without v_offs."""
        return fg.cycloid_cone_arc_length(t, rb=self.rb, rc=self.rc, C=self.C)


class CycloidLineCurve(AnalyticCurve):
    """Cycloid of a circle rolling on a straight line, the Y axis.

    The limit of CycloidCurve for an infinite base circle, but the parameter is the
    rolling circle's own angle. rc > 0 rolls on the +X side, rc < 0 on the -X side.
    With v_offs, the curve is the trochoid of a point attached to the rolling circle.
    Exact arc length and derivatives.
    """

    def __init__(
        self,
        rc: float = 1,
        y_offs: float = 0,
        v_offs=ORIGIN,
        z_offs: float = 0,
        t0=0,
        t1=1,
        active=True,
        enable_vectorize=False,
    ):
        self.rc = rc
        self.y_offs = y_offs
        self.v_offs = v_offs
        self.z_offs = z_offs

        super().__init__(
            self.cycloid_func,
            active=active,
            t0=t0,
            t1=t1,
            enable_vectorize=enable_vectorize,
        )

    def cycloid_func(self, t):
        """Evaluate the cycloid at rolling angle(s) t."""
        return fg.cycloid_line(
            t, rc=self.rc, y_offs=self.y_offs, v_offs=self.v_offs, z_offs=self.z_offs
        )

    def natural_derivative(self, t, n=1):
        """Return the exact n-th derivative in rolling angle t."""
        return fg.cycloid_line_derivative(t, rc=self.rc, v_offs=self.v_offs, n=n)

    def speed(self, t):
        """Return the exact speed ``|dp/dt|`` at rolling angle(s) t."""
        return fg.cycloid_line_speed(t, rc=self.rc, v_offs=self.v_offs)

    def arc_length_at(self, t):
        """Return the exact arc length antiderivative F(t)."""
        return fg.cycloid_line_arc_length(t, rc=self.rc, v_offs=self.v_offs)
