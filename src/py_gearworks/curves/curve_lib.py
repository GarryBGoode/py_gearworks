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

import numpy as np
from scipy.spatial.transform import Rotation as scp_Rotation

from py_gearworks.defs import *
from py_gearworks.function_generators import *
import copy

from py_gearworks.curves.curve_base import (
    AffineTransform,
    AnalyticCurve,
    Curve,
    CurveChain,
    CurveLenMap,
    PointTransform,
)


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
        if isinstance(t, np.ndarray):
            return (1 - t)[:, np.newaxis] * self.p0[np.newaxis, :] + t[
                :, np.newaxis
            ] * self.p1[np.newaxis, :]
        else:
            return self.p0 * (1 - t) + self.p1 * t

    def update_lengths(self):
        self.length = np.linalg.norm(self.p1 - self.p0) * np.abs(self.t_1 - self.t_0)
        self.len_map = CurveLenMap(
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
        """Transformed copy. Exact LineCurve for any affine transform."""
        affine = AffineTransform.coerce(transform)
        if affine is None:
            return super().transformed(transform)
        new_line = LineCurve(affine(self(0)), affine(self(1)), active=self.active)
        new_line.label = self.label
        return new_line

    def set_start_and_end_on(self, s0, s1):
        self.p0, self.p1 = self(s0), self(s1)
        self.update_lengths()

    def set_start_on(self, s0):
        self.p0 = self(s0)
        self.update_lengths()

    def set_end_on(self, s1):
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
        return scp_Rotation.from_euler(
            "zyx", [self._yaw, self._pitch, self._roll]
        ).as_matrix()

    def _circle_vector(self, phase):
        """Radius vector at angle(s) phase in the arc's own frame, rotated to world."""
        phase = np.asarray(phase)
        local = self._radius * np.stack(
            (np.cos(phase), np.sin(phase), np.zeros_like(phase)), axis=-1
        )
        return local @ self._rotmat.T

    def arcfunc(self, t):
        return self._circle_vector(self._angle * np.asarray(t)) + self._center

    def update_lengths(self):
        self.length = np.abs(self._radius * self._angle * (self.t_1 - self.t_0))
        self.len_map = CurveLenMap(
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
        return self._radius

    @radius.setter
    def radius(self, value):
        self._radius = value
        if self.active:
            self.update_lengths()

    @property
    def r(self):
        return self._radius

    @property
    def angle(self):
        return self._angle

    @property
    def center(self):
        return self._center

    @center.setter
    def center(self, value):
        self._center = value

    @property
    def p0(self):
        return self(0)

    @property
    def p1(self):
        return self(1)

    @property
    def curvature(self):
        return 1 / self._radius

    @property
    def revolutions(self):
        return self._angle // (PI * 2)

    @property
    def axis(self):
        return self._rotmat @ OUT

    @property
    def roll(self):
        return self._roll

    @property
    def pitch(self):
        return self._pitch

    @property
    def yaw(self):
        return self._yaw

    @property
    def rotmat(self):
        return self._rotmat

    @rotmat.setter
    def rotmat(self, R):
        yaw, pitch, roll = scp_Rotation.from_matrix(R).as_euler("zyx")
        self._rotmat = R
        self._yaw = yaw
        self._pitch = pitch
        self._roll = roll

    def gen_rotation_angles(self):
        return scp_Rotation.from_matrix(self._rotmat).as_euler("zyx")

    @classmethod
    def from_2_point_center(
        cls, p0=RIGHT, p1=UP, center=ORIGIN, revolutions=0, active=True
    ):
        r = np.linalg.norm(p0 - center)
        x = normalize_vector(p0 - center)
        z = normalize_vector(np.cross(p0 - center, p1 - center))
        y = np.cross(z, x)
        R = np.transpose(np.array([x, y, z]))
        yaw, pitch, roll = scp_Rotation.from_matrix(R).as_euler("zyx")
        return cls(
            radius=r,
            angle=angle_between_vectors(p0 - center, p1 - center)
            + revolutions * PI * 2,
            center=center,
            yaw=yaw,
            pitch=pitch,
            roll=roll,
            active=active,
        )

    @classmethod
    def from_2_point_curvature(
        cls, p0=RIGHT, p1=UP, curvature=1, axis=OUT, revolutions=0, active=True
    ):
        r = 1 / curvature
        if any((p1 - p0) != 0):
            dp = normalize_vector(p1 - p0)
        else:
            # this is baaad but can't deal with it rn
            dp = UP

        axis = normalize_vector(axis - np.dot(axis, dp) * dp)

        if abs(r) < np.linalg.norm(p1 - p0) / 2:
            r = np.linalg.norm(p1 - p0) / 2 * np.sign(r)

        h = np.sqrt(r**2 - (np.linalg.norm(p1 - p0) / 2) ** 2) * np.sign(r)

        center = (p0 + p1) / 2 - np.cross(dp, axis) * h
        return cls.from_2_point_center(
            p0=p0, p1=p1, center=center, revolutions=revolutions, active=active
        )

    @classmethod
    def from_point_center_angle(
        cls, p0=RIGHT, center=ORIGIN, angle=PI / 2, axis=OUT, active=True
    ):
        r = np.linalg.norm(p0 - center)
        x = normalize_vector(p0 - center)
        y = normalize_vector(np.cross(axis, x))
        z = np.cross(x, y)
        R = np.transpose(np.array([x, y, z]))
        yaw, pitch, roll = scp_Rotation.from_matrix(R).as_euler("zyx")
        return cls(
            radius=r,
            angle=angle,
            center=center,
            yaw=yaw,
            pitch=pitch,
            roll=roll,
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
        z = axis
        x = np.cross(UP, z)
        if np.linalg.norm(x) == 0:
            x = OUT
        else:
            x = normalize_vector(x)
        y = np.cross(z, x)
        R = np.transpose(np.array([x, y, z]))
        # in theory this should not return any yaw value
        yaw, pitch, roll = scp_Rotation.from_matrix(R).as_euler("zyx")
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
        """Transformed copy. Exact ArcCurve for similarity transforms.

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
    """Involute of a circle, or with v_offs, the trochoid of a point attached to the
    rolling tangent line (undercut). Exact arc length and derivatives."""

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
        return involute_circle(
            t, r=self.r, angle=self.angle, v_offs=self.v_offs, z_offs=self.z_offs
        )

    def natural_derivative(self, t, n=1):
        return involute_circle_derivative(
            t, r=self.r, angle=self.angle, v_offs=self.v_offs, n=n
        )

    def speed(self, t):
        return involute_circle_speed(t, r=self.r, v_offs=self.v_offs)

    def arc_length_at(self, t):
        return involute_circle_arc_length(t, r=self.r, v_offs=self.v_offs)

    def natural_from_arc_length(self, f, guess=None):
        return involute_circle_arc_length_inverse(
            f, r=self.r, v_offs=self.v_offs, guess=guess
        )

    @property
    def base_radius(self):
        return self.r


class SphericalInvoluteCurve(AnalyticCurve):
    """Spherical involute (bevel flank), or with v_offs, the spherical trochoid of a
    point attached to the rolling great-circle plane (bevel undercut). Exact arc
    length and derivatives."""

    def __init__(
        self,
        r=1,
        t0=0,
        t1=1,
        angle=0,
        c_sphere=1,
        v_offs=ORIGIN,
        z_offs=0,
        active=True,
        enable_vectorize=False,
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
        """Tooth flank of the spherical involute crown gear: the reference rack of
        spherical involute bevel gears.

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
        return involute_sphere(
            t,
            r=self.r,
            C=self.c_sphere,
            angle=self.angle,
            v_offs=self.v_offs,
            z_offs=self.z_offs,
        )

    def natural_derivative(self, t, n=1):
        return involute_sphere_derivative(
            t, r=self.r, C=self.c_sphere, angle=self.angle, v_offs=self.v_offs, n=n
        )

    def speed(self, t):
        return involute_sphere_speed(t, r=self.r, C=self.c_sphere, v_offs=self.v_offs)

    def arc_length_at(self, t):
        return involute_sphere_arc_length(
            t, r=self.r, C=self.c_sphere, v_offs=self.v_offs
        )

    def natural_from_arc_length(self, f, guess=None):
        try:
            return involute_sphere_arc_length_inverse(
                f, r=self.r, C=self.c_sphere, v_offs=self.v_offs
            )
        except ValueError:
            # offset normal to the rolling plane: no closed form
            return super().natural_from_arc_length(f, guess)

    @property
    def center(self):
        return (
            np.sqrt(self.R**2 - self.r**2) * np.sign(self.c_sphere) + self.z_offs
        ) * OUT

    @property
    def center_sphere(self):
        return self.center

    @property
    def R(self):
        return 1 / self.c_sphere

    @property
    def base_radius(self):
        return self.r


class OctoidCurve(AnalyticCurve):
    """Octoidal bevel flank. Analytic derivatives; the arc length has no closed form,
    so the sampled length map is used."""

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
        return octoid(
            t,
            base_rad=self.r,
            sphere_rad=1 / self.c_sphere,
            alpha=self.alpha,
            angle=self.angle,
            v_offs=self.v_offs,
            z_offs=self.z_offs,
        )

    def has_exact_length(self) -> bool:
        return False

    def natural_derivative(self, t, n=1):
        return octoid_derivative(
            t,
            base_rad=self.r,
            sphere_rad=1 / self.c_sphere,
            alpha=self.alpha,
            angle=self.angle,
            n=n,
        )

    @property
    def center(self):
        return (
            np.sqrt(self.R**2 - self.r**2) * np.sign(self.c_sphere) + self.z_offs
        ) * OUT

    @property
    def center_sphere(self):
        return self.center

    @property
    def R(self):
        return 1 / self.c_sphere

    @property
    def base_radius(self):
        return self.r


class OctoidLineOfContactCurve(AnalyticCurve):
    """Line of contact (path of contact) of octoidal bevel gears: the figure-eight
    path on the sphere. Analytic derivatives; the arc length is an elliptic integral
    of the third kind (see octoid_line_of_contact_derivative()), so the sampled
    length map is used.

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
        super().__init__(
            self.contact_func, active, t0, t1, enable_vectorize=False
        )

    def contact_func(self, t):
        return octoid_line_of_contact(
            t,
            base_rad=self.r,
            sphere_rad=1 / self.c_sphere,
            alpha=self.alpha,
            angle=self.angle,
        )

    def has_exact_length(self) -> bool:
        return False

    def natural_derivative(self, t, n=1):
        return octoid_line_of_contact_derivative(
            t,
            base_rad=self.r,
            sphere_rad=1 / self.c_sphere,
            alpha=self.alpha,
            angle=self.angle,
            n=n,
        )

    @property
    def R(self):
        return 1 / self.c_sphere

    @property
    def center(self):
        return np.sqrt(self.R**2 - self.r**2) * OUT


class RationalBezier(Curve):
    """Class to represent a Rational Bezier (bezier with weights) curve as a Curve.
    A single rational Bezier segment. Chains of segments are RationalBezierChain.
    """

    def __init__(self, points, weights, active=True):
        self.points = points
        self.weights = weights
        super().__init__(
            self.function, active, t0=0, t1=1, enable_vectorize=False
        )

    def function(self, t):
        return ratbezier(t, self.points, self.weights)

    def reverse(self):
        """Reverse the curve in place by flipping the control points and weights.

        Flipping maps the natural parameter t to 1 - t, so the trim range and the
        length map are mapped the same way.
        """
        self.points = np.flip(self.points, axis=0)
        self.weights = np.flip(self.weights, axis=0)
        self.t_0, self.t_1 = 1 - self.t_1, 1 - self.t_0
        self.len_map = CurveLenMap(
            t=1 - self.len_map.t[::-1], s=1 - self.len_map.s[::-1]
        )

    @property
    def n_points(self):
        return self.points.shape[0]

    def apply_transform(self, transform):
        self.points = transform(self.points)
        return self

    def transformed(self, transform: PointTransform) -> Curve:
        """Transformed copy. Exact RationalBezier for any affine transform (control
        points transform, weights stay). Similarities keep the length map as is."""
        affine = AffineTransform.coerce(transform)
        if affine is None:
            return super().transformed(transform)
        new_curve = copy.deepcopy(self)
        new_curve.points = affine(self.points)
        if not affine.is_similarity and new_curve.active:
            new_curve.update_lengths()
        return new_curve


class RationalBezierChain(CurveChain):
    """Class to represent a Rational Bezier curve chain as a CurveChain of Rational Bezier curves.
    Equivalent to a B-spline with internal knots of full multiplicity, but stored as segments, and the degree can change from segment to segment.
    """

    def __init__(self, *curves: "RationalBezier", active=True, **kwargs):
        super().__init__(*curves, active=active)
        self.curves: list[RationalBezier]

    @property
    def n_points(self):
        return sum([curve.n_points for curve in self.curves])

    @property
    def points(self):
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

    @property
    def weights(self):
        out_arr = np.concatenate([curve.weights[:-1] for curve in self.curves])
        out_arr = np.append(out_arr, self.curves[-1].weights[-1, np.newaxis], axis=0)
        return out_arr

    @property
    def segment_breaks(self):
        out_arr = np.array([0])
        for curve in self.curves:
            out_arr = np.append(out_arr, curve.n_points - 1 + out_arr[-1])
        return out_arr

    def enforce_continuity(self):
        for curve1, curve2 in zip(self.curves[:-1], self.curves[1:]):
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
        for k in range(len(self.curves)):
            if not self.curves[k].active:
                p = self(self.get_s_for_index(k)[0])
                for j in range(self.curves[k].points.shape[0]):
                    self.curves[k].points[j] = p

    @classmethod
    def from_points(cls, points, segment_breaks, weights=None, active=True):
        if weights is None:
            weights = np.ones((points.shape[0]))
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

    def apply_transform(self, transform):
        for curve in self.curves:
            curve.apply_transform(transform)
        return self

    @classmethod
    def from_curve_chain(cls, curve_chain: CurveChain):
        check = all(
            [isinstance(curve, RationalBezier) for curve in curve_chain.get_curves()]
        )
        if not check:
            raise ValueError("All curves of chain must be RationalBezier curves")
        else:
            return cls(*curve_chain.get_curves(), active=curve_chain.active)


class CycloidCurve(AnalyticCurve):
    """Epicycloid (rc > 0) or hypocycloid (rc < 0) of a circle rolling on a base
    circle, or with v_offs, the trochoid of a point attached to the rolling circle.
    Exact arc length and derivatives."""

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
        return cycloid_circle(
            t,
            rb=self.rb,
            rc=self.rc,
            angle=self.angle,
            v_offs=self.v_offs,
            z_offs=self.z_offs,
        )

    def natural_derivative(self, t, n=1):
        return cycloid_circle_derivative(
            t, rb=self.rb, rc=self.rc, angle=self.angle, v_offs=self.v_offs, n=n
        )

    def speed(self, t):
        return cycloid_circle_speed(t, rb=self.rb, rc=self.rc, v_offs=self.v_offs)

    def arc_length_at(self, t):
        return cycloid_circle_arc_length(t, rb=self.rb, rc=self.rc, v_offs=self.v_offs)


class CycloidConicCurve(AnalyticCurve):
    """Conic (spherical) cycloid of a cone rolling on a base cone. Analytic
    derivatives; exact arc length without v_offs, sampled length map with it (the
    arc length of the trochoid is a general elliptic integral)."""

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
        return 1 / self.C

    def cycloid_func(self, t):
        return cycloid_cone(
            t,
            rb=self.rb,
            rc=self.rc,
            C=self.C,
            angle=self.angle,
            v_offs=self.v_offs,
            z_offs=self.z_offs,
        )

    def has_exact_length(self) -> bool:
        return not np.any(np.asarray(self.v_offs)[:2] != 0)

    def natural_derivative(self, t, n=1):
        return cycloid_cone_derivative(
            t,
            rb=self.rb,
            rc=self.rc,
            C=self.C,
            angle=self.angle,
            v_offs=self.v_offs,
            n=n,
        )

    def speed(self, t):
        return cycloid_cone_speed(
            t, rb=self.rb, rc=self.rc, C=self.C, v_offs=self.v_offs
        )

    def arc_length_at(self, t):
        return cycloid_cone_arc_length(t, rb=self.rb, rc=self.rc, C=self.C)
