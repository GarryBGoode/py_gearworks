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

import functools
import warnings
from collections.abc import Callable
from typing import Concatenate, ParamSpec, TypeVar

import numpy as np
from scipy.spatial.transform import Rotation as scp_Rotation
from scipy.special import comb, ellipeinc

from py_gearworks.defs import *

__all__ = [
    "rotate_vector",
    "normalize_vector",
    "angle_between_vectors",
    "angle_between_vector_and_plane",
    "project_vector_to_plane",
    "project_point_to_line",
    "angle_of_vector_in_xy",
    "rotation_matrix_axis_angle",
    "reflection_matrix",
    "rotation_matrix_from_euler",
    "euler_from_rotation_matrix",
    "orthonormal_frame",
    "arc_center_from_2_point_curvature",
    "involute_circle",
    "involute_sphere",
    "cycloid_circle",
    "rotate_xy",
    "involute_circle_derivative",
    "involute_circle_speed",
    "involute_circle_arc_length",
    "involute_circle_arc_length_inverse",
    "cycloid_circle_derivative",
    "cycloid_circle_speed",
    "cycloid_circle_arc_length",
    "cycloid_line",
    "cycloid_line_derivative",
    "cycloid_line_speed",
    "cycloid_line_arc_length",
    "cycloid_cone",
    "involute_sphere_derivative",
    "involute_sphere_speed",
    "involute_sphere_arc_length",
    "involute_sphere_arc_length_inverse",
    "cycloid_cone_derivative",
    "cycloid_cone_speed",
    "cycloid_cone_arc_length",
    "octoid_derivative",
    "vectorize",
    "arc_from_2_point",
    "arc_from_2_point_center",
    "bezier",
    "bezier_coeff",
    "bezierdc",
    "lerp",
    "interpolate",
    "interp_extrapolate",
    "ratbezier",
    "bezier_diff_t",
    "ratbezier_diff_t",
    "bezier_diff_p",
    "ratbezier_diff_points",
    "ratbezier_diff_weights",
    "ratbezier_surface",
    "ratbezier_surface_2",
    "calc_ratbezier_arc",
    "calc_quadratic_bezier_interp",
    "xyz_to_spherical",
    "spherical_to_xyz",
    "xyz_to_cylindrical",
    "cylindrical_to_xyz",
    "xyz_to_hpv",
    "hpv_to_xyz",
    "winding_number",
    "octoid",
    "octoid_line_of_contact",
    "octoid_line_of_contact_derivative",
]

_P = ParamSpec("_P")
_R = TypeVar("_R")


def rotate_vector(v: np.ndarray, angle: float) -> np.ndarray:
    """
    Rotate a vector v by a given angle around the Z-axis.
    """
    rot1 = scp_Rotation.from_euler("z", angles=angle)
    return rot1.apply(v)


def normalize_vector(v: np.ndarray) -> np.ndarray:
    """
    Normalize a vector v.
    """
    return v / np.linalg.norm(v)


def angle_between_vectors(v1: np.ndarray, v2: np.ndarray) -> float:
    """
    Calculate the angle between two vectors v1 and v2.
    """
    return np.arctan2(np.linalg.norm(np.cross(v1, v2)), np.dot(v1, v2))


def angle_between_vector_and_plane(v: np.ndarray, plane_normal: np.ndarray) -> float:
    """
    Calculate the angle between a vector v and a plane defined by its normal vector plane_normal.
    """
    v_plane = v - np.dot(v, plane_normal) * plane_normal
    if np.linalg.norm(v_plane) == 0:
        return PI / 2
    else:
        return angle_between_vectors(v_plane, v)


def project_vector_to_plane(v: np.ndarray, plane_normal: np.ndarray) -> np.ndarray:
    """
    Project a vector v onto a plane defined by its normal vector plane_normal.
    """
    return v - np.dot(v, plane_normal) * plane_normal


def project_point_to_line(
    p: np.ndarray, line_point: np.ndarray, line_dir: np.ndarray
) -> np.ndarray:
    """
    Project a point p onto a line defined by a point line_point and direction line_dir.
    """
    line_dir_norm = normalize_vector(line_dir)
    v = p - line_point
    d = np.dot(v, line_dir_norm)
    return line_point + d * line_dir_norm


def angle_of_vector_in_xy(v: np.ndarray) -> float:
    """
    Calculate the angle of a vector v in the XY plane.
    """
    return np.arctan2(v[1], v[0])


# Rotations, reflections and frames, as (3, 3) matrices acting on column vectors.


def rotation_matrix_axis_angle(
    angle: float | np.ndarray, axis: np.ndarray = OUT
) -> np.ndarray:
    """Matrix of the rotation by angle around axis (right-hand rule).

    Parameters
    ----------
    angle : float or np.ndarray
        Angle(s), shape () or S.
    axis : np.ndarray
        (3,) axis direction, need not be unit length.

    Returns
    -------
    np.ndarray
        (3, 3) for scalar angle, S + (3, 3) otherwise.
    """
    angle = np.asarray(angle, dtype=float)
    unit_axis = normalize_vector(np.asarray(axis, dtype=float))
    rotvec = np.multiply.outer(angle, unit_axis)
    matrix = scp_Rotation.from_rotvec(rotvec.reshape(-1, 3)).as_matrix()
    return matrix.reshape(angle.shape + (3, 3))


def reflection_matrix(plane_normal: np.ndarray) -> np.ndarray:
    """Householder matrix I - 2 n n^T: reflection across the plane through the
    origin with normal n.

    Parameters
    ----------
    plane_normal : np.ndarray
        (3,) or (..., 3) normal(s), need not be unit length.

    Returns
    -------
    np.ndarray
        (3, 3) or (..., 3, 3).
    """
    n = np.asarray(plane_normal, dtype=float)
    n = n / np.linalg.norm(n, axis=-1, keepdims=True)
    return np.eye(3) - 2 * n[..., :, np.newaxis] * n[..., np.newaxis, :]


def _elementary_rotations(
    yaw: float | np.ndarray, pitch: float | np.ndarray, roll: float | np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rz(yaw), Ry(pitch), Rx(roll), broadcast together, shape S + (3, 3)."""
    yaw, pitch, roll = np.broadcast_arrays(
        *(np.asarray(a, dtype=float) for a in (yaw, pitch, roll))
    )
    zero, one = np.zeros_like(yaw), np.ones_like(yaw)

    def matrix(rows):
        out = np.empty(yaw.shape + (3, 3))
        for i, row in enumerate(rows):
            for j, value in enumerate(row):
                out[..., i, j] = value
        return out

    cy, sy = np.cos(yaw), np.sin(yaw)
    cp, sp = np.cos(pitch), np.sin(pitch)
    cr, sr = np.cos(roll), np.sin(roll)
    r_z = matrix([[cy, -sy, zero], [sy, cy, zero], [zero, zero, one]])
    r_y = matrix([[cp, zero, sp], [zero, one, zero], [-sp, zero, cp]])
    r_x = matrix([[one, zero, zero], [zero, cr, -sr], [zero, sr, cr]])
    return r_z, r_y, r_x


def rotation_matrix_from_euler(
    yaw: float | np.ndarray,
    pitch: float | np.ndarray,
    roll: float | np.ndarray,
    extrinsic: bool = False,
) -> np.ndarray:
    """Rotation matrix from yaw, pitch and roll angles (Z, Y and X rotations).

    Two conventions:

    - intrinsic (default): R = Rz(yaw) @ Ry(pitch) @ Rx(roll). Yaw, then pitch
      around the turned Y, then roll around the turned X; equivalently roll first
      around the fixed X. scipy's "ZYX", the usual yaw-pitch-roll of vehicles.
    - extrinsic (ArcCurve, Placement): R = Rx(roll) @ Ry(pitch) @ Rz(yaw). Yaw
      first, around the object's own Z: it turns an arc within its plane, or a gear
      around its axis, while pitch and roll set where that axis points.
      scipy's "zyx".

    The angles broadcast together. Returns (3, 3) for scalar angles, S + (3, 3)
    otherwise.
    """
    r_z, r_y, r_x = _elementary_rotations(yaw, pitch, roll)
    if extrinsic:
        return r_x @ r_y @ r_z
    return r_z @ r_y @ r_x


def euler_from_rotation_matrix(
    matrix: np.ndarray, extrinsic: bool = False
) -> tuple[float | np.ndarray, float | np.ndarray, float | np.ndarray]:
    """Inverse of rotation_matrix_from_euler(): (yaw, pitch, roll) of a rotation.

    pitch is in [-pi/2, pi/2], yaw and roll in [-pi, pi]. At gimbal lock
    (pitch = +-pi/2) only yaw +- roll is defined: roll is set to 0, and the matrix
    is still reproduced.

    Parameters
    ----------
    matrix : np.ndarray
        (3, 3) or S + (3, 3) rotation matrix.
    extrinsic : bool
        Convention, see rotation_matrix_from_euler().

    Returns
    -------
    tuple
        yaw, pitch, roll: floats for a single matrix, arrays of shape S otherwise.
    """
    matrix = np.asarray(matrix, dtype=float)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Gimbal lock detected")
        angles = scp_Rotation.from_matrix(matrix.reshape(-1, 3, 3)).as_euler(
            "zyx" if extrinsic else "ZYX"
        )
    angles = angles.reshape(matrix.shape[:-2] + (3,))
    yaw, pitch, roll = (angles[..., k][()] for k in range(3))
    return yaw, pitch, roll


def orthonormal_frame(x: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Right-handed orthonormal frame with x along x and z as close to z as possible.

    x is kept (normalized), z is made perpendicular to it (Gram-Schmidt), y = z cross
    x.

    Parameters
    ----------
    x, z : np.ndarray
        (3,) or (..., 3) directions, not parallel.

    Returns
    -------
    np.ndarray
        (3, 3) or (..., 3, 3) rotation matrix with the unit axes as columns.
    """
    x = np.asarray(x, dtype=float)
    z = np.asarray(z, dtype=float)
    x = x / np.linalg.norm(x, axis=-1, keepdims=True)
    z = z - np.sum(z * x, axis=-1, keepdims=True) * x
    z = z / np.linalg.norm(z, axis=-1, keepdims=True)
    y = np.cross(z, x)
    return np.stack([x, y, z], axis=-1)


def arc_center_from_2_point_curvature(
    p0: np.ndarray, p1: np.ndarray, curvature: float, axis: np.ndarray = OUT
) -> np.ndarray:
    """Center of the arc from p0 to p1 with the given curvature, turning around axis.

    The axis is made perpendicular to the chord. Positive curvature turns
    counterclockwise around the axis. If the radius is less than half the chord,
    it is raised to half the chord (half circle). For p0 == p1 the chord direction
    falls back to UP.

    Parameters
    ----------
    p0, p1 : np.ndarray
        (3,) start and end points.
    curvature : float
        Signed curvature 1 / r, not 0.
    axis : np.ndarray
        (3,) approximate rotation axis.

    Returns
    -------
    np.ndarray
        (3,) center.
    """
    r = 1 / curvature
    chord = p1 - p0
    chord_len = np.linalg.norm(chord)
    dp = normalize_vector(chord) if chord_len > 0 else UP
    axis = normalize_vector(axis - np.dot(axis, dp) * dp)
    if abs(r) < chord_len / 2:
        r = chord_len / 2 * np.sign(r)
    h = np.sqrt(r**2 - (chord_len / 2) ** 2) * np.sign(r)
    return (p0 + p1) / 2 - np.cross(dp, axis) * h


def involute_circle(
    t: float | np.ndarray,
    r: float = 1,
    angle: float = 0,
    v_offs: np.ndarray = ORIGIN,
    z_offs: float = 0,
) -> np.ndarray:
    """Point(s) of the involute of a circle, vectorized.

    p(t) = Rz(t + angle) (r RIGHT + v_offs - r t UP) + z_offs OUT: the point of the
    tangent line rolling on the base circle, which touches it at angle t + angle.

    Parameters
    ----------
    t : float or np.ndarray
        Roll angle(s), scalar or (N,).
    r : float
        Base circle radius.
    angle : float
        Angle of the starting point of the involute on the base circle.
    v_offs : np.ndarray
        (3,) offset vector for the trochoid (undercut) curve. The offset rotates with
        the tangent line of the involute.
    z_offs : float
        Offset in the z direction.

    Returns
    -------
    np.ndarray
        (3,) for scalar t, (N, 3) for (N,) t.
    """
    t = np.asarray(t, dtype=float)
    a = r * RIGHT + np.asarray(v_offs, dtype=float)
    return rotate_xy(a + t[..., np.newaxis] * (r * DOWN), t + angle) + z_offs * OUT


def involute_sphere(
    t: float | np.ndarray,
    r: float = 1,
    C: float = 0.5,
    angle: float = 0,
    v_offs: np.ndarray = ORIGIN,
    z_offs: float = 0,
) -> np.ndarray:
    """Point(s) of the spherical involute, vectorized.

    The base circle is in the XY plane, the sphere center is in +Z for positive C.
    p(t) = Rz(t + angle) G Rz(-k t) v1 + z_center + z_offs OUT, see
    _involute_sphere_frame().

    Parameters
    ----------
    t : float or np.ndarray
        Roll angle(s), scalar or (N,).
    r : float
        Base circle radius.
    C : float
        Spherical curvature 1/R. C == 0 reverts to involute_circle(). Negative values
        put the sphere center in -Z. abs(C) <= 1/r should be kept.
    angle : float
        Angle of the starting point on the base circle.
    v_offs : np.ndarray
        (3,) offset vector for the trochoid (undercut) curve, attached to the
        rolling great-circle plane.
    z_offs : float
        Offset in the z direction.

    Returns
    -------
    np.ndarray
        (3,) for scalar t, (N, 3) for (N,) t.
    """
    if C == 0:
        return involute_circle(t, r, angle, v_offs, z_offs)
    t = np.asarray(t, dtype=float)
    G, k, v1, _ = _involute_sphere_frame(r, C, v_offs)
    R = 1 / np.abs(C)
    z_center = np.sqrt(R**2 - r**2) * np.sign(C) + z_offs
    return rotate_xy(rotate_xy(v1, -k * t) @ G.T, t + angle) + z_center * OUT


def cycloid_circle(
    t: float | np.ndarray,
    rb: float = 1,
    rc: float = 1,
    angle: float = 0,
    v_offs: np.ndarray = ORIGIN,
    z_offs: float = 0,
) -> np.ndarray:
    """Point(s) of the cycloid of a circle rc rolling on a circle rb, vectorized.

    rc > 0 rolls outside (epicycloid), rc < 0 inside (hypocycloid).
    p(t) = Rz(t + angle) ((rb + rc) RIGHT + Rz(t rb / rc) (rc LEFT + v_offs))
    + z_offs OUT.

    Parameters
    ----------
    t : float or np.ndarray
        Rolling angle(s), scalar or (N,).
    rb : float
        Base circle radius.
    rc : float
        Rolling circle radius.
    angle : float
        Angle of the starting point on the base circle.
    v_offs : np.ndarray
        (3,) offset vector for the trochoid, rotates with the rolling circle.
    z_offs : float
        Offset in the z direction.

    Returns
    -------
    np.ndarray
        (3,) for scalar t, (N, 3) for (N,) t.
    """
    t = np.asarray(t, dtype=float)
    v0 = (rb + rc) * RIGHT
    v1 = rc * LEFT + np.asarray(v_offs, dtype=float)
    return rotate_xy(v0 + rotate_xy(v1, t * rb / rc), t + angle) + z_offs * OUT


# Analytic derivatives, arc lengths and their inverses of the planar curves.
# Arc length functions return an antiderivative F(t) of the speed |p'(t)|, so the
# length between t0 and t1 is F(t1) - F(t0). F is increasing in t.


def rotate_xy(v: np.ndarray, angle: float | np.ndarray) -> np.ndarray:
    """Rotate vector(s) v around the Z axis by angle(s), vectorized.

    Parameters
    ----------
    v : np.ndarray
        (3,) or (N, 3) vector(s).
    angle : float or np.ndarray
        Scalar or (N,) angle(s).

    Returns
    -------
    np.ndarray
        (3,) for scalar angle and (3,) v, (N, 3) otherwise.
    """
    v = np.asarray(v, dtype=float)
    angle = np.asarray(angle, dtype=float)
    cos_a = np.cos(angle)[..., np.newaxis]
    sin_a = np.sin(angle)[..., np.newaxis]
    x, y, z = v[..., 0:1], v[..., 1:2], v[..., 2:3]
    x_new = cos_a * x - sin_a * y
    y_new = sin_a * x + cos_a * y
    return np.concatenate([x_new, y_new, np.broadcast_to(z, x_new.shape)], axis=-1)


def _cache_on_values(func: Callable[..., _R]) -> Callable[..., _R]:
    """Cache a small helper whose arguments are floats and short arrays.

    The curve formulas call their coefficient helpers (fixed frames, speed
    coefficients) on every evaluation with the same curve parameters. Arrays are
    keyed by value. The returned arrays are shared between calls, so they are made
    read-only.
    """

    @functools.lru_cache(maxsize=256)
    def cached(*key: float | tuple[float, ...]) -> _R:
        out = func(*(np.array(k) if isinstance(k, tuple) else k for k in key))
        for item in out if isinstance(out, tuple) else (out,):
            if isinstance(item, np.ndarray):
                item.flags.writeable = False
        return out

    @functools.wraps(func)
    def wrapper(*args: float | np.ndarray) -> _R:
        key = tuple(
            (
                tuple(np.asarray(a, dtype=float).ravel().tolist())
                if np.ndim(a) > 0
                else float(a)
            )
            for a in args
        )
        return cached(*key)

    return wrapper


def _perp_xy(v: np.ndarray) -> np.ndarray:
    """Planar part of v rotated by +90 degrees around Z: (x, y, z) -> (-y, x, 0)."""
    return np.array([-v[1], v[0], 0.0])


def involute_circle_derivative(
    t: float | np.ndarray,
    r: float = 1,
    angle: float = 0,
    v_offs: np.ndarray = ORIGIN,
    n: int = 1,
) -> np.ndarray:
    """n-th derivative of involute_circle() with respect to t.

    The point is p(t) = R(t + angle) (a + b t), with a = r RIGHT + v_offs and
    b = r DOWN. Since d/dt R = R J (J: +90 degree rotation in XY), every derivative
    keeps that form: a_{k+1} = b_k + J a_k, b_{k+1} = J b_k.

    Parameters
    ----------
    t : float or np.ndarray
        Roll angle(s), scalar or (N,).
    r : float
        Base circle radius.
    angle : float
        Angle of the starting point on the base circle.
    v_offs : np.ndarray
        (3,) offset vector, rotates with the tangent line (trochoid).
    n : int
        Derivative order, n >= 1.

    Returns
    -------
    np.ndarray
        (3,) or (N, 3) derivative vector(s).
    """
    a = r * RIGHT + np.asarray(v_offs, dtype=float)
    b = r * DOWN
    for _ in range(n):
        a, b = b + _perp_xy(a), _perp_xy(b)
    t = np.asarray(t, dtype=float)
    return rotate_xy(a + t[..., np.newaxis] * b, t + angle)


def involute_circle_speed(
    t: float | np.ndarray, r: float = 1, v_offs: np.ndarray = ORIGIN
) -> float | np.ndarray:
    """|d/dt involute_circle()| = sqrt((r t - v_offs[1])^2 + v_offs[0]^2).

    This is the distance of the point from the pitch point (the instantaneous
    center of the rolling tangent line), times the unit angular rate.
    """
    return np.hypot(r * np.asarray(t, dtype=float) - v_offs[1], v_offs[0])


def involute_circle_arc_length(
    t: float | np.ndarray, r: float = 1, v_offs: np.ndarray = ORIGIN
) -> float | np.ndarray:
    """Arc length antiderivative F(t) of involute_circle().

    The speed is |p'(t)| = sqrt(u^2 + h^2) with u = r t - v_offs[1] and
    h = v_offs[0], so

        F(t) = (u sqrt(u^2 + h^2) + h^2 asinh(u / |h|)) / (2 r),

    which reduces to u |u| / (2 r) for h = 0 (plain involute: F = r t^2 / 2).
    F(t) = 0 where u = 0, i.e. at the cusp of the plain involute.

    Parameters
    ----------
    t : float or np.ndarray
        Roll angle(s).
    r : float
        Base circle radius, positive.
    v_offs : np.ndarray
        (3,) offset vector, see involute_circle(). The z component has no effect.
    """
    u = r * np.asarray(t, dtype=float) - v_offs[1]
    h = abs(v_offs[0])
    if h == 0:
        return u * np.abs(u) / (2 * r)
    return (u * np.sqrt(u**2 + h**2) + h**2 * np.arcsinh(u / h)) / (2 * r)


def involute_circle_arc_length_inverse(
    f: float | np.ndarray,
    r: float = 1,
    v_offs: np.ndarray = ORIGIN,
    guess: float | np.ndarray | None = None,
    rtol: float = 1e-11,
) -> float | np.ndarray:
    """Inverse of involute_circle_arc_length(): the roll angle t where F(t) = f.

    For h = v_offs[0] = 0 the inverse is closed form. Otherwise it is solved by
    Newton's method in u = r t - v_offs[1]. G(u) = F is odd, increasing and convex
    for u > 0 with G'(u) >= |h| / r > 0, so Newton converges from any start of the
    same sign as the root (a start below the root overshoots once, then the
    iterates decrease monotonically). G(u) >= u^2 / (2r) and G(u) >= |h| u / r
    give an upper bound u_max = min(sqrt(2 r |f|), r |f| / |h|), used as the start
    when no guess is given and to clip the guess.

    Parameters
    ----------
    f : float or np.ndarray
        Arc length value(s) of the antiderivative F.
    r : float
        Base circle radius, positive.
    v_offs : np.ndarray
        (3,) offset vector, see involute_circle().
    guess : float or np.ndarray, optional
        Approximate roll angle(s), speeds up the iteration for h != 0.
    rtol : float
        Relative Newton step size where the iteration stops. Convergence is
        quadratic, so the error after that step is far below rtol.
    """
    f = np.asarray(f, dtype=float)
    h = abs(v_offs[0])
    g = np.abs(f)
    if h == 0:
        u = np.sqrt(2 * r * g)
    else:
        u = np.minimum(np.sqrt(2 * r * g), r * g / h)
        if guess is not None:
            u_guess = np.sign(f) * (r * np.asarray(guess, dtype=float) - v_offs[1])
            u = np.where(u_guess > 0, np.minimum(u_guess, u), u)
        for _ in range(100):
            root = np.sqrt(u**2 + h**2)
            step = ((u * root + h**2 * np.arcsinh(u / h)) / (2 * r) - g) * r / root
            u = u - step
            if np.all(np.abs(step) <= rtol * (np.abs(u) + h)):
                break
    t = (np.sign(f) * u + v_offs[1]) / r
    return t[()] if t.ndim == 0 else t


def involute_function(alpha: float | np.ndarray) -> float | np.ndarray:
    """inv(alpha) = tan(alpha) - alpha, the involute function of gear geometry.

    The polar angle of an involute point, measured from the start of the involute on
    the base circle, where the pressure angle is alpha.
    """
    return np.tan(alpha) - alpha


def inverse_involute_function(inv: float | np.ndarray) -> float | np.ndarray:
    """Angle alpha in [0, pi/2) where tan(alpha) - alpha = inv.

    Inverse of `involute_function`. nan for negative values.
    """
    inv = np.asarray(inv, dtype=float)
    inv = np.where(inv >= 0, inv, np.nan)
    # Two upper bounds: tan(a) - a >= a^3 / 3, and a <= pi/2. The function is convex, so
    # Newton steps from above go down to the solution without overshoot.
    alpha = np.minimum(np.cbrt(3 * inv), np.arctan(inv + np.pi / 2))
    for _ in range(50):
        slope = np.tan(alpha) ** 2
        error = involute_function(alpha) - inv
        step = np.divide(error, slope, out=np.zeros_like(alpha), where=slope > 0)
        alpha = alpha - step
        if not np.any(np.abs(step) > 1e-15):
            break
    return alpha[()]


def circular_trace_angle(
    R: float | np.ndarray, R_ref: float, beta: float, curvature: float = 0.0
) -> float | np.ndarray:
    """Polar angle where a circular or straight tooth trace crosses the radius R.

    The trace lies in the plane of the crown gear, with the cone apex at the origin.
    It passes through the polar angle 0 at R_ref, at the spiral angle beta from the
    radial line. The spiral angle beta_R at other radii follows from

        R sin(beta_R) = R_ref sin(beta) + curvature (R^2 - R_ref^2) / 2

    and the polar angle is the change of the spiral angle plus the angle the trace
    itself turns by.

    Parameters
    ----------
    R : float or np.ndarray
        Distance from the apex. Same sign as R_ref; both are negative for an apex
        below the gear (gamma < 0).
    R_ref : float
        Distance of the reference point from the apex.
    beta : float
        Spiral angle at R_ref. Positive: the polar angle grows as R decreases.
    curvature : float
        1 / radius of the trace, signed. 0 is a straight line. With the sign of beta,
        the spiral angle is larger away from the apex than for a straight trace.

    Returns
    -------
    float or np.ndarray
        Polar angle, the shape of R. nan where the trace doesn't reach R.
    """
    R = np.asarray(R, dtype=float)
    R_sin = R_ref * np.sin(beta) + curvature * (R**2 - R_ref**2) / 2
    with np.errstate(invalid="ignore"):
        beta_R = np.arcsin(R_sin / R)

    def center_direction(R, beta_R):
        """Direction of the trace's center, in the frame of its tangent."""
        k_R = curvature * R
        return np.arctan2(-k_R * np.cos(beta_R), 1 - k_R * np.sin(beta_R))

    turn = center_direction(R, beta_R) - center_direction(R_ref, beta)
    return (beta_R - beta + turn)[()]


def involute_circle_roll_at_radius(
    rho: float | np.ndarray,
    r: float = 1,
    v_offs: np.ndarray = ORIGIN,
    branch: int = 1,
) -> float | np.ndarray:
    """Roll angle t where involute_circle(t, r, v_offs=v_offs) is at radius rho.

    |p(t)|^2 = (r + v_offs[0])^2 + u^2 with u = v_offs[1] - r t, so u = -+sqrt(rho^2
    - (r + v_offs[0])^2). The radius is smallest, r + v_offs[0], at u = 0, and grows
    towards both sides of it.

    For a trochoid, r is the pitch radius and v_offs the rack point that traces it,
    (h, p) relative to the pitch point (see involute_circle()).

    Parameters
    ----------
    rho : float or np.ndarray
        Radius (distance from the circle center). Below the smallest radius the
        lowest point is returned.
    r : float
        Base circle radius.
    v_offs : np.ndarray
        (3,) offset vector, see involute_circle().
    branch : int
        +1: the branch t >= v_offs[1] / r (the plain involute's own branch, t >= 0
        for v_offs = 0). -1: the branch t <= v_offs[1] / r.

    Returns
    -------
    float or np.ndarray
        Roll angle(s), the shape of rho.
    """
    a = r + v_offs[0]
    u = np.sqrt(np.maximum(np.asarray(rho, dtype=float) ** 2 - a**2, 0.0))
    t = (v_offs[1] + branch * u) / r
    return t[()] if t.ndim == 0 else t


def cycloid_circle_derivative(
    t: float | np.ndarray,
    rb: float = 1,
    rc: float = 1,
    angle: float = 0,
    v_offs: np.ndarray = ORIGIN,
    n: int = 1,
) -> np.ndarray:
    """n-th derivative of cycloid_circle() with respect to t.

    The point is p(t) = R(t + angle) c + R(w t + angle) d with c = (rb + rc) RIGHT,
    d = rc LEFT + v_offs and w = 1 + rb / rc. Each derivative multiplies a rotating
    term by its angular rate and turns it by 90 degrees.

    Parameters
    ----------
    t : float or np.ndarray
        Rolling angle(s), scalar or (N,).
    rb, rc, angle, v_offs :
        See cycloid_circle().
    n : int
        Derivative order, n >= 1.

    Returns
    -------
    np.ndarray
        (3,) or (N, 3) derivative vector(s).
    """
    t = np.asarray(t, dtype=float)
    omega = 1 + rb / rc
    c = (rb + rc) * RIGHT
    d = rc * LEFT + np.asarray(v_offs, dtype=float) * np.array([1.0, 1.0, 0.0])
    turn = n * PI / 2
    return rotate_xy(c, t + angle + turn) + omega**n * rotate_xy(
        d, omega * t + angle + turn
    )


@_cache_on_values
def _cycloid_speed_coeffs(
    rb: float, rc: float, v_offs: np.ndarray
) -> tuple[float, float, float, float]:
    """Coefficients of the cycloid speed |p'(t)| = sqrt(A + B cos(k t + phi)).

    Returns (A, B, k, phi) with B >= 0. See cycloid_circle_arc_length().
    """
    omega = 1 + rb / rc
    c = rb + rc
    d_x, d_y = v_offs[0] - rc, v_offs[1]
    d_len = np.hypot(d_x, d_y)
    phi = np.arctan2(d_y, d_x)
    a_coeff = c**2 + omega**2 * d_len**2
    b_coeff = 2 * omega * c * d_len
    if b_coeff < 0:
        b_coeff, phi = -b_coeff, phi + PI
    return a_coeff, b_coeff, rb / rc, phi


def cycloid_circle_speed(
    t: float | np.ndarray,
    rb: float = 1,
    rc: float = 1,
    v_offs: np.ndarray = ORIGIN,
) -> float | np.ndarray:
    """|d/dt cycloid_circle()|, see cycloid_circle_arc_length()."""
    a_coeff, b_coeff, k, phi = _cycloid_speed_coeffs(rb, rc, v_offs)
    t = np.asarray(t, dtype=float)
    return np.sqrt(np.maximum(a_coeff + b_coeff * np.cos(k * t + phi), 0))


def cycloid_circle_arc_length(
    t: float | np.ndarray,
    rb: float = 1,
    rc: float = 1,
    v_offs: np.ndarray = ORIGIN,
) -> float | np.ndarray:
    """Arc length antiderivative F(t) of cycloid_circle().

    With c = rb + rc, d = rc LEFT + v_offs, w = 1 + rb / rc (as in
    cycloid_circle_derivative()) and k = rb / rc, the speed is
    |p'(t)| = sqrt(A + B cos(k t + phi)) with A = c^2 + w^2 |d|^2, B = 2 w c |d|,
    phi = angle of d. With B >= 0 (shift phi by pi otherwise) and m = 2B / (A + B):

        F(t) = 2 sqrt(A + B) E((k t + phi) / 2 | m) / k,

    E being the incomplete elliptic integral of the second kind. A plain cycloid
    (v_offs = 0) has m = 1 and cusps where the speed is 0; m < 1 for trochoids.

    Parameters
    ----------
    t : float or np.ndarray
        Rolling angle(s).
    rb, rc, v_offs :
        See cycloid_circle(). The z component of v_offs has no effect.
    """
    a_coeff, b_coeff, k, phi = _cycloid_speed_coeffs(rb, rc, v_offs)
    t = np.asarray(t, dtype=float)
    if a_coeff + b_coeff == 0:
        return np.zeros_like(t)[()]
    if k == 0:
        return np.sqrt(a_coeff + b_coeff * np.cos(phi)) * t
    m = min(2 * b_coeff / (a_coeff + b_coeff), 1.0)
    return 2 * np.sqrt(a_coeff + b_coeff) * ellipeinc((k * t + phi) / 2, m) / k


def cycloid_line(
    t: float | np.ndarray,
    rc: float = 1,
    y_offs: float = 0,
    v_offs: np.ndarray = ORIGIN,
    z_offs: float = 0,
) -> np.ndarray:
    """Point(s) of the cycloid of a circle rc rolling on the Y axis, vectorized.

    p(t) = rc RIGHT + rc t UP + Rz(t) (rc LEFT + v_offs) + y_offs UP + z_offs OUT,
    without offsets rc (1 - cos(t), t - sin(t)). It is the limit of cycloid_circle()
    for rb -> infinity, moved by -rb RIGHT, with t the angle of the rolling circle
    (t rb / rc there).

    Parameters
    ----------
    t : float or np.ndarray
        Rolling circle angle(s), scalar or (N,).
    rc : float
        Rolling circle radius. rc > 0 rolls on the +X side of the line, towards +Y for
        growing t; rc < 0 on the -X side, towards -Y.
    y_offs : float
        Position of the starting point on the line.
    v_offs : np.ndarray
        (3,) offset vector for the trochoid, rotates with the rolling circle.
    z_offs : float
        Offset in the z direction.

    Returns
    -------
    np.ndarray
        (3,) for scalar t, (N, 3) for (N,) t.
    """
    t = np.asarray(t, dtype=float)
    center = rc * RIGHT + (rc * t + y_offs)[..., np.newaxis] * UP
    v1 = rc * LEFT + np.asarray(v_offs, dtype=float)
    return center + rotate_xy(v1, t) + z_offs * OUT


def cycloid_line_derivative(
    t: float | np.ndarray,
    rc: float = 1,
    v_offs: np.ndarray = ORIGIN,
    n: int = 1,
) -> np.ndarray:
    """n-th derivative (n >= 1) of cycloid_line() with respect to t.

    Rz(t + n pi/2) d with d = rc LEFT + v_offs, plus rc UP for n = 1.
    """
    d = (rc * LEFT + np.asarray(v_offs, dtype=float)) * np.array([1.0, 1.0, 0.0])
    turned = rotate_xy(d, np.asarray(t, dtype=float) + n * PI / 2)
    return turned + rc * UP if n == 1 else turned


def _cycloid_line_speed_coeffs(
    rc: float, v_offs: np.ndarray
) -> tuple[float, float, float]:
    """(A, B, phi) of the speed |p'(t)| = sqrt(A + B cos(t + phi)), B >= 0."""
    d_x, d_y = v_offs[0] - rc, v_offs[1]
    d_len = np.hypot(d_x, d_y)
    phi = np.arctan2(d_y, d_x)
    if rc < 0:
        phi += PI
    return rc**2 + d_len**2, 2 * abs(rc) * d_len, phi


def cycloid_line_speed(
    t: float | np.ndarray, rc: float = 1, v_offs: np.ndarray = ORIGIN
) -> float | np.ndarray:
    """|d/dt cycloid_line()|, 2 |rc sin(t / 2)| for the plain cycloid."""
    a_coeff, b_coeff, phi = _cycloid_line_speed_coeffs(rc, v_offs)
    t = np.asarray(t, dtype=float)
    return np.sqrt(np.maximum(a_coeff + b_coeff * np.cos(t + phi), 0))


def cycloid_line_arc_length(
    t: float | np.ndarray, rc: float = 1, v_offs: np.ndarray = ORIGIN
) -> float | np.ndarray:
    """Arc length antiderivative F(t) of cycloid_line().

    F(t) = 2 sqrt(A + B) E((t + phi) / 2 | m), m = 2B / (A + B), as in
    cycloid_circle_arc_length() with k = 1. The plain cycloid has m = 1.
    """
    a_coeff, b_coeff, phi = _cycloid_line_speed_coeffs(rc, v_offs)
    t = np.asarray(t, dtype=float)
    total = a_coeff + b_coeff
    if total == 0:
        return np.zeros_like(t)[()]
    m = min(2 * b_coeff / total, 1.0)
    return 2 * np.sqrt(total) * ellipeinc((t + phi) / 2, m)


def cycloid_cone(
    t: float | np.ndarray,
    rb: float = 1,
    rc: float = 1,
    C: float = 0.5,
    angle: float = 0,
    v_offs: np.ndarray = ORIGIN,
    z_offs: float = 0,
) -> np.ndarray:
    """Point(s) of the conic (spherical) cycloid, vectorized.

    A cone with base radius rc rolls on a cone with base radius rb, both with apex at
    the sphere center. p(t) = Rz(t + angle) (c0 + G Rz(q t) w) + z_offs OUT, see
    _cycloid_cone_frame().

    Parameters
    ----------
    t : float or np.ndarray
        Rolling angle(s), scalar or (N,).
    rb : float
        Base circle radius.
    rc : float
        Rolling circle radius, negative rolls inside.
    C : float
        Spherical curvature 1/R. C == 0 reverts to cycloid_circle(). Negative values
        put the sphere center in -Z. abs(C) <= 1/rb should be kept.
    angle : float
        Angle of the starting point on the base circle.
    v_offs : np.ndarray
        (3,) offset vector for the trochoid, rotates with the rolling circle.
    z_offs : float
        Offset in the z direction.

    Returns
    -------
    np.ndarray
        (3,) for scalar t, (N, 3) for (N,) t.
    """
    if C == 0:
        return cycloid_circle(t, rb, rc, angle, v_offs, z_offs)
    t = np.asarray(t, dtype=float)
    c0, G, q, w, *_ = _cycloid_cone_frame(rb, rc, C, v_offs)
    return rotate_xy(c0 + rotate_xy(w, q * t) @ G.T, t + angle) + z_offs * OUT


# Analytic derivatives and arc lengths of the conic (spherical) curves.
# The spherical involute and the conic cycloid are traced by a point fixed to a body
# rolling on the base cone. Both are written as
#     p(t) = Rz(t + angle) (c0 + G Rz(q t) w)
# with a fixed tilt matrix G, so they share _rolling_point_derivative(). At every
# instant the body turns around the contact line (through the sphere center), so the
# speed is |omega| times the distance of the point from that line.


def _rotation_y(angle: float) -> np.ndarray:
    """(3, 3) matrix of the rotation by angle around Y (same as scipy's)."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


def _rotate_z_derivative(
    v: np.ndarray, angle: float | np.ndarray, j: int
) -> np.ndarray:
    """j-th derivative of Rz(theta) v at theta = angle: Rz(angle + j pi/2) v, with the
    z component dropped for j >= 1."""
    if j > 0:
        v = np.asarray(v, dtype=float) * np.array([1.0, 1.0, 0.0])
    return rotate_xy(v, np.asarray(angle, dtype=float) + j * PI / 2)


def _rolling_point_derivative(
    t: float | np.ndarray,
    angle: float,
    c0: np.ndarray,
    G: np.ndarray,
    q: float,
    w: np.ndarray,
    n: int,
) -> np.ndarray:
    """n-th derivative (n >= 1) of p(t) = Rz(t + angle) (c0 + G Rz(q t) w).

    Leibniz rule over the outer and inner rotation:
    p^(n) = sum_j C(n, j) Rz^(j)(t + angle) inner^(n-j)(t), with
    inner^(0) = c0 + G Rz(q t) w and inner^(m) = q^m G Rz^(m)(q t) w.
    """
    t = np.asarray(t, dtype=float)
    result = 0.0
    for j in range(n + 1):
        m = n - j
        inner = q**m * _rotate_z_derivative(w, q * t, m) @ G.T
        if m == 0:
            inner = inner + c0
        result = result + comb(n, j, exact=True) * _rotate_z_derivative(
            inner, t + angle, j
        )
    return result


@_cache_on_values
def _involute_sphere_frame(
    r: float, C: float, v_offs: np.ndarray
) -> tuple[np.ndarray, float, np.ndarray, float]:
    """Rolling-body data of involute_sphere(): (G, k, v1, cos_beta).

    p(t) = Rz(t + angle) G Rz(-k t) v1 + z_center, k = sin(beta) = r / R.
    """
    R = 1 / np.abs(C)
    c_sig = np.sign(C)
    beta = np.arcsin(r / R)
    v1 = _rotation_y(-PI / 2 * c_sig) @ np.asarray(v_offs, dtype=float) + R * RIGHT
    G = _rotation_y((PI / 2 - beta) * c_sig)
    return G, r / R, v1, np.cos(beta)


def involute_sphere_offset(
    point: np.ndarray, r: float = 1, C: float = 0.5, z_offs: float = 0
) -> np.ndarray:
    """Offset that puts involute_sphere() at `point` for t = 0 and angle = 0.

    The inverse of v_offs -> involute_sphere(0, r, C, 0, v_offs, z_offs). For a
    spherical trochoid, r is the pitch circle radius and `point` the point of the
    rolling crown gear that traces it, given where it is at t = 0.

    Parameters
    ----------
    point : np.ndarray
        (3,) point on the sphere.
    r, C, z_offs : float
        As in involute_sphere(), C != 0.

    Returns
    -------
    np.ndarray
        (3,) v_offs.
    """
    G, _, _, _ = _involute_sphere_frame(r, C, ORIGIN)
    R = 1 / np.abs(C)
    z_center = np.sqrt(R**2 - r**2) * np.sign(C) + z_offs
    v1 = G.T @ (np.asarray(point, dtype=float) - z_center * OUT)
    return _rotation_y(PI / 2 * np.sign(C)) @ (v1 - R * RIGHT)


def involute_sphere_turning_roll(r: float, C: float, v_offs: np.ndarray) -> float:
    """Roll angle where the point of a spherical trochoid is closest to the axis.

    That is where the point passes the meridian plane of the contact point: its
    azimuth in the rolling body's frame (v1 of _involute_sphere_frame()) is rolled
    back to zero. The trochoid's turning point in height; for the plain spherical
    involute (v_offs = 0) it is t = 0.

    Parameters
    ----------
    r, C : float
        As in involute_sphere(), C != 0.
    v_offs : np.ndarray
        (3,) offset vector, see involute_sphere().
    """
    _, k, v1, _ = _involute_sphere_frame(r, C, v_offs)
    return float(np.arctan2(v1[1], v1[0]) / k)


def involute_sphere_derivative(
    t: float | np.ndarray,
    r: float = 1,
    C: float = 0.5,
    angle: float = 0,
    v_offs: np.ndarray = ORIGIN,
    n: int = 1,
) -> np.ndarray:
    """n-th derivative of involute_sphere() with respect to t.

    Parameters
    ----------
    t : float or np.ndarray
        Roll angle(s), scalar or (N,).
    r, C, angle, v_offs :
        See involute_sphere().
    n : int
        Derivative order, n >= 1.

    Returns
    -------
    np.ndarray
        (3,) or (N, 3) derivative vector(s).
    """
    if C == 0:
        return involute_circle_derivative(t, r, angle, v_offs, n)
    G, k, v1, _ = _involute_sphere_frame(r, C, v_offs)
    return _rolling_point_derivative(t, angle, ORIGIN, G, -k, v1, n)


@_cache_on_values
def _involute_sphere_speed_coeffs(
    r: float, C: float, v_offs: np.ndarray
) -> tuple[float, float, float, float, float, bool]:
    """(k, cos_beta, |v1|, rho, psi, plain) of the speed
    |p'(t)| = cos(beta) sqrt(|v1|^2 - rho^2 cos^2(k t - psi)).

    plain is True when v1 has no z component (m = 1 in the arc length).

    In the rolling body's frame the contact line points along Rz(k t) RIGHT, so the
    distance of the point v1 from it is sqrt(|v1|^2 - (v1 . Rz(k t) RIGHT)^2), and
    |omega| = cos(beta).
    """
    _, k, v1, cos_beta = _involute_sphere_frame(r, C, v_offs)
    rho = np.hypot(v1[0], v1[1])
    psi = np.arctan2(v1[1], v1[0])
    return k, cos_beta, np.linalg.norm(v1), rho, psi, v1[2] == 0


def involute_sphere_speed(
    t: float | np.ndarray,
    r: float = 1,
    C: float = 0.5,
    v_offs: np.ndarray = ORIGIN,
) -> float | np.ndarray:
    """|d/dt involute_sphere()|, see involute_sphere_arc_length()."""
    if C == 0:
        return involute_circle_speed(t, r, v_offs)
    k, cos_beta, v_len, rho, psi, _ = _involute_sphere_speed_coeffs(r, C, v_offs)
    t = np.asarray(t, dtype=float)
    return cos_beta * np.sqrt(
        np.maximum(v_len**2 - rho**2 * np.cos(k * t - psi) ** 2, 0)
    )


def involute_sphere_arc_length(
    t: float | np.ndarray,
    r: float = 1,
    C: float = 0.5,
    v_offs: np.ndarray = ORIGIN,
) -> float | np.ndarray:
    """Arc length antiderivative F(t) of involute_sphere().

    The speed is cos(beta) sqrt(|v1|^2 - rho^2 cos^2(k t - psi)), with k = sin(beta)
    = r / R and v1 the rolling body's point (see _involute_sphere_speed_coeffs()). So

        F(t) = cot(beta) |v1| E(k t - psi + pi/2 | m),  m = rho^2 / |v1|^2,

    E being the incomplete elliptic integral of the second kind. Without offset
    m = 1, and F(t) = R cot(beta) (1 - cos(k t)) up to a constant: the closed form
    R -> infinity limit of which is r t^2 / 2.

    Parameters
    ----------
    t : float or np.ndarray
        Roll angle(s).
    r, C, v_offs :
        See involute_sphere().
    """
    if C == 0:
        return involute_circle_arc_length(t, r, v_offs)
    k, cos_beta, v_len, rho, psi, plain = _involute_sphere_speed_coeffs(r, C, v_offs)
    t = np.asarray(t, dtype=float)
    if v_len == 0:
        return np.zeros_like(t)[()]
    m = 1.0 if plain else min(rho**2 / v_len**2, 1.0)
    return cos_beta / k * v_len * ellipeinc(k * t - psi + PI / 2, m)


def involute_sphere_arc_length_inverse(
    f: float | np.ndarray,
    r: float = 1,
    C: float = 0.5,
    v_offs: np.ndarray = ORIGIN,
) -> float | np.ndarray:
    """Closed-form inverse of involute_sphere_arc_length() for m = 1.

    m = 1 holds when the rolling body's point lies in the plane swept by the contact
    line (no offset normal to it), including the plain spherical involute. Then
    E(phi | 1) = 2 j + sin(phi - j pi) with j = round(phi / pi), so
    phi = j pi + asin(e - 2 j), j = round(e / 2), for e = F / (cot(beta) |v1|).

    Raises
    ------
    ValueError
        If m < 1 (the inverse has no closed form, use a numeric solver).
    """
    if C == 0:
        return involute_circle_arc_length_inverse(f, r, v_offs)
    k, cos_beta, v_len, rho, psi, plain = _involute_sphere_speed_coeffs(r, C, v_offs)
    if not plain:
        raise ValueError("No closed-form inverse for an offset normal to the plane.")
    e = np.asarray(f, dtype=float) / (cos_beta / k * v_len)
    j = np.round(e / 2)
    phi = j * PI + np.arcsin(np.clip(e - 2 * j, -1, 1))
    t = (phi - PI / 2 + psi) / k
    return t[()] if t.ndim == 0 else t


@_cache_on_values
def _cycloid_cone_frame(
    rb: float, rc: float, C: float, v_offs: np.ndarray
) -> tuple[np.ndarray, np.ndarray, float, np.ndarray, float, float, float]:
    """Rolling-body data of cycloid_cone(): (c0, G, q, w, R, gamma1, gamma2).

    p(t) = Rz(t + angle) (c0 + G Rz(q t) w) + z_offs OUT.
    """
    R = 1 / np.abs(C)
    c_sig = np.sign(C)
    ratio = rb / R
    if abs(ratio - 1) < 1e-14:
        # flat base cone (crown gear): R = 1 / |C| is rounded, arcsin(1 + eps) is nan
        ratio = 1.0
    gamma1 = np.arcsin(ratio)
    gamma2 = np.arcsin(rc / R)
    G = _rotation_y(-c_sig * (gamma1 + gamma2))
    c0 = rb * RIGHT + G @ (RIGHT * rc)
    w = LEFT * rc + np.asarray(v_offs, dtype=float)
    return c0, G, rb / rc, w, R, gamma1, gamma2


def cycloid_cone_derivative(
    t: float | np.ndarray,
    rb: float = 1,
    rc: float = 1,
    C: float = 0.5,
    angle: float = 0,
    v_offs: np.ndarray = ORIGIN,
    n: int = 1,
) -> np.ndarray:
    """n-th derivative of cycloid_cone() with respect to t.

    Parameters
    ----------
    t : float or np.ndarray
        Rolling angle(s), scalar or (N,).
    rb, rc, C, angle, v_offs :
        See cycloid_cone().
    n : int
        Derivative order, n >= 1.

    Returns
    -------
    np.ndarray
        (3,) or (N, 3) derivative vector(s).
    """
    if C == 0:
        return cycloid_circle_derivative(t, rb, rc, angle, v_offs, n)
    c0, G, q, w, *_ = _cycloid_cone_frame(rb, rc, C, v_offs)
    return _rolling_point_derivative(t, angle, c0, G, q, w, n)


@_cache_on_values
def _cycloid_cone_plain_coeffs(
    rb: float, rc: float, C: float
) -> tuple[float, float, float]:
    """(scale, q, k) of the plain conic cycloid speed
    |p'(t)| = scale |sin(y)| sqrt(1 - k^2 sin^2(y)),  y = q t / 2.

    The point and the contact point lie on the rolling circle of angular radius
    gamma2, at an angle q t apart around its axis, so their angle theta on the sphere
    has cos(theta) = 1 - 2 k^2 sin^2(y), k = |sin(gamma2)|. The speed is
    |omega| R sin(theta), |omega|^2 = 1 + q^2 + 2 q cos(gamma1 + gamma2).
    """
    _, _, q, _, R, gamma1, gamma2 = _cycloid_cone_frame(rb, rc, C, ORIGIN)
    omega = np.sqrt(1 + q**2 + 2 * q * np.cos(gamma1 + gamma2))
    k = abs(np.sin(gamma2))
    return 2 * omega * R * k, q, k


def cycloid_cone_speed(
    t: float | np.ndarray,
    rb: float = 1,
    rc: float = 1,
    C: float = 0.5,
    v_offs: np.ndarray = ORIGIN,
) -> float | np.ndarray:
    """|d/dt cycloid_cone()|. Closed form without offset, see
    _cycloid_cone_plain_coeffs(); the norm of the derivative otherwise."""
    if C == 0:
        return cycloid_circle_speed(t, rb, rc, v_offs)
    if np.any(np.asarray(v_offs)[:2] != 0):
        return np.linalg.norm(
            cycloid_cone_derivative(t, rb, rc, C, 0, v_offs, 1), axis=-1
        )
    scale, q, k = _cycloid_cone_plain_coeffs(rb, rc, C)
    sin_y = np.sin(q * np.asarray(t, dtype=float) / 2)
    return scale * np.abs(sin_y) * np.sqrt(1 - k**2 * sin_y**2)


def cycloid_cone_arc_length(
    t: float | np.ndarray, rb: float = 1, rc: float = 1, C: float = 0.5
) -> float | np.ndarray:
    """Arc length antiderivative F(t) of the plain conic cycloid (no v_offs).

    With y = q t / 2 (see _cycloid_cone_plain_coeffs()), the substitution
    u = cos(y) turns sin(y) sqrt(1 - k^2 sin^2 y) dy into -sqrt(k'^2 + k^2 u^2) du,
    k' = sqrt(1 - k^2). Its antiderivative

        Q(u) = (u sqrt(k'^2 + k^2 u^2) + k'^2 / k asinh(k u / k')) / 2

    is odd, and |sin y| makes the integral grow by 2 Q(1) per half period:

        F(t) = 2 scale / q (2 j Q(1) + Q(1) - Q(cos(y - j pi))),  j = floor(y / pi).

    The offset case (a trochoid) leads to a general elliptic integral and is not
    covered.

    Parameters
    ----------
    t : float or np.ndarray
        Rolling angle(s).
    rb, rc, C :
        See cycloid_cone().
    """
    if C == 0:
        return cycloid_circle_arc_length(t, rb, rc)
    scale, q, k = _cycloid_cone_plain_coeffs(rb, rc, C)
    k_c = np.sqrt(1 - k**2)

    def antideriv(u: float | np.ndarray) -> float | np.ndarray:
        if k == 0:
            return u
        return (
            u * np.sqrt(k_c**2 + k**2 * u**2) + k_c**2 / k * np.arcsinh(k * u / k_c)
        ) / 2

    y = q * np.asarray(t, dtype=float) / 2
    j = np.floor(y / PI)
    q1 = antideriv(1.0)
    return 2 * scale / q * (2 * j * q1 + q1 - antideriv(np.cos(y - j * PI)))


def _octoid_profile_q(
    w: float | np.ndarray, alpha: float, beta: float, r: float, n: int
) -> np.ndarray:
    """n-th derivative (n = 0, 1, 2) in w of the octoid's in-frame vector q(w).

    With u the rolling parameter and w = u sin(beta), Figliolini's formula (see
    octoid()) factors into P(u) = Rz(pi/2 - u) q(w), q = Rf (A, B, V2), where
    D = 1 - cos^2(alpha) sin^2(w), Rf = -r D^(-1/2), A = sin(beta) D + K sin(w),
    B = cos^2(alpha) sin(2w) / 2, V2 = -cos(beta) D + L sin(w),
    K = cos(beta) sin(alpha) cos(alpha), L = sin(beta) sin(alpha) cos(alpha).
    """
    sa, ca, sb, cb = np.sin(alpha), np.cos(alpha), np.sin(beta), np.cos(beta)
    K, L = cb * sa * ca, sb * sa * ca
    w = np.asarray(w, dtype=float)
    sw, cw, s2w, c2w = np.sin(w), np.cos(w), np.sin(2 * w), np.cos(2 * w)
    D = [1 - ca**2 * sw**2, -(ca**2) * s2w, -2 * ca**2 * c2w]
    Rf = [
        -r * D[0] ** -0.5,
        r / 2 * D[0] ** -1.5 * D[1],
        r / 2 * (-1.5 * D[0] ** -2.5 * D[1] ** 2 + D[0] ** -1.5 * D[2]),
    ]
    A = [sb * D[0] + K * sw, sb * D[1] + K * cw, sb * D[2] - K * sw]
    B = [ca**2 * s2w / 2, ca**2 * c2w, -2 * ca**2 * s2w]
    V2 = [-cb * D[0] + L * sw, -cb * D[1] + L * cw, -cb * D[2] - L * sw]

    def product(
        f: list[float | np.ndarray], g: list[float | np.ndarray]
    ) -> float | np.ndarray:
        # Leibniz rule up to n = 2
        return [
            f[0] * g[0],
            f[1] * g[0] + f[0] * g[1],
            f[2] * g[0] + 2 * f[1] * g[1] + f[0] * g[2],
        ][n]

    return np.stack([product(Rf, A), product(Rf, B), product(Rf, V2)], axis=-1)


def octoid_derivative(
    t: float | np.ndarray,
    base_rad: float = 0.5,
    sphere_rad: float = 1.0,
    alpha: float = 20 * PI / 180,
    angle: float = 0.0,
    n: int = 1,
) -> np.ndarray:
    """n-th derivative (n = 1 or 2) of octoid() with respect to t.

    octoid() is Ro (Rz(pi/2 - t) q(t sin(beta))) + const, with the fixed rotation
    Ro = Rz(pi/2 + angle) Ry(pi), see _octoid_profile_q(). Leibniz rule over the
    rotation and q.

    Parameters
    ----------
    t : float or np.ndarray
        Rolling parameter(s), scalar or (N,).
    base_rad, sphere_rad, alpha, angle :
        See octoid().
    n : int
        Derivative order, 1 or 2.

    Returns
    -------
    np.ndarray
        (3,) or (N, 3) derivative vector(s).
    """
    if n not in (1, 2):
        raise NotImplementedError("octoid_derivative supports n = 1 and 2.")
    beta = np.arcsin(base_rad / sphere_rad)
    sb = np.sin(beta)
    t = np.asarray(t, dtype=float)
    result = 0.0
    for j in range(n + 1):
        m = n - j
        q_m = sb**m * _octoid_profile_q(t * sb, alpha, beta, sphere_rad, m)
        # d^j/dt^j Rz(pi/2 - t) = (-1)^j Rz^(j)(pi/2 - t)
        result = result + comb(n, j, exact=True) * (-1) ** j * _rotate_z_derivative(
            q_m, PI / 2 - t, j
        )
    outer = scp_Rotation.from_euler("yz", angles=[PI, PI / 2 + angle]).as_matrix()
    return result @ outer.T


def vectorize(
    func: Callable[Concatenate[float, _P], _R],
) -> Callable[Concatenate[float | np.ndarray | list, _P], _R | np.ndarray]:
    """Make a function of one scalar parameter numpy-like in that parameter.

    Usable as a decorator or a wrapper. The first argument may be a scalar, a 0-d
    array, a list or an array of any shape; the other arguments are passed through.
    For an input of shape S and a per-value output of shape P (e.g. (3,) for a
    point) the result has shape S + P; scalar input returns func's own output. The
    values are evaluated one by one, so prefer writing func with numpy operations
    where possible.

    Parameters
    ----------
    func : callable
        func(t, *args, **kwargs) for a scalar t.

    Returns
    -------
    callable
        Same signature, vectorized over t.
    """

    @functools.wraps(func)
    def vector_handler(
        t: float | np.ndarray | list, *args: _P.args, **kwargs: _P.kwargs
    ) -> _R | np.ndarray:
        if np.ndim(t) == 0:
            return func(t[()] if isinstance(t, np.ndarray) else t, *args, **kwargs)
        t_arr = np.asarray(t)
        values = [np.asarray(func(u, *args, **kwargs)) for u in t_arr.ravel()]
        if not values:
            return np.empty(t_arr.shape + (3,))
        shapes = {v.shape for v in values}
        if len(shapes) > 1:
            raise ValueError(
                f"{getattr(func, '__name__', func)} returned values of different "
                f"shapes {sorted(shapes)} over the input."
            )
        return np.stack(values).reshape(t_arr.shape + values[0].shape)

    return vector_handler


def arc_from_2_point(
    t: float,
    p0: np.ndarray = RIGHT,
    p1: np.ndarray = UP,
    curvature: float = 1.0,
    axis: np.ndarray = OUT,
    revolutions: float = 0.0,
) -> np.ndarray:
    if curvature == 0:
        return p0 + t * (p1 - p0)
    else:
        # axis = normalize_vector( np.cross((p0-center),(p1-center)))
        if any((p1 - p0) != 0):
            dp = normalize_vector(p1 - p0)
            axis = normalize_vector(axis - np.dot(axis, dp) * dp)
        r = 1 / curvature
        if abs(r) < np.linalg.norm(p1 - p0) / 2:
            r = np.linalg.norm(p1 - p0) / 2 * np.sign(r)

        h = np.sqrt(r**2 - (np.linalg.norm(p1 - p0) / 2) ** 2) * np.sign(r)

        center = (p0 + p1) / 2 - np.cross(dp, axis) * h

        if any(np.isnan(axis)):
            axis = OUT
        d_angle = np.arctan2(
            np.linalg.norm(np.cross((p0 - center), (p1 - center))),
            np.dot((p1 - center), (p0 - center)),
        )
        d_angle += revolutions * PI * 2

        angles = t * axis * d_angle
        rot1 = scp_Rotation.from_rotvec(angles)
        return center + rot1.apply((p0 - center)).reshape(VSHAPE)


def arc_from_2_point_center(
    t: float,
    p0: np.ndarray = RIGHT,
    p1: np.ndarray = UP,
    center: np.ndarray = ORIGIN,
    revolutions: float = 0.0,
) -> np.ndarray:

    axis = normalize_vector(np.cross(p0 - center, p1 - center))

    d_angle = np.arctan2(
        np.linalg.norm(np.cross((p0 - center), (p1 - center))),
        np.dot((p1 - center), (p0 - center)),
    )
    d_angle += revolutions * PI * 2

    angles = t * axis * d_angle
    rot1 = scp_Rotation.from_rotvec(angles)
    return center + rot1.apply((p0 - center)).reshape(VSHAPE)


def bezier(t: float | np.ndarray, points: np.ndarray) -> float | np.ndarray:
    # n is the number of points, degree of polynomial is n-1
    n = np.shape(points)[0]
    d = n - 1
    output = np.zeros(points.shape[1:])
    for k in range(n):
        output = output + points[k] * comb(d, k) * (t**k) * ((1 - t) ** (d - k))
    return output


def bezier_coeff(t: float | np.ndarray, n: int) -> np.ndarray:
    return np.stack(
        [comb((n - 1), k) * (t**k) * ((1 - t) ** ((n - 1) - k)) for k in range(n)],
        axis=-1,
    )


def bezierdc(t: float | np.ndarray, points: np.ndarray) -> np.ndarray:
    """
    Bezier curve evaluation using decasteljau algorithm. Works faster for arrays of t than iterating naive Bezier algorithm with bernstein polynomials.
    t: float or np 1darray
    points: 2d array of control points
    """

    if not isinstance(t, np.ndarray):
        t = np.array([t])
        single_t = True
    else:
        single_t = False

    # points axis 0: control points listing, axis 1+ : coordinates
    # t axis 0: t values
    # working axis 0: t values, axis 1: control points listing, axis 2+ : coordinates

    n = t.shape[0]
    d = points.shape[0]
    # Add as many singleton dimensions as needed
    t_shape = t.shape + (1,) * (points.ndim)
    t_expanded = t.reshape(t_shape)

    points2 = np.repeat(np.expand_dims(points, 0), n, axis=0)

    for k in range(d - 1):
        points2 = (1 - t_expanded) * points2[:, :-1] + (t_expanded) * points2[:, 1:]

    if single_t:
        return points2.squeeze()
    else:
        return points2.squeeze(1)


def lerp(t: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    t_shape = t.shape + (1,) * a.ndim  # Add as many singleton dimensions as needed
    t_expanded = t.reshape(t_shape)
    return (1 - t_expanded) * a + (t_expanded) * b


def interpolate(
    x: float | np.ndarray,
    x0: float | np.ndarray,
    x1: float | np.ndarray,
    y0: float | np.ndarray,
    y1: float | np.ndarray,
) -> float | np.ndarray:
    return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


def bracketed_roots(
    func: Callable[[np.ndarray], np.ndarray],
    a: np.ndarray,
    b: np.ndarray,
    fa: np.ndarray,
    fb: np.ndarray,
    xtol: float = 2e-12,
    maxiter: int = 100,
) -> np.ndarray:
    """Roots of many scalar problems at once, each within its own bracket.

    Chandrupatla's method: inverse quadratic interpolation where it is safe, bisection
    elsewhere. For a single root scipy's brentq is the better choice.

    Parameters
    ----------
    func : callable
        Maps (N,) to (N,), element i belongs to problem i.
    a, b : np.ndarray
        (N,) bracket ends.
    fa, fb : np.ndarray
        (N,) values at a and b, of opposite signs (or zero) in each problem.
    xtol : float
        Bracket width where a problem is done.
    maxiter : int
        A RuntimeError is raised if the problems take more steps than this.

    Returns
    -------
    np.ndarray
        (N,) roots.
    """
    # x1 is the latest point, [x1, x2] the bracket, x3 the point dropped last
    x1, x2, f1, f2 = (np.array(x, dtype=float) for x in (a, b, fa, fb))
    if np.any(~(f1 * f2 <= 0)):
        raise ValueError("Every bracket needs values of opposite signs at its ends.")
    t = np.full(x1.shape, 0.5)
    for _ in range(maxiter):
        best = np.where(np.abs(f1) <= np.abs(f2), x1, x2)
        width = np.abs(x2 - x1)
        done = (f1 == 0) | (f2 == 0) | (width <= xtol + 4 * np.spacing(np.abs(best)))
        if np.all(done):
            return best
        x = np.where(done, best, x1 + t * (x2 - x1))
        f = func(x)
        same = np.sign(f) == np.sign(f1)
        # a solved problem keeps its bracket
        x3, f3 = np.where(same, x1, x2), np.where(same, f1, f2)
        x2 = np.where(done | same, x2, x1)
        f2 = np.where(done | same, f2, f1)
        x1, f1 = np.where(done, x1, x), np.where(done, f1, f)
        with np.errstate(all="ignore"):
            xi, phi = (x1 - x2) / (x3 - x2), (f1 - f2) / (f3 - f2)
            t = f1 / (f2 - f1) * f3 / (f2 - f3) + (x3 - x1) / (x2 - x1) * f1 / (
                f3 - f1
            ) * f2 / (f3 - f2)
            smooth = (phi**2 < xi) & ((1 - phi) ** 2 < 1 - xi) & np.isfinite(t)
            # at least half of xtol off the ends, so that the bracket closes
            t_min = np.minimum(0.5 * xtol / np.abs(x2 - x1), 0.5)
        t = np.where(smooth, np.clip(t, t_min, 1 - t_min), 0.5)
    raise RuntimeError(f"bracketed_roots did not converge in {maxiter} steps.")


def interp_extrapolate(
    x: float | np.ndarray, xp: np.ndarray, fp: np.ndarray
) -> float | np.ndarray:
    """Piecewise linear interpolation, like np.interp, with linear extrapolation.

    Outside [xp[0], xp[-1]] the first and last segments are extended, where np.interp
    would clamp.

    Parameters
    ----------
    x : float or np.ndarray
        Where to evaluate, any shape.
    xp : np.ndarray
        (N,) increasing sample locations, N >= 2.
    fp : np.ndarray
        (N,) sample values.

    Returns
    -------
    float or np.ndarray
        Same shape as x, a scalar for scalar x.
    """
    x = np.asarray(x, dtype=float)
    out = np.array(np.interp(x, xp, fp), dtype=float)
    below = x < xp[0]
    if np.any(below):
        out[below] = interpolate(x[below], xp[0], xp[1], fp[0], fp[1])
    above = x > xp[-1]
    if np.any(above):
        out[above] = interpolate(x[above], xp[-1], xp[-2], fp[-1], fp[-2])
    return out[()]


def ratbezier(
    t: float | np.ndarray, points: np.ndarray, weights: np.ndarray
) -> np.ndarray:
    """Non-uniform rational bezier curve evaluation at parameter t."""
    n = points.shape[0]
    point2 = points * weights.reshape(n, 1)
    if hasattr(t, "__iter__"):
        out_points = bezierdc(t, point2)
        out_weights = bezierdc(t, weights)
        return out_points / out_weights.reshape(
            out_weights.shape + (1,) * (out_points.ndim - 1)
        )
    else:
        return bezierdc(t, point2) / bezierdc(t, weights)


def bezier_diff_t(t: float | np.ndarray, points: np.ndarray, n: int = 1) -> np.ndarray:
    d = points.shape[0]
    diffpoints = points
    if n > d:
        return np.zeros(np.shape(t) + points.shape)
    for k in range(n):
        diffpoints = (d - k - 1) * (diffpoints[1:] - diffpoints[:-1])
    # diffpoints = points[1:] - points[:-1]
    diffpoints_bez = bezierdc(t, diffpoints)
    return diffpoints_bez


def ratbezier_diff_t(
    t: float | np.ndarray, points: np.ndarray, weights: np.ndarray
) -> np.ndarray:
    """Derivative of a rational bezier segment by t"""
    n = points.shape[0]
    wpoints = points * weights.reshape(n, 1)
    diffpoints = (n - 1) * (wpoints[1:] - wpoints[:-1])
    diffweights = (n - 1) * (weights[1:] - weights[:-1])

    points_bez = bezierdc(t, wpoints)
    weights_bez = bezierdc(t, weights)

    if hasattr(t, "__iter__"):
        diffpoints_bez = bezierdc(t, diffpoints)
        diffweight_bez = bezierdc(t, diffweights)
        diffweight_bez = diffweight_bez.reshape(
            diffweight_bez.shape + (1,) * (diffpoints_bez.ndim - 1)
        )
        weights_bez = weights_bez.reshape(
            weights_bez.shape + (1,) * (points_bez.ndim - 1)
        )
        out_points = (
            weights_bez * diffpoints_bez - diffweight_bez * points_bez
        ) / weights_bez**2

    else:
        diffpoints_bez = bezierdc(t, diffpoints)
        diffweight_bez = bezierdc(t, diffweights)

        out_points = (
            diffpoints_bez * weights_bez - points_bez * diffweight_bez
        ) / weights_bez**2
    return out_points


def bezier_diff_p(t: float | np.ndarray, n: int) -> np.ndarray:
    """The coefficients of points for a bezier same as differentiation by points"""
    if not isinstance(t, np.ndarray):
        t = np.array([t])
        single_t = True
    else:
        single_t = False

    nt = t.shape[0]
    out_points = np.zeros((nt, n))
    for k in range(n):
        zero_one_arr = np.zeros(n)
        zero_one_arr[k] = 1
        out_points[:, k] = bezierdc(t, zero_one_arr)
    if single_t:
        return out_points.squeeze()
    else:
        return out_points


def ratbezier_diff_points(
    t: float | np.ndarray, n: int, weights: np.ndarray
) -> np.ndarray:
    """the derivative of a rational bezier segment by points"""
    if not isinstance(t, np.ndarray):
        t = np.array([t])
        single_t = True
    else:
        single_t = False

    outval = (
        bezier_diff_p(t, n)
        * weights[np.newaxis, :]
        / bezierdc(t, weights)[:, np.newaxis]
    )
    if single_t:
        return outval.squeeze()
    else:
        return outval


def ratbezier_diff_weights(
    t: float | np.ndarray, points: np.ndarray, weights: np.ndarray
) -> np.ndarray:
    """Derivative of a rational bezier segment by weights"""
    if not isinstance(t, np.ndarray):
        t = np.array([t])
        single_t = True
    else:
        single_t = False

    # axis 0: t values, , axis 1 : weights/num degree, axis 2: control point dim

    n = points.shape[0]
    ratbez = ratbezier(t, points, weights)
    bezier_diffp = bezier_diff_p(t, n)
    bezier_weights = bezierdc(t, weights)
    diffpart_1 = (
        bezier_diffp[:, :, np.newaxis]
        * points[np.newaxis, :, :]
        / bezier_weights[:, np.newaxis, np.newaxis]
    )
    diffpart_2 = (
        bezier_diffp[:, :, np.newaxis] / bezier_weights[:, np.newaxis, np.newaxis]
    )

    out = diffpart_1 - diffpart_2 * ratbez[:, np.newaxis, :]
    if single_t:
        return out.squeeze()
    else:
        return out


def ratbezier_surface(
    u: float, v: float, points: np.ndarray, weights: np.ndarray
) -> np.ndarray:
    # u is for first coord (dimension), v is for second dimension
    n_0 = points.shape[0]
    n_1 = points.shape[1]
    q = []
    qw = []
    for ii in range(n_0):
        rowpoints = points[ii, :]
        rowweights = weights[ii, :]
        q.append(ratbezier(v, rowpoints, rowweights))
        qw.append(bezier(v, rowweights))

    qpoints = np.stack(q, axis=0)
    qweights = np.stack(qw, axis=0)
    p_out = ratbezier(u, qpoints, qweights)
    return p_out


def ratbezier_surface_2(
    u: float, v: float, points: np.ndarray, weights: np.ndarray
) -> np.ndarray:
    n, m = points.shape[:2]
    cn = bezier_coeff(u, n)
    cm = bezier_coeff(v, m)
    parts = []
    weights_bezier = []

    for ii, jj in np.ndindex((n, m)):
        weights_bezier.append(weights[ii, jj] * cn[ii] * cm[jj])
        parts.append(points[ii, jj] * weights[ii, jj] * cn[ii] * cm[jj])

    return np.sum(parts, axis=0) / np.sum(weights_bezier)


def calc_ratbezier_arc(
    p0: np.ndarray, p2: np.ndarray, center: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Returns points and weights of a quadratic non-uniform bezier segment representing
    an arc of a circle defined by the points p0, p2, and the center."""
    pmid = (p0 + p2) / 2
    h_angle = angle_between_vectors(p0 - center, p2 - center) / 2
    # p0 and p2 should be on the same radius, but adding little numeric redundancy here with the average
    radius = (np.linalg.norm(p0 - center) + np.linalg.norm(p2 - center)) / 2
    p1 = (
        normalize_vector(pmid - center)
        * (np.sin(h_angle) ** 2 / np.cos(h_angle) + np.cos(h_angle))
        * radius
        + center
    )
    bz_points = np.array([p0, p1, p2])
    bz_weights = np.array([1, np.cos(h_angle), 1])
    return bz_points, bz_weights


def calc_quadratic_bezier_interp(
    p0: np.ndarray, p1: np.ndarray, p2: np.ndarray
) -> np.ndarray:
    """Returns the control points of a quadratic bezier curve that interpolates the
    points p0, p1, p2 at t=0, t=0.5, t=1 respectively."""
    return np.array([p0, (4 * p1 - p0 - p2), p2])


def xyz_to_spherical(v: np.ndarray, center: np.ndarray = ORIGIN) -> np.ndarray:
    """Convert to spherical coordinates. Spherical center can be set as kwarg. Zero angles are at the north pole and along the x axis.
    Returns: r: radius, phi: azimuth angle (rotation around z), theta: polar angle (altitude angle)
    """
    v = np.asarray(v)
    center = np.asarray(center)
    single_vector = v.ndim == 1
    if single_vector:
        v = v[np.newaxis, :]
    r = np.linalg.norm(v - center, axis=-1)
    theta = np.arccos((v - center)[:, 2] / r)
    phi = np.arctan2((v - center)[:, 1], (v - center)[:, 0])
    result = np.stack([r, phi, theta], axis=-1)
    return result[0] if single_vector else result


def spherical_to_xyz(s: np.ndarray, center: np.ndarray = ORIGIN) -> np.ndarray:
    """
    Convert to cartesian coordinates. Spherical center can be set as kwarg. Zero angles are at the north pole and along the x axis.
    Input convention: s= [r, phi, theta] (radius, azimuth angle, polar angle)
    Returns: x, y, z coordinates
    """
    s = np.asarray(s)
    center = np.asarray(center)
    single_vector = s.ndim == 1
    if single_vector:
        s = s[np.newaxis, :]
    r, phi, theta = s[:, 0], s[:, 1], s[:, 2]
    x = r * np.sin(theta) * np.cos(phi) + center[0]
    y = r * np.sin(theta) * np.sin(phi) + center[1]
    z = r * np.cos(theta) + center[2]
    result = np.stack([x, y, z], axis=-1)
    return result[0] if single_vector else result


def xyz_to_cylindrical(v: np.ndarray, center: np.ndarray = ORIGIN) -> np.ndarray:
    """
    Convert to cylindrical coordinates. Cylindrical center can be set as kwarg. Zero angles are at the x axis.
    Returns:
    r: radius,
    phi: azimuth angle (rotation around z),
    z: height"""
    v = np.asarray(v)
    center = np.asarray(center)
    single_vector = v.ndim == 1
    if single_vector:
        v = v[np.newaxis, :]
    r = np.linalg.norm((v - center)[:, :2], axis=-1)
    phi = np.arctan2((v - center)[:, 1], (v - center)[:, 0])
    z = (v - center)[:, 2]
    result = np.stack([r, phi, z], axis=-1)
    return result[0] if single_vector else result


def cylindrical_to_xyz(c: np.ndarray, center: np.ndarray = ORIGIN) -> np.ndarray:
    """
    Convert to cartesian coordinates. Cylindrical center can be set as kwarg. Zero angles are at the x axis.
    Input convention: c= [r, phi, z]
    Returns: x, y, z coordinates
    """
    c = np.asarray(c)
    center = np.asarray(center)
    single_vector = c.ndim == 1
    if single_vector:
        c = c[np.newaxis, :]
    r, phi, z = c[:, 0], c[:, 1], c[:, 2]
    x = r * np.cos(phi) + center[0]
    y = r * np.sin(phi) + center[1]
    z = z + center[2]
    result = np.stack([x, y, z], axis=-1)
    return result[0] if single_vector else result


# hpv coordinates (GEOM_CONVENTIONS), in the unit frame of a gear: pitch point at the
# origin, gear axis parallel to Z through (-r, 0, 0), r = 1 / curvature.


def _hpv_carrier(curvature: float, gamma: float) -> tuple[float, float, np.ndarray]:
    """Pitch radius r, sphere radius R (inf on a plane) and the carrier center.

    The center is the gear center for a plane, the cone apex for a sphere.
    """
    r = 1 / curvature
    if gamma == 0:
        return r, np.inf, np.array([-r, 0.0, 0.0])
    big_r = r / np.sin(gamma)
    return r, big_r, np.array([-r, 0.0, big_r * np.cos(gamma)])


def xyz_to_hpv(points: np.ndarray, curvature: float, gamma: float) -> np.ndarray:
    """hpv coordinates of unit-frame points.

    - h: distance along the carrier surface from the pitch circle, positive
      towards the addendum (+x at the pitch point, for any curvature and gamma).
    - p: arc length along the pitch circle (r * azimuth), 0 at the pitch point. One
      tooth is p -> p + PI, like a module-1 rack. The azimuth wraps at +-PI, so p
      is returned in (-PI*|r|, PI*|r|].
    - v: signed distance off the carrier surface, 0 on it (+z for spur).

    Per kind:

    - rack (curvature == 0): identity, h = x, p = y, v = z.
    - cylindrical (gamma == 0): h = radius offset, v = z.
    - spherical: h = arc along the meridian great circle, v = radial offset from
      the sphere around the cone apex.

    Works for negative curvature (inside ring) and negative gamma, where r and R
    are negative.

    Parameters
    ----------
    points : np.ndarray
        (3,) or (N, 3) points in the unit frame.
    curvature : float
        Curvature of the pitch circle, 2 / z for z teeth at unit module.
    gamma : float
        Half cone angle, 0 for a plane.

    Returns
    -------
    np.ndarray
        Same shape as points.
    """
    points = np.asarray(points, dtype=float)
    if curvature == 0:
        return points.copy()

    r, big_r, center = _hpv_carrier(curvature, gamma)
    s = np.sign(r)
    d = points - center
    dx, dy, dz = d[..., 0], d[..., 1], d[..., 2]
    rho = np.hypot(dx, dy)
    # rotated by pi for s < 0, so the pitch point is at 0 for rings too
    p = r * np.arctan2(s * dy, s * dx)

    if gamma == 0:
        h = s * rho - r
        return np.stack([h, p, dz], axis=-1)

    altitude = np.arctan2(dz, rho)
    altitude_0 = np.arctan2(-center[2], abs(r))
    h = s * big_r * (altitude - altitude_0)
    v = big_r - np.sign(big_r) * np.hypot(rho, dz)
    return np.stack([h, p, v], axis=-1)


def hpv_to_xyz(hpv: np.ndarray, curvature: float, gamma: float) -> np.ndarray:
    """Inverse of xyz_to_hpv(): unit-frame points from hpv coordinates.

    p is not wrapped, so p -> p + 2*PI*|r| returns the same point.

    Parameters
    ----------
    hpv : np.ndarray
        (3,) or (N, 3) hpv coordinates.
    curvature, gamma : float
        See xyz_to_hpv().

    Returns
    -------
    np.ndarray
        Same shape as hpv.
    """
    hpv = np.asarray(hpv, dtype=float)
    if curvature == 0:
        return hpv.copy()

    r, big_r, center = _hpv_carrier(curvature, gamma)
    s = np.sign(r)
    h, p, v = hpv[..., 0], hpv[..., 1], hpv[..., 2]
    azimuth = p / r

    if gamma == 0:
        rho_signed = h + r  # = s * rho
        dz = v
    else:
        altitude_0 = np.arctan2(-center[2], abs(r))
        altitude = altitude_0 + h / (s * big_r)
        dist = np.sign(big_r) * (big_r - v)
        rho_signed = s * dist * np.cos(altitude)
        dz = dist * np.sin(altitude)

    d = np.stack(
        [rho_signed * np.cos(azimuth), rho_signed * np.sin(azimuth), dz], axis=-1
    )
    return d + center


def winding_number(
    points: np.ndarray, center: np.ndarray = ORIGIN
) -> float | np.ndarray:
    """Winding number of a closed polygon around point(s), in the XY plane.

    Absolute value, from the discrete contour integral of dz / (z - c). Accurate
    for densely sampled smooth loops.

    Parameters
    ----------
    points : np.ndarray
        (N, 2+) vertices of the closed loop, the first point not repeated at the end.
    center : np.ndarray
        (2+,) point or (M, 2+) points.

    Returns
    -------
    float or np.ndarray
        Scalar for a single center, (M,) otherwise.
    """
    cpoints = points[:, 0].astype(complex) + points[:, 1].astype(complex) * 1j
    diffs = (np.roll(cpoints, -1, axis=0) - np.roll(cpoints, 1, axis=0)) / 2
    if center.ndim == 1:
        ccenter = center[0] + center[1] * 1j
        return np.abs(np.sum(diffs / (cpoints - ccenter))) / (2 * PI)
    ccenter = center[:, 0] + center[:, 1] * 1j
    return np.abs(
        np.sum(
            diffs[np.newaxis, :] / (cpoints[np.newaxis, :] - ccenter[:, np.newaxis]),
            axis=1,
        )
    ) / (2 * PI)


def octoid(
    t: float | np.ndarray,
    base_rad: float = 0.5,
    sphere_rad: float = 1.0,
    alpha: float = 20 * PI / 180,
    angle: float = 0.0,
    v_offs: np.ndarray = ORIGIN,
    z_offs: float = 0.0,
) -> np.ndarray:
    """Point(s) of the octoidal bevel gear tooth flank for rolling parameter(s) t,
    vectorized.

    From Giorgio Figliolini: Algorithms for Involute and Octoidal Bevel-Gear
    Generation, DOI: 10.1115/1.1900147. The formula factors into
    Ro (Rz(pi/2 - t) q(t sin(beta))) + zshift OUT, see _octoid_profile_q(), with
    Ro = Rz(pi/2 + angle) Ry(pi).

    Parameters
    ----------
    t : float or np.ndarray
        Rolling parameter(s), scalar or (N,).
    base_rad : float
        Base circle radius.
    sphere_rad : float
        Sphere radius.
    alpha : float
        Flat tooth flank angle (pressure angle).
    angle : float
        Rotation angle around Z.
    v_offs : np.ndarray
        Not supported (no octoid trochoid yet): must be zero. Kept for a signature
        common with the other flank functions.
    z_offs : float
        Offset along the Z axis.

    Returns
    -------
    np.ndarray
        (3,) for scalar t, (N, 3) for (N,) t.
    """
    if np.any(np.asarray(v_offs) != 0):
        raise NotImplementedError("octoid() does not support v_offs")
    t = np.asarray(t, dtype=float)
    beta = np.arcsin(base_rad / sphere_rad)
    q = _octoid_profile_q(t * np.sin(beta), alpha, beta, sphere_rad, 0)
    outer = scp_Rotation.from_euler("yz", angles=[PI, PI / 2 + angle]).as_matrix()
    zshift = np.sqrt(sphere_rad**2 - base_rad**2) + z_offs
    return rotate_xy(q, PI / 2 - t) @ outer.T + zshift * OUT


def _octoid_contact_q(
    w: float | np.ndarray, alpha: float, r: float, n: int
) -> np.ndarray:
    """n-th derivative (n = 0, 1, 2) in w of the octoid contact point's in-frame
    vector q(w), w = t sin(beta).

    Figliolini's contact point (see octoid_line_of_contact()) is
    q = Rf (B, -D, L sin(w)) with D = 1 - cos^2(alpha) sin^2(w), Rf = -r D^(-1/2),
    B = cos^2(alpha) sin(2w) / 2, L = sin(alpha) cos(alpha); |q| = r. Unlike the
    flank, it has no rotation with t: the path is a fixed figure-eight on the
    sphere.
    """
    sa, ca = np.sin(alpha), np.cos(alpha)
    L = sa * ca
    w = np.asarray(w, dtype=float)
    sw, cw, s2w, c2w = np.sin(w), np.cos(w), np.sin(2 * w), np.cos(2 * w)
    D = [1 - ca**2 * sw**2, -(ca**2) * s2w, -2 * ca**2 * c2w]
    Rf = [
        -r * D[0] ** -0.5,
        r / 2 * D[0] ** -1.5 * D[1],
        r / 2 * (-1.5 * D[0] ** -2.5 * D[1] ** 2 + D[0] ** -1.5 * D[2]),
    ]
    B = [ca**2 * s2w / 2, ca**2 * c2w, -2 * ca**2 * s2w]
    minus_D = [-D[0], -D[1], -D[2]]
    V2 = [L * sw, L * cw, -L * sw]

    def product(
        f: list[float | np.ndarray], g: list[float | np.ndarray]
    ) -> float | np.ndarray:
        # Leibniz rule up to n = 2
        return [
            f[0] * g[0],
            f[1] * g[0] + f[0] * g[1],
            f[2] * g[0] + 2 * f[1] * g[1] + f[0] * g[2],
        ][n]

    return np.stack([product(Rf, B), product(Rf, minus_D), product(Rf, V2)], axis=-1)


def octoid_line_of_contact(
    t: float | np.ndarray,
    base_rad: float = 0.5,
    sphere_rad: float = 1.0,
    alpha: float = 20 * PI / 180,
    angle: float = 0.0,
) -> np.ndarray:
    """Point(s) of the line of contact of octoidal bevel gears, vectorized.

    The contact point of the octoidal tooth flank for rolling parameter t, from
    Giorgio Figliolini: Algorithms for Involute and Octoidal Bevel-Gear Generation,
    DOI: 10.1115/1.1900147. It is Ro q(t sin(beta)) + zshift OUT, see
    _octoid_contact_q(), with Ro = Rz(-pi/2 + angle) Ry(pi).

    Parameters
    ----------
    t : float or np.ndarray
        Rolling parameter(s), scalar or (N,).
    base_rad : float
        Base circle radius.
    sphere_rad : float
        Sphere radius.
    alpha : float
        Flat tooth flank angle (pressure angle).
    angle : float
        Rotation angle around Z.

    Returns
    -------
    np.ndarray
        (3,) for scalar t, (N, 3) for (N,) t.
    """
    t = np.asarray(t, dtype=float)
    beta = np.arcsin(base_rad / sphere_rad)
    q = _octoid_contact_q(t * np.sin(beta), alpha, sphere_rad, 0)
    outer = scp_Rotation.from_euler("yz", angles=[PI, -PI / 2 + angle]).as_matrix()
    zshift = np.sqrt(sphere_rad**2 - base_rad**2)
    return q @ outer.T + zshift * OUT


def octoid_line_of_contact_derivative(
    t: float | np.ndarray,
    base_rad: float = 0.5,
    sphere_rad: float = 1.0,
    alpha: float = 20 * PI / 180,
    angle: float = 0.0,
    n: int = 1,
) -> np.ndarray:
    """n-th derivative (n = 1 or 2) of octoid_line_of_contact() with respect to t.

    The arc length has no elementary form: the speed is
    r sin(beta) cos(alpha) sqrt(N(sin^2 w)) / D(w) with N quadratic, an elliptic
    integral of the third kind (with complex roots for usual pressure angles).

    Parameters
    ----------
    t : float or np.ndarray
        Rolling parameter(s), scalar or (N,).
    base_rad, sphere_rad, alpha, angle :
        See octoid_line_of_contact().
    n : int
        Derivative order, 1 or 2.

    Returns
    -------
    np.ndarray
        (3,) or (N, 3) derivative vector(s).
    """
    if n not in (1, 2):
        raise NotImplementedError(
            "octoid_line_of_contact_derivative supports n = 1 and 2."
        )
    beta = np.arcsin(base_rad / sphere_rad)
    sb = np.sin(beta)
    q_n = sb**n * _octoid_contact_q(
        np.asarray(t, dtype=float) * sb, alpha, sphere_rad, n
    )
    outer = scp_Rotation.from_euler("yz", angles=[PI, -PI / 2 + angle]).as_matrix()
    return q_n @ outer.T
