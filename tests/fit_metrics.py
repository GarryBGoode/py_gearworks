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

"""Fitting accuracy metrics (REWORK_PLAN section 5.2).

Measures how well the rational Bezier data built by ``GearToSplines`` follows the
exact (analytic) gear geometry. Two levels are measured separately, so the error
budget can be split between the two fitters:

- Profile: each fitted 2D segment against its exact curve, at a few of the z levels
  the profiles were fitted at (``fit_ratbezier_optim``).
- Surface: each side-surface patch against the exact profile at z levels *between*
  the fitted levels (``conv_spline.fit_bezier_rows``). This is the total error of
  the side faces. Points are measured against the patch and its two neighbours, so
  an exact segment joint that slides along the profile between the fitted levels
  doesn't count as fit error.

Per segment / patch, distances are two-sided (exact -> fitted and fitted -> exact,
closest-point, refined with Gauss-Newton), measured at points that are not the fit
samples. Tangent-direction error is measured along the whole segment, not only at
joins; it is the cheap stand-in for curvature-based wiggle detection (deferred to
M8). Joins and patch seams are measured where the exact profile is tangent.

Bevel profiles lie on a sphere around the cone apex. For them, the radial distance
of the fitted (and, as a sanity check, the exact) profile segments from that sphere
is measured too: the off-sphere part of the profile deviation.

All distances in the results are in module units: ``GearToSplines`` works in the
gear's own frame, before the gear transform, whose scale is the module. Angles are
in radians.

This module only reads existing data structures (``GearToSplines`` attributes). It
lives in tests/ until the engine rework (M2/M3) gives it a home in the package.
"""

import contextlib
import dataclasses
import time
from typing import Callable
from unittest import mock

import numpy as np
from scipy.special import comb

import py_gearworks.core as pgw
import py_gearworks.curves as crv
import py_gearworks.conv_spline as conv_spline
from py_gearworks.conv_spline import GearToSplines
from py_gearworks.function_generators import ratbezier, ratbezier_diff_t

N_SEGMENT_SAMPLES = 101  # measured points per segment (and per patch, per z level)
N_DENSE = 401  # dense samples for the closest-point initial guess
N_GN_ITER = 8  # Gauss-Newton iterations for closest-point refinement
N_BACKTRACK = 20  # step halvings per Gauss-Newton iteration
FD_STEP = 1e-6  # finite-difference step in the exact curve parameter
TANGENT_JOIN_TOL = 1e-4  # exact joins below this angle count as tangent [rad]
MIN_SEGMENT_LENGTH = 1e-6  # shorter active segments are skipped: tangents are noise
N_SEAM_SAMPLES = 9  # samples along the height of a patch seam
N_PATCH_GRID = 21  # per patch direction, for the projection initial guess


# --- math -------------------------------------------------------------------------


def angle_between(a, b):
    """Unsigned angle between row vectors, robust near 0 and pi.

    Parameters
    ----------
    a, b : np.ndarray
        Shape (..., 3).

    Returns
    -------
    np.ndarray
        Shape (...).
    """
    cross = np.linalg.norm(np.cross(a, b), axis=-1)
    dot = np.sum(a * b, axis=-1)
    return np.arctan2(cross, dot)


def closest_param_ratbezier(points, ctrl, weights, t_init, n_iter=N_GN_ITER):
    """Parameter of the closest point on a rational Bezier segment, per point.

    Safeguarded Gauss-Newton on ``|C(t) - p|^2``, see ``_gauss_newton_closest``.

    Parameters
    ----------
    points : np.ndarray
        Shape (k, 3), the points to project.
    ctrl : np.ndarray
        Shape (n, 3), control points.
    weights : np.ndarray
        Shape (n,).
    t_init : np.ndarray
        Shape (k,), initial guesses.

    Returns
    -------
    np.ndarray
        Shape (k,).
    """
    return _gauss_newton_closest(
        points,
        lambda t: ratbezier(t, ctrl, weights),
        lambda t: ratbezier_diff_t(t, ctrl, weights),
        t_init,
        n_iter,
    )


def _gauss_newton_closest(points, func, deriv, t_init, n_iter):
    """Closest-point parameters by Gauss-Newton, clamped to [0, 1].

    Steps are halved (backtracking) until they bring the point closer. Near a
    zero-speed end (a cusp, which the fit reproduces with coinciding end control
    points) the plain step ``r.d / |d|^2`` overshoots to the far end of the segment.
    """
    t = np.array(t_init, dtype=float)
    r = func(t) - points
    dist2 = np.sum(r * r, axis=1)
    for _ in range(n_iter):
        d = deriv(t)
        step = -np.sum(r * d, axis=1) / np.maximum(np.sum(d * d, axis=1), 1e-300)
        todo = np.ones(len(t), dtype=bool)
        for _ in range(N_BACKTRACK):
            t_new = np.clip(t + step, 0, 1)
            r_new = func(t_new) - points
            dist2_new = np.sum(r_new * r_new, axis=1)
            better = todo & (dist2_new < dist2)
            t = np.where(better, t_new, t)
            r = np.where(better[:, None], r_new, r)
            dist2 = np.where(better, dist2_new, dist2)
            todo &= ~better
            if not np.any(todo):
                break
            step = np.where(todo, step / 2, 0.0)
    return t


def closest_param_curve(points, curve, s_init, n_iter=N_GN_ITER, h=FD_STEP):
    """Parameter of the closest point on an exact curve, per point.

    Like ``closest_param_ratbezier``, with a finite-difference derivative that stays
    inside [0, 1] (one-sided at the ends, see ``exact_tangent``). A central
    difference at s = 1 reads the curve beyond its end; past a cusp the curve turns
    back there, the difference vanishes and the iteration stalls at the wrong point.

    Parameters
    ----------
    points : np.ndarray
        Shape (k, 3).
    curve : Callable[[np.ndarray], np.ndarray]
        Maps parameters, shape (k,), to points, shape (k, 3).
    s_init : np.ndarray
        Shape (k,).

    Returns
    -------
    np.ndarray
        Shape (k,).
    """
    return _gauss_newton_closest(
        points, curve, lambda s: exact_tangent(curve, s, h), s_init, n_iter
    )


def nearest_index(points, cloud):
    """Index of the nearest cloud point for each point. Shapes (k, 3), (m, 3)."""
    d2 = np.sum((points[:, None, :] - cloud[None, :, :]) ** 2, axis=2)
    return np.argmin(d2, axis=1)


def bernstein(n, t):
    """Bernstein basis of degree n-1 and its derivative.

    Parameters
    ----------
    n : int
        Number of control points.
    t : np.ndarray
        Shape (k,).

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        Basis and derivative, each shape (k, n).
    """
    i = np.arange(n)
    t = np.asarray(t, dtype=float)[:, None]
    basis = comb(n - 1, i) * t**i * (1 - t) ** (n - 1 - i)
    if n == 1:
        return basis, np.zeros_like(basis)
    lower = (
        comb(n - 2, np.arange(n - 1))
        * t ** np.arange(n - 1)
        * (1 - t) ** (n - 2 - np.arange(n - 1))
    )
    deriv = np.zeros_like(basis)
    deriv[:, :-1] -= (n - 1) * lower
    deriv[:, 1:] += (n - 1) * lower
    return basis, deriv


def ratbezier_patch(u, v, ctrl, weights):
    """Rational Bezier patch point and partial derivatives at paired (u, v).

    Parameters
    ----------
    u, v : np.ndarray
        Shape (k,). u runs along axis 0 of the control net (height), v along axis 1
        (along the profile), as in ``RationalBezierSurfaceData``.
    ctrl : np.ndarray
        Shape (m, n, 3).
    weights : np.ndarray
        Shape (m, n).

    Returns
    -------
    tuple[np.ndarray, np.ndarray, np.ndarray]
        S, dS/du, dS/dv, each shape (k, 3).
    """
    m, n = weights.shape
    bu, dbu = bernstein(m, u)
    bv, dbv = bernstein(n, v)
    pw = ctrl * weights[:, :, None]
    num = np.einsum("ki,kj,ijd->kd", bu, bv, pw)
    num_u = np.einsum("ki,kj,ijd->kd", dbu, bv, pw)
    num_v = np.einsum("ki,kj,ijd->kd", bu, dbv, pw)
    w = np.einsum("ki,kj,ij->k", bu, bv, weights)[:, None]
    w_u = np.einsum("ki,kj,ij->k", dbu, bv, weights)[:, None]
    w_v = np.einsum("ki,kj,ij->k", bu, dbv, weights)[:, None]
    s = num / w
    return s, (num_u - s * w_u) / w, (num_v - s * w_v) / w


def project_to_patch(points, ctrl, weights, n_iter=N_GN_ITER):
    """Closest-point parameters (u, v) on a rational Bezier patch.

    Grid initial guess, then Gauss-Newton with a simple active set: where a step
    leaves [0, 1] in one coordinate, that coordinate is clamped and the step in the
    other one is redone on its own. (Clamping the joint step alone stalls on the
    patch edge with a wrong v, because the v step assumed u would move too.)

    Parameters
    ----------
    points : np.ndarray
        Shape (k, 3).
    ctrl, weights : np.ndarray
        As in ``ratbezier_patch``.

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        u, v, each shape (k,).
    """
    g = np.linspace(0, 1, N_PATCH_GRID)
    gu, gv = [a.ravel() for a in np.meshgrid(g, g, indexing="ij")]
    grid, _, _ = ratbezier_patch(gu, gv, ctrl, weights)
    idx = nearest_index(points, grid)
    u, v = gu[idx].copy(), gv[idx].copy()
    for _ in range(n_iter):
        s, su, sv = ratbezier_patch(u, v, ctrl, weights)
        r = s - points
        jac = np.stack([su, sv], axis=2)  # (k, 3, 2)
        jtj = np.einsum("kdi,kdj->kij", jac, jac) + 1e-14 * np.eye(2)
        jtr = np.einsum("kdi,kd->ki", jac, r)
        step = np.linalg.solve(jtj, -jtr[:, :, None])[:, :, 0]
        u_new, v_new = u + step[:, 0], v + step[:, 1]
        u_out = (u_new < 0) | (u_new > 1)
        v_out = (v_new < 0) | (v_new > 1)
        u_new, v_new = np.clip(u_new, 0, 1), np.clip(v_new, 0, 1)
        # one coordinate on the boundary: 1D step in the other, from the clamped value
        only_u = u_out & ~v_out
        only_v = v_out & ~u_out
        if np.any(only_u | only_v):
            uu = np.where(only_u, u_new, u)
            vv = np.where(only_v, v_new, v)
            s, su, sv = ratbezier_patch(uu, vv, ctrl, weights)
            r = s - points
            dv = -np.sum(r * sv, axis=1) / np.maximum(np.sum(sv * sv, axis=1), 1e-300)
            du = -np.sum(r * su, axis=1) / np.maximum(np.sum(su * su, axis=1), 1e-300)
            v_new = np.where(only_u, np.clip(vv + dv, 0, 1), v_new)
            u_new = np.where(only_v, np.clip(uu + du, 0, 1), u_new)
        u, v = u_new, v_new
    return u, v


def exact_tangent(curve, s, h=FD_STEP):
    """Tangent direction of an exact curve (not normalized). Forward difference at
    s=0, backward at s=1, central otherwise."""
    s = np.atleast_1d(np.asarray(s, dtype=float))
    lo = np.clip(s - h, 0, 1)
    hi = np.clip(s + h, 0, 1)
    return (curve(hi) - curve(lo)) / (hi - lo)[:, None]


# --- segments ---------------------------------------------------------------------


@dataclasses.dataclass
class Segment:
    """One exact curve and its fitted rational Bezier segment, in the same frame.

    Attributes
    ----------
    label : str
        Role in the profile and source curve type, e.g. ``tooth.InvoluteCurve``.
    exact : Callable[[np.ndarray], np.ndarray]
        Maps length parameters s in [0, 1], shape (k,), to points, shape (k, 3).
    fitted : crv.RationalBezier
        The fitted segment, or None when only the exact side is needed (surfaces).
    converted_exactly : bool
        True for lines and arcs under 180 degrees, which convert without fitting.
    """

    label: str
    exact: Callable[[np.ndarray], np.ndarray]
    fitted: "crv.RationalBezier | None"
    converted_exactly: bool


def _source_name(curve):
    while isinstance(curve, crv.TransformedCurve):
        curve = curve.target_curve
    name = type(curve).__name__
    return f"{name}[{curve.label}]" if getattr(curve, "label", "") else name


def _is_exact_conversion(curve):
    while isinstance(curve, crv.TransformedCurve):
        curve = curve.target_curve
    if isinstance(curve, crv.LineCurve):
        return True
    return isinstance(curve, crv.ArcCurve) and abs(curve.angle) < np.pi


def _as_list(curve):
    return curve.get_curves() if isinstance(curve, crv.CurveChain) else [curve]


def _evaluator(curve):
    """Array evaluation of a curve, shape (k,) -> (k, 3)."""
    return lambda s: curve(np.asarray(s, dtype=float))


def exact_closed_segments(profile: pgw.GearRefProfileExtended):
    """Active exact segments of the closed profile, in the order the spline profile
    lists them.

    The mirrored flank is a single mirrored chain on the exact side and a flat list
    of segments on the spline side. It is expanded here the same way
    ``gearprofile_to_spline`` builds it: mirror across the local XZ plane, reverse.

    Returns
    -------
    list[tuple[str, Callable, bool]]
        Label, exact curve (s -> points in the profile's transformed frame), and
        whether the segment converts exactly.
    """
    transform = profile.transform
    roles = [
        ("rd", profile.rd_curve),
        ("tooth", profile.tooth_curve),
        ("ra", profile.ra_curve),
        ("mirror", profile.tooth_curve_mirror),
        ("ro_conn2", profile.ro_connector_2),
        ("ro", profile.ro_curve),
        ("ro_conn0", profile.ro_connector_0),
    ]
    reversed_roles = {"ro_conn2", "ro"}  # as in GearRefProfileExtended.profile_closed
    tooth_parts = [c for c in _as_list(profile.tooth_curve) if c.active]

    def label(role, k, part, n):
        # index the tooth parts (mirror keeps the index of its source part), so
        # labels are unique within a profile
        return (
            f"{role}[{k}].{_source_name(part)}"
            if n > 1
            else f"{role}.{_source_name(part)}"
        )

    out = []
    for role, curve in roles:
        if role == "mirror":
            if not curve.active:
                continue
            for k in reversed(range(len(tooth_parts))):
                part = tooth_parts[k]

                def mirrored(s, f=_evaluator(part)):
                    return transform(f(1 - np.asarray(s)) * np.array([1, -1, 1]))

                out.append(
                    (
                        label(role, k, part, len(tooth_parts)),
                        mirrored,
                        _is_exact_conversion(part),
                    )
                )
            continue
        parts = [c for c in _as_list(curve) if c.active]
        for k, part in enumerate(parts):
            if role in reversed_roles:
                part = part.reversed()

            def placed(s, f=_evaluator(part)):
                return transform(f(s))

            out.append(
                (label(role, k, part, len(parts)), placed, _is_exact_conversion(part))
            )
    return out


def fitted_closed_segments(spline_profile):
    """Active fitted segments of a spline profile's closed chain, flattened."""
    return [c for c in spline_profile.profile_closed.get_curves() if c.active]


def paired_segments(profile, spline_profile, check_tol=1e-4):
    """Pair exact and fitted segments of one closed profile.

    The end point check only guards the pairing (a wrong pairing is off by a sizable
    fraction of the module). Small gaps are real: the fitted mirror chain is forced
    C0, so it inherits a gap of the exact chain on one side. Gaps are reported by
    ``join_metrics``.

    Raises
    ------
    AssertionError
        If the segment counts differ or end points don't coincide, i.e. the pairing
        logic no longer matches ``gearprofile_to_spline``.
    """
    exact = exact_closed_segments(profile)
    fitted = fitted_closed_segments(spline_profile)
    assert len(exact) == len(
        fitted
    ), f"segment count mismatch: exact {len(exact)}, fitted {len(fitted)}"
    segments = []
    for (label, curve, exactly), fit in zip(exact, fitted):
        ends = np.array([0.0, 1.0])
        gap = np.max(
            np.linalg.norm(
                curve(ends) - ratbezier(ends, fit.points, fit.weights), axis=1
            )
        )
        assert gap < check_tol, f"{label}: end points differ by {gap:.3e}"
        segments.append(Segment(label, curve, fit, exactly))
    return segments


# --- profile metrics --------------------------------------------------------------


def sphere_radial_error(points, sphere):
    """Distance of points from a sphere surface.

    Parameters
    ----------
    points : np.ndarray
        Shape (k, 3).
    sphere : tuple[np.ndarray, float]
        Center, shape (3,), and radius.

    Returns
    -------
    np.ndarray
        Shape (k,).
    """
    center, radius = sphere
    return np.abs(np.linalg.norm(points - center, axis=1) - radius)


def segment_metrics(seg: Segment, scale=1.0, sphere=None):
    """Two-sided deviation and tangent-direction error of one fitted segment.

    Parameters
    ----------
    seg : Segment
    scale : float
        Distances are divided by this (the module).
    sphere : tuple[np.ndarray, float], optional
        For bevel gears: the sphere the profile lies on (center, radius). Adds the
        radial (off-sphere) error of the fitted and the exact segment. The fitted
        one is the part of the deviation that leaves the sphere; it is at most
        ``dev_max``.

    Returns
    -------
    dict or None
        None for degenerate (near zero length) segments.
    """
    ctrl, w = seg.fitted.points, seg.fitted.weights
    s_dense = np.linspace(0, 1, N_DENSE)
    exact_dense = seg.exact(s_dense)
    if _polyline_length(exact_dense) < MIN_SEGMENT_LENGTH:
        return None
    t_dense = np.linspace(0, 1, N_DENSE)
    fitted_dense = ratbezier(t_dense, ctrl, w)

    # exact -> fitted
    step = (N_DENSE - 1) // (N_SEGMENT_SAMPLES - 1)
    s_meas = s_dense[::step]
    exact_pts = exact_dense[::step]
    t_match = closest_param_ratbezier(
        exact_pts, ctrl, w, t_dense[nearest_index(exact_pts, fitted_dense)]
    )
    d_ef = np.linalg.norm(ratbezier(t_match, ctrl, w) - exact_pts, axis=1)

    # fitted -> exact. Offset half a step so these are not the same points.
    t_meas = np.linspace(
        0.5 / N_SEGMENT_SAMPLES, 1 - 0.5 / N_SEGMENT_SAMPLES, N_SEGMENT_SAMPLES
    )
    fitted_pts = ratbezier(t_meas, ctrl, w)
    s_match = closest_param_curve(
        fitted_pts, seg.exact, s_dense[nearest_index(fitted_pts, exact_dense)]
    )
    d_fe = np.linalg.norm(seg.exact(s_match) - fitted_pts, axis=1)

    # tangent direction along the segment, at the exact samples
    tan_err = angle_between(
        exact_tangent(seg.exact, s_meas), ratbezier_diff_t(t_match, ctrl, w)
    )

    dist = np.concatenate([d_ef, d_fe]) / scale
    row = {
        "label": seg.label,
        "converted_exactly": bool(seg.converted_exactly),
        "dev_max": float(dist.max()),
        "dev_rms": float(np.sqrt(np.mean(dist**2))),
        "tan_max": float(tan_err.max()),
        "tan_rms": float(np.sqrt(np.mean(tan_err**2))),
        "w_min": float(w.min()),
        "w_max": float(w.max()),
        "sphere_max": None,
        "exact_sphere_max": None,
    }
    if sphere is not None:
        row["sphere_max"] = float(
            sphere_radial_error(fitted_dense, sphere).max() / scale
        )
        row["exact_sphere_max"] = float(
            sphere_radial_error(exact_dense, sphere).max() / scale
        )
    return row


def _polyline_length(points):
    return float(np.sum(np.linalg.norm(np.diff(points, axis=0), axis=1)))


def _is_degenerate(seg):
    return _polyline_length(seg.exact(np.linspace(0, 1, 11))) < MIN_SEGMENT_LENGTH


def _end_tangent(ctrl, at_end):
    """Rational Bezier end tangent direction: P1-P0 or Pn-P(n-1), whatever the
    weights (as long as they are positive)."""
    return ctrl[-1] - ctrl[-2] if at_end else ctrl[1] - ctrl[0]


def join_metrics(segments, closed=True, scale=1.0):
    """Tangent angles and position gaps at the joins between consecutive segments.

    Returns
    -------
    list[dict]
        Per join: labels, exact and fitted angle, whether the exact join is tangent,
        exact and fitted position gap (divided by ``scale``). Degenerate (near zero
        length) segments are left out, their neighbours are paired directly.
    """
    segments = [s for s in segments if not _is_degenerate(s)]
    pairs = list(zip(segments[:-1], segments[1:]))
    if closed:
        pairs.append((segments[-1], segments[0]))
    out = []
    for a, b in pairs:
        ta = exact_tangent(a.exact, [1.0])[0]
        tb = exact_tangent(b.exact, [0.0])[0]
        exact_angle = float(angle_between(ta, tb))
        fitted_angle = float(
            angle_between(
                _end_tangent(a.fitted.points, True),
                _end_tangent(b.fitted.points, False),
            )
        )
        exact_gap = np.linalg.norm(
            a.exact(np.array([1.0]))[0] - b.exact(np.array([0.0]))[0]
        )
        fitted_gap = np.linalg.norm(a.fitted.points[-1] - b.fitted.points[0])
        out.append(
            {
                "labels": f"{a.label} | {b.label}",
                "exact": exact_angle,
                "fitted": fitted_angle,
                "tangent": bool(exact_angle < TANGENT_JOIN_TOL),
                "exact_gap": float(exact_gap / scale),
                "fitted_gap": float(fitted_gap / scale),
            }
        )
    return out


# --- surface metrics --------------------------------------------------------------


def _patch_arrays(surf_data):
    return [(p["points"], p["weights"]) for p in surf_data.get_patches()]


def patch_metrics(patch, exact_curve, scale=1.0):
    """Distance of exact profile points (at one z) to a patch, one-sided.

    The exact points are at a z level between the fitted ones; their v (along the
    profile) and u (height) on the patch are both unknown, hence the projection.
    """
    ctrl, w = patch
    pts = exact_curve(np.linspace(0, 1, N_SEGMENT_SAMPLES))
    u, v = project_to_patch(pts, ctrl, w)
    s, _, _ = ratbezier_patch(u, v, ctrl, w)
    return np.linalg.norm(s - pts, axis=1) / scale


def seam_angles(patch_a, patch_b):
    """Angle between the two patches' surface normals along their shared edge (the
    v=1 edge of a, v=0 edge of b).

    The edge tangent dS/du is shared, so the normal angle is the angle between the
    across-seam tangents dS/dv with their dS/du component removed.
    """
    u = np.linspace(0, 1, N_SEAM_SAMPLES)
    _, su, sva = ratbezier_patch(u, np.ones_like(u), *patch_a)
    _, _, svb = ratbezier_patch(u, np.zeros_like(u), *patch_b)
    e = su / np.linalg.norm(su, axis=1, keepdims=True)
    sva = sva - np.sum(sva * e, axis=1, keepdims=True) * e
    svb = svb - np.sum(svb * e, axis=1, keepdims=True) * e
    return angle_between(sva, svb)


# --- per gear ---------------------------------------------------------------------


def profile_sphere(builder, z_seg, z_level):
    """Sphere of a fitted bevel profile, in the builder's frame, or None for
    cylindrical gears.

    The cone of ``shape_recipe(z)`` gives center and radius in the profile's local
    frame; the profile transform places them.
    """
    z = builder.z_levels[z_seg][z_level]
    cone = builder.gear.shape_recipe(z).cone
    if cone.cone_angle == 0:
        return None
    transform = builder.gear_stacks[z_seg][z_level].transform
    center = transform(cone.center_untransformed[None, :])[0]
    return center, cone.spherical_radius_untransformed * transform.scale


def _profile_z_indices(n_tweens):
    """First, middle and last fitted level of a z segment."""
    return sorted({0, n_tweens // 2, n_tweens - 1})


def _surface_z_values(z_levels):
    """z levels between fitted levels: midpoints of the first, middle and last gap.

    Parameters
    ----------
    z_levels : np.ndarray
        z of the fitted levels (slices) of a z segment, increasing.
    """
    tweens = np.asarray(z_levels)
    mids = (tweens[:-1] + tweens[1:]) / 2
    return [mids[k] for k in sorted({0, len(mids) // 2, len(mids) - 1})]


def measure_builder(builder: GearToSplines, scale=1.0):
    """Fit metrics of a built ``GearToSplines`` (or ``GearBuilder``).

    Parameters
    ----------
    builder : GearToSplines
        After construction; ``gear.builder`` once ``build_part()`` has run.
    scale : float
        Distances are divided by this. The builder's data is already in module
        units, so the default of 1 gives module units.

    Returns
    -------
    dict
        ``profile_segments``, ``joins``, ``surface_patches``, ``seams`` (lists of
        per-item records) and ``summary``.
    """
    seg_rows, join_rows, patch_rows, seam_rows = [], [], [], []
    z_vals = builder.z_vals
    n_tw = builder.n_z_tweens
    for zi in range(len(z_vals) - 1):
        # profile fits, at fitted levels
        tangent_joins = None
        for k in _profile_z_indices(n_tw):
            exact = builder.gear_stacks[zi][k]
            spline = builder.spline_profile_stacks[zi][k]
            segments = paired_segments(exact, spline)
            sphere = profile_sphere(builder, zi, k)
            for seg in segments:
                row = segment_metrics(seg, scale, sphere)
                if row is not None:
                    seg_rows.append({"z_seg": zi, "z_level": k, **row})
            joins = join_metrics(segments, scale=scale)
            join_rows += [{"z_seg": zi, "z_level": k, **j} for j in joins]
            if tangent_joins is None:
                tangent_joins = {j["labels"]: j["tangent"] for j in joins}

        # surfaces, between fitted levels
        patches = _patch_arrays(builder.side_surf_data[zi])
        labels = [
            lab for lab, _, _ in exact_closed_segments(builder.gear_stacks[zi][0])
        ]
        assert len(patches) == len(
            labels
        ), f"patch count {len(patches)} != segment count {len(labels)}"
        n = len(patches)
        for z in _surface_z_values(builder.z_levels[zi]):
            profile = pgw.GearRefProfileExtended.from_refprofile(
                builder.gear.curve_gen_at_z(z), builder.gear.shape_recipe(z).cone
            )
            exact = exact_closed_segments(profile)
            for i, ((label, curve, _), patch) in enumerate(zip(exact, patches)):
                # the patch and its neighbours: an exact joint that slides along
                # the profile (between the fitted levels) moves a bit of one
                # segment over the next patch, which is not a fit error
                dist = np.min(
                    [
                        patch_metrics(patches[j], curve, scale)
                        for j in sorted({(i - 1) % n, i, (i + 1) % n})
                    ],
                    axis=0,
                )
                patch_rows.append(
                    {
                        "z_seg": zi,
                        "z": float(z),
                        "label": label,
                        "dev_max": float(dist.max()),
                        "dev_rms": float(np.sqrt(np.mean(dist**2))),
                        "w_min": float(patch[1].min()),
                        "w_max": float(patch[1].max()),
                    }
                )
        for i in range(n):
            pair = f"{labels[i]} | {labels[(i + 1) % n]}"
            if tangent_joins.get(pair):
                ang = seam_angles(patches[i], patches[(i + 1) % n])
                seam_rows.append(
                    {"z_seg": zi, "labels": pair, "angle_max": float(ang.max())}
                )

    return {
        "profile_segments": seg_rows,
        "joins": join_rows,
        "surface_patches": patch_rows,
        "seams": seam_rows,
        "summary": summarize(seg_rows, join_rows, patch_rows, seam_rows),
    }


def _worst(rows, key):
    if not rows:
        return 0.0, ""
    row = max(rows, key=lambda r: r[key])
    return row[key], row["label"] if "label" in row else row["labels"]


def summarize(seg_rows, join_rows, patch_rows, seam_rows):
    """Per-gear maxima, with the label of the worst item."""
    fitted = [r for r in seg_rows if not r["converted_exactly"]]
    tangent = [
        {"labels": j["labels"], "fitted": j["fitted"]}
        for j in join_rows
        if j["tangent"]
    ]
    prof_dev, prof_dev_at = _worst(seg_rows, "dev_max")
    prof_tan, prof_tan_at = _worst(fitted, "tan_max")
    join, join_at = _worst(tangent, "fitted")
    gap, gap_at = _worst(join_rows, "fitted_gap")
    exact_gap, exact_gap_at = _worst(join_rows, "exact_gap")
    surf_dev, surf_dev_at = _worst(patch_rows, "dev_max")
    seam, seam_at = _worst(seam_rows, "angle_max")
    on_sphere = [r for r in seg_rows if r["sphere_max"] is not None]
    sphere, sphere_at = _worst(on_sphere, "sphere_max")
    exact_sphere, exact_sphere_at = _worst(on_sphere, "exact_sphere_max")
    weights = [r["w_min"] for r in seg_rows + patch_rows]
    weights_max = [r["w_max"] for r in seg_rows + patch_rows]
    return {
        "profile_dev_max": prof_dev,
        "profile_dev_max_at": prof_dev_at,
        "profile_tan_max": prof_tan,
        "profile_tan_max_at": prof_tan_at,
        "join_tan_max": join,
        "join_tan_max_at": join_at,
        "join_gap_max": gap,
        "join_gap_max_at": gap_at,
        "exact_join_gap_max": exact_gap,
        "exact_join_gap_max_at": exact_gap_at,
        "profile_sphere_max": sphere,
        "profile_sphere_max_at": sphere_at,
        "exact_sphere_max": exact_sphere,
        "exact_sphere_max_at": exact_sphere_at,
        "surface_dev_max": surf_dev,
        "surface_dev_max_at": surf_dev_at,
        "seam_tan_max": seam,
        "seam_tan_max_at": seam_at,
        "weight_min": float(min(weights)),
        "weight_max": float(max(weights_max)),
    }


# --- optimizer instrumentation ----------------------------------------------------


@dataclasses.dataclass
class FitRecord:
    """Optimizer results and timing collected while a gear is built."""

    profile_status: list = dataclasses.field(default_factory=list)
    profile_nit: list = dataclasses.field(default_factory=list)
    profile_time: float = 0.0
    surface_status: list = dataclasses.field(default_factory=list)
    surface_time: float = 0.0

    def summary(self):
        def counts(status):
            values, n = np.unique(status, return_counts=True)
            return {str(int(v)): int(c) for v, c in zip(values, n)}

        return {
            "profile_fits": len(self.profile_status),
            "profile_status_counts": counts(self.profile_status),
            "profile_nit_max": int(max(self.profile_nit, default=0)),
            "profile_time": self.profile_time,
            "surface_fits": len(self.surface_status),
            "surface_status_counts": counts(self.surface_status),
            "surface_time": self.surface_time,
        }


@contextlib.contextmanager
def record_fits():
    """Record scipy results and time of the profile and surface fits.

    Wraps ``fit_ratbezier_optim`` (in ``curves.curve_ops``, where
    ``convert_curve_ratbezier`` looks it up), ``conv_spline.fit_bezier_rows`` and
    ``GearToSplines.generate_surface_points_sides`` for the duration of the context.
    Test-side instrumentation: the package doesn't keep these results.

    Status follows the ``scipy.optimize.minimize`` convention, 0 is converged. Both
    fits use ``least_squares``, whose status is mapped: 0 converged, 1 stopped at
    ``max_nfev``. ``profile_nit`` holds the function evaluation count. Unfitted
    segments (n_points = 2) and surfaces solved without iteration (2 rows, or 2
    slices) are not recorded. Row fits outside the surface generation (the
    n_points_vert rule) are not recorded either.
    """
    rec = FitRecord()
    fit_optim = crv.curve_ops.fit_ratbezier_optim
    fit_rows = conv_spline.fit_bezier_rows
    gen_surfaces = GearToSplines.generate_surface_points_sides
    in_surfaces = {"active": False}

    def fit_optim_rec(*args, **kwargs):
        start = time.perf_counter()
        out = fit_optim(*args, **kwargs)
        rec.profile_time += time.perf_counter() - start
        sol = out[0]
        if sol is not None:
            rec.profile_status.append(0 if sol.status > 0 else 1)
            rec.profile_nit.append(sol.nfev)
        return out

    def fit_rows_rec(*args, **kwargs):
        out = fit_rows(*args, **kwargs)
        if in_surfaces["active"] and out[0] is not None:
            rec.surface_status.append(0 if out[0].status > 0 else 1)
        return out

    def gen_surfaces_rec(self):
        start = time.perf_counter()
        in_surfaces["active"] = True
        try:
            return gen_surfaces(self)
        finally:
            in_surfaces["active"] = False
            rec.surface_time += time.perf_counter() - start

    with (
        mock.patch.object(crv.curve_ops, "fit_ratbezier_optim", fit_optim_rec),
        mock.patch.object(conv_spline, "fit_bezier_rows", fit_rows_rec),
        mock.patch.object(
            GearToSplines, "generate_surface_points_sides", gen_surfaces_rec
        ),
    ):
        yield rec


def build_and_measure(case):
    """Build a gear case's part and measure its fit.

    Parameters
    ----------
    case : gear_cases.GearCase

    Returns
    -------
    dict
        ``measure_builder`` output plus ``optimizer`` and ``time`` (total build, in
        seconds).
    """
    with record_fits() as rec:
        gear = case.build()
        start = time.perf_counter()
        gear.build_part()
        build_time = time.perf_counter() - start
    # builder data is already in module units, the module is the scale of the gear's
    # transform
    report = measure_builder(gear.builder)
    report["module"] = float(gear.module)
    report["optimizer"] = rec.summary()
    report["build_time"] = build_time
    return report
