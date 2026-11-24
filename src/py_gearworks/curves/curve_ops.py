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

"""Curve operations: functions that take curves and return curves or parameters.

Intersections, nearest point, fillets and rational Bezier fitting/conversion.
"""

import copy
import logging
from enum import Enum

import numpy as np
from scipy.optimize import least_squares, minimize, root

from py_gearworks.defs import *
from py_gearworks.function_generators import *
from py_gearworks.fit_defs import DEFAULT_CURVE_FIT, recommend_n_points
from py_gearworks.curves.curve_base import (
    AffineTransform,
    Curve,
    CurveChain,
    TransformedCurve,
)
from py_gearworks.curves.curve_lib import (
    ArcCurve,
    LineCurve,
    RationalBezier,
    RationalBezierChain,
)


class IntersectMethod(Enum):
    EQUALITY = 1
    MINDISTANCE = 2


def find_curve_intersect(
    curve1: Curve,
    curve2: Curve,
    guess=[0.5, 0.5],
    method: "IntersectMethod" = IntersectMethod.EQUALITY,
):
    """Find the intersection point of two curves."""
    if method == IntersectMethod.EQUALITY:
        res = root(
            lambda t: curve1(t[0]) - curve2(t[1]), np.array([guess[0], guess[1], 0])
        )
    elif method == IntersectMethod.MINDISTANCE:

        def minfunc(t):
            diff = (curve1(t[0]) - curve2(t[1])) / DELTA
            return np.dot(diff, diff)

        res = minimize(minfunc, np.array([guess[0], guess[1]]))
    return res


def find_curve_line_intersect(curve, offset=ORIGIN, line_direction=RIGHT, guess=0):
    """Find the intersection point of a curve and a line."""
    res = root(
        lambda t: np.linalg.norm(np.cross((curve(t) - offset), line_direction)), guess
    )
    return res


def find_curve_plane_intersect(
    curve, plane_normal=OUT, offset=ORIGIN, guess=0, method=IntersectMethod.EQUALITY
):
    """Find the intersection point of a curve and a plane."""

    def target_func(t):
        val = np.dot((curve(t[0]) - offset), plane_normal)
        return val

    if method == IntersectMethod.EQUALITY:
        res = root(target_func, guess)
    else:
        res = minimize(lambda t: target_func(t) ** 2, guess)
    return res


def find_curve_nearest_point(curve: Curve, point, guesses=[0.5]):
    """Find the curve parameter where the curve is closest to a point."""
    results = []
    for guess in guesses:
        results.append(
            minimize(
                lambda t: np.dot((curve(t[0]) - point), (curve(t[0]) - point)), guess
            )
        )
    pass

    return min(results, key=lambda res: res.fun).x[0]


def _end_tangents(curve: Curve, start: np.ndarray, end: np.ndarray):
    """Unit end tangent directions of a curve, pointing along the curve at both
    ends.

    Uses the curve's derivative in s (one-sided limits at cusps for analytic
    curves). Falls back to a short secant if the derivative is degenerate or points
    against the curve (a curve trimmed a hair past a cusp).

    Parameters
    ----------
    curve : Curve
    start, end : np.ndarray
        Shape (3,), points near the start and the end (e.g. the second and the
        second-to-last sample), used for the orientation check.

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        Each shape (3,).
    """
    out = []
    for s, direction, near in ((0.0, 1, start), (1.0, -1, end)):
        p = curve(s)
        with np.errstate(all="ignore"):
            tangent = np.asarray(curve.derivative(s, direction), dtype=float).reshape(3)
        chord = (near - p) * direction
        norm = np.linalg.norm(tangent)
        if not np.isfinite(norm) or norm == 0 or np.dot(tangent, chord) <= 0:
            step = 1e-6 * direction
            tangent = (curve(s + step) - p) / step
            norm = np.linalg.norm(tangent)
        out.append(tangent / norm)
    return out


def _point_map(p_first, p_last, n_points, tangents=None):
    """Control points as an affine function of the free point parameters q:
    ``P.ravel() = p0 + A @ q``.

    End points are fixed. With tangents (n >= 4), P[1] = p_first + a T0 and
    P[-2] = p_last - b T1, and q starts with a, b; the remaining inner points are
    free in all coordinates.
    """
    p0 = np.zeros((n_points, 3))
    p0[0], p0[-1] = p_first, p_last
    columns = []
    lo, hi = 1, n_points - 1
    if tangents is not None and n_points >= 4:
        p0[1], p0[-2] = p_first, p_last
        for index, direction in ((1, tangents[0]), (-2, -tangents[1])):
            col = np.zeros((n_points, 3))
            col[index] = direction
            columns.append(col.ravel())
        lo, hi = 2, n_points - 2
    for i in range(lo, hi):
        for d in range(3):
            col = np.zeros((n_points, 3))
            col[i, d] = 1
            columns.append(col.ravel())
    a = np.array(columns).T if columns else np.zeros((3 * n_points, 0))
    return p0.ravel(), a


def fit_ratbezier_samples(
    target_points: np.ndarray,
    u: np.ndarray,
    n_points: int,
    tangents=None,
    options=None,
    initpoints=None,
):
    """Fit a rational Bezier segment to sample points of a curve.

    End points are interpolated, inner control points, inner weights and the inner
    sample parameters are free. Initial guess: polynomial least squares fit with
    the sample parameters fixed at u (unless initpoints is given). Then
    ``scipy.optimize.least_squares`` refines all unknowns.

    Parameters
    ----------
    target_points : np.ndarray
        Shape (N, 3), samples of the curve, the first and last are the end points.
    u : np.ndarray
        Shape (N,), increasing in [0, 1] with u[0] = 0, u[-1] = 1: sample locations
        in the curve's parameter, mapped to [0, 1]. Initial guess of the Bezier
        parameters of the samples.
    n_points : int
        Number of control points, >= 3.
    tangents : tuple[np.ndarray, np.ndarray], optional
        Unit end tangents. For n_points >= 4 the second and second-to-last control
        points are held on the tangent rays.
    options : fit_defs.CurveFitOptions, optional
        Solver settings, ``fit_defs.DEFAULT_CURVE_FIT`` by default.
    initpoints : np.ndarray, optional
        Shape (n_points, 3), initial control points instead of the polynomial fit.

    Returns
    -------
    tuple
        (scipy OptimizeResult, points (n_points, 3), weights (n_points,)).
        ``status > 0`` is converged, 0 is the ``max_nfev`` cap.
    """
    options = DEFAULT_CURVE_FIT if options is None else options
    n_samples = target_points.shape[0]
    p0, a_map = _point_map(target_points[0], target_points[-1], n_points, tangents)
    n_q = a_map.shape[1]
    n_w = n_points - 2
    n_t = n_samples - 2
    pinned = tangents is not None and n_points >= 4
    eye3 = np.eye(3)

    if initpoints is None:
        basis = np.kron(bezier_diff_p(u, n_points), eye3)
        q0 = np.linalg.lstsq(
            basis @ a_map, target_points.ravel() - basis @ p0, rcond=None
        )[0]
    else:
        q0 = np.linalg.lstsq(a_map, np.ravel(initpoints) - p0, rcond=None)[0]
    if pinned:
        # tangent lengths start inside the bounds
        chord = np.linalg.norm(target_points[-1] - target_points[0])
        q0[:2] = np.maximum(q0[:2], 1e-3 * chord)

    def unpack(x):
        points = (p0 + a_map @ x[:n_q]).reshape(n_points, 3)
        weights = np.ones(n_points)
        weights[1:-1] = x[n_q : n_q + n_w]
        t = u.copy()
        t[1:-1] = x[n_q + n_w :]
        return points, weights, t

    def residual(x):
        points, weights, t = unpack(x)
        return (ratbezier(t, points, weights) - target_points).ravel()

    def jacobian(x):
        points, weights, t = unpack(x)
        jac_q = np.kron(ratbezier_diff_points(t, n_points, weights), eye3) @ a_map
        jac_w = np.transpose(
            ratbezier_diff_weights(t, points, weights)[:, 1:-1, :], (0, 2, 1)
        ).reshape(3 * n_samples, n_w)
        jac_t = np.zeros((n_samples, 3, n_t))
        inner = np.arange(1, n_samples - 1)
        jac_t[inner, :, inner - 1] = ratbezier_diff_t(t[1:-1], points, weights)
        return np.hstack([jac_q, jac_w, jac_t.reshape(3 * n_samples, n_t)])

    x0 = np.concatenate([q0, np.ones(n_w), u[1:-1]])
    lower = np.full(x0.shape, -np.inf)
    upper = np.full(x0.shape, np.inf)
    if pinned:
        lower[:2] = 0.0
    lower[n_q : n_q + n_w] = options.weight_min
    lower[n_q + n_w :], upper[n_q + n_w :] = 0.0, 1.0
    x0 = np.clip(x0, lower, upper)

    sol = least_squares(
        residual,
        x0,
        jac=jacobian,
        bounds=(lower, upper),
        method="trf",
        xtol=options.xtol,
        ftol=options.ftol,
        gtol=options.gtol,
        max_nfev=options.max_nfev,
    )
    logging.debug(
        f"Rational Bezier fit: n_points {n_points}, nfev {sol.nfev}, "
        f"status {sol.status}, cost {sol.cost:.3e}"
    )
    points, weights, _ = unpack(sol.x)
    return sol, points, weights


def fit_ratbezier_optim(
    target_curve: Curve,
    n_points=None,
    force_2D=False,
    samp_ratio=None,
    initguess=None,
    options=None,
):
    """Fit a rational Bezier segment to a curve.

    The curve is sampled in its natural parameter (see ``fit_defs.CurveFitOptions``)
    and fitted with ``fit_ratbezier_samples``, end tangents pinned to the exact
    curve.

    Parameters
    ----------
    target_curve : Curve
    n_points : int, optional
        Number of control points. Default: ``fit_defs.recommend_n_points``.
    force_2D : bool
        Flatten the result to the mean z of the samples.
    samp_ratio : float, optional
        Legacy sample count control: ``ceil((n_points - 2) * 2 * samp_ratio) + 2``
        samples. Default: ``options.samples_per_point`` per control point.
    initguess : np.ndarray, optional
        Shape (n_points, 3), initial control points.
    options : fit_defs.CurveFitOptions, optional
        Default: ``fit_defs.DEFAULT_CURVE_FIT``.

    Returns
    -------
    tuple
        (scipy OptimizeResult or None, points (n_points, 3), weights (n_points,)).
        The result is None for n_points = 2 (no fit, a line).
    """
    options = DEFAULT_CURVE_FIT if options is None else options
    if n_points is None:
        n_points = recommend_n_points(target_curve)
    if n_points == 2:
        points = np.array([target_curve(0.0), target_curve(1.0)], dtype=float)
        return None, points, np.ones(2)
    if samp_ratio is not None:
        n_samples = int(np.ceil((n_points - 2) * 2 * samp_ratio)) + 2
    else:
        n_samples = options.n_samples(n_points)
    n_samples = max(n_samples, n_points + 1)

    u = options.sample_nodes(n_samples)
    if options.natural_parameter:
        t_nat = target_curve.t_0 + u * (target_curve.t_1 - target_curve.t_0)
        target_points = np.asarray(target_curve._eval_natural(t_nat), dtype=float)
    else:
        target_points = np.asarray(target_curve(u), dtype=float)
    # exact end points, as the length parametrization gives them
    target_points[0] = target_curve(0.0)
    target_points[-1] = target_curve(1.0)

    tangents = None
    if options.end_tangents and n_points >= 4:
        tangents = _end_tangents(target_curve, target_points[1], target_points[-2])

    sol, points, weights = fit_ratbezier_samples(
        target_points,
        u,
        n_points,
        tangents=tangents,
        options=options,
        initpoints=initguess,
    )
    if force_2D:
        points[:, 2] = np.mean(target_points[:, 2])
    return sol, points, weights


def convert_curve_ratbezier(input_curve: Curve, skip_inactive=True, **kwargs):
    """Convert a curve to a rational Bezier curve.

    If the input is a single Curve, it is converted to a RationalBezier curve. If the input is a CurveChain,
    it is converted to a RationalBezierChain.
    If the input is an arc (ArcCurve) shorter tha 180deg, it is converted to a 3-point RationalBezier with exact solution.
    If the input is a LineCurve, it is converted to a 2-point RationalBezier.
    Otherwise conversion is done via approximation using optimization."""
    if hasattr(input_curve, "__iter__"):
        out_curve_list = []
        for curve in input_curve:
            if curve.active or not skip_inactive:
                out_curve_list.append(convert_curve_ratbezier(curve, **kwargs))
        return RationalBezierChain(*out_curve_list)

    else:
        if isinstance(input_curve, RationalBezier):
            # a copy, so that callers can transform the result without touching
            # the input
            return input_curve.copy()
        elif isinstance(input_curve, TransformedCurve):
            # the target is the wrapper's private copy and already carries its
            # trims and reversal
            converted = convert_curve_ratbezier(input_curve.target_curve, **kwargs)
            if isinstance(input_curve.transform, AffineTransform):
                converted = converted.transformed(input_curve.transform)
            else:
                # approximation: a non-affine map applied to control points
                converted.apply_transform(input_curve.transform)
            if not input_curve.active:
                converted.active = False
            return converted
        elif isinstance(input_curve, LineCurve):
            bz_points = np.array([input_curve(0), input_curve(1)])
            bz_weights = np.ones((2))
        elif isinstance(input_curve, ArcCurve):
            if abs(input_curve.angle) < PI:
                bz_points, bz_weights = calc_ratbezier_arc(
                    input_curve(0), input_curve(1), input_curve.center
                )
            else:
                sol, bz_points, bz_weights = fit_ratbezier_optim(input_curve, **kwargs)
        else:
            sol, bz_points, bz_weights = fit_ratbezier_optim(input_curve, **kwargs)
        out_curve = RationalBezier(bz_points, bz_weights, active=input_curve.active)

    return out_curve


def calc_tangent_arc(
    curve1: Curve,
    curve2: Curve,
    radius: float,
    start_locations=[1, 0],
    method=IntersectMethod.EQUALITY,
):
    def calc_centers(t1, t2):
        p1 = curve1(t1)
        p2 = curve2(t2)
        tan1 = normalize_vector(curve1.derivative(t1))
        tan2 = normalize_vector(curve2.derivative(t2))

        arc_axis = np.cross(tan1, tan2)
        angle = np.linalg.norm(arc_axis)
        arc_axis = arc_axis / angle

        normal1 = np.cross(tan1, arc_axis)
        normal2 = np.cross(tan2, arc_axis)

        center1 = p1 - normal1 * radius
        center2 = p2 - normal2 * radius
        return center1, center2

    def cost_fun(x):
        t1 = start_locations[0] - x[0]
        t2 = start_locations[1] + x[1]
        center1, center2 = calc_centers(t1, t2)
        return center1 - center2

    def cost_fun2(x):
        t1 = start_locations[0] - x[0]
        t2 = start_locations[1] + x[1]
        center1, center2 = calc_centers(t1, t2)
        return np.dot(center1 - center2, center1 - center2)

    if method == IntersectMethod.EQUALITY:
        sol1 = root(cost_fun, np.array([0, 0, 0]))
    elif method == IntersectMethod.MINDISTANCE:
        sol1 = minimize(cost_fun2, np.array([0, 0]))

    t1 = start_locations[0] - sol1.x[0]
    t2 = start_locations[1] + sol1.x[1]
    center1, center2 = calc_centers(t1, t2)
    center = (center1 + center2) / 2

    arc = ArcCurve.from_2_point_center(p0=curve1(t1), p1=curve2(t2), center=center)
    return arc, t1, t2, sol1


def fillet_curve(input_curves: CurveChain, radius: float, start_locations=[0.5, 0.5]):

    def calc_centers(t1, t2):
        p1 = input_curves(t1)
        p2 = input_curves(t2)
        tan1 = normalize_vector(input_curves.derivative(t1))
        tan2 = normalize_vector(input_curves.derivative(t2))

        arc_axis = np.cross(tan1, tan2)
        angle = np.linalg.norm(arc_axis)
        arc_axis = arc_axis / angle

        normal1 = np.cross(tan1, arc_axis)
        normal2 = np.cross(tan2, arc_axis)

        center1 = p1 - normal1 * radius
        center2 = p2 - normal2 * radius
        return center1, center2

    def cost_fun(x):
        t1 = start_locations[0] - x[0]
        t2 = start_locations[1] + x[1]
        center1, center2 = calc_centers(t1, t2)
        # return [np.linalg.norm(center1-center2),np.linalg.norm(center1-center2)]
        return center1 - center2

    sol1 = root(cost_fun, np.array([0, 0, 0]))
    if not sol1.success:
        # try again with different first guess
        guess2 = radius / input_curves.length
        sol1 = root(cost_fun, np.array([guess2, guess2, 0]))
    if not sol1.success:
        # try again with different first guess
        guess2 = radius / input_curves.length
        sol1 = root(cost_fun, np.array([DELTA, DELTA, 0]))
    t1 = start_locations[0] - sol1.x[0]
    t2 = start_locations[1] + sol1.x[1]

    center1, center2 = calc_centers(t1, t2)
    center = (center1 + center2) / 2

    arc = ArcCurve.from_2_point_center(
        p0=input_curves(t1), p1=input_curves(t2), center=center
    )

    return arc, t1, t2


def fillet_chain_at_locations(chain: CurveChain, radius: float, locations=(0.5, 0.6)):
    """Return a new chain with a fillet (tangent arc) near the specified locations.

    Suitable points for the tangent arc are searched with starting points at the
    specified locations. The input chain is not modified.

    Formerly ``CurveChain.fillet_at_locations``.
    """
    arc, t1, t2 = fillet_curve(chain, radius, start_locations=list(locations))
    curve1 = copy.deepcopy(chain)
    curve2 = copy.deepcopy(chain)
    curve1.set_end_on(t1)
    curve2.set_start_on(t2)
    return CurveChain(*curve1.get_segments(), arc, *curve2.get_segments())


def fillet_chain(chain: CurveChain, radius: float, location=0.5):
    """Return a new chain with a fillet (tangent arc) at the specified location.

    Suitable points for the tangent arc are searched around the single location.
    The input chain is not modified.

    Formerly ``CurveChain.fillet``.
    """
    return fillet_chain_at_locations(
        chain,
        radius,
        [location + radius / chain.length, location - radius / chain.length],
    )


def fillet_chain_at_index(chain: CurveChain, radius: float, index: int):
    """Return a new chain with a fillet at the end of the index-th curve.

    Formerly ``CurveChain.fillet_at_index``.
    """
    location = chain.get_s_for_index(index % chain.num_curves)[1]
    return fillet_chain(chain, radius, location)


def lerp_inactive_curves(curves: list[Curve]) -> list[Curve]:
    """Return a copy of the list where inactive curves are replaced by inactive lines
    bridging the neighbouring curves (cyclically).

    Formerly ``CurveChain.get_curves(lerp_inactive=True)``.
    """
    curve_list = list(curves)
    n = len(curve_list)
    for k in range(n):
        if not curve_list[k].active:
            curve_list[k] = LineCurve(
                curve_list[(k - 1) % n](1), curve_list[(k + 1) % n](0), active=False
            )
    return curve_list


def curve_index(curve: Curve, center: np.ndarray = ORIGIN, n_points=1000):
    """Calculate the index (winding number) of a curve around a point or points."""
    # assumed curve is closed
    points = curve(np.linspace(0, 1, n_points + 1))[:-1, :]
    cpoints = points[:, 0].astype(complex) + points[:, 1].astype(complex) * 1j
    diffs = (np.roll(cpoints, -1, axis=0) - np.roll(cpoints, 1, axis=0)) / 2
    if center.ndim == 1:
        ccenter = center[0] + center[1] * 1j
        index = np.abs(np.sum(diffs / (cpoints - ccenter))) * 1 / (2 * PI)
        return index
    else:
        ccenter = center[:, 0] + center[:, 1] * 1j
        index = (
            np.abs(
                np.sum(
                    diffs[np.newaxis, :]
                    / (cpoints[np.newaxis, :] - ccenter[:, np.newaxis]),
                    axis=1,
                )
            )
            * 1
            / (2 * PI)
        )
        return index
