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
from scipy.optimize import root, minimize

from py_gearworks.defs import *
from py_gearworks.function_generators import *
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


def fit_bezier_hermite_cubic(target_curve: Curve):
    """Fit a cubic bezier curve to a curve using Hermite interpolation."""
    points = np.zeros((4, 3))
    points[0] = target_curve(0)
    points[3] = target_curve(1)
    points[1] = points[0] + target_curve.derivative(0, 1, delta=1e-4) / 3
    points[2] = points[3] - target_curve.derivative(1, -1, delta=1e-4) / 3
    return points


def fit_bezier_hermite_quadratic(target_curve: Curve):
    """Fit a quadratic bezier curve to a curve using Hermite interpolation."""
    points = np.zeros((3, 3))
    points[0] = target_curve(0)
    points[2] = target_curve(1)
    d1 = target_curve.derivative(0, 1, delta=1e-4) / 3
    d2 = target_curve.derivative(1, -1, delta=1e-4) / 3
    # rooting is probably overkill but I don't want to think harder
    sol = root(
        lambda x: points[0] + x[0] * d1 - points[2] - x[1] * d2,
        0.5 * np.ones(points[0].shape),
    )
    points[1] = points[0] + sol.x[0] * d1
    return points


def fit_ratbezier_points(
    target_points: np.ndarray, n_points=4, force_2D=False, initpoints=None
):
    N_target = target_points.shape[0]

    N_Dim = 2 if force_2D else 3
    scaler = 1

    def point_allocator(x):
        points = np.zeros((n_points, N_Dim))
        points[0] = target_points[0, :N_Dim]
        points[-1] = target_points[-1, :N_Dim]
        weights = np.ones((n_points))
        for k in range(1, n_points - 1):
            ii = N_Dim * (k - 1)
            points[k] = np.array([x[ii + j] for j in range(N_Dim)])
            weights[k] = x[N_Dim * (n_points - 2) + k - 1]
        t = np.zeros((N_target))
        t[1:-1] = x[
            (N_Dim + 1) * (n_points - 2) : (N_Dim + 1) * (n_points - 2) + N_target - 2
        ]
        t[-1] = 1
        return points, weights, t

    def inverse_allocator(points, weights, t):
        x = np.zeros((N_Dim + 1) * (n_points - 2) + N_target - 2)

        for k in range(1, n_points - 1):
            ii = N_Dim * (k - 1)
            for j in range(N_Dim):
                x[ii + j] = points[k, j]
            x[N_Dim * (n_points - 2) + k - 1] = weights[k]

        x[
            (N_Dim + 1) * (n_points - 2) : (N_Dim + 1) * (n_points - 2) + N_target - 2
        ] = t[1:-1]
        return x

    if initpoints is None:
        initpoints = bezierdc(t=np.linspace(0, 1, n_points), points=target_points)

    initguess_x = inverse_allocator(
        points=initpoints,
        weights=np.ones(n_points),
        t=np.linspace(0, 1, N_target),
    )

    def cost_fun_combined(x):
        points, weights, t = point_allocator(x)
        diff = (target_points[:, :N_Dim] - ratbezier(t, points, weights)) * scaler
        deriv_dpoints = -ratbezier_diff_points(t, points.shape[0], weights)
        deriv_dweights = -ratbezier_diff_weights(t, points, weights)
        deriv_dt = -ratbezier_diff_t(t, points, weights)
        dp = deriv_dpoints.T @ diff
        dt = np.diag(diff @ deriv_dt.T)
        dw = np.einsum("ij,ikj->k", diff, deriv_dweights)
        jac = inverse_allocator(dp, dw, dt)
        costval = np.sum(diff**2) / 2
        return costval, jac

    sol = minimize(
        cost_fun_combined,
        initguess_x,
        # method="TNC",
        method="BFGS",
        jac=True,
        # tol=1e-8,
        # options={"eps": DELTA / 100},
    )

    logging.debug(
        f"Rational Bezier point fit stats: n_iter: {sol.nit}, nfev: {sol.nfev}, status: {sol.status}"
    )
    logging.debug(f"Final cost: {sol.fun}")
    logging.debug(f"message: {sol.message}")

    points, weights, t = point_allocator(sol.x)

    return sol, points, weights


def fit_ratbezier_optim(
    target_curve: Curve, n_points=4, force_2D=False, samp_ratio=1.5, initguess=None
):
    N_Dim = 2 if force_2D else 3

    scaler = 1
    # each bezier point brings 4 DoF unknown (xyz + w)
    # each eval point uses 2 DoF known (xyz - t)
    # on average at least 2 eval points are needed per bezier point

    n_fit_points = int(np.ceil((n_points - 2) * 2 * samp_ratio)) + 2
    # the 2 edge points are enforced
    tvals = np.linspace(0, 1, n_fit_points)
    target_points = (target_curve(tvals) * scaler)[:, :N_Dim]

    if initguess is None:
        if n_points == 3:
            initpoints = fit_bezier_hermite_quadratic(target_curve)
        elif n_points == 4:
            initpoints = fit_bezier_hermite_cubic(target_curve)
        else:
            hermite_points = fit_bezier_hermite_cubic(target_curve)
            initpoints = np.zeros((n_points, N_Dim))
            initpoints[0] = hermite_points[0]
            initpoints[-1] = hermite_points[-1]
            initpoints[1] = hermite_points[1]
            initpoints[-2] = hermite_points[2]
            initpoints[2:-2] = np.linspace(
                hermite_points[1], hermite_points[-1], n_points - 2
            )[1:-1]
    else:
        initpoints = initguess
    sol, points, weights = fit_ratbezier_points(
        target_points, n_points, force_2D=force_2D, initpoints=initpoints
    )
    if force_2D:
        points = np.pad(
            points, [(0, 0), (0, 1)], constant_values=np.mean(target_curve(tvals)[:, 2])
        )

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
    return CurveChain(*curve1.get_curves(), arc, *curve2.get_curves())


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
