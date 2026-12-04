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

Intersections, nearest point, rational Bezier fitting/conversion and fillets.
"""

import copy
import dataclasses
import logging
from enum import Enum

import numpy as np
from scipy.optimize import OptimizeResult, least_squares, minimize, root
from scipy.spatial.transform import Rotation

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
from py_gearworks.defs import DELTA, ORIGIN, OUT, PI, RIGHT
from py_gearworks.fit_defs import DEFAULT_CURVE_FIT, recommend_n_points
from py_gearworks.function_generators import (
    angle_between_vectors,
    bezier_diff_p,
    calc_ratbezier_arc,
    normalize_vector,
    ratbezier,
    ratbezier_diff_points,
    ratbezier_diff_t,
    ratbezier_diff_weights,
)


class IntersectMethod(Enum):
    """Solver formulation of the intersection finders."""

    EQUALITY = 1
    MINDISTANCE = 2


def find_curve_intersect(
    curve1: Curve,
    curve2: Curve,
    guess=(0.5, 0.5),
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


def find_curve_nearest_point(curve: Curve, point, guesses=(0.5,)):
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


def _point_map(p_first, p_last, n_points, tangents=None):
    """Map the free point parameters q to control points, ``P.ravel() = p0 + A @ q``.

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


@dataclasses.dataclass
class CurveFitResult:
    """Result of a rational Bezier curve fit.

    Returned by ``fit_ratbezier_samples`` and ``fit_ratbezier_curve``.

    Attributes
    ----------
    points : np.ndarray
        Shape (n_points, 3), control points.
    weights : np.ndarray
        Shape (n_points,), weights, the end weights are 1.
    sol : scipy.optimize.OptimizeResult or None
        The ``least_squares`` result. None if nothing was solved (n_points = 2: the
        chord of the curve).
    sample_points : np.ndarray
        Shape (N, 3), the target samples, the first and last are the end points.
    sample_params : np.ndarray
        Shape (N,), Bezier parameter of each sample after the fit (free in the
        fit, so the samples sit close to their nearest curve points).
    errors : np.ndarray
        Shape (N,), distance of each sample from the fitted curve at its
        parameter.
    """

    points: np.ndarray
    weights: np.ndarray
    sol: "OptimizeResult | None"
    sample_points: np.ndarray
    sample_params: np.ndarray
    errors: np.ndarray

    @property
    def n_points(self) -> int:
        """Number of control points."""
        return self.points.shape[0]

    @property
    def n_samples(self) -> int:
        """Number of samples."""
        return self.sample_points.shape[0]

    @property
    def max_error(self) -> float:
        """Largest sample error."""
        return float(np.max(self.errors))

    @property
    def rms_error(self) -> float:
        """Root mean square of the sample errors."""
        return float(np.sqrt(np.mean(self.errors**2)))

    @property
    def min_weight(self) -> float:
        """Smallest weight.

        Near ``CurveFitOptions.weight_min`` means the bound is active, the fit
        wanted a smaller one.
        """
        return float(np.min(self.weights))

    @property
    def converged(self) -> bool:
        """Whether the solver met a tolerance.

        True if ``status > 0`` or nothing was solved, False if it hit ``max_nfev``.
        """
        return self.sol is None or bool(self.sol.status > 0)

    @property
    def nfev(self) -> int:
        """Residual evaluations of the solver, 0 when nothing was solved."""
        return 0 if self.sol is None else int(self.sol.nfev)


def fit_ratbezier_samples(
    target_points: np.ndarray,
    u: np.ndarray,
    n_points: int,
    tangents=None,
    options=None,
    initpoints=None,
) -> CurveFitResult:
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
    CurveFitResult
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
        jac=jacobian,  # pyright: ignore[reportArgumentType] (scipy infers str)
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
    points, weights, t = unpack(sol.x)
    return CurveFitResult(
        points=points,
        weights=weights,
        sol=sol,
        sample_points=target_points,
        sample_params=t,
        errors=np.linalg.norm(sol.fun.reshape(n_samples, 3), axis=1),
    )


def _chord_fit(target_points: np.ndarray) -> CurveFitResult:
    """Return the 2 point 'fit': the chord between the end samples.

    Each sample is measured to its nearest chord point.
    """
    p_first, p_last = target_points[0], target_points[-1]
    chord = p_last - p_first
    chord_sq = chord @ chord
    if chord_sq > 0:
        t = np.clip((target_points - p_first) @ chord / chord_sq, 0.0, 1.0)
    else:
        t = np.zeros(target_points.shape[0])
    nearest = p_first + t[:, np.newaxis] * chord
    return CurveFitResult(
        points=np.array([p_first, p_last]),
        weights=np.ones(2),
        sol=None,
        sample_points=target_points,
        sample_params=t,
        errors=np.linalg.norm(target_points - nearest, axis=1),
    )


def fit_ratbezier_curve(
    target_curve: Curve, n_points=None, options=None
) -> CurveFitResult:
    """Fit a rational Bezier segment to a curve.

    The curve is sampled as ``fit_defs.CurveFitOptions`` sets (count, placement,
    natural or length parameter) and fitted with ``fit_ratbezier_samples``, end
    tangents pinned to the exact curve. For n_points = 2 the result is the chord,
    nothing is solved.

    Parameters
    ----------
    target_curve : Curve
    n_points : int, optional
        Number of control points. Default: ``fit_defs.recommend_n_points``.
    options : fit_defs.CurveFitOptions, optional
        Default: ``fit_defs.DEFAULT_CURVE_FIT``.

    Returns
    -------
    CurveFitResult
    """
    options = DEFAULT_CURVE_FIT if options is None else options
    if n_points is None:
        n_points = recommend_n_points(target_curve)

    u = options.sample_nodes(options.n_samples(n_points))
    if options.natural_parameter:
        t_nat = target_curve.t_0 + u * (target_curve.t_1 - target_curve.t_0)
        target_points = np.asarray(target_curve._eval_natural(t_nat), dtype=float)
    else:
        target_points = np.asarray(target_curve(u), dtype=float)
    # exact end points, as the length parametrization gives them
    target_points[0] = target_curve(0.0)
    target_points[-1] = target_curve(1.0)

    if n_points == 2:
        return _chord_fit(target_points)

    tangents = None
    if options.end_tangents and n_points >= 4:
        # Unit end tangents, pointing along the curve at both ends. If one points
        # against the nearest sample (a curve trimmed a hair past a cusp), use a
        # short secant from the end instead.
        tangents = []
        for s, direction, near in (
            (0.0, 1, target_points[1]),
            (1.0, -1, target_points[-2]),
        ):
            p = target_curve(s)
            tangent = target_curve.tangent(s, direction)
            # `not > 0` also catches a NaN tangent
            if not np.dot(tangent, (near - p) * direction) > 0:
                tangent = (target_curve(s + 1e-6 * direction) - p) * direction
                tangent = tangent / np.linalg.norm(tangent)
            tangents.append(tangent)

    return fit_ratbezier_samples(
        target_points, u, n_points, tangents=tangents, options=options
    )


def convert_curve_ratbezier(
    input_curve: Curve, skip_inactive=True, n_points=None, options=None
):
    """Convert a curve to a rational Bezier curve.

    - CurveChain: each member is converted, the result is a RationalBezierChain.
      Inactive members are left out with skip_inactive.
    - RationalBezier: a copy.
    - TransformedCurve: its target is converted, then transformed (exact for
      affine transforms, the control points are mapped otherwise).
    - LineCurve: 2 points, exact.
    - ArcCurve below 180 degrees: 3 points, exact.
    - Anything else: fitted with ``fit_ratbezier_curve``.

    Parameters
    ----------
    input_curve : Curve
    skip_inactive : bool
        Leave inactive chain members out.
    n_points : int, optional
        Control points of the fitted curves (each fitted member of a chain).
        Default: ``fit_defs.recommend_n_points``.
    options : fit_defs.CurveFitOptions, optional
        Settings of the fit. Default: ``fit_defs.DEFAULT_CURVE_FIT``.

    Returns
    -------
    RationalBezier or RationalBezierChain
    """
    if isinstance(input_curve, CurveChain):
        # nested chains give chain members, see TODO.md (Open curve issues)
        return RationalBezierChain(
            *[  # pyright: ignore[reportArgumentType]
                convert_curve_ratbezier(
                    curve, skip_inactive, n_points=n_points, options=options
                )
                for curve in input_curve
                if curve.active or not skip_inactive
            ]
        )
    if isinstance(input_curve, RationalBezier):
        # a copy, so that callers can transform the result without touching the
        # input
        return input_curve.copy()
    if isinstance(input_curve, TransformedCurve):
        # the target is the wrapper's private copy and already carries its trims
        # and reversal
        converted = convert_curve_ratbezier(
            input_curve.target_curve, skip_inactive, n_points=n_points, options=options
        )
        if isinstance(input_curve.transform, AffineTransform):
            converted = converted.transformed(input_curve.transform)
        else:
            # approximation: a non-affine map applied to control points
            converted.apply_transform(input_curve.transform)
        if not input_curve.active:
            converted.active = False
        return converted

    if isinstance(input_curve, LineCurve):
        bz_points = np.array([input_curve(0), input_curve(1)])
        bz_weights = np.ones(2)
    elif isinstance(input_curve, ArcCurve) and abs(input_curve.angle) < PI:
        bz_points, bz_weights = calc_ratbezier_arc(
            input_curve(0), input_curve(1), input_curve.center
        )
    else:
        fit = fit_ratbezier_curve(input_curve, n_points=n_points, options=options)
        bz_points, bz_weights = fit.points, fit.weights
    return RationalBezier(bz_points, bz_weights, active=input_curve.active)


# ---------------------------------------------------------------------------
# Fillets
#
# One calculator (calc_tangent_arc) for an arc tangent to two curves, and
# adapters on top of it: fillet_curve (a single curve around a point, e.g. a cusp)
# and fillet_chain (corners of a chain: one, several or all).
# ---------------------------------------------------------------------------


class FilletError(ValueError):
    """No tangent arc of the requested radius was found."""


@dataclasses.dataclass
class TangentArc:
    """Result of ``calc_tangent_arc``.

    Attributes
    ----------
    arc : ArcCurve
        Runs from ``curve1(s1)`` to ``curve2(s2)``, tangent to both curves and
        following their direction.
    s1, s2 : float
        Contact parameters on curve1 and curve2.
    residual : float
        Remaining mismatch, relative to the radius (see ``calc_tangent_arc``).
    """

    arc: ArcCurve
    s1: float
    s2: float
    residual: float


# Start offsets of the contact points from the corner, in units of the radius
# (along curve1 backward, along curve2 forward). Tried in order.
_FILLET_START_OFFSETS = (
    (1.0, 1.0),
    (0.5, 0.5),
    (2.0, 2.0),
    (0.25, 0.25),
    (4.0, 4.0),
    (1.0, 2.0),
    (2.0, 1.0),
    (8.0, 8.0),
    (1.0, 4.0),
    (4.0, 1.0),
)
_FILLET_METHODS = ("trf", "dogbox")


def _tangent_arc_frame(curve1, curve2, radius, s1, s2):
    """Contact points, tangents, arc axis n and the two center estimates.

    The arc axis comes from the contacts: for a circle through p1, p2 with
    tangents t1, t2, (t1 - t2) x (p2 - p1) is along the axis, pointing so that the
    circle runs counterclockwise around it. Unlike t1 x t2 it stays well defined
    for turns near 180 degrees (cusps). None if degenerate (p1 = p2, or tangents
    and chord all parallel).
    """
    p1, p2 = curve1(s1), curve2(s2)
    t1, t2 = curve1.tangent(s1), curve2.tangent(s2)
    chord = p2 - p1
    n = np.cross(t1 - t2, chord)
    n_len = np.linalg.norm(n)
    if not np.isfinite(n_len) or n_len <= 1e-12 * np.linalg.norm(chord):
        return None
    n = n / n_len
    c1 = p1 + radius * np.cross(n, t1)
    c2 = p2 + radius * np.cross(n, t2)
    return p1, p2, t1, t2, n, c1, c2


def _tangent_arc_residual(curve1, curve2, radius, x):
    """Residual of the tangent arc conditions at contacts (s1, s2) = x.

    Center mismatch (3, relative to the radius) and the tangents' components along
    the arc axis (2, zero for a planar arc). Divided by tanh(|p2 - p1| / r): as the
    contacts merge on a single curve the plain residual goes to zero (a trivial,
    zero-length "arc"), the division removes that false solution.
    """
    with np.errstate(all="ignore"):
        frame = _tangent_arc_frame(curve1, curve2, radius, x[0], x[1])
        if frame is None:
            return np.full(5, 2.0)
        p1, p2, t1, t2, n, c1, c2 = frame
        res = np.concatenate([(c1 - c2) / radius, [t1 @ n, t2 @ n]])
        res = res / np.tanh(np.linalg.norm(p2 - p1) / radius)
    return np.nan_to_num(res, nan=2.0, posinf=1e6, neginf=-1e6)


def _arc_from_contacts(curve1, curve2, radius, s1, s2) -> ArcCurve:
    """Return the tangent arc from curve1(s1) to curve2(s2), around the axis n."""
    frame = _tangent_arc_frame(curve1, curve2, radius, s1, s2)
    if frame is None:
        raise FilletError(f"Degenerate tangent arc frame at s1={s1}, s2={s2}.")
    p1, p2, _, _, n, c1, c2 = frame
    center = (c1 + c2) / 2
    x = p1 - center
    x = normalize_vector(x - (x @ n) * n)
    y = np.cross(n, x)
    v2 = p2 - center
    angle = np.arctan2(v2 @ y, v2 @ x) % (2 * PI)
    yaw, pitch, roll = Rotation.from_matrix(np.column_stack([x, y, n])).as_euler("zyx")
    return ArcCurve(
        radius=np.linalg.norm(p1 - center),
        angle=angle,
        center=center,
        yaw=yaw,
        pitch=pitch,
        roll=roll,
    )


def calc_tangent_arc(
    curve1: Curve,
    curve2: Curve,
    radius: float,
    corner=(1.0, 0.0),
    bounds1=None,
    bounds2=None,
    guesses=None,
    tol: float = 1e-7,
    max_angle: float = PI,
) -> TangentArc:
    """Find the arc of the given radius tangent to curve1 and curve2.

    It is the fillet of the corner where curve1 runs into curve2. The arc leaves
    curve1 at s1 and joins curve2 at s2, following the curves' direction: curve1
    is traversed toward the corner, curve2 away from it. The two curves can be the
    same object, e.g. a single curve around a cusp:
    ``calc_tangent_arc(c, c, r, corner=(s, s))``. ``fillet_curve`` and
    ``fillet_chain`` wrap these cases.

    Works in 2D and 3D. A 3D arc needs both contacts and tangents in one plane,
    which a general pair of space curves doesn't allow (curves on a common sphere,
    as in bevel gears, do). Then no arc is found and FilletError is raised.

    Solved with ``scipy.optimize.least_squares`` for s1, s2. Several start points
    (offsets from the corner) and two methods are tried, the first result with
    residual below tol and arc angle up to max_angle is returned. Where the curves
    cross, a second tangent circle exists that goes the long way around (more
    than 180 degrees, contacts past the crossing); max_angle rejects it.

    Parameters
    ----------
    curve1, curve2 : Curve
    radius : float
        Fillet radius, > 0.
    corner : tuple[float, float]
        Parameters of the corner on curve1 and curve2: their intersection, a
        cusp, a chain joint. Start points and default bounds are taken from it.
    bounds1, bounds2 : tuple[float, float], optional
        Search ranges of s1 and s2. Default: s1 <= corner[0], s2 >= corner[1]
        (the contacts on the near side of the corner), otherwise unbounded. Pass
        ``(-np.inf, np.inf)`` to lift the bound.
    guesses : sequence of tuple[float, float], optional
        Start points (s1, s2), tried before the default ones.
    tol : float
        Acceptance limit of the residual: center mismatch relative to the radius
        and out-of-plane tangent components.
    max_angle : float
        Largest accepted arc angle (radians).

    Returns
    -------
    TangentArc

    Raises
    ------
    FilletError
        If no start point gives an arc within tol.
    """
    if not radius > 0:
        raise ValueError(f"Fillet radius must be positive, got {radius}.")
    c1, c2 = (float(c) for c in corner)
    lo1, hi1 = (-np.inf, c1) if bounds1 is None else bounds1
    lo2, hi2 = (c2, np.inf) if bounds2 is None else bounds2
    lower, upper = np.array([lo1, lo2], dtype=float), np.array([hi1, hi2], dtype=float)
    if np.any(lower >= upper):
        raise ValueError(f"Empty fillet search range: {bounds1}, {bounds2}.")

    # the radius in each curve's parameter
    scale = np.array([radius / curve1.length, radius / curve2.length])
    starts = [np.asarray(g, dtype=float) for g in (guesses or ())]
    starts += [
        np.array([c1 - a * scale[0], c2 + b * scale[1]])
        for a, b in _FILLET_START_OFFSETS
    ]

    def fun(x):
        return _tangent_arc_residual(curve1, curve2, radius, x)

    best = np.inf
    n_reflex = 0
    for method in _FILLET_METHODS:
        for x0 in starts:
            x0 = np.clip(x0, lower, upper)
            try:
                sol = least_squares(
                    fun,
                    x0,
                    bounds=(lower, upper),
                    method=method,
                    x_scale=scale,
                    xtol=1e-12,
                    ftol=1e-12,
                    gtol=1e-12,
                    max_nfev=200,
                )
            except ValueError:
                continue
            residual = float(np.linalg.norm(sol.fun))
            if residual >= tol:
                best = min(best, residual)
                continue
            s1, s2 = (float(v) for v in sol.x)
            arc = _arc_from_contacts(curve1, curve2, radius, s1, s2)
            if arc.angle <= max_angle + 1e-9:
                return TangentArc(arc, s1, s2, residual)
            n_reflex += 1
    raise FilletError(
        f"No tangent arc of radius {radius} found at corner {(c1, c2)}: best "
        f"residual {best:.2e}, tolerance {tol:.0e}. Either the radius doesn't fit "
        "(the curve is already smoother than the radius, or the neighbours are too "
        "short), or the curves near the corner aren't coplanar."
        + (
            f" {n_reflex} arcs within tolerance were rejected for turning more "
            f"than max_angle = {max_angle:.4f}."
            if n_reflex
            else ""
        )
    )


def _sub_members(curve: Curve, s0: float, s1: float) -> list[Curve]:
    """Return a copy of curve trimmed to [s0, s1], as a list of chain members.

    Empty if the piece is shorter than DELTA / 100.
    """
    if (s1 - s0) * curve.length < DELTA / 100:
        return []
    piece = curve.copy()
    piece.set_start_and_end_on(s0, s1)
    if isinstance(piece, CurveChain):
        return list(piece.curves)
    return [piece]


def _chain_like(curve: Curve, members: list[Curve]) -> CurveChain:
    """Return a chain of members, with the settings of curve if it is a chain."""
    if isinstance(curve, CurveChain):
        out = copy.copy(curve)
        out.curves = members
        out.update_lengths()
        return out
    return CurveChain(*members)


def fillet_curve(curve: Curve, radius: float, s: float, **kwargs) -> CurveChain:
    """Return a chain where the part of curve around s is replaced by a tangent arc.

    For anything sharper than the radius at s: a cusp (e.g. where an involute
    meets its undercut), a corner of a chain, or a smooth bend whose local radius
    of curvature is below the fillet radius. The contacts lie on either side of
    s. The input is not modified.

    Parameters
    ----------
    curve : Curve
    radius : float
    s : float
        Length-proportional parameter of the point to fillet around.
    **kwargs
        Passed to ``calc_tangent_arc`` (bounds1, bounds2, guesses, tol). The
        default bounds keep the contacts within the curve, on either side of s.

    Returns
    -------
    CurveChain
        Curve up to the first contact, the arc, curve from the second contact. A
        chain input keeps its members and settings (label, periodic).

    Raises
    ------
    FilletError
        See ``calc_tangent_arc``.
    """
    kwargs.setdefault("bounds1", (0.0, s))
    kwargs.setdefault("bounds2", (s, 1.0))
    tarc = calc_tangent_arc(curve, curve, radius, corner=(s, s), **kwargs)
    members = [
        *_sub_members(curve, 0.0, tarc.s1),
        tarc.arc,
        *_sub_members(curve, tarc.s2, 1.0),
    ]
    return _chain_like(curve, members)


def _chain_joints(chain: CurveChain) -> list[tuple[int, int]]:
    """Return pairs (k, m) of consecutive active, non-degenerate members.

    For a closed chain the last pair is the closing joint (last member, first
    member).
    """
    active = [
        k for k, curve in enumerate(chain.curves) if curve.active and curve.length > 0
    ]
    joints = list(zip(active[:-1], active[1:], strict=True))
    if len(active) > 1 and chain.is_closed:
        joints.append((active[-1], active[0]))
    return joints


def find_chain_corners(chain: CurveChain, angle_tol: float = 1e-6) -> list[int]:
    """Return indices of chain members whose end is a corner.

    A corner is where the tangent turns by more than angle_tol (radians) to the
    next active member. For a closed chain the closing corner (last member to
    first) is included, as the index of the last active member.
    """
    corners = []
    for k, m in _chain_joints(chain):
        t_end = chain.curves[k].tangent(1.0, -1)
        t_start = chain.curves[m].tangent(0.0, 1)
        if angle_between_vectors(t_end, t_start) > angle_tol:
            corners.append(k)
    return corners


def fillet_chain(
    chain: CurveChain, radius: float, corners=None, **kwargs
) -> CurveChain:
    """Return a copy of the chain with tangent arcs at corners.

    Parameters
    ----------
    chain : CurveChain
    radius : float
    corners : int or sequence of int, optional
        Members whose end gets filleted (the joint to the next active member).
        Negative indices count from the end. For a closed chain the last active
        member's end is the closing corner. Default: all corners
        (``find_chain_corners``).
    **kwargs
        Passed to ``calc_tangent_arc`` (guesses, tol).

    Returns
    -------
    CurveChain
        Keeps the chain's settings (label, periodic). The contacts of each fillet
        stay between the neighbouring filleted corners. With the closing corner
        filleted, the result starts at that fillet's second contact and ends with
        its arc.

    Raises
    ------
    FilletError
        If a fillet isn't found (see ``calc_tangent_arc``) or two fillets overlap.
    ValueError
        If a requested index is not a joint.
    """
    joints = _chain_joints(chain)
    joint_ends = [k for k, _ in joints]
    closed = len(joints) > 0 and chain.is_closed
    if corners is None:
        selected = find_chain_corners(chain)
    else:
        selected = []
        for k in np.atleast_1d(corners):
            k = int(k) % chain.num_curves
            if k not in joint_ends:
                raise ValueError(
                    f"Chain member {k} has no next active member to fillet to."
                )
            selected.append(k)
    selected = sorted(set(selected))
    if not selected:
        return chain.copy()

    closing = joint_ends[-1] if closed and joint_ends[-1] in selected else None
    portions = chain.get_length_portions()
    s_inner = [float(portions[k + 1]) for k in selected if k != closing]

    # each fillet's contacts stay between the neighbouring filleted corners
    edges = [0.0, *s_inner, 1.0]
    arcs = [
        calc_tangent_arc(
            chain,
            chain,
            radius,
            corner=(s, s),
            bounds1=(edges[i], s),
            bounds2=(s, edges[i + 2]),
            **kwargs,
        )
        for i, s in enumerate(s_inner)
    ]
    closing_arc = None
    if closing is not None:
        closing_arc = calc_tangent_arc(
            chain,
            chain,
            radius,
            corner=(1.0, 0.0),
            bounds1=(edges[-2], 1.0),
            bounds2=(0.0, edges[1]),
            **kwargs,
        )

    # pieces between consecutive fillets, in order along the chain
    start = 0.0 if closing_arc is None else closing_arc.s2
    end = 1.0 if closing_arc is None else closing_arc.s1
    members = []
    for tarc in arcs:
        if tarc.s1 < start:
            raise FilletError(
                f"Fillets of radius {radius} overlap near s = {tarc.s1:.4f}."
            )
        members += [*_sub_members(chain, start, tarc.s1), tarc.arc]
        start = tarc.s2
    if end < start:
        raise FilletError(f"Fillets of radius {radius} overlap near s = {end:.4f}.")
    members += _sub_members(chain, start, end)
    if closing_arc is not None:
        members.append(closing_arc.arc)
    return _chain_like(chain, members)


def lerp_inactive_curves(curves: list[Curve]) -> list[Curve]:
    """Return a copy of the list with inactive curves replaced by inactive lines.

    The lines bridge the neighbouring curves (cyclically). Formerly
    ``CurveChain.get_curves(lerp_inactive=True)``.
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
