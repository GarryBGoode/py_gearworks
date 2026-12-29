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

"""Fitting targets, default fit settings and degree rules.

The profile fitter (``curves.fit_ratbezier_curve``) turns each analytic profile
curve into one rational Bezier segment; the surface fit
(``output.bezier_surface.fit_bezier_rows``) lofts the side surfaces through the fitted
profiles of a few z slices. This module holds the numbers they work with:

- ``FIT_TOLERANCE``: the global deviation target, in module units.
- ``CurveFitOptions``, ``SurfaceFitOptions``: sample placement and solver settings.
- ``recommend_n_points``: the smallest number of control points expected to meet
  the tolerance, from the curve's own natural parameters.
- ``recommend_n_points_vert``: the same along the gear height, from the flank angle
  offsets of the gear recipe.

How the rules were found (2026-11-22, ~640 tooth curves of spur, ring, bevel and
cycloid gears, z = 3..200, see TODO.md "Curve fit rework"): fit at n = 3..7, measure
the two-sided deviation, pick the thresholds so the profile deviation stays below
``PROFILE_BUDGET * FIT_TOLERANCE``. The rest of the budget is left to the surface
fit. Errors are in module units, because profiles are built at module 1 and scaled
by the gear transform afterwards.

Degrees are kept as low as the tolerance allows. A degree that is too high for a
gentle curve doesn't make the fit better: the control points, weights and sample
parameters become nearly redundant, the solver slows down and may stop worse than
a lower degree would (seen on octoid flanks and long arcs at n = 6..7).
"""

import dataclasses

import numpy as np
from scipy.interpolate import BarycentricInterpolator

from py_gearworks.defs import PI
from py_gearworks.functions import bezier_diff_p

FIT_TOLERANCE = 1e-4
"""Global deviation target of fitted geometry, in module units. 1e-4 module is about
1 micron at module 10."""

PROFILE_BUDGET = 0.3
"""Share of ``FIT_TOLERANCE`` the degree rules allow for the profile (curve) fit."""

VERTICAL_BUDGET = 1 - PROFILE_BUDGET
"""Share of ``FIT_TOLERANCE`` left for the vertical (surface) fit."""

VERTICAL_RULE_MARGIN = 0.5
"""The n_points_vert rule aims its proxy error at this fraction of the vertical
budget: the proxy tracks a few flank points, the surface fit all control points."""

DEFAULT_N_POINTS = 5
"""Control points for curves without a dedicated rule."""

MAX_N_POINTS = 7

MAX_N_POINTS_VERT = 12


@dataclasses.dataclass
class CurveFitOptions:
    """Settings of the rational Bezier curve fit (``fit_ratbezier_curve``).

    The fit samples the exact curve, solves a linear least squares polynomial fit
    at fixed sample parameters as the initial guess, then refines control points,
    weights and sample parameters with ``scipy.optimize.least_squares`` (trust
    region reflective, analytic Jacobian).

    Attributes
    ----------
    samples_per_point : float
        Number of samples per control point (end points included). 4 was the knee:
        3 and 5 gave the same deviation.
    nodes : str
        Sample placement within the sampled parameter range: "chebyshev"
        (Chebyshev-Lobatto, end points included) or "uniform". After the nonlinear
        refinement both reach the same deviation; Chebyshev gives a slightly better
        initial guess.
    natural_parameter : bool
        Sample in the curve's natural parameter (involute roll angle, cycloid base
        angle, ...) instead of the length parameter s. This is what matters for
        accuracy: the gear curves are entire functions of their natural parameter,
        while in arc length they have square-root behaviour near the base circle
        and at cusps. For a polynomial initial fit at n = 6, the median deviation
        was 6e-7 in the natural parameter against 4e-4 in arc length.
    end_tangents : bool
        Pin the end tangent directions to the exact curve (n >= 4): the second and
        second-to-last control points lie on the end tangent rays, only their
        distances are free (bounded >= 0, which also prevents folds at cusps).
        Fitted joins are then as tangent as the exact ones. Fewer free parameters,
        faster convergence.
    xtol, ftol, gtol : float
        ``least_squares`` tolerances. 1e-7 keeps the median deviation around 3e-7
        (300x below ``FIT_TOLERANCE``); 1e-8 halves the error at 1.5x the time,
        1e-6 is 3x faster with a median of 2e-6.
    max_nfev : int
        Cap on function evaluations, bounds the run time of ill-conditioned fits
        (median is ~10).
    weight_min : float
        Lower bound of the inner weights.
    pull : float
        Weak pull of the inner weights towards 1 and of the sample parameters towards
        their initial values, relative to the chord length. Some combinations of
        points, weights and parameters hardly change the curve. Without a pull the
        solver stops anywhere among them, so similar curves (the slices of a crowned
        flank) get different control points, which breaks the surface fit. Too strong
        costs accuracy: median deviation 7e-7 without, 1e-6 at 1e-4, 5e-6 at 1e-3.
        0 turns it off.
    """

    samples_per_point: float = 4
    nodes: str = "chebyshev"
    natural_parameter: bool = True
    end_tangents: bool = True
    xtol: float = 1e-7
    ftol: float = 1e-7
    gtol: float = 1e-7
    max_nfev: int = 100
    weight_min: float = 1e-3
    pull: float = 1e-4

    def __post_init__(self):
        if self.pull < 0:
            raise ValueError(f"pull can't be negative: {self.pull}")
        if self.nodes not in ("chebyshev", "uniform"):
            raise ValueError(f"Unknown node placement: {self.nodes}")

    def n_samples(self, n_points: int) -> int:
        """Number of samples for a fit with n_points control points."""
        return max(int(np.ceil(self.samples_per_point * n_points)), n_points + 1)

    def sample_nodes(self, n_samples: int) -> np.ndarray:
        """Sample locations in [0, 1], end points included."""
        if self.nodes == "uniform":
            return np.linspace(0, 1, n_samples)
        return chebyshev_lobatto(n_samples)


DEFAULT_CURVE_FIT = CurveFitOptions()


def chebyshev_lobatto(n: int) -> np.ndarray:
    """n Chebyshev-Lobatto nodes in [0, 1], end points included."""
    if n < 2:
        raise ValueError("At least 2 nodes are needed.")
    k = np.arange(n)
    return 0.5 - 0.5 * np.cos(PI * k / (n - 1))


@dataclasses.dataclass
class SurfaceFitOptions:
    """Settings of the side surface fit (``output.bezier_surface.fit_bezier_rows``).

    The side surface of a z segment is lofted through the fitted profiles of its
    slices: each control point column (one control point of the profile, followed
    along z) is fitted by a Bezier curve in the height direction. All columns share
    the slice parameters, which are free (geometric fit: a helix-like column path is
    approximated about twice as well as with fixed parameters). For given slice
    parameters the fit is linear least squares with one basis matrix for all
    columns; only the slice parameters are solved iteratively (variable
    projection). Columns are fitted in homogeneous coordinates (w * P, w), which is
    what the rational patch blends.

    Attributes
    ----------
    oversampling_ratio : float
        Slices per inner control row: ``ceil((n_points_vert - 2) * ratio) + 2``
        slices. With free slice parameters 2 fits as well as 3, and each slice is a
        full profile fit.
    slices : str
        Slice placement in z: "chebyshev" (Chebyshev-Lobatto) or "uniform".
        Chebyshev was equal or better (worm, n_points_vert 6: 5e-5 vs 9e-5).
    free_parameters : bool
        Solve the slice parameters (True) or keep them at the slice positions.
    max_shift : float
        How far a free slice parameter may move, as a fraction of the gap to its
        neighbour. Below 0.5 the slices can't swap or meet, which would fold the
        surface. A slice that reaches this limit is logged as a warning: the slices
        probably don't fit together.
    xtol, ftol, gtol : float
        ``least_squares`` tolerances of the slice parameter solve.
    max_nfev : int
        Cap on its function evaluations (each one is a small lstsq).
    """

    oversampling_ratio: float = 2
    slices: str = "chebyshev"
    free_parameters: bool = True
    max_shift: float = 0.4
    xtol: float = 1e-8
    ftol: float = 1e-8
    gtol: float = 1e-8
    max_nfev: int = 50

    def __post_init__(self):
        if self.slices not in ("chebyshev", "uniform"):
            raise ValueError(f"Unknown slice placement: {self.slices}")
        if self.oversampling_ratio < 1:
            raise ValueError("oversampling_ratio must be at least 1.")
        if not 0 < self.max_shift < 0.5:
            raise ValueError(
                f"max_shift has to be between 0 and 0.5, got {self.max_shift}. Use "
                "free_parameters=False to keep the slices in place."
            )

    def n_slices(self, n_points_vert: int) -> int:
        """Number of profile slices of a z segment."""
        if n_points_vert <= 2:
            return 2
        return int(np.ceil((n_points_vert - 2) * self.oversampling_ratio)) + 2

    def slice_nodes(self, n_slices: int) -> np.ndarray:
        """Slice positions in [0, 1] along the z segment, end points included."""
        if self.slices == "uniform":
            return np.linspace(0, 1, n_slices)
        return chebyshev_lobatto(n_slices)


DEFAULT_SURFACE_FIT = SurfaceFitOptions()


# --- degree rules -----------------------------------------------------------------


def _profile_tol(tol):
    return PROFILE_BUDGET * tol


def _roll_range(curve):
    """Absolute natural parameter range (t_lo, t_hi, t_hi - t_lo)."""
    t_a, t_b = abs(float(curve.t_0)), abs(float(curve.t_1))
    t_lo, t_hi = min(t_a, t_b), max(t_a, t_b)
    return t_lo, t_hi, abs(float(curve.t_1) - float(curve.t_0))


def involute_flank_n_points(r: float, t_lo: float, t_hi: float, tol=FIT_TOLERANCE):
    """Control points for a circle involute flank between roll angles t_lo, t_hi.

    The conic (n = 3) fit error follows ``4e-4 r dt^5.5 / t_hi^2.1`` (log residual
    std 0.08): short roll ranges far from the base circle (large gears) fit with 3
    points. n = 4 stayed below 3e-5 up to dt = 1.5 (z = 4 pinions).
    """
    dt = t_hi - t_lo
    if dt <= 0:
        return 3
    est_3 = 4e-4 * r * dt**5.5 / t_hi**2.1
    if 2 * est_3 < _profile_tol(tol):
        return 3
    if dt < 1.6:
        return 4
    return 5


def involute_undercut_n_points(r: float, t_lo: float, t_hi: float, tol=FIT_TOLERANCE):
    """Control points for the undercut trochoid of a circle involute.

    n = 3: error about ``3.4e-3 r^0.15 dt^4.6 / t_hi^2.1`` (log residual std 0.21,
    hence the factor 3 margin). n = 4 stayed below 1e-6 on all cases.
    """
    dt = t_hi - t_lo
    if dt <= 0:
        return 3
    est_3 = 3.4e-3 * r**0.15 * dt**4.6 / max(t_hi, 1e-3) ** 2.1
    if 3 * est_3 < _profile_tol(tol):
        return 3
    return 4


def octoid_n_points(dt: float, tol=FIT_TOLERANCE):
    """Control points for octoid (and spherical involute) bevel flanks, by the span
    of the natural parameter.

    The span shrinks with tooth count (z = 100: 0.14, z = 8: 0.9 to 1.8). Flanks
    that start at the base cusp (no undercut, steep cones) are the hardest.
    """
    if dt < 0.35:
        return 4
    if dt < 1.2:
        return 5
    if dt < 1.6:
        return 6
    return 7


def spherical_undercut_n_points(dt: float, tol=FIT_TOLERANCE):
    """Control points for the undercut trochoid of spherical involutes / octoids.

    n = 4 reached 1.8e-5 at dt = 0.27 (z = 24) and 1.8e-4 at dt = 0.7 (z = 8).
    Very long undercuts (dt > 1.5, inner bevels with cone angle near pi) loop and
    are not fitted well by any degree up to 7.
    """
    if dt < 0.3:
        return 4
    if dt < 1.5:
        return 5
    return MAX_N_POINTS


def cycloid_n_points(rolling_angle: float, straight: bool = False, tol=FIT_TOLERANCE):
    """Control points for epi- and hypocycloids, by the rolling circle's angle
    ``|dt * rb / rc|``.

    Full lobes (roots-blower type, rolling angle pi) need 5; ordinary cycloid teeth
    (rolling angle < 2) fit below 1e-5 with 4. A hypocycloid with rc = -rb / 2 is a
    straight line.
    """
    if straight:
        return 2
    if rolling_angle < 2.0:
        return 4
    return 5


def arc_n_points(angle: float, radius: float, tol=FIT_TOLERANCE):
    """Control points for arcs of half a turn or more (shorter ones are exact).

    n = 5 gives ~2e-7 r up to 1.5 pi, near a full turn ~4e-5 r.
    """
    if abs(angle) < 1.5 * PI:
        return 5
    if 4e-5 * abs(radius) < _profile_tol(tol):
        return 5
    return MAX_N_POINTS


def recommend_n_points(curve, tol: float = FIT_TOLERANCE) -> int:
    """Recommended number of rational Bezier control points for fitting a curve.

    Lines need 2 and arcs under 180 degrees 3 (both exact). The rules for the gear
    curves are in the ``*_n_points`` functions of this module. Wrapped curves
    (``TransformedCurve``) are judged by their target; transforms used on profiles
    are similarities, and the target is in module units.

    Parameters
    ----------
    curve : Curve
        The curve to fit.
    tol : float
        Deviation target, module units.

    Returns
    -------
    int
    """
    # local import: curves imports this module's settings
    import py_gearworks.curves as crv

    while isinstance(curve, crv.TransformedCurve):
        curve = curve.target_curve
    if isinstance(curve, crv.RationalBezier):
        return curve.n_points
    if isinstance(curve, crv.LineCurve):
        return 2
    if isinstance(curve, crv.ArcCurve):
        if abs(curve.angle) < PI:
            return 3
        return arc_n_points(curve.angle, curve.radius, tol)

    has_offset = np.any(np.asarray(getattr(curve, "v_offs", 0.0)) != 0)
    if isinstance(curve, crv.InvoluteCurve):
        t_lo, t_hi, _ = _roll_range(curve)
        if has_offset:
            return involute_undercut_n_points(curve.r, t_lo, t_hi, tol)
        return involute_flank_n_points(curve.r, t_lo, t_hi, tol)
    if isinstance(curve, (crv.SphericalInvoluteCurve, crv.OctoidCurve)):
        _, _, dt = _roll_range(curve)
        if has_offset:
            return spherical_undercut_n_points(dt, tol)
        # spherical involute flanks: no data yet, octoid rule assumed
        return octoid_n_points(dt, tol)
    if isinstance(curve, crv.CycloidLineCurve):
        # t is the rolling angle itself; planar rule, never straight
        _, _, dt = _roll_range(curve)
        return cycloid_n_points(abs(dt), tol=tol)
    if isinstance(curve, (crv.CycloidCurve, crv.CycloidConicCurve)):
        # conic cycloids: no data yet, planar rule assumed
        _, _, dt = _roll_range(curve)
        rolling = abs(dt * curve.rb / curve.rc) if curve.rc != 0 else np.inf
        straight = (
            isinstance(curve, crv.CycloidCurve)
            and not has_offset
            and abs(2 * curve.rc + curve.rb) < 1e-12 * abs(curve.rb)
        )
        return cycloid_n_points(rolling, straight, tol)
    return DEFAULT_N_POINTS


# --- n_points_vert rule -----------------------------------------------------------


def flank_reference_trajectories(gear, z0: float, z1: float, n_samples: int = 17):
    """Paths of the left and right tooth flank along a z segment, at the tip and the
    root radius.

    Per z, the recipe gives the flank angle offset at the pitch circle: the left and
    right flank sit at ``transform.angle -+ pitch_intersect_angle``. Twist (helix,
    spiral) moves both flanks the same way, crowning or anything else that widens or
    narrows the tooth moves them in opposite directions. The reference points at
    the tip and root radius are placed by the slice transform, so the bevel scaling
    toward the cone apex is included too (a straight line, unless twisted).

    Parameters
    ----------
    gear : core.Gear
    z0, z1 : float
        The z segment.
    n_samples : int
        Recipe evaluations, at Chebyshev-Lobatto nodes. The paths are smooth, their
        barycentric interpolant is accurate far below the fit tolerance.

    Returns
    -------
    scipy.interpolate.BarycentricInterpolator
        Maps u in [0, 1] (position along the segment), shape (k,), to the
        reference points, shape (k, 12): 4 points (tip/root x right/left) x xyz,
        in module units.
    """
    u = chebyshev_lobatto(n_samples)
    rows = []
    for z in z0 + u * (z1 - z0):
        recipe = gear.shape_recipe(z)
        generator = recipe.tooth_generator
        r_p = getattr(generator, "pitch_radius", gear.tooth_param.num_teeth / 2)
        offset = getattr(generator, "pitch_intersect_angle", 0.0)
        limits = recipe.limits
        matrix = recipe.transform.affine_matrix
        points = []
        for radius in (abs(r_p + limits.h_a), abs(r_p - limits.h_d)):
            for side in (-1, 1):
                local = np.array(
                    [
                        radius * np.cos(side * offset),
                        radius * np.sin(side * offset),
                        0,
                        1,
                    ]
                )
                points.append((matrix @ local)[:3])
        rows.append(np.concatenate(points))
    return BarycentricInterpolator(u, np.array(rows))


def _point_polyline_distance(points: np.ndarray, polyline: np.ndarray) -> np.ndarray:
    """Distance of each point, shape (k, 3), to a polyline, shape (m, 3)."""
    a, ab = polyline[:-1], np.diff(polyline, axis=0)
    ab2 = np.maximum(np.sum(ab * ab, axis=1), 1e-300)
    rel = points[:, None, :] - a[None, :, :]
    t = np.clip(np.sum(rel * ab[None], axis=2) / ab2, 0, 1)
    foot = a[None] + t[..., None] * ab[None]
    return np.min(np.linalg.norm(foot - points[:, None, :], axis=2), axis=1)


def trajectory_fit_error(trajectories, n_points_vert: int, options=None) -> float:
    """Deviation of the surface fit emulated on reference trajectories.

    The trajectories are sampled at the slice positions and fitted exactly like the
    control point columns of the side surfaces; the result is measured between
    the slices.

    Parameters
    ----------
    trajectories : Callable[[np.ndarray], np.ndarray]
        u, shape (k,), -> points, shape (k, 3 * n_paths).
    n_points_vert : int
    options : SurfaceFitOptions, optional

    Returns
    -------
    float
        Max distance of the exact paths from the fitted ones.
    """
    # local import: bezier_surface imports this module
    from py_gearworks.output.bezier_surface import fit_bezier_rows

    options = DEFAULT_SURFACE_FIT if options is None else options
    u_slices = options.slice_nodes(options.n_slices(n_points_vert))
    _, ctrl, _ = fit_bezier_rows(
        trajectories(u_slices), u_slices, n_points_vert, options
    )
    fitted = bezier_diff_p(np.linspace(0, 1, 401), n_points_vert) @ ctrl
    n_meas = 40
    exact = trajectories((np.arange(n_meas) + 0.5) / n_meas)
    error = 0.0
    for k in range(exact.shape[1] // 3):
        cols = slice(3 * k, 3 * k + 3)
        error = max(
            error, _point_polyline_distance(exact[:, cols], fitted[:, cols]).max()
        )
    return float(error)


def recommend_n_points_vert(gear, tol: float = FIT_TOLERANCE, options=None) -> int:
    """Recommended number of control rows of the side surfaces along the height.

    The smallest n_points_vert for which the flank reference trajectories
    (``flank_reference_trajectories``: left/right flank angle offsets at the tip and
    root radius, placed by the slice transform) fit within
    ``VERTICAL_RULE_MARGIN * VERTICAL_BUDGET * tol``, emulating the surface fit
    (``trajectory_fit_error``). The largest over the z segments of the gear.

    This covers twist (helical, spiral, worm-like screws), lead crowning or any
    other z-dependent tooth thickness, and the bevel scaling: a profile that only
    scales toward the cone apex moves along straight lines, which gives 2 (ruled
    surface between the end profiles). Spur gears without modification get 2 too.

    Checked against the real surface fit (2026-11-22, see TODO.md "Surface fit
    rework"): the trajectory error tracks the side surface deviation, so the rule
    lands at the smallest n_points_vert within the vertical budget, or one above.

    Parameters
    ----------
    gear : core.Gear
    tol : float
        Deviation target, module units.
    options : SurfaceFitOptions, optional

    Returns
    -------
    int
    """
    n_vert = 2
    for k in range(len(gear.z_vals) - 1):
        paths = flank_reference_trajectories(gear, gear.z_vals[k], gear.z_vals[k + 1])
        n_vert = n_points_vert_for_trajectories(paths, tol, options, n_min=n_vert)
    return n_vert


def n_points_vert_for_trajectories(
    trajectories, tol: float = FIT_TOLERANCE, options=None, n_min: int = 2
) -> int:
    """Smallest n_points_vert whose emulated surface fit follows the trajectories.

    The vertical part of the error budget, with the rule margin:
    ``VERTICAL_RULE_MARGIN * VERTICAL_BUDGET * tol``. ``MAX_N_POINTS_VERT`` if none
    is good enough.

    Parameters
    ----------
    trajectories : Callable[[np.ndarray], np.ndarray]
        u, shape (k,), -> points, shape (k, 3 * n_paths), see
        ``trajectory_fit_error``.
    tol : float
        Deviation target, module units.
    options : SurfaceFitOptions, optional
    n_min : int
        Start of the search.

    Returns
    -------
    int
    """
    target = VERTICAL_RULE_MARGIN * VERTICAL_BUDGET * tol
    for n in range(n_min, MAX_N_POINTS_VERT + 1):
        if trajectory_fit_error(trajectories, n, options) <= target:
            return n
    return MAX_N_POINTS_VERT
