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

import py_gearworks.curves as crv
import matplotlib.pyplot as plt
import numpy as np
from py_gearworks.defs import *
from py_gearworks.curves.curve_base import numeric_derivative
from py_gearworks.functions import angle_between_vectors, vectorize
import pytest as pytest


@pytest.mark.parametrize("radius", [0, 1, 3])
@pytest.mark.parametrize("t", np.linspace(0, 1, 31))
def test_curve_length_param(radius, t):
    """
    Basic test of curve class. Tests the lenght-parametrization of an arc curve.
    """

    # this arc is kind of badly parameterized with t
    def arc(t, radius=radius):
        return np.array([t * radius, radius * np.sqrt(1 - t**2), 0])

    # the curve will update the length-lookup parametrization upon creation
    curve1 = crv.Curve(
        arc,
        active=True,
        t0=-1,
        t1=1,
        enable_vectorize=True,
        lenght_approx_ndiv=101,
    )
    assert curve1.length == pytest.approx(np.pi * radius, rel=1e-3, abs=1e-3)
    # redo the length-lookup with a higher resolution cause otherwise the accuracy is abysmal
    curve1.len_approx_N = int(1e4)
    curve1.update_lengths()
    # the result should be close to an angle-parameterized arc
    expected = np.array([np.cos((1 - t) * np.pi), np.sin((1 - t) * np.pi), 0]) * radius

    assert curve1(t) == pytest.approx(expected, rel=1e-3, abs=1e-3)


def test_curve_chain():
    """
    Test CurveChain basics.
    """

    curve1 = crv.LineCurve(3 * LEFT, RIGHT)
    curve2 = crv.LineCurve(RIGHT, RIGHT + UP)
    curve3 = crv.LineCurve(RIGHT + UP, UP)

    chain = crv.CurveChain(curve1, curve2, curve3)

    assert chain.length == pytest.approx(6, rel=1e-9, abs=1e-9)
    assert not chain.is_closed
    assert chain.is_continuous

    curve4 = crv.LineCurve(UP, 3 * LEFT)
    chain.append(curve4)
    assert chain.is_closed
    assert chain.is_continuous
    assert chain.length == pytest.approx(6 + np.sqrt(3**2 + 1), rel=1e-9, abs=1e-9)

    tvals = np.linspace(0, 1, 31)
    diffs = np.linalg.norm(chain(tvals[0:-1]) - chain(tvals[1:]), axis=1)
    # points evenly spaced in t should have relatively equal distances
    assert np.std(diffs / np.mean(diffs)) < 1e-1


def _analytic_curves():
    return {
        "involute": crv.InvoluteCurve(r=2, t0=0, t1=1.2, angle=0.3),
        "undercut": crv.InvoluteCurve(
            r=2, t0=0, t1=-1, v_offs=np.array([-0.4, 0.2, 0.1])
        ),
        "epicycloid": crv.CycloidCurve(rb=3, rc=0.5, t0=0, t1=0.8),
        "hypocycloid": crv.CycloidCurve(rb=3, rc=-0.5, t0=0, t1=0.8),
        "trochoid": crv.CycloidCurve(
            rb=3, rc=0.5, v_offs=np.array([0.1, 0.05, 0]), t0=-0.3, t1=0.9
        ),
        "line_cycloid": crv.CycloidLineCurve(rc=0.5, y_offs=0.3, t0=0, t1=2.5),
        "line_cycloid_neg": crv.CycloidLineCurve(rc=-0.5, t0=0, t1=2.5),
        "line_trochoid": crv.CycloidLineCurve(
            rc=-0.5, v_offs=np.array([0.1, 0.05, 0]), t0=-0.3, t1=2
        ),
        "arc": crv.ArcCurve(radius=1.5, angle=2.0, center=np.array([1.0, 2, 0])),
        "line": crv.LineCurve(np.array([0.0, 0, 0]), np.array([1.0, 2, 3])),
        "sph_involute": crv.SphericalInvoluteCurve(
            r=0.8, c_sphere=0.5, t0=0, t1=1.2, angle=0.3
        ),
        "sph_involute_neg": crv.SphericalInvoluteCurve(
            r=0.8, c_sphere=-0.5, t0=0, t1=1.2
        ),
        # offset with a component normal to the rolling plane: elliptic case
        "sph_undercut": crv.SphericalInvoluteCurve(
            r=0.8, c_sphere=0.5, t0=0, t1=-1, v_offs=np.array([0.1, -0.07, 0.05])
        ),
        "cone_epicycloid": crv.CycloidConicCurve(rb=0.8, rc=0.3, C=0.5, t0=0, t1=0.8),
        "cone_hypocycloid": crv.CycloidConicCurve(
            rb=0.8, rc=-0.3, C=0.5, t0=-0.5, t1=0
        ),
    }


def _modified(curve, variant):
    curve = curve.copy()
    if variant == "trimmed":
        curve.set_start_and_end_on(0.2, 0.7)
    elif variant == "reversed":
        curve.set_start_on(0.1)
        curve.reverse()
    return curve


@pytest.mark.parametrize("variant", ["plain", "trimmed", "reversed"])
@pytest.mark.parametrize("name", list(_analytic_curves()))
def test_analytic_length_param(name, variant):
    """Exact length and length-proportional parameter of the analytic curves."""
    curve = _modified(_analytic_curves()[name], variant)
    s = np.linspace(0, 1, 4001)
    chords = np.linalg.norm(np.diff(curve(s), axis=0), axis=1)
    # chord sum converges to the length from below, with O(h^2)
    assert chords.sum() == pytest.approx(curve.length, rel=1e-6)
    # equal s steps give equal arc lengths: each chord is the arc length step up
    # to its O(h^3) chord-arc difference
    assert np.max(np.abs(chords / (curve.length / 4000) - 1)) < 1e-4
    assert curve.t2s(curve.s2t(s)) == pytest.approx(s, abs=1e-12)


@pytest.mark.parametrize("variant", ["plain", "trimmed", "reversed"])
@pytest.mark.parametrize("name", list(_analytic_curves()))
def test_analytic_derivative(name, variant):
    """Analytic derivatives in s against numeric differentiation."""
    curve = _modified(_analytic_curves()[name], variant)
    s = np.linspace(0.05, 0.95, 7)
    d1 = curve.derivative(s)
    d2 = curve.derivative(s, n=2)
    d1_num = numeric_derivative(curve, s, 0, 1, 1e-5)
    d2_num = numeric_derivative(curve, s, 0, 2, 1e-4)
    assert d1 == pytest.approx(d1_num, abs=1e-6 * curve.length)
    assert d2 == pytest.approx(d2_num, abs=1e-3 * curve.length**2)
    # arc length parametrization: |dp/ds| = L, d2p/ds2 normal to dp/ds
    assert np.linalg.norm(d1, axis=1) == pytest.approx(curve.length, rel=1e-12)
    assert np.sum(d1 * d2, axis=1) == pytest.approx(0, abs=1e-9 * curve.length**3)


def test_involute_curvature():
    """|d2p/ds2| = L^2 kappa, with the involute curvature kappa = 1 / (r t)."""
    curve = crv.InvoluteCurve(r=2, t0=0.05, t1=1.2)
    s = np.linspace(0, 1, 9)
    kappa = 1 / (2 * curve.s2t(s))
    d2 = curve.derivative(s, n=2)
    assert np.linalg.norm(d2, axis=1) == pytest.approx(
        curve.length**2 * kappa, rel=1e-12
    )


@pytest.mark.parametrize(
    "v_offs", [ORIGIN, 0.3 * RIGHT + 0.2 * UP, -0.3 * RIGHT], ids=["v0", "h+", "h-"]
)
def test_involute_doc_formulas(v_offs):
    """The closed forms written on docs/source/curves.rst (Involute and trochoid),
    evaluated as written, match InvoluteCurve. Update both together."""
    from scipy.integrate import quad

    r, phi = 1.5, 0.4
    curve = crv.InvoluteCurve(r=r, angle=phi, t0=-1, t1=1.3, v_offs=v_offs)
    t = np.linspace(-1, 1.3, 11)
    th = t + phi
    vx, vy = v_offs[0], v_offs[1]

    def rot(x, y):
        return np.stack(
            [x * np.cos(th) - y * np.sin(th), x * np.sin(th) + y * np.cos(th)], axis=-1
        )

    # definition: R(t + phi) (r e_x - r t e_y + v)
    p = curve.function(t)
    assert p[:, :2] == pytest.approx(rot(r + vx, -r * t + vy), abs=1e-12)
    # first derivative: R(t + phi) ((r t - v_y) e_x + v_x e_y)
    assert curve.natural_derivative(t)[:, :2] == pytest.approx(
        rot(r * t - vy, vx), abs=1e-12
    )
    # speed and arc length antiderivative
    u, h = r * t - vy, abs(vx)
    assert curve.speed(t) == pytest.approx(np.hypot(u, h), abs=1e-12)
    if h == 0:
        F = u * np.abs(u) / (2 * r)
        # componentwise form, |p|, polar angle (plain involute only)
        assert p[:, 0] == pytest.approx(r * (np.cos(th) + t * np.sin(th)), abs=1e-12)
        assert p[:, 1] == pytest.approx(r * (np.sin(th) - t * np.cos(th)), abs=1e-12)
        assert np.linalg.norm(p, axis=1) == pytest.approx(r * np.sqrt(1 + t**2))
        polar = np.arctan2(p[:, 1], p[:, 0])
        assert polar == pytest.approx(phi + t - np.arctan(t), abs=1e-12)
        # closed form inverse
        t_inv = (np.sign(F) * np.sqrt(2 * r * np.abs(F)) + vy) / r
        assert t_inv == pytest.approx(t, abs=1e-12)
    else:
        F = (u * np.sqrt(u**2 + h**2) + h**2 * np.arcsinh(u / h)) / (2 * r)
    assert curve.arc_length_at(t) == pytest.approx(F, abs=1e-12)
    for k in range(len(t) - 1):
        integral = quad(curve.speed, t[k], t[k + 1], epsabs=1e-13)[0]
        assert F[k + 1] - F[k] == pytest.approx(integral, abs=1e-11)
    assert curve.natural_from_arc_length(F) == pytest.approx(t, abs=1e-10)


def test_involute_doc_v_y_rotates():
    """Docs claim: with v_x = 0, an offset v_y along the line is the same involute
    rotated by v_y / r."""
    r, vy = 1.5, 0.45
    shifted = crv.InvoluteCurve(r=r, angle=0, v_offs=vy * UP)
    rotated = crv.InvoluteCurve(r=r, angle=vy / r)
    t = np.linspace(-1, 1, 11)
    assert shifted.function(t) == pytest.approx(rotated.function(t - vy / r), abs=1e-12)


@pytest.mark.parametrize(
    "curve",
    [
        crv.InvoluteCurve(r=2, t0=0, t1=1.2),
        crv.CycloidCurve(rb=3, rc=0.5, t0=0, t1=0.8),
    ],
    ids=["involute", "epicycloid"],
)
def test_cusp_tangent(curve):
    """At a cusp (zero speed) the one-sided tangent limits are returned."""
    d_fwd = curve.derivative(0, direction=1)
    d_num = numeric_derivative(curve, 0, 1, 1, 1e-6)
    assert np.linalg.norm(d_fwd) == pytest.approx(curve.length)
    assert angle_between_vectors(d_fwd, d_num) < 1e-2
    reversed_curve = curve.reversed()
    assert reversed_curve.derivative(1, direction=-1) == pytest.approx(-d_fwd)


@pytest.mark.parametrize(
    "curve",
    [
        crv.OctoidCurve(r=0.8, c_sphere=0.5, t0=0, t1=1.0, alpha=0.35),
        crv.CycloidConicCurve(
            rb=0.8, rc=0.3, C=0.5, t0=0, t1=0.8, v_offs=np.array([0.05, 0.03, 0])
        ),
        crv.OctoidLineOfContactCurve(r=0.8, c_sphere=0.5, alpha=0.35),
    ],
    ids=["octoid", "cone_trochoid", "octoid_line_of_contact"],
)
def test_analytic_derivative_sampled_length(curve):
    """Curves with sampled length map: exact natural derivatives, and s-derivatives
    of the curve as evaluated (piecewise linear t(s)), checked at segment midpoints
    of the map, away from its kinks."""
    t = np.linspace(0.1, 0.7, 5)
    for n, h in ((1, 1e-5), (2, 1e-4)):
        d_num = numeric_derivative(curve._eval_natural, t, 0, n, h)
        assert curve.natural_derivative(t, n) == pytest.approx(d_num, abs=1e-6)
    for variant in ("plain", "reversed"):
        c = _modified(curve, variant)
        s = (c.len_map.s[:-1] + c.len_map.s[1:]) / 2
        scale = c.length
        assert c.derivative(s) == pytest.approx(
            numeric_derivative(c, s, 0, 1, 1e-6), abs=1e-7 * scale
        )
        assert c.derivative(s, n=2) == pytest.approx(
            numeric_derivative(c, s, 0, 2, 1e-4), abs=1e-4 * scale**2
        )
        # one-sided at the nodes: the segment after / before the node
        node = c.len_map.s[3]
        fwd = numeric_derivative(c, node, 1, 1, 1e-7)
        bwd = numeric_derivative(c, node, -1, 1, 1e-7)
        assert c.derivative(node, direction=1) == pytest.approx(fwd, abs=1e-5 * scale)
        assert c.derivative(node, direction=-1) == pytest.approx(bwd, abs=1e-5 * scale)


def _numpy_like_curves():
    curves = dict(_analytic_curves())
    curves["octoid"] = crv.OctoidCurve(r=0.8, c_sphere=0.5, t0=0, t1=1.0, alpha=0.35)
    curves["octoid_line_of_contact"] = crv.OctoidLineOfContactCurve(
        r=0.8, c_sphere=0.5, alpha=0.35
    )
    curves["crown_rack_flank"] = crv.SphericalInvoluteCurve.crown_rack_flank(7.0, 0.35)
    curves["rational_bezier"] = crv.RationalBezier(
        np.array([[0.0, 0, 0], [1, 1, 0], [2, 0, 1]]), np.array([1.0, 0.7, 1])
    )
    curves["chain"] = crv.CurveChain(
        crv.LineCurve(np.array([0.0, 0, 0]), np.array([1.0, 0, 0])),
        crv.ArcCurve.from_2_point_curvature(
            np.array([1.0, 0, 0]), np.array([2.0, 1, 0]), curvature=1
        ),
        crv.InvoluteCurve(r=2, t0=0.1, t1=0.8).transformed(
            crv.AffineTransform.translation(np.array([3.0, 0, 0]))
        ),
    )
    curves["mirrored_involute"] = crv.MirroredCurve(
        crv.InvoluteCurve(r=2, t0=0, t1=1.2), plane_normal=UP
    )
    return curves


@pytest.mark.parametrize("name", list(_numpy_like_curves()))
def test_numpy_like(name):
    """Scalar s gives one point (3,), (N,) s gives (N, 3), for points and
    derivatives, and the array result equals the scalar results."""
    curve = _numpy_like_curves()[name]
    s = np.linspace(-0.1, 1.1, 13)
    for evaluate in (
        curve,
        curve.derivative,
        lambda x: curve.derivative(x, n=2),
    ):
        assert np.shape(evaluate(0.3)) == (3,)
        assert np.shape(evaluate(np.float64(0.3))) == (3,)
        points = evaluate(s)
        assert points.shape == (13, 3)
        scalar = np.stack([evaluate(x) for x in s])
        assert points == pytest.approx(scalar, rel=1e-9, abs=1e-12)


def test_vectorize():
    """vectorize: shape S input gives S + output shape, extra arguments pass."""

    @vectorize
    def point(t, scale, offset=0.0):
        assert np.ndim(t) == 0
        return np.array([t, 2 * t, 0.0]) * scale + offset

    assert point(0.5, 2).shape == (3,)
    assert point(np.float64(0.5), 2).shape == (3,)
    assert point(np.array(0.5), 2).shape == (3,)
    assert point([0.1, 0.2], 2, offset=1).shape == (2, 3)
    grid = point(np.ones((4, 5)), 1)
    assert grid.shape == (4, 5, 3)
    assert grid[3, 4] == pytest.approx([1, 2, 0])
    assert point(np.array([]), 1).shape == (0, 3)
    assert point.__name__ == "point"


def _scalar_only(t):
    # branches on t: does not work with arrays
    if t < 0.5:
        return np.array([t, 0.0, 0.0])
    return np.array([t, t - 0.5, 0.0])


def _wrong_broadcast(t):
    # array input gives (3, N) instead of (N, 3)
    return np.array([np.cos(t), np.sin(t), 0 * t])


def _numpy_native(t):
    t = np.asarray(t, dtype=float)
    return np.stack([np.cos(t), np.sin(t), np.zeros_like(t)], axis=-1)


@pytest.mark.parametrize(
    "func, wrapped",
    [(_scalar_only, True), (_wrong_broadcast, True), (_numpy_native, False)],
    ids=["scalar_only", "wrong_broadcast", "numpy_native"],
)
def test_vectorize_auto_detect(func, wrapped):
    """Curve wraps its function with vectorize only when it is not numpy-like, and
    is numpy-like either way."""
    curve = crv.Curve(func, t0=0, t1=1)
    assert curve.enable_vectorize == wrapped
    s = np.linspace(0, 1, 7)
    assert curve(0.3).shape == (3,)
    assert curve(s) == pytest.approx(np.stack([curve(x) for x in s]))
    assert crv.Curve(func, enable_vectorize=True).enable_vectorize


def test_periodic_chain():
    """A periodic chain repeats outside [0, 1]; inside it is the plain chain."""
    corners = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 0, 0]])
    lines = [crv.LineCurve(a, b) for a, b in zip(corners[:-1], corners[1:])]
    plain = crv.CurveChain(*[c.copy() for c in lines])
    periodic = crv.CurveChain(*[c.copy() for c in lines], periodic=True)
    s = np.linspace(-1.3, 2.4, 23)
    assert periodic(s) == pytest.approx(plain(s % 1), abs=1e-12)
    inside = np.linspace(0, 1, 11)
    assert periodic(inside) == pytest.approx(plain(inside))
    assert periodic.derivative(1.0, direction=-1) == pytest.approx(
        plain.derivative(1.0, direction=-1)
    )
    assert periodic.derivative(s) == pytest.approx(plain.derivative(s % 1))


@pytest.mark.parametrize(
    "R, alpha, angle", [(7.0, 0.35, -0.2), (3.0, 0.25, 0.4), (12.0, 0.45, -0.05)]
)
def test_crown_rack_flank(R, alpha, angle):
    """The crown gear flank is the formula the spherical rack used to be: a point on
    a great circle tilted by alpha, moving by t cos(alpha) while rotating by t."""
    from scipy.spatial.transform import Rotation

    def rack(t):
        axis = Rotation.from_euler("x", -alpha).apply(OUT)
        v1 = Rotation.from_rotvec(-axis * t * np.cos(alpha)).apply(R * RIGHT)
        return Rotation.from_euler("z", t + angle).apply(v1)

    curve = crv.SphericalInvoluteCurve.crown_rack_flank(R, alpha, angle, -1, 1)
    t = np.linspace(-1, 1, 21)
    natural = curve.t_0 + (t + 1) / 2 * (curve.t_1 - curve.t_0)
    expected = np.stack([rack(x) for x in t])
    assert curve._eval_natural(natural) == pytest.approx(expected, abs=1e-12)
    # pitch point at t = 0 on the equator, at the given azimuth
    assert rack(0) == pytest.approx(R * np.array([np.cos(angle), np.sin(angle), 0]))


def test_arc_trimmed_length():
    """A trimmed or negative-angle arc reports the length of its visible part."""
    arc = crv.ArcCurve(radius=1.5, angle=2.0)
    arc.set_start_on(0.25)
    assert arc.length == pytest.approx(1.5 * 2.0 * 0.75)
    assert crv.ArcCurve(radius=1.5, angle=-2.0).length == pytest.approx(3.0)


def test_lengths_are_lazy():
    """The length map is sampled on first use: not by construction, ends or trims."""
    calls = []

    def parabola(t):
        calls.append(np.size(t))
        t = np.asarray(t, dtype=float)
        return np.stack([t, t**2, np.zeros_like(t)], axis=-1)

    curve = crv.Curve(parabola, t0=0.0, t1=2.0, enable_vectorize=False)
    chain = crv.CurveChain(crv.LineCurve(-RIGHT, ORIGIN), curve)
    assert calls == []
    assert curve(0) == pytest.approx(ORIGIN)
    assert chain(1) == pytest.approx([2.0, 4.0, 0.0])
    assert max(calls) == 1

    length = curve.length
    n_calls = len(calls)
    assert curve.length == length
    curve(0.5)
    assert len(calls) == n_calls + 1  # the point only, the map is kept

    curve.t_1 = 1.0
    curve.update_lengths()
    assert len(calls) == n_calls + 1
    assert curve.length < length
    assert curve(1) == pytest.approx([1.0, 1.0, 0.0])


@pytest.mark.parametrize(
    "curve",
    [
        crv.LineCurve(ORIGIN, 2 * RIGHT + UP),
        crv.ArcCurve(radius=1.5, angle=2.0),
        crv.InvoluteCurve(r=2.0, t0=0.1, t1=1.0),
        crv.OctoidCurve(t0=0.1, t1=0.6, c_sphere=0.5),
        crv.InvoluteCurve(r=2.0, t0=0.1, t1=1.0).transformed(
            crv.AffineTransform.scaling(2.0)
        ),
        crv.CurveChain(crv.LineCurve(ORIGIN, RIGHT), crv.LineCurve(RIGHT, UP)),
    ],
    ids=lambda curve: type(curve).__name__,
)
def test_trimmed(curve):
    """trimmed() returns a trimmed copy and leaves the original alone."""
    length, points = curve.length, curve(np.linspace(0, 1, 5))
    for trimmed, s0, s1 in (
        (curve.trimmed(0.2, 0.7), 0.2, 0.7),
        (curve.trimmed(s0=0.2), 0.2, 1.0),
        (curve.trimmed(s1=0.7), 0.0, 0.7),
    ):
        assert trimmed(0) == pytest.approx(curve(s0), abs=1e-12)
        assert trimmed(1) == pytest.approx(curve(s1), abs=1e-12)
        assert trimmed.length == pytest.approx((s1 - s0) * length, rel=2e-3)
    assert curve.length == length
    assert np.array_equal(curve(np.linspace(0, 1, 5)), points)


def test_bezier_length_follows_transform():
    """Scaling a Bezier, copied or in place, scales its length, computed or not."""
    scaling = crv.AffineTransform.scaling(3.0)
    points = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]])
    fresh = crv.RationalBezier(points, np.ones(3))
    used = crv.RationalBezier(points, np.ones(3))
    length = used.length
    assert used.transformed(scaling).length == pytest.approx(3 * length)
    for curve in (fresh, used):
        curve.transform(scaling)
        assert curve.length == pytest.approx(3 * length)


if __name__ == "__main__":
    test_curve_chain()


@pytest.mark.parametrize("branch", [1, -1])
@pytest.mark.parametrize(
    "r, v_offs",
    [(3.0, ORIGIN), (4.0, np.array([-1.25, -1.24, 0.0])), (10.0, np.array([0.3, 0.5, 0]))],
)
def test_involute_circle_roll_at_radius(r, v_offs, branch):
    import py_gearworks.functions as fn

    rho_min = r + v_offs[0]
    rho = rho_min + np.array([0.0, 0.1, 1.0, 3.0])
    t = fn.involute_circle_roll_at_radius(rho, r, v_offs, branch=branch)
    points = fn.involute_circle(t, r, v_offs=v_offs)
    np.testing.assert_allclose(np.linalg.norm(points, axis=1), rho, rtol=1e-12)
    # the branch: on which side of the lowest point (u = 0) the roll angle is
    assert np.all(branch * (t - v_offs[1] / r) >= 0)
    assert fn.involute_circle_roll_at_radius(rho_min - 0.5, r, v_offs) == pytest.approx(
        v_offs[1] / r
    )


def test_involute_function():
    import py_gearworks.functions as fn

    alpha = np.deg2rad(20)
    assert fn.involute_function(alpha) == pytest.approx(0.014904383867336446)
    # polar angle of the involute point at radius r_b / cos(alpha)
    t = np.tan(alpha)
    point = fn.involute_circle(t, r=2.0)
    assert np.arctan2(point[1], point[0]) == pytest.approx(fn.involute_function(alpha))


def test_transformed_curve_keeps_label():
    """A label set on a TransformedCurve survives further transforms."""
    shift = crv.AffineTransform(linear=np.eye(3), offset=np.array([1.0, 0, 0]))
    curve = crv.InvoluteCurve(r=4, t0=0, t1=0.5).transformed(shift)
    curve.label = "outer"
    assert curve.transformed(shift).label == "outer"
    assert crv.TransformedCurve(shift, curve).label == "outer"
