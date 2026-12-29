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

"""Curve core.

Contains the base classes and utilities for curve representations, including
length mapping and numeric differentiation.
"""

import copy
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import newton

from py_gearworks.defs import DELTA, ORIGIN, OUT, RIGHT
from py_gearworks.functions import (
    interp_extrapolate,
    normalize_vector,
    reflection_matrix,
    rotation_matrix_axis_angle,
    vectorize,
)


def numeric_derivative(
    func: Callable[[float], np.ndarray], t, direction=0, n=1, delta=DELTA
):
    """Numerically approximate the n-th derivative of func at t.

    Parameters
    ----------
    func: callable
        Function of one parameter, returning a point (or array of points).
    t: float
        Parameter where the derivative is evaluated at.
    direction: int
        1: forward, -1: backward, 0: balanced derivative.
    n: int
        Derivative order (n=2: second derivative, etc.). Values below 1 are treated
        as 1.
    delta: float
        Small value used for numeric differentiation.
    """
    if n > 1:

        def lower(x):
            return numeric_derivative(func, x, direction, n - 1, delta)

        return numeric_derivative(lower, t, direction, 1, delta)
    if direction == 0:
        return (func(t + delta) - func(t - delta)) / 2 / delta
    elif direction > 0:
        return (func(t + delta) - func(t)) / delta
    else:
        return (func(t) - func(t - delta)) / delta


@dataclass
class CurveLenMap:
    """Mapping between natural parameter t and length-proportional parameter s."""

    t: np.ndarray  # Natural parameter t
    s: np.ndarray  # Length parameter s

    def reverse(self):
        """Reverse the mapping.

        Old sample i becomes new sample N-1-i, and its length parameter is
        measured from the other end: s'_i = 1 - s_(N-1-i). This assumes s is
        normalized to [0, 1]. s stays increasing, t becomes decreasing.
        """
        self.t = self.t[::-1]
        self.s = 1 - self.s[::-1]

    def reversed(self):
        """Return a new CurveLenMap with reversed mapping."""
        return CurveLenMap(t=self.t[::-1], s=1 - self.s[::-1])

    def slope(self, s, direction=0):
        """dt/ds of the piecewise linear map at s.

        At a node, direction > 0 takes the segment after it, direction < 0 the one
        before, direction 0 their average. Outside [0, 1] the end segments are
        extended, as in s2t().
        """
        seg = np.diff(self.t) / np.diff(self.s)
        s = np.asarray(s, dtype=float)
        after = np.clip(np.searchsorted(self.s, s, side="right") - 1, 0, len(seg) - 1)
        before = np.clip(np.searchsorted(self.s, s, side="left") - 1, 0, len(seg) - 1)
        if direction > 0:
            out = seg[after]
        elif direction < 0:
            out = seg[before]
        else:
            out = (seg[after] + seg[before]) / 2
        return out[()] if np.ndim(out) == 0 else out

    def s2t(self, s):
        """Convert length-proportional parameter s to natural parameter t.

        Outside the map the end segments are extended.
        """
        return interp_extrapolate(s, self.s, self.t)

    def t2s(self, t):
        """Convert natural parameter t to length-proportional parameter s.

        Outside the map the end segments are extended.
        """
        # interpolation needs increasing t. After reverse() t is decreasing, so
        # work on flipped views (t ascending, s descending).
        if self.t[0] > self.t[-1]:
            return interp_extrapolate(t, self.t[::-1], self.s[::-1])
        return interp_extrapolate(t, self.t, self.s)


def sampled_len_map(func: Callable, t0, t1, n: int) -> tuple[float, CurveLenMap]:
    """Sample func on [t0, t1] and build the length and length-parameter map.

    func must accept an (n,) array and return (n, 3) points. A zero-length curve
    gets a linear map, so that any s still returns the (single) point.
    """
    t_range = np.linspace(t0, t1, n)
    value_array = func(t_range)
    curve_len = np.concatenate(
        [[0], np.cumsum(np.linalg.norm(np.diff(value_array, axis=0), axis=1))]
    )
    length = curve_len[-1]
    if length == 0:
        s_range = np.linspace(0, 1, n)
    else:
        s_range = curve_len / length
    return length, CurveLenMap(t=t_range, s=s_range)


@dataclass(eq=False)
class AffineTransform:
    """Affine point transform: p -> linear @ p + offset.

    Curves use this to transform themselves exactly where their type allows (lines,
    arcs, rational Beziers, chains of those), see Curve.transformed().
    The arrays are copied on construction, so later changes to the inputs do not
    propagate.

    Attributes
    ----------
    linear : np.ndarray
        (3, 3) linear part.
    offset : np.ndarray
        (3,) translation, applied after the linear part.
    """

    linear: np.ndarray = field(default_factory=lambda: np.eye(3))
    offset: np.ndarray = field(default_factory=lambda: np.zeros(3))

    def __post_init__(self):
        self.linear = np.array(self.linear, dtype=float)
        self.offset = np.array(self.offset, dtype=float)

    def __call__(self, points: np.ndarray) -> np.ndarray:
        """Transform a point (3,) or points (N, 3)."""
        return np.asarray(points) @ self.linear.T + self.offset

    def __matmul__(self, other: "AffineTransform") -> "AffineTransform":
        """Composition: (self @ other)(p) == self(other(p))."""
        if not isinstance(other, AffineTransform):
            return NotImplemented
        return AffineTransform(
            linear=self.linear @ other.linear,
            offset=self.linear @ other.offset + self.offset,
        )

    def inverse(self) -> "AffineTransform":
        """Return the inverse of the transform."""
        inv = np.linalg.inv(self.linear)
        return AffineTransform(linear=inv, offset=-inv @ self.offset)

    def map_vector(self, v: np.ndarray) -> np.ndarray:
        """Transform a direction vector (no translation)."""
        return np.asarray(v) @ self.linear.T

    def map_axis(self, axis: np.ndarray) -> np.ndarray:
        """Transform a rotation axis, as a unit vector.

        A rotation axis is a pseudovector: under a reflection (det < 0) it flips sign
        relative to an ordinary vector, so that the sense of rotation is mirrored.
        """
        v = self.map_vector(axis)
        return v / np.linalg.norm(v) * np.sign(self.det)

    @property
    def det(self) -> float:
        """Determinant of the linear part of the transform."""
        return float(np.linalg.det(self.linear))

    @property
    def is_reflection(self) -> bool:
        """True if the transform includes a reflection."""
        return self.det < 0

    @property
    def scale(self) -> float:
        """Uniform scale factor. Meaningful for similarity transforms."""
        return abs(self.det) ** (1 / 3)

    @property
    def is_similarity(self) -> bool:
        """True for rotation / reflection with uniform scale, plus translation.

        Similarities keep the length-proportional parameter of a curve unchanged
        and scale its length by `scale`.
        """
        gram = self.linear.T @ self.linear
        return np.allclose(gram, np.eye(3) * self.scale**2, rtol=1e-9, atol=1e-12)

    @classmethod
    def identity(cls) -> "AffineTransform":
        """Identity transform: no rotation, no translation."""
        return cls()

    @classmethod
    def translation(cls, offset: np.ndarray) -> "AffineTransform":
        """Translate by the given offset vector."""
        return cls(offset=offset)

    @classmethod
    def rotation(cls, angle: float, axis=OUT, center=ORIGIN) -> "AffineTransform":
        """Rotate by angle around axis through center (right-hand rule)."""
        rot = rotation_matrix_axis_angle(angle, axis)
        return cls(linear=rot, offset=center - rot @ center)

    @classmethod
    def mirror(cls, plane_normal=RIGHT, center=ORIGIN) -> "AffineTransform":
        """Reflection across the plane through center with the given normal."""
        lin = reflection_matrix(plane_normal)
        return cls(linear=lin, offset=center - lin @ center)

    @classmethod
    def scaling(cls, factor: float, center=ORIGIN) -> "AffineTransform":
        """Scale uniformly by the given factor around the center."""
        lin = np.eye(3) * factor
        return cls(linear=lin, offset=center - lin @ center)

    @classmethod
    def from_affine_matrix(cls, matrix: np.ndarray) -> "AffineTransform":
        """Create an AffineTransform from a (4, 4) homogeneous matrix."""
        matrix = np.asarray(matrix, dtype=float)
        return cls(linear=matrix[:3, :3], offset=matrix[:3, 3])

    @classmethod
    def coerce(cls, transform) -> "AffineTransform | None":
        """Convert a transform to AffineTransform, or None if it cannot be converted.

        Accepts AffineTransform, and objects with an `affine_matrix` (4, 4) attribute,
        such as GearTransform / TransformData / Placement(the result is a frozen
        snapshot of it). Any other callable gives None.
        """
        if isinstance(transform, AffineTransform):
            return transform
        matrix = getattr(transform, "affine_matrix", None)
        if matrix is not None:
            return cls.from_affine_matrix(matrix)
        return None


PointTransform = AffineTransform | Callable[[np.ndarray], np.ndarray]
"""A point transform: AffineTransform, or any callable mapping (N, 3) -> (N, 3)."""


class Curve:
    """
    A class to represent a curve in space.

    Calling a Curve object with a parameter (s) will return the point on the curve at
    that parameter. The parameter (s) is in the range [0, 1] and is lenght-equalized,
    meaning equally distributed (s) values will result in (approximately) equally
    distanced points in space.
    s=0 is considered the start and s=1 is considered the end of the curve.
    Extrapolation outside this range is possible, but not recommended.

    Attributes
    ----------
    curve_function : callable
        The mathematical function to generate curve points, called with the natural
        parameter t only. Bind any further parameters beforehand, with a bound
        method (as the curve library does) or functools.partial. Note that a copy of
        the curve shares curve_function: a closure or partial over mutable objects
        keeps using the originals, a bound method of the curve itself follows the
        copy.
        Has to return one or more points in 3D space. Points have to correspond to
        the input argument.
    active : bool
        Used in CurveChains to show if curve is degenerate, such as a 0 length line.
    t_0 : float
        Start of the curve in its natural parameter.
    t_1 : float
        End of the curve in its natural parameter.
    enable_vectorize : bool or None
        Curves are numpy-like: scalar s gives a (3,) point, an (N,) array gives
        (N, 3) points. A curve_function that does not handle arrays that way is
        wrapped with functions.vectorize (one call per value).
        None (default): detect it on construction, by calling the function once with
        a 2-element array and comparing with the two scalar calls; wrap only if the
        result is not (2, 3) and equal. True: always wrap. False: trust the function
        to be numpy-like.

    Notes
    -----
    The length and the length map are computed on first use and kept. Trimming and
    reversing take care of them. After changing anything else that shapes the curve
    (t_0, t_1, a radius, ...), call `update_lengths()`.
    """

    def __init__(
        self,
        curve_function: Callable,
        active: bool = True,
        t0: float = 0.0,
        t1: float = 1.0,
        enable_vectorize: bool | None = None,
        lenght_approx_ndiv: int = 21,
    ):
        # active is used to show if curve is degenerate, such as a 0 length line
        self.active = active
        # start and end of the curve in its natural parameter,
        # eg. an arc that starts and ends at 30 and 60 degrees
        self.t_0 = t0
        self.t_1 = t1
        # mathematical function to generate curve points
        self.function = curve_function

        # number of samples of the length map, where the length has no closed form
        self.len_approx_N = lenght_approx_ndiv
        # length and length-parametrization lookup, None until first use, see
        # _ensure_lengths()
        self._length = 0.0
        self._len_map: CurveLenMap | None = None
        if not self.active:
            # a degenerate curve is not worth sampling: identity map (t = s)
            self._len_map = CurveLenMap(
                t=np.array([-1e6, 1e6]), s=np.array([-1e6, 1e6])
            )

        # Optional label for the curve
        self.label: str = ""

        # wrap curve_function with vectorize if it is not numpy-like
        if enable_vectorize is None:
            enable_vectorize = not self._is_numpy_like()
        self.enable_vectorize = enable_vectorize

    def __call__(self, s):
        """Evaluate the curve at length-proportional parameter(s) s."""
        return self._eval_natural(self.s2t(s))

    def _is_numpy_like(self) -> bool:
        """Check if curve_function maps an (N,) array to (N, 3) points.

        The array result also has to be consistent with the scalar calls. Any
        failure counts as not numpy-like.
        """
        t_probe = np.array([self.t_0, (self.t_0 + self.t_1) / 2], dtype=float)
        try:
            with np.errstate(all="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                array_out = np.asarray(self.function(t_probe))
                if array_out.shape != (2, 3):
                    return False
                scalar_out = np.stack([np.asarray(self.function(t)) for t in t_probe])
        except Exception:  # noqa: BLE001 - any failure means: wrap it
            return False
        return scalar_out.shape == (2, 3) and np.allclose(
            array_out, scalar_out, rtol=1e-12, atol=1e-12, equal_nan=True
        )

    def _eval_natural(self, t):
        """Evaluate the curve function at natural parameter(s) t."""
        if self.enable_vectorize:
            return vectorize(self.function)(t)
        return self.function(t)

    @property
    def length(self) -> float:
        """Length of the curve."""
        self._ensure_lengths()
        return self._length

    @property
    def len_map(self) -> CurveLenMap:
        """Lookup between natural and length-proportional parameter."""
        self._ensure_lengths()
        return self._len_map

    def _ensure_lengths(self):
        """Compute the length and the length map if they are not up to date."""
        if self._len_map is None:
            self._length, self._len_map = self._compute_lengths()

    def _compute_lengths(self) -> tuple[float, CurveLenMap]:
        """Return the length and the length map. Subclasses override it."""
        return sampled_len_map(
            self._eval_natural, self.t_0, self.t_1, self.len_approx_N
        )

    def _end_t(self, s):
        """Natural parameter of a curve end (scalar s of 0 or 1), else None.

        The ends don't need the length map, so asking for them doesn't compute it.
        """
        if self._len_map is None and isinstance(s, (int, float)):
            if s == 0:
                return self.t_0
            if s == 1:
                return self.t_1
        return None

    def s2t(self, s):
        """Convert length-proportional parameter s to natural parameter t."""
        t_end = self._end_t(s)
        return self.len_map.s2t(s) if t_end is None else t_end

    def t2s(self, t):
        """Convert natural parameter t to length-proportional parameter s."""
        return self.len_map.t2s(t)

    def update_lengths(self):
        """Mark the length and the length map as outdated, after a change.

        Cheap: they are computed again when they are needed next.
        """
        self._len_map = None

    def reverse(self):
        """Reverse the curve in place."""
        self.t_0, self.t_1 = self.t_1, self.t_0
        if self._len_map is not None:
            self._len_map.reverse()

    def reversed(self):
        """Return a new curve that is the reverse of the current curve."""
        new_curve = copy.deepcopy(self)
        new_curve.reverse()
        return new_curve

    def derivative(self, t, direction=0, n=1, delta=DELTA):
        """
        Numerically approximate the curve gradient at t.

        Parameters
        ----------
        t: float
            curve parameter where the derivative is evaluated at.
        direction: int
            1: forward, -1: backward, 0: balanced derivative.
        n: int
            derivative order (n=2: second derivative, etc.)
            0 and negative value (integral) does not work.
        delta: float
            small value used for numeric differentiation.
            Hint: consider using larger deltas for higher order derivatives,
            it is easy to run into floating point issues even on double precision.
        """
        return numeric_derivative(self, t, direction, n, delta)

    def tangent(self, s, direction=0, step=1e-6):
        """Return the unit tangent vector at length-proportional parameter s.

        Normalized first derivative. If the derivative is not finite or zero, falls
        back to a short secant in s: forward or backward for direction = +-1,
        central for direction 0. If the secant is degenerate too, the result is NaN.

        Parameters
        ----------
        s : float or np.ndarray
            Length-proportional parameter(s), shape () or (N,).
        direction : int
            1: forward, -1: backward (one-sided, e.g. at a cusp or a chain corner),
            0: balanced.
        step : float
            Step in s for the secant fallback.

        Returns
        -------
        np.ndarray
            Shape (3,) for scalar s, (N, 3) for array s.
        """
        s_arr = np.asarray(s, dtype=float)
        out = np.stack(
            [
                self._tangent_scalar(float(s_i), direction, step)
                for s_i in s_arr.reshape(-1)
            ]
        )
        return out[0] if s_arr.ndim == 0 else out

    def _tangent_scalar(self, s, direction, step):
        with np.errstate(all="ignore"):
            tangent = np.asarray(self.derivative(s, direction), dtype=float).reshape(3)
            norm = np.linalg.norm(tangent)
            if not np.isfinite(norm) or norm == 0:
                if direction == 0:
                    tangent = self(s + step) - self(s - step)
                else:
                    tangent = (self(s + step * direction) - self(s)) * direction
                norm = np.linalg.norm(tangent)
            return tangent / norm

    def cut(self, t):
        """Cut the curve at t and return two new curves."""
        curve1 = copy.deepcopy(self)
        curve2 = copy.deepcopy(self)
        curve1.set_end_on(t)
        curve2.set_start_on(t)
        return curve1, curve2

    def copy(self):
        """Return a deep copy of the curve."""
        return copy.deepcopy(self)

    def set_start_and_end_on(self, s0, s1):
        """Set the start and end of the curve in length-proportional parameter s."""
        self.t_0, self.t_1 = self.s2t(s0), self.s2t(s1)
        self.update_lengths()

    def set_start_on(self, s0):
        """Set the start of the curve in length-proportional parameter s."""
        self.t_0 = self.s2t(s0)
        self.update_lengths()

    def set_end_on(self, s1):
        """Set the end of the curve in length-proportional parameter s."""
        self.t_1 = self.s2t(s1)
        self.update_lengths()

    def trimmed(self, s0=None, s1=None) -> "Curve":
        """Return a copy trimmed to [s0, s1]. The original is not modified.

        Parameters
        ----------
        s0, s1 : float or None
            Length-proportional parameters of the new start and end, on this curve.
            Outside [0, 1] the curve is extended. None leaves that end as it is.
        """
        new_curve = self.copy()
        if s0 is not None and s1 is not None:
            new_curve.set_start_and_end_on(s0, s1)
        elif s0 is not None:
            new_curve.set_start_on(s0)
        elif s1 is not None:
            new_curve.set_end_on(s1)
        return new_curve

    def transformed(self, transform: PointTransform) -> "Curve":
        """Return a transformed copy of the curve. The original is not modified.

        Subclasses that can represent the result exactly with their own type
        (LineCurve, ArcCurve, RationalBezier, CurveChain) override this. The default
        is a TransformedCurve holding a private copy of this curve.
        """
        return TransformedCurve(transform, self)

    def mirrored(self, plane_normal=RIGHT, center=ORIGIN) -> "Curve":
        """Return a copy mirrored across the plane through center with plane_normal."""
        return self.transformed(AffineTransform.mirror(plane_normal, center))

    def rotated(self, angle: float, axis=OUT, center=ORIGIN) -> "Curve":
        """Return a copy rotated by angle around axis through center."""
        return self.transformed(AffineTransform.rotation(angle, axis, center))

    @property
    def is_closed(self) -> bool:
        """Property to check if the curve starts and ends on the same point."""
        return bool(np.linalg.norm(self(0) - self(1)) < DELTA / 100)

    def get_segments(self):
        """Return the segments of the curve. For a simple curve, it's just itself."""
        return [self]


class AnalyticCurve(Curve):
    """A Curve with analytic derivatives and, where available, analytic arc length.

    With exact length (has_exact_length() is True) the length-proportional parameter
    s is exact: s = (F(t) - F(t_0)) / (F(t_1) - F(t_0)), where F is the arc length
    antiderivative of the natural parameter t. s -> t is solved to machine
    precision, and the sampled length map (len_map) is only the starting guess of
    that solver.

    Without it, the sampled length map of Curve is used as is, and only the
    derivatives are analytic.

    Subclasses implement natural_derivative(), and arc_length_at() unless
    has_exact_length() returns False. They can override natural_from_arc_length()
    with a dedicated inverse.
    """

    def __init__(self, *args, **kwargs):
        # F(t_0) and F(t_1) - F(t_0), set by _compute_lengths(). They belong to the
        # length map: call _ensure_lengths() before reading them
        self._f0 = 0.0
        self._df: float | None = None
        super().__init__(*args, **kwargs)

    def natural_derivative(self, t, n: int = 1) -> np.ndarray:
        """n-th derivative of the curve function in natural parameter t."""
        raise NotImplementedError

    def arc_length_at(self, t):
        """Arc length antiderivative F(t), increasing in t."""
        raise NotImplementedError

    def has_exact_length(self) -> bool:
        """Return True if arc_length_at() is available for the current parameters."""
        return True

    def speed(self, t):
        """``|dp/dt|`` at natural parameter(s) t."""
        return np.linalg.norm(self.natural_derivative(t, 1), axis=-1)

    def natural_from_arc_length(self, f, guess=None):
        """Natural parameter t where arc_length_at(t) == f.

        Newton's method (scipy.optimize.newton, vectorized) from guess, by default
        the sampled length map. F is increasing, so the iteration converges; at a
        cusp (zero speed) it slows down. Landing exactly on a cusp stops scipy with
        a zero derivative, typically with a roundoff-level residual, so scipy's own
        reporting is off and the residual is checked here instead.
        """
        self._ensure_lengths()
        df = self._df
        if df is None:
            raise ValueError(
                f"{type(self).__name__}: no exact arc length for these parameters."
            )
        f = np.asarray(f, dtype=float)
        if guess is None:
            guess = self.len_map.s2t((f - self._f0) / df)
        if f.ndim == 0:
            # scalar path of scipy's newton: less overhead per call
            t = float(guess)
            if abs(self.arc_length_at(t) - f) <= 4 * np.spacing(abs(float(f))):
                return t
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                t = newton(
                    lambda x: self.arc_length_at(x) - f,
                    t,
                    fprime=self.speed,
                    tol=1e-14,
                    maxiter=100,
                    disp=False,
                )
            target = f
        else:
            t = np.asarray(guess, dtype=float) * np.ones(f.shape)
            target = f
            # scipy's array newton stops every element when one hits a zero
            # derivative, so points already at their root (e.g. on a cusp) are left
            # out
            todo = np.abs(self.arc_length_at(t) - target) > 4 * np.spacing(
                np.abs(target)
            )
            if np.any(todo):
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    t[todo] = newton(
                        lambda x: self.arc_length_at(x) - target[todo],
                        t[todo],
                        fprime=self.speed,
                        # Above roundoff: if no element gets below it, the array
                        # version raises even with disp=False. The last step is
                        # quadratic, so the error is a lot smaller.
                        tol=1e-12,
                        maxiter=100,
                        disp=False,
                    )
        residual = np.max(np.abs(self.arc_length_at(t) - target))
        if residual > 1e-9 * max(abs(df), 1.0):
            warnings.warn(
                f"{type(self).__name__}: arc length inversion did not converge "
                f"(residual {residual:.1e}).",
                RuntimeWarning,
                stacklevel=2,
            )
        return t

    def _compute_lengths(self) -> tuple[float, CurveLenMap]:
        """Return the length and length map, exactly where arc length is known."""
        if not self.has_exact_length():
            self._df = None
            return super()._compute_lengths()
        self._f0 = float(self.arc_length_at(self.t_0))
        self._df = float(self.arc_length_at(self.t_1)) - self._f0
        t_range = np.linspace(self.t_0, self.t_1, self.len_approx_N)
        if self._df == 0:
            s_range = np.linspace(0, 1, self.len_approx_N)
        else:
            s_range = (self.arc_length_at(t_range) - self._f0) / self._df
        return abs(self._df), CurveLenMap(t=t_range, s=s_range)

    def s2t(self, s):
        """Convert length-proportional parameter s to natural parameter t."""
        t_end = self._end_t(s)
        if t_end is not None:
            return t_end
        self._ensure_lengths()
        if self._df is None:
            return super().s2t(s)
        if self._df == 0:
            return self.t_0 + np.asarray(s) * (self.t_1 - self.t_0)
        return self.natural_from_arc_length(
            self._f0 + np.asarray(s, dtype=float) * self._df,
            guess=self.len_map.s2t(s),
        )

    def t2s(self, t):
        """Convert natural parameter t to length-proportional parameter s."""
        self._ensure_lengths()
        if self._df is None:
            return super().t2s(t)
        if self._df == 0:
            return self.len_map.t2s(t)
        return (self.arc_length_at(t) - self._f0) / self._df

    def reverse(self):
        """Reverse the curve in place by swapping t_0 and t_1."""
        if self._df is None:
            super().reverse()
        else:
            self.t_0, self.t_1 = self.t_1, self.t_0
            self.update_lengths()

    def derivative(self, t, direction=0, n=1, delta=DELTA):
        """Return the derivative in the length-proportional parameter s.

        With exact length, orders 1 and 2 are analytic: dp/ds = L T and
        d2p/ds2 = L^2 kappa N, with L = F(t_1) - F(t_0). At a cusp (zero speed) the
        order 1 one-sided limits are used for direction = +-1.

        Without exact length, the curve follows the piecewise linear t(s) of the
        sampled map, and its derivative is p^(n)(t) (dt/ds)^n with the slope of the
        map segment (exact inside a segment; at a node the segment is picked by
        direction, both are averaged for direction 0).

        Other cases (higher orders, direction 0 at a cusp, degenerate curves) fall
        back to numeric differentiation.

        Parameters
        ----------
        t: float or np.ndarray
            Length-proportional parameter(s) s where the derivative is evaluated.
        direction: int
            1: forward, -1: backward, 0: balanced. Matters at cusps, at nodes of the
            sampled map and for the numeric fallback.
        n: int
            Derivative order.
        delta: float
            Step of the numeric fallback.
        """
        self._ensure_lengths()
        if self._df is None and self.length > 0 and n <= 2:
            slope = self.len_map.slope(t, direction)
            t_nat = self.s2t(t)
            return (
                self.natural_derivative(t_nat, n)
                * np.asarray(slope)[..., np.newaxis] ** n
            )
        length_factor = self._df
        if n > 2 or not length_factor:
            return numeric_derivative(self, t, direction, n, delta)
        t_nat = self.s2t(t)
        d1 = self.natural_derivative(t_nat, 1)
        speed = np.linalg.norm(d1, axis=-1, keepdims=True)
        mean_speed = abs(length_factor / (self.t_1 - self.t_0))
        at_cusp = (speed <= 1e-12 * mean_speed)[..., 0]
        with np.errstate(divide="ignore", invalid="ignore"):
            tangent = d1 / speed
            if n == 1:
                result = length_factor * tangent
            else:
                d2 = self.natural_derivative(t_nat, 2)
                d2_normal = d2 - np.sum(d2 * tangent, axis=-1, keepdims=True) * tangent
                result = length_factor**2 * d2_normal / speed**2
        if not np.any(at_cusp):
            return result
        # cusps, per element: one-sided tangent limits where possible, else numeric
        s_arr = np.asarray(t, dtype=float)
        result = np.array(result).reshape(s_arr.shape + (3,))
        cusp_s = s_arr[at_cusp]
        if n == 1 and direction != 0:
            # p'(t) ~ p''(t_c) (t - t_c): the tangent limit follows p''
            d2_cusp = self.natural_derivative(np.asarray(t_nat)[at_cusp], 2)
            d2_len = np.linalg.norm(d2_cusp, axis=-1, keepdims=True)
            if np.all(d2_len > 0):
                limit = np.sign(direction) * d2_cusp / d2_len
                result[at_cusp] = abs(length_factor) * limit
                return result
        result[at_cusp] = numeric_derivative(self, cusp_s, direction, n, delta)
        return result


class CurveChain(Curve):
    """A polyline-like chain of Curves that also behaves like a Curve.

    Parameters
    ----------
    *curves : Curve
        The member curves, in order.
    active : bool
        False marks the whole chain as degenerate.
    periodic : bool
        For closed chains (e.g. a gear boundary): evaluation and derivatives take s
        modulo 1 outside [0, 1], so the chain repeats instead of extrapolating its
        first and last member. Trimming is not affected.
    """

    def __init__(self, *curves: "Curve", active=True, periodic=False, **kwargs):
        self.curves: list[Curve] = [*curves]
        self._active = active
        self.periodic = periodic
        self.label: str = ""
        # super().__init__() is actually not needed.
        # the internal data of a curve relates to handling its function(),
        #   a curvechain has no function() of its own
        # all handling (lengths, etc.) is deferred to the contained curves,
        #   curvechain handles navigating the chain

    @property
    def active(self):
        """True if the chain's own _active flag is set and any member is active."""
        return self._active and any([curve.active for curve in self.curves])

    @active.setter
    def active(self, value):
        self._active = value

    @property
    def active_list(self):
        """List of active statuses of the curves in the chain."""
        return [curve.active for curve in self.curves]

    def update_lengths(self):
        """Mark the lengths of the active member curves as outdated.

        Only needed after changing a member's shape, not after adding or removing
        members.
        """
        for curve in self.curves:
            if curve.active:
                curve.update_lengths()

    @property
    def num_curves(self):
        """Number of curves in the chain, active or not."""
        return len(self.curves)

    @property
    def length_array(self):
        """Return the lengths of each curve in the chain in an array."""
        return np.array([curve.length if curve.active else 0 for curve in self.curves])

    @property
    def length(self):
        """Total length of the active curves."""
        return np.sum(self.length_array)

    # these might still show up some time
    # needed to override these from inherited functions, but not needed for CurveChain
    def s2t(self, s):
        """Identity: a chain has no natural parameter of its own."""
        return s

    def t2s(self, t):
        """Identity: a chain has no natural parameter of its own."""
        return t

    @property
    def idx_active_min(self):
        """Find the first active curve in the chain."""
        try:
            return [curve.active for curve in self.curves].index(True)
        # normally not called if the entire curve is inactive, but just in case
        except ValueError:
            return len(self.curves)

    @property
    def idx_active_max(self):
        """Find the last active curve in the chain."""
        try:
            return (
                len(self.curves)
                - [curve.active for curve in reversed(self.curves)].index(True)
                - 1
            )
        # normally not called if the entire curve is inactive, but just in case
        except ValueError:
            return -1

    def del_inactive_curves(self):
        """Remove inactive curves from the chain."""
        self.curves = [curve for curve in self.curves if curve.active]

    def get_s_index(self, s):
        """Find which curve index s belongs to and how far along it is in the curve.

        Vectorized: s outside [0, 1] goes to the first / last active curve
        (extrapolation), a zero-length curve gets the local parameter 0.5.

        Parameters
        ----------
        s : float or np.ndarray
            Length-proportional parameter(s) of the chain.

        Returns
        -------
        tuple : (int, float) or (np.ndarray, np.ndarray)
            Index of the curve in the chain and the length-proportional parameter of
            the indexed curve, scalars for scalar s.
        """
        s_arr = np.asarray(s, dtype=float)
        idx, s_idx = self._s_index_array(s_arr)
        if s_arr.ndim == 0:
            return int(idx), float(s_idx)
        return idx, s_idx

    def _s_index_array(self, s_arr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Array form of get_s_index(): always returns arrays shaped like s_arr."""
        length_portions = self.get_length_portions()
        idx = np.searchsorted(length_portions, s_arr)
        idx = np.minimum(idx, self.idx_active_max + 1)
        idx = np.maximum(idx, self.idx_active_min + 1)

        width = length_portions[idx] - length_portions[idx - 1]
        with np.errstate(divide="ignore", invalid="ignore"):
            s_idx = np.where(
                width != 0, (s_arr - length_portions[idx - 1]) / width, 0.5
            )
        return idx - 1, s_idx

    def _eval_members(self, s, member_func):
        """Evaluate member_func(curve, s_local) for each s on the curve it falls on.

        Vectorized over s: the points are grouped by member curve, each member is
        called once with its group. Returns (3,) for scalar s, (N, 3) otherwise.
        """
        s_arr = np.asarray(s, dtype=float)
        if self.periodic:
            s_arr = np.where((s_arr < 0) | (s_arr > 1), s_arr - np.floor(s_arr), s_arr)
        idx, s_local = self._s_index_array(s_arr)
        if s_arr.ndim == 0:
            return member_func(self.curves[int(idx)], float(s_local))
        out = np.empty(idx.shape + (3,))
        for k in np.unique(idx):
            mask = idx == k
            out[mask] = member_func(self.curves[k], s_local[mask])
        return out

    def get_s_for_index(self, idx):
        """Return the start and end s of the curve at index idx in the chain."""
        length_portions = self.get_length_portions()
        return length_portions[idx], length_portions[idx + 1]

    def get_length_portions(self):
        """Return the s values of the member curve start and end points."""
        length_sum = np.cumsum(self.length_array)
        return np.concatenate([[0], length_sum / length_sum[-1:]])

    def curve_list_eval(self, s):
        """Return the point(s) corresponding to length-proportional parameter s."""
        # the ends don't depend on the lengths, so they are not computed for them
        if isinstance(s, (int, float)) and s in (0, 1) and self.active:
            k = self.idx_active_min if s == 0 else self.idx_active_max
            return self.curves[k](s)
        return self._eval_members(s, lambda curve, s_local: curve(s_local))

    def __call__(self, p):
        """Evaluate the chain at length-proportional parameter(s) p."""
        # the functions belong to the members, a chain only navigates them
        return self.curve_list_eval(p)

    def get_segments(self) -> list[Curve]:
        """Return the list of curves in the chain, flattening nested chains."""
        curve_list = []
        for curve in self.curves:
            if isinstance(curve, CurveChain):
                curve_list.extend(curve.get_segments())
            else:
                curve_list.append(curve)
        return curve_list

    def __len__(self):
        return len(self.curves)

    def __getitem__(self, index):
        return self.curves[index]

    def __setitem__(self, index, value):
        self.curves[index] = value

    def __delitem__(self, index):
        del self.curves[index]

    def __iter__(self):
        return iter(self.curves)

    def append(self, value):
        """Append a curve to the end of the chain."""
        self.curves.append(value)

    def extend(self, iterable):
        """Append the curves of iterable to the end of the chain."""
        self.curves = [*self.curves, *iterable]

    def insert(self, index, value):
        """Insert a curve before index."""
        self.curves.insert(index, value)

    def pop(self, index=-1):
        """Remove and return the curve at index (default last)."""
        return self.curves.pop(index)

    def clear(self):
        """Remove all curves from the chain."""
        self.curves.clear()

    def reverse(self):
        """Reverse the chain in place: member order and each member."""
        self.curves.reverse()
        for curve in self.curves:
            curve.reverse()

    def _trim(self, s0=None, s1=None, preserve_inactive_curves=False):
        """Trim the chain to [s0, s1] in length-proportional parameter s.

        Both locations are resolved on the untrimmed chain, before anything is
        changed. None leaves that end as it is.
        """
        idx0, s0_local = (None, None) if s0 is None else self.get_s_index(s0)
        idx1, s1_local = (None, None) if s1 is None else self.get_s_index(s1)

        if idx0 is not None and idx0 == idx1:
            self.curves[idx0].set_start_and_end_on(s0_local, s1_local)
        else:
            if idx0 is not None:
                self.curves[idx0].set_start_on(s0_local)
            if idx1 is not None:
                self.curves[idx1].set_end_on(s1_local)

        lo = 0 if idx0 is None else idx0
        hi = len(self.curves) - 1 if idx1 is None else idx1
        if preserve_inactive_curves:
            for k, curve in enumerate(self.curves):
                if k < lo or k > hi:
                    curve.active = False
        else:
            self.curves = self.curves[lo : hi + 1]

    def set_start_and_end_on(self, s0, s1, preserve_inactive_curves=False):
        """Set the start and end of the chain in length-proportional parameter s.

        Parameters
        ----------
        s0 : float
            Start of the chain in length-proportional parameter s.
        s1 : float
            End of the chain in length-proportional parameter s. Both s0 and s1 are
            understood on the chain before trimming.
        preserve_inactive_curves : bool
            If True, curves that are not part of the range will remain in the curves
            array of the chain, with active=False status.
            If False, curves outside of the range get removed.
        """
        self._trim(s0, s1, preserve_inactive_curves)

    def set_start_on(self, s0, preserve_inactive_curves=False):
        """Set the start of the chain in length-proportional parameter s.

        Parameters
        ----------
        s0 : float
            Start of the chain in length-proportional parameter s.
        preserve_inactive_curves : bool
            If True, curves that are not part of the range will remain in the curves
            array of the chain, with active=False status.
            If False, curves outside of the range get removed.
        """
        self._trim(s0=s0, preserve_inactive_curves=preserve_inactive_curves)

    def set_end_on(self, s1, preserve_inactive_curves=False):
        """Set the end of the chain in length-proportional parameter s.

        Parameters
        ----------
        s1 : float
            End of the chain in length-proportional parameter s.
        preserve_inactive_curves : bool
            If True, curves that are not part of the range will remain in the curves
            array of the chain, with active=False status.
            If False, curves outside of the range get removed.
        """
        self._trim(s1=s1, preserve_inactive_curves=preserve_inactive_curves)

    def cut(self, t, preserve_inactive_curves=False):
        """Cut the chain at t and return two new chains."""
        curve1 = copy.deepcopy(self)
        curve2 = copy.deepcopy(self)
        curve1.set_end_on(t, preserve_inactive_curves)
        curve2.set_start_on(t, preserve_inactive_curves)
        return curve1, curve2

    def transformed(self, transform: PointTransform) -> Curve:
        """Return a transformed copy of the chain.

        For affine transforms each member is transformed on its own (keeping exact
        types where possible) and the chain keeps its class, label and active state.
        Other transforms give a TransformedCurve around a copy of the chain.
        """
        affine = AffineTransform.coerce(transform)
        if affine is None:
            return TransformedCurve(transform, self)
        new_chain = copy.copy(self)
        new_chain.curves = [curve.transformed(affine) for curve in self.curves]
        return new_chain

    @property
    def continuity_list(self):
        """List of booleans, True where a curve continues into the next one.

        The last value shows if the chain is closed (continuity between the last and
        first curve). Inactive curves count as continuous.
        """
        out_list = []
        for k in range(self.num_curves):
            diff = np.linalg.norm(
                self.curves[k](1) - self.curves[(k + 1) % self.num_curves](0)
            )
            out_list.append(
                diff < DELTA / 100
                or not self.curves[k].active
                or not self.curves[(k + 1) % self.num_curves].active
            )
        return out_list

    @property
    def is_continuous(self):
        """True if every curve continues into the next one (closure not required)."""
        return all(self.continuity_list[:-1])

    @property
    def is_closed(self) -> bool:
        """True if the chain is continuous and ends where it starts."""
        return super().is_closed and self.is_continuous

    def derivative(
        self, t, direction=0, n=1, delta=DELTA, sharp_edge_discontinuity=True
    ):
        """
        Numerically approximate the curve gradient at t.

        Parameters
        ----------
        t: float
            curve parameter where the derivative is evaluated at.
        direction: int
            1: forward, -1: backward, 0: balanced derivative.
        n: int
            derivative order (n=2: second derivative, etc.)
            0 and negative value (integral) does not work.
        delta: float
            small value used for numeric differentiation.
            Hint: consider using larger deltas for higher order derivatives,
            it is easy to run into floating point issues even on double precision.
        sharp_edge_discontinuity: bool
            If True, sharp edges between curve elements will produce discontinuous
            derivatives. If False, the derivative will have small ramp due to numeric
            approximation of derivative.
        """
        if sharp_edge_discontinuity:

            def member_derivative(curve, s_local):
                scale = self.length / curve.length
                return (
                    curve.derivative(
                        s_local, direction=direction, n=n, delta=delta * scale
                    )
                    * scale**n
                )

            return self._eval_members(t, member_derivative)
        else:
            return numeric_derivative(self, t, direction, n, delta)


class TransformedCurve(Curve):
    """A transformed copy of a Curve.

    For curve types without an exact transform of their own (e.g. involute,
    octoid). Prefer `curve.transformed(T)`, which returns an exact type where one
    exists.

    The target curve is deep-copied on construction: later changes to the original
    do not reach the transformed curve. Trimming and reversing the transformed curve
    are applied to its private copy, so the target always describes exactly the
    visible part, in the visible direction.

    For similarity transforms (rotation, reflection, uniform scale, translation, which
    covers everything the gear code uses) the length-proportional parameter is
    unchanged by the transform, so s is passed straight to the target and the
    target's own (possibly exact) parametrization is kept. Other callables get a
    sampled length map on top.

    Attributes
    ----------
    target_curve : Curve
        Private copy of the transformed curve.
    transform : AffineTransform or callable
        The point transform. GearTransform-like objects are converted to (and frozen
        as) AffineTransform.
    """

    def __init__(self, transform: PointTransform, curve: Curve, active=True):
        affine = AffineTransform.coerce(transform)
        label = curve.label  # the wrapper's own label, not its target's
        # nested wrappers with affine transforms collapse into one
        if (
            affine is not None
            and isinstance(curve, TransformedCurve)
            and isinstance(curve.transform, AffineTransform)
        ):
            affine = affine @ curve.transform
            active = active and curve._active
            curve = curve.target_curve
        self.target_curve: Curve = copy.deepcopy(curve)
        self.transform: PointTransform = affine if affine is not None else transform
        self._active = active
        self.label: str = label
        self.len_approx_N = getattr(curve, "len_approx_N", 21)
        self._update_own_map()

    @property
    def is_similarity(self) -> bool:
        """True if the transform is an affine similarity (s is kept unchanged)."""
        return (
            isinstance(self.transform, AffineTransform) and self.transform.is_similarity
        )

    @property
    def active(self):
        """True if both this wrapper and the target curve are active."""
        return self._active and self.target_curve.active

    @active.setter
    def active(self, value):
        self._active = value

    def _eval_target(self, t):
        return self.transform(self.target_curve(t))

    def _update_own_map(self):
        """Mark the own length map as outdated."""
        self._own_map: CurveLenMap | None = None
        self._own_map_valid = False
        self._generic_length = 0.0

    def _own_len_map(self) -> CurveLenMap | None:
        """Return the map between own s and the target's s, None if they are equal."""
        if not self._own_map_valid:
            if not self.is_similarity and self.target_curve.active:
                self._generic_length, self._own_map = sampled_len_map(
                    self._eval_target, 0.0, 1.0, self.len_approx_N
                )
            self._own_map_valid = True
        return self._own_map

    @property
    def length(self):
        """Length of the transformed curve."""
        if not self.target_curve.active:
            return 0
        own_map = self._own_len_map()
        if own_map is None and isinstance(self.transform, AffineTransform):
            return self.transform.scale * self.target_curve.length
        return self._generic_length

    def s2t(self, s):
        """Own s to the target's s. Identity for similarity transforms."""
        own_map = self._own_len_map()
        return s if own_map is None else own_map.s2t(s)

    def t2s(self, t):
        """Target's s to own s. Identity for similarity transforms."""
        own_map = self._own_len_map()
        return t if own_map is None else own_map.t2s(t)

    def __call__(self, s):
        """Evaluate the transformed curve at length-proportional parameter(s) s."""
        return self._eval_target(self.s2t(s))

    def update_lengths(self):
        """Mark the target's lengths and the own length map as outdated."""
        if self.target_curve.active:
            self.target_curve.update_lengths()
        self._update_own_map()

    def reverse(self):
        """Reverse the curve in place (reverses the private target copy)."""
        self.target_curve.reverse()
        self._update_own_map()

    def set_start_and_end_on(self, s0, s1):
        """Set the start and end of the curve in length-proportional parameter s."""
        self.target_curve.set_start_and_end_on(self.s2t(s0), self.s2t(s1))
        self._update_own_map()

    def set_start_on(self, s0):
        """Set the start of the curve in length-proportional parameter s."""
        self.target_curve.set_start_on(self.s2t(s0))
        self._update_own_map()

    def set_end_on(self, s1):
        """Set the end of the curve in length-proportional parameter s."""
        self.target_curve.set_end_on(self.s2t(s1))
        self._update_own_map()

    def derivative(self, t, direction=0, n=1, delta=DELTA):
        """Return the derivative in the length-proportional parameter s.

        For similarity transforms it is the target's derivative mapped by the
        linear part (exact for any order); otherwise numeric.
        """
        own_map = self._own_len_map()
        if own_map is None and isinstance(self.transform, AffineTransform):
            return self.transform.map_vector(
                self.target_curve.derivative(t, direction=direction, n=n, delta=delta)
            )
        return numeric_derivative(self, t, direction, n, delta)

    def transformed(self, transform: PointTransform) -> Curve:
        """Compose with another transform.

        For affine transforms this is delegated to the target, so the result can be
        an exact type (e.g. an ArcCurve).
        """
        affine = AffineTransform.coerce(transform)
        if affine is not None and isinstance(self.transform, AffineTransform):
            result = self.target_curve.transformed(affine @ self.transform)
            if not self._active:
                result.active = False
            result.label = self.label
            return result
        return TransformedCurve(transform, self)


class MirroredCurve(TransformedCurve):
    """A copy of a Curve mirrored across a plane. See TransformedCurve."""

    def __init__(self, curve: Curve, plane_normal=RIGHT, center=ORIGIN):
        self.plane_normal = normalize_vector(plane_normal)
        self.center = np.array(center, dtype=float)
        super().__init__(AffineTransform.mirror(self.plane_normal, self.center), curve)


class RotatedCurve(TransformedCurve):
    """A copy of a Curve rotated around an axis. See TransformedCurve."""

    def __init__(self, curve: Curve, angle=0.0, axis=OUT, center=ORIGIN):
        self.axis = normalize_vector(axis)
        self.angle = angle
        self.center = np.array(center, dtype=float)
        super().__init__(
            AffineTransform.rotation(self.angle, self.axis, self.center), curve
        )
