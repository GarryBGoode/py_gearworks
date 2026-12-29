"""Loft of rational Bezier surfaces through rows of control points."""

import logging
from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

from py_gearworks.fit_defs import DEFAULT_SURFACE_FIT, SurfaceFitOptions
from py_gearworks.functions import bezier_diff_p


def _bezier_rows_lstsq(target: np.ndarray, u: np.ndarray, n_points: int):
    """Bezier control rows through data rows at parameters u, end rows pinned.

    Returns (control rows (n_points, k), residual (n_rows, k)).
    """
    basis = bezier_diff_p(u, n_points)
    rhs = target - basis[:, [0]] * target[0] - basis[:, [-1]] * target[-1]
    inner = np.linalg.lstsq(basis[1:-1, 1:-1], rhs[1:-1], rcond=None)[0]
    rows = np.vstack([target[0], inner, target[-1]])
    return rows, basis @ rows - target


def fit_bezier_rows(
    target: np.ndarray,
    u: np.ndarray,
    n_points: int,
    options: SurfaceFitOptions | None = None,
):
    """Fit one Bezier curve per column of data through rows of samples.

    All columns share the sample parameters: this is the loft of the side surfaces. End
    rows are interpolated. For given parameters the inner control rows are a
    linear least squares solution with the same basis for every column. With
    ``options.free_parameters`` the inner sample parameters are solved by
    ``scipy.optimize.least_squares`` on the residual of that solution (variable
    projection): a few unknowns, however many columns. Each may move by
    ``options.max_shift`` of the gap to its neighbours.

    Parameters
    ----------
    target : np.ndarray
        Shape (n_rows, k): rows of samples, e.g. the homogeneous control points of
        the profile slices, flattened per slice.
    u : np.ndarray
        Shape (n_rows,), increasing, u[0] = 0, u[-1] = 1: sample positions, the
        initial (or fixed) parameters.
    n_points : int
        Number of control rows.
    options : fit_defs.SurfaceFitOptions, optional

    Returns
    -------
    tuple
        (scipy OptimizeResult or None, control rows (n_points, k), parameters
        (n_rows,)). The result is None when nothing was solved iteratively.
    """
    options = DEFAULT_SURFACE_FIT if options is None else options
    u = np.asarray(u, dtype=float)
    if n_points <= 2 or len(u) <= 2:
        return None, target[[0, -1]].copy(), u
    if not options.free_parameters:
        rows, _ = _bezier_rows_lstsq(target, u, n_points)
        return None, rows, u

    def full(t_inner):
        return np.concatenate([[0.0], t_inner, [1.0]])

    def residual(t_inner):
        return _bezier_rows_lstsq(target, full(t_inner), n_points)[1][1:-1].ravel()

    gaps = np.diff(u)
    lower = u[1:-1] - options.max_shift * gaps[:-1]
    upper = u[1:-1] + options.max_shift * gaps[1:]
    sol = least_squares(
        residual,
        u[1:-1],
        bounds=(lower, upper),
        method="trf",
        xtol=options.xtol,
        ftol=options.ftol,
        gtol=options.gtol,
        max_nfev=options.max_nfev,
    )
    if np.any(sol.x - lower < 1e-3 * gaps[:-1]) or np.any(
        upper - sol.x < 1e-3 * gaps[1:]
    ):
        logging.warning(
            "Surface fit: a slice moved as far as allowed (max_shift %s). The profile "
            "slices probably don't fit together, or n_points_vert is too low.",
            options.max_shift,
        )
    t = full(sol.x)
    rows, _ = _bezier_rows_lstsq(target, t, n_points)
    logging.debug(
        "Surface row fit: n_points %s, nfev %s, status %s",
        n_points,
        sol.nfev,
        sol.status,
    )
    return sol, rows, t


@dataclass
class RationalBezierSurfaceData:
    """Strip of rational Bezier patches next to each other, with the same rows.

    Attributes
    ----------
    points : np.ndarray
        Shape (n_rows, n_cols, 3), control points. Rows are along the width, columns
        along the profile.
    weights : np.ndarray
        Shape (n_rows, n_cols).
    segment_breaks : np.ndarray
        Columns where a patch ends and the next one starts, first and last included.
        Neighbours share that column.
    n_points_vert : int
        Number of rows.
    """

    points: np.ndarray
    weights: np.ndarray
    segment_breaks: np.ndarray
    n_points_vert: int = 4

    def get_patches(self) -> Iterator[dict[str, np.ndarray]]:
        """Yield the "points" and "weights" of each patch."""
        for u0, u1 in zip(
            self.segment_breaks[:-1], self.segment_breaks[1:], strict=True
        ):
            yield {
                "points": self.points[:, u0 : u1 + 1, :],
                "weights": self.weights[:, u0 : u1 + 1],
            }
