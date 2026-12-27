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

import py_gearworks.core as pgw
import numpy as np
import py_gearworks.curves as crv
from scipy.optimize import least_squares
from py_gearworks.defs import *
from py_gearworks.functions import *
from py_gearworks.fit_defs import (
    DEFAULT_SURFACE_FIT,
    CurveFitOptions,
    SurfaceFitOptions,
    recommend_n_points,
    recommend_n_points_vert,
)
import dataclasses
from typing import Union, List
import time
import logging


class GearToSplines:
    """A class to manage the conversion of gear profile curves into rational Bezier surfaces.

    Parameters
    ----------
    gear : pgw.Gear
        The gear object to build.
    n_points_hz : int, optional
        Number of control points used for each fitted segment of the 2D gear profile
        (segments that are not a line or an arc under 180 degrees; those use exact
        rational bezier representation with 2 and 3 points). The default (None)
        picks the number per segment with ``fit_defs.recommend_n_points``, the
        largest over all z levels, so that every level of a segment has the same
        number of points (needed for the surface fit).
    n_points_vert : int, optional
        Number of control rows of the side surfaces along the height, per z
        segment. The default (None) picks it with
        ``fit_defs.recommend_n_points_vert`` from the flank angle offsets (twist,
        crowning, bevel scaling).
    oversampling_ratio : float, optional
        Number of profile slices per inner control row:
        ``ceil((n_points_vert - 2) * oversampling_ratio) + 2`` slices per z segment
        (2 for n_points_vert = 2). The profile curve fit has its own sampling,
        ``fit_defs.CurveFitOptions``. Default: ``fit_defs.SurfaceFitOptions``.
        Example: for 3 rows and a ratio of 3, the unknown row is the middle one,
        fitted through the 2 end slices + 3 in between, 5 slices in total.
    surface_options : fit_defs.SurfaceFitOptions, optional
        Slice placement and solver settings of the surface fit.
    """

    def __init__(
        self,
        gear: pgw.Gear,
        n_points_hz=None,
        n_points_vert=None,
        oversampling_ratio=None,
        surface_options: SurfaceFitOptions = None,
    ):
        self.gear = gear
        self.z_vals = gear.z_vals
        self.n_points_hz = n_points_hz
        options = DEFAULT_SURFACE_FIT if surface_options is None else surface_options
        if oversampling_ratio is not None:
            options = dataclasses.replace(
                options, oversampling_ratio=oversampling_ratio
            )
        self.surface_options = options
        self.oversamp_ratio = options.oversampling_ratio
        start = time.time()
        if n_points_vert is None:
            n_points_vert = recommend_n_points_vert(gear, options=options)
            logging.info(
                f"n_points_vert {n_points_vert} chosen in "
                f"{time.time() - start:.5f} seconds"
            )
        self.n_points_vert = n_points_vert
        self.n_z_tweens = options.n_slices(n_points_vert)
        # slice positions in [0, 1] along each z segment, and their z values
        self.slice_u = options.slice_nodes(self.n_z_tweens)
        self.z_levels = [
            self.z_vals[ii] + self.slice_u * (self.z_vals[ii + 1] - self.z_vals[ii])
            for ii in range(len(self.z_vals) - 1)
        ]
        start = time.time()
        self.gear_stacks: List[pgw.GearRefProfile] = self.generate_gear_stacks()
        logging.info(f"Gears generated in {time.time() - start:.5f} seconds")
        self.gear_generator_ref = self.gear_stacks[0][0]
        self.tooth_n_points = self.recommend_tooth_n_points()
        start = time.time()
        self.spline_profile_stacks = self.generate_splines()
        logging.info(f"Splines generated in {time.time() - start:.5f} seconds")
        start = time.time()
        self.side_surf_data = self.generate_surface_points_sides()
        logging.info(f"Surfaces generated in {time.time() - start:.5f} seconds")

    def generate_splines(self):
        spline_profile_stacks = []
        for gear_stack_loc in self.gear_stacks:
            spline_stack = []
            for k in range(len(gear_stack_loc)):
                gearprofile = gear_stack_loc[k]

                spline_profile = gearprofile_to_spline(
                    gearprofile,
                    n_points=self.tooth_n_points,
                )

                spline_stack.append(spline_profile)
            spline_profile_stacks.append(spline_stack)
        return spline_profile_stacks

    def recommend_tooth_n_points(self) -> Union[int, List[int]]:
        """Number of control points per active tooth curve segment.

        An explicit ``n_points_hz`` is used for every segment. Otherwise each
        segment gets the largest ``fit_defs.recommend_n_points`` over all profiles
        of all z stacks: the surface fit stacks the control points of the levels,
        so a segment needs the same number of points on every level."""
        if self.n_points_hz is not None:
            return self.n_points_hz
        n_points = None
        for stack in self.gear_stacks:
            for profile in stack:
                level = [
                    recommend_n_points(curve)
                    for curve in profile.tooth_curve.get_segments()
                    if curve.active
                ]
                if n_points is None:
                    n_points = level
                elif len(level) != len(n_points):
                    raise RuntimeError(
                        "Active tooth curve count changes along the gear height "
                        f"({len(n_points)} vs {len(level)}), the side surfaces "
                        "can't be fitted."
                    )
                else:
                    n_points = [max(a, b) for a, b in zip(n_points, level, strict=True)]
        return n_points

    def generate_gear_stacks(self) -> List[List[pgw.GearRefProfileExtended]]:
        gear_stacks = []
        for z_tweens in self.z_levels:
            # more slices than control rows, the rows are fitted through them;
            # the end slices are the end rows
            gear_stack_loc = [
                pgw.GearRefProfileExtended.from_refprofile(
                    self.gear.curve_gen_at_z(z), self.gear.shape_recipe(z).cone
                )
                for z in z_tweens
            ]
            gear_stacks.append(gear_stack_loc)
        return gear_stacks

    def generate_surface_points_sides(self):
        surface_data = []
        for ii in range(len(self.z_vals) - 1):
            spline_profile_stack = self.spline_profile_stacks[ii]
            stack = []
            for k in range(len(spline_profile_stack)):
                chain = crv.RationalBezierChain(
                    *[
                        curve
                        for curve in spline_profile_stack[k]
                        .profile_closed.copy()
                        .get_segments()
                        if curve.active
                    ]
                )
                stack.append(chain)

            # axis 0: vertical, axis 1: horizontal, axis 2: x-y-z-w
            points_asd = np.stack([chain.points for chain in stack], axis=0)
            weights_asd = np.stack([chain.weights for chain in stack], axis=0)
            if self.n_z_tweens == 2:
                # 2 slices: the end rows are the surface, nothing to fit
                points_out, weights_out = points_asd, weights_asd
            else:
                # homogeneous coordinates (w * P, w): what the rational patch blends
                homogeneous = np.concatenate(
                    [points_asd * weights_asd[..., None], weights_asd[..., None]],
                    axis=2,
                )
                n_slices, n_cols, _ = homogeneous.shape
                _, rows, _ = fit_bezier_rows(
                    homogeneous.reshape(n_slices, -1),
                    self.slice_u,
                    self.n_points_vert,
                    self.surface_options,
                )
                rows = rows.reshape(self.n_points_vert, n_cols, 4)
                weights_out = rows[..., 3]
                if np.any(weights_out <= 0):
                    raise RuntimeError(
                        "Side surface fit produced non-positive weights "
                        f"(min {weights_out.min():.3g}), n_points_vert "
                        f"{self.n_points_vert} is probably too low for this gear."
                    )
                points_out = rows[..., :3] / weights_out[..., None]
            surface_data.append(
                RationalBezierSurfaceData(
                    points=points_out,
                    weights=weights_out,
                    segment_breaks=stack[0].segment_breaks[:],
                )
            )

        return surface_data


def _bezier_rows_lstsq(target: np.ndarray, u: np.ndarray, n_points: int):
    """Bezier control rows through data rows at parameters u, end rows pinned.

    Returns (control rows (n_points, k), residual (n_rows, k))."""
    basis = bezier_diff_p(u, n_points)
    rhs = target - basis[:, [0]] * target[0] - basis[:, [-1]] * target[-1]
    inner = np.linalg.lstsq(basis[1:-1, 1:-1], rhs[1:-1], rcond=None)[0]
    rows = np.vstack([target[0], inner, target[-1]])
    return rows, basis @ rows - target


def fit_bezier_rows(
    target: np.ndarray,
    u: np.ndarray,
    n_points: int,
    options: SurfaceFitOptions = None,
):
    """Fit one Bezier curve per column of data through rows of samples, all columns
    sharing the sample parameters (the loft of the side surfaces).

    End rows are interpolated. For given parameters the inner control rows are a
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
            "Surface fit: a slice moved as far as allowed (max_shift "
            f"{options.max_shift}). The profile slices probably don't fit together, "
            "or n_points_vert is too low."
        )
    t = full(sol.x)
    rows, _ = _bezier_rows_lstsq(target, t, n_points)
    logging.debug(
        f"Surface row fit: n_points {n_points}, nfev {sol.nfev}, status {sol.status}"
    )
    return sol, rows, t


@dataclasses.dataclass
class RationalBezierSurfaceData:
    """
    Dataclass for storing surface data of b-spline strips.
    """

    points: np.ndarray
    weights: np.ndarray
    segment_breaks: np.ndarray
    n_points_vert: int = 4

    def get_patches(self):
        for ui in range(len(self.segment_breaks) - 1):
            u0 = self.segment_breaks[ui]
            u1 = self.segment_breaks[ui + 1]
            points = self.points[:, u0 : u1 + 1, :]
            weights = self.weights[:, u0 : u1 + 1]
            yield {"points": points, "weights": weights}


def gearprofile_to_spline(
    gearprofile: pgw.GearRefProfile,
    n_points: Union[int, List[int], None] = None,
    curve_options: CurveFitOptions = None,
    pad_inactive: bool = False,
):
    """Convert a gear profile to rational Bezier curves.

    Parameters
    ----------
    gearprofile : GearRefProfile
    n_points : int or list of int, optional
        Control points of the fitted tooth curve segments: one number for all, or
        one per converted tooth curve (the active ones, or all with pad_inactive).
        None: ``fit_defs.recommend_n_points`` per curve.
    curve_options : fit_defs.CurveFitOptions, optional
        Settings of the curve fit (``curves.fit_ratbezier_curve``). Default:
        ``fit_defs.DEFAULT_CURVE_FIT``.
    pad_inactive : bool
        Convert inactive curves too.
    """
    tooth_curves = [
        curve
        for curve in gearprofile.tooth_curve.get_segments()
        if curve.active or pad_inactive
    ]
    if n_points is None or np.ndim(n_points) == 0:
        n_points = [n_points] * len(tooth_curves)
    if len(n_points) != len(tooth_curves):
        raise ValueError(
            f"Got {len(n_points)} point counts for {len(tooth_curves)} tooth curves."
        )
    tooth_spline = crv.RationalBezierChain(
        *[
            crv.convert_curve_ratbezier(curve, n_points=n, options=curve_options)
            for curve, n in zip(tooth_curves, n_points, strict=True)
        ]
    )

    tooth_mirror_spline = tooth_spline.copy()
    tooth_mirror_spline.points = tooth_mirror_spline.points * np.array([1, -1, 1])
    tooth_mirror_spline.reverse()

    if isinstance(gearprofile, pgw.GearRefProfileExtended):
        Spline_profile = pgw.GearRefProfileExtended(
            ra_curve=crv.convert_curve_ratbezier(
                gearprofile.ra_curve, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            rd_curve=crv.convert_curve_ratbezier(
                gearprofile.rd_curve, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            ro_curve=crv.convert_curve_ratbezier(
                gearprofile.ro_curve, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            tooth_curve=tooth_spline.transformed(gearprofile.transform),
            tooth_curve_mirror=tooth_mirror_spline.transformed(gearprofile.transform),
            pitch_angle=gearprofile.pitch_angle,
            # unity transform since the transform is directly applied to the curves
            transform=pgw.GearTransform(),
            ro_connector_0=crv.convert_curve_ratbezier(
                gearprofile.ro_connector_0, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            ro_connector_1=crv.convert_curve_ratbezier(
                gearprofile.ro_connector_1, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            ro_connector_2=crv.convert_curve_ratbezier(
                gearprofile.ro_connector_2, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            rd_connector=crv.convert_curve_ratbezier(
                gearprofile.rd_connector, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            ra_connector=crv.convert_curve_ratbezier(
                gearprofile.ra_connector, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            ro_curve_tooth=crv.convert_curve_ratbezier(
                gearprofile.ro_curve_tooth, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            ro_curve_dedendum=crv.convert_curve_ratbezier(
                gearprofile.ro_curve_dedendum, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            tooth_centerline=crv.convert_curve_ratbezier(
                gearprofile.tooth_centerline, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
        )
    elif isinstance(gearprofile, pgw.GearRefProfile):
        Spline_profile = pgw.GearRefProfile(
            ra_curve=crv.convert_curve_ratbezier(
                gearprofile.ra_curve, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            rd_curve=crv.convert_curve_ratbezier(
                gearprofile.rd_curve, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            ro_curve=crv.convert_curve_ratbezier(
                gearprofile.ro_curve, skip_inactive=not pad_inactive
            ).transformed(gearprofile.transform),
            tooth_curve=tooth_spline.transformed(gearprofile.transform),
            tooth_curve_mirror=tooth_mirror_spline.transformed(gearprofile.transform),
            pitch_angle=gearprofile.pitch_angle,
            # unity transform since the transform is directly applied to the curves
            transform=pgw.GearTransform(),
        )

    return Spline_profile
