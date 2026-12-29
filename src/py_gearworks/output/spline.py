"""Rational Bezier data of an engine Gear, kernel-neutral.

The outline of each section is fitted at slices along the width, and the side
surfaces are lofted through the fitted outlines (``bezier_surface.fit_bezier_rows``).
Each profile slot of the reference tooth is fitted once; the teeth are copies of
it, moved by the tooth motion (``GearSection.toothed_loop_parts_unit``). Only the
closure curves of a partial gear or rack are fitted on their own. A similarity
maps rational Bezier control points exactly, so the copies are exact, and a
section that differs from another only by its placement and scale (a helical gear,
for example) is fitted once.

Everything here is in the gear frame, at unit module (the base section's module).
Gear scale and placement are applied by the CAD side.
"""

from dataclasses import dataclass, replace

import numpy as np

import py_gearworks.curves as crv
from py_gearworks.defs import DELTA, PI
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Gear
from py_gearworks.engine.section import GearSection
from py_gearworks.fit_defs import (
    DEFAULT_SURFACE_FIT,
    FIT_TOLERANCE,
    CurveFitOptions,
    SurfaceFitOptions,
    n_points_vert_for_trajectories,
    recommend_n_points,
)
from py_gearworks.functions import calc_ratbezier_arc
from py_gearworks.output.bezier_surface import (
    RationalBezierSurfaceData,
    fit_bezier_rows,
)

ARC_PIECE_ANGLE = PI / 2
"""Arcs longer than this are split into pieces of at most this angle. Below 180
degrees an arc is an exact 3-point rational Bezier."""

MAX_PLACEMENT_TWIST = PI / 2
"""`placement_sampling` splits the width into segments twisting at most this much."""


@dataclass(frozen=True)
class WidthSampling:
    """Where along the width a gear is sliced for the surface fit.

    Comes from whoever knows the gear's parameters (a preset), not guessed from the
    width law.

    Attributes
    ----------
    stations : tuple[float, ...]
        Width parameters w of the segment ends, increasing from 0 to 1. Places of
        sharp change (a herringbone apex) must be stations.
    n_points_vert : tuple[int, ...]
        Control rows of the side surfaces along the width, one per segment. 2 is a
        ruled surface.
    """

    stations: tuple[float, ...] = (0.0, 1.0)
    n_points_vert: tuple[int, ...] = (2,)

    def __post_init__(self):
        object.__setattr__(self, "stations", tuple(float(w) for w in self.stations))
        object.__setattr__(
            self, "n_points_vert", tuple(int(n) for n in self.n_points_vert)
        )
        stations = np.array(self.stations)
        if len(stations) < 2:
            raise ValueError(f"Need at least two stations, got {self.stations}.")
        if np.any(np.diff(stations) <= 0):
            raise ValueError(f"Stations have to increase, got {self.stations}.")
        if len(self.n_points_vert) != len(stations) - 1:
            raise ValueError(
                f"{len(stations) - 1} segments need as many n_points_vert values, got "
                f"{self.n_points_vert}."
            )
        if min(self.n_points_vert) < 2:
            raise ValueError(f"n_points_vert has to be >= 2, got {self.n_points_vert}.")

    def segments(self) -> list[tuple[float, float]]:
        """Return the (w0, w1) pairs of the segments."""
        return list(zip(self.stations[:-1], self.stations[1:], strict=True))

    def with_min_rows(
        self, n_min: int, w0: float = 0.0, w1: float = 1.0
    ) -> "WidthSampling":
        """Copy with at least n_min control rows in the segments within [w0, w1].

        For what `placement_sampling` doesn't see: changes of the profile shape.
        """
        rows = [
            max(n, n_min) if a >= w0 - DELTA and b <= w1 + DELTA else n
            for (a, b), n in zip(self.segments(), self.n_points_vert, strict=True)
        ]
        return WidthSampling(self.stations, tuple(rows))

    def with_extra_rows(
        self, n_extra: int, w0: float = 0.0, w1: float = 1.0
    ) -> "WidthSampling":
        """Copy with n_extra more control rows in the segments within [w0, w1].

        For a change of the profile shape on top of a placement that needs its rows
        already, e.g. crowning on spiral teeth.
        """
        rows = [
            n + n_extra if a >= w0 - DELTA and b <= w1 + DELTA else n
            for (a, b), n in zip(self.segments(), self.n_points_vert, strict=True)
        ]
        return WidthSampling(self.stations, tuple(rows))


def placement_sampling(
    gear: Gear,
    stations: tuple[float, ...] = (0.0, 1.0),
    tol: float = FIT_TOLERANCE,
    surface_options: SurfaceFitOptions | None = None,
) -> WidthSampling:
    """Width sampling that follows how the sections are scaled and placed.

    The tip and root points of the actual sections are fitted like the side surfaces
    (``fit_defs.trajectory_fit_error``). On a cone this sees the twist speeding up
    towards the apex, which a rule from helix angle and width doesn't. Changes of the
    profile shape along the width (crowning, varying fillets) are not seen: a first
    guess, to refine with `WidthSampling.with_extra_rows` or `with_min_rows`.

    Parameters
    ----------
    gear : Gear
    stations : tuple[float, ...]
        Places that have to be segment ends, 0 and 1 included. Sharp changes (a
        herringbone apex) must be given. Segments with a long twist are split
        further, into equal twists.
    tol : float
        Deviation target of the side surfaces, module units.
    surface_options : fit_defs.SurfaceFitOptions, optional
    """
    out, n_vert = [stations[0]], []
    for w0, w1 in zip(stations[:-1], stations[1:], strict=True):
        w = np.linspace(w0, w1, 201)
        yaw = np.array([gear.section_at(x).placement.yaw for x in w])
        twist = np.concatenate([[0.0], np.cumsum(np.abs(np.diff(yaw)))])
        n_sub = max(int(np.ceil(twist[-1] / MAX_PLACEMENT_TWIST - DELTA)), 1)
        ends = [w0, w1]
        if n_sub > 1:
            inner = np.interp(np.linspace(0, twist[-1], n_sub + 1)[1:-1], twist, w)
            ends = [w0, *inner, w1]
        for a, b in zip(ends[:-1], ends[1:], strict=True):

            def paths(u, a=a, b=b):
                return np.stack(
                    [_land_points(gear.section_at(x)) for x in a + u * (b - a)]
                )

            n_vert.append(n_points_vert_for_trajectories(paths, tol, surface_options))
            out.append(b)
    return WidthSampling(tuple(out), tuple(n_vert))


def _land_points(section: GearSection) -> np.ndarray:
    """Gear-frame points at p = 0 on the addendum and dedendum, shape (6,)."""
    limits = section.domain.h_limits
    hpv = np.array([[limits.h_a, 0.0, 0.0], [limits.h_d, 0.0, 0.0]])
    return section.transform()(section.domain.hpv_to_xyz_center(hpv)).ravel()


@dataclass
class SweptLoop:
    """One loop of the gear outline, fitted at the slices and lofted.

    Attributes
    ----------
    labels : list[str]
        Name of each segment of the loop: profile slot, index of the member in the
        slot's chain, and tooth phase, e.g. "primary[1]@3"; "closure[2]" for a free
        curve of the closure, "rim0[1]" for the outside circle of a ring.
    profiles : list[list[crv.RationalBezierChain]]
        The whole loop, [width segment][slice], gear frame.
    surfaces : list[RationalBezierSurfaceData]
        Side surfaces of the loop, one per width segment.
    """

    labels: list[str]
    profiles: list[list[crv.RationalBezierChain]]
    surfaces: list[RationalBezierSurfaceData]

    def end_profile(self, end: int) -> crv.RationalBezierChain:
        """Return the loop at w = 0 (end=0) or w = 1 (end=-1), gear frame."""
        return self.profiles[end][end]


@dataclass
class GearSplineData:
    """Rational Bezier data of a gear, gear frame, unit module.

    Attributes
    ----------
    sampling : WidthSampling
    levels : list[np.ndarray]
        Width parameters of the slices, one array per width segment, end slices
        included.
    sections : list[list[GearSection]]
        The exact sections at the slices, [width segment][slice].
    loops : list[SweptLoop]
        The toothed loop first, then rim loops (the outside of an inside ring).
    """

    sampling: WidthSampling
    levels: list[np.ndarray]
    sections: list[list[GearSection]]
    loops: list[SweptLoop]


def fit_gear(
    gear: Gear,
    sampling: WidthSampling,
    curve_options: CurveFitOptions | None = None,
    surface_options: SurfaceFitOptions | None = None,
) -> GearSplineData:
    """Fit the outlines of a gear at slices along its width and loft the sides.

    Parameters
    ----------
    gear : Gear
        A complete gear, a partial gear (sector) or a rack. Its profile may change
        along the width, but not its topology: every section needs the same active
        profile curves.
    sampling : WidthSampling
        Stations and control rows per width segment.
    curve_options : fit_defs.CurveFitOptions, optional
        Settings of the profile curve fit.
    surface_options : fit_defs.SurfaceFitOptions, optional
        Slice placement and solver settings of the surface fit.

    Returns
    -------
    GearSplineData
    """
    surface_options = (
        DEFAULT_SURFACE_FIT if surface_options is None else surface_options
    )
    levels, sections, slice_nodes = [], [], []
    for (w0, w1), n_vert in zip(
        sampling.segments(), sampling.n_points_vert, strict=True
    ):
        u = surface_options.slice_nodes(surface_options.n_slices(n_vert))
        slice_nodes.append(u)
        levels.append(w0 + u * (w1 - w0))
        sections.append([gear.section_at(w) for w in levels[-1]])

    flat = [section for row in sections for section in row]
    unit_index, unit_sections = _distinct_unit_sections(flat)
    outlines = [outline_parts(section) for section in unit_sections]
    _check_topology(outlines, unit_sections)
    fitted = _fit_outlines(outlines, curve_options)

    loops = []
    for i_loop, labels in enumerate(_labels(outlines[0])):
        profiles, surfaces = [], []
        k = 0
        for row, u, n_vert in zip(
            sections, slice_nodes, sampling.n_points_vert, strict=True
        ):
            chains = []
            for section in row:
                chain = fitted[unit_index[k]][i_loop]
                chains.append(_transformed_chain(chain, section.transform()))
                k += 1
            profiles.append(chains)
            surfaces.append(fit_side_surface(chains, u, n_vert, surface_options))
        loops.append(SweptLoop(labels, profiles, surfaces))
    return GearSplineData(sampling, levels, sections, loops)


def fit_side_surface(
    chains: list[crv.RationalBezierChain],
    u: np.ndarray,
    n_points_vert: int,
    options: SurfaceFitOptions | None = None,
) -> RationalBezierSurfaceData:
    """Loft rational Bezier surfaces through profile slices.

    Parameters
    ----------
    chains : list[crv.RationalBezierChain]
        The slices, with the same segment structure (point counts) each.
    u : np.ndarray
        Shape (n_slices,), positions of the slices in [0, 1].
    n_points_vert : int
        Control rows of the surface.
    options : fit_defs.SurfaceFitOptions, optional

    Returns
    -------
    RationalBezierSurfaceData
        Points (n_points_vert, n_cols, 3), weights (n_points_vert, n_cols).
    """
    points = np.stack([chain.points for chain in chains], axis=0)
    weights = np.stack([chain.weights for chain in chains], axis=0)
    if len(chains) == 2:
        # the end slices are the surface, nothing to fit
        points_out, weights_out = points, weights
    else:
        # homogeneous coordinates (w * P, w): what the rational patch blends
        homogeneous = np.concatenate(
            [points * weights[..., None], weights[..., None]], axis=2
        )
        n_slices, n_cols, _ = homogeneous.shape
        _, rows, _ = fit_bezier_rows(
            homogeneous.reshape(n_slices, -1), u, n_points_vert, options
        )
        rows = rows.reshape(n_points_vert, n_cols, 4)
        weights_out = rows[..., 3]
        if np.any(weights_out <= 0):
            raise RuntimeError(
                "Side surface fit produced non-positive weights "
                f"(min {weights_out.min():.3g}), n_points_vert {n_points_vert} is "
                "probably too low for this gear."
            )
        points_out = rows[..., :3] / weights_out[..., None]
    return RationalBezierSurfaceData(
        points=points_out,
        weights=weights_out,
        segment_breaks=np.array(chains[0].segment_breaks),
        n_points_vert=n_points_vert,
    )


# --- pieces -----------------------------------------------------------------------


def _unit_part(section: GearSection) -> GearSection:
    """Strip placement and scale from a section: what the profile depends on."""
    return replace(section, placement=Placement(), scale=1.0)


def _distinct_unit_sections(
    sections: list[GearSection],
) -> tuple[list[int], list[GearSection]]:
    """Index of each section's unit part in the list of distinct unit parts.

    Sections compare by value (frozen dataclasses). If a section isn't hashable
    (a generator with array parameters), every section counts as distinct.
    """
    units = [_unit_part(section) for section in sections]
    try:
        seen: dict[GearSection, int] = {}
        index = [seen.setdefault(unit, len(seen)) for unit in units]
    except TypeError:
        return list(range(len(units))), units
    distinct = [None] * len(seen)
    for unit, i in seen.items():
        distinct[i] = unit
    return index, distinct


def _segments(curve: crv.Curve) -> list[crv.Curve]:
    """Active members of a curve or chain, flattened, zero-length ones dropped."""
    members = curve.get_segments() if isinstance(curve, crv.CurveChain) else [curve]
    return [
        member
        for member in members
        if member.active
        and np.linalg.norm(member(1) - member(0)) + member.length > DELTA
    ]


@dataclass
class _Part:
    """A loop piece in center frame: its fit key, motion and active segments."""

    key: str
    """Slot name for a tooth piece (fitted once per slot), else unique in the loop."""
    phase: float | None
    """Tooth phase, None for a free curve."""
    motion: crv.AffineTransform | None
    """Tooth motion in center frame, None for a free curve."""
    segments: list[crv.Curve]


def outline_parts(section: GearSection) -> list[list[_Part]]:
    """Pieces of each loop, center frame (unit module): toothed loop, then rims."""
    bend = section.domain.bend
    to_center = bend.transform_to_center().to_affine_transform()
    toothed = []
    n_free = 0
    slot_segments = {}  # every tooth has the same slot curves, so once per slot
    for part in section.toothed_loop_parts_unit():
        if part.slot is None:
            key, phase, motion = f"closure[{n_free}]", None, None
            n_free += 1
        else:
            key, phase = part.slot.value, part.phase
            motion = bend.motion_center(part.phase).to_affine_transform()
        if key not in slot_segments:
            slot_segments[key] = _segments(part.curve.transformed(to_center))
        segments = slot_segments[key]
        if segments:
            toothed.append(_Part(key, phase, motion, segments))
    rims = [
        [_Part(f"rim{k}", None, None, _segments(loop.transformed(to_center)))]
        for k, loop in enumerate(section.rim_loops_unit())
    ]
    return [toothed, *rims]


def _labels(outline: list[list[_Part]]) -> list[list[str]]:
    """Segment labels of each loop, see SweptLoop."""
    labels = []
    for loop in outline:
        loop_labels = []
        for part in loop:
            phase = "" if part.phase is None else f"@{part.phase:g}"
            loop_labels += [
                f"{part.key}[{i}]{phase}" for i in range(len(part.segments))
            ]
        labels.append(loop_labels)
    return labels


def _check_topology(outlines, sections: list[GearSection]) -> None:
    """Raise if the active outline curves differ between sections."""

    def signature(outline):
        return [[(part.key, len(part.segments)) for part in loop] for loop in outline]

    ref = signature(outlines[0])
    for outline, section in zip(outlines[1:], sections[1:], strict=True):
        if signature(outline) != ref:
            raise NotImplementedError(
                "The profile changes topology along the width (e.g. a land or a "
                f"fillet vanishes): {ref} vs {signature(outline)} (at gamma "
                f"{section.domain.gamma}, limits {section.domain.h_limits}). This "
                "isn't supported yet."
            )


def _arc_angle(curve: crv.Curve) -> float:
    """Angle of an ArcCurve between its trims, 0 for anything else."""
    if not isinstance(curve, crv.ArcCurve):
        return 0.0
    return abs(curve.angle * (curve.t_1 - curve.t_0))


def _fit_segment(
    curve: crv.Curve, n_points: int, options: CurveFitOptions | None
) -> list[crv.RationalBezier]:
    """Rational Bezier pieces of one segment: long arcs split, the rest converted."""
    angle = _arc_angle(curve)
    if angle >= PI - DELTA:
        n = int(np.ceil(angle / ARC_PIECE_ANGLE - DELTA))
        s = np.linspace(0, 1, n + 1)
        pieces = []
        for s0, s1 in zip(s[:-1], s[1:], strict=True):
            points, weights = calc_ratbezier_arc(curve(s0), curve(s1), curve.center)
            pieces.append(crv.RationalBezier(points, weights))
        return pieces
    return [crv.convert_curve_ratbezier(curve, n_points=n_points, options=options)]


def _fit_outlines(outlines, curve_options) -> list[list[crv.RationalBezierChain]]:
    """Fit the loops of every distinct section, with shared point counts.

    Every slot is fitted once per section and moved to each tooth, a free curve is
    fitted on its own. The surface fit stacks the control points of the slices, so
    a segment gets the same number of points in every section: the largest
    recommended one.
    """
    # first occurrence of each key in each loop: what gets fitted
    keyed = [
        [{part.key: part.segments for part in reversed(loop)} for loop in outline]
        for outline in outlines
    ]
    n_points = [
        {
            key: [
                max(recommend_n_points(sections[i_loop][key][i]) for sections in keyed)
                for i in range(len(segments))
            ]
            for key, segments in keys.items()
        }
        for i_loop, keys in enumerate(keyed[0])
    ]
    fitted = []
    for outline, sections in zip(outlines, keyed, strict=True):
        chains = []
        for loop, keys, loop_n in zip(outline, sections, n_points, strict=True):
            fits = {
                key: [
                    fit
                    for curve, n in zip(segments, loop_n[key], strict=True)
                    for fit in _fit_segment(curve, n, curve_options)
                ]
                for key, segments in keys.items()
            }
            segments = []
            for part in loop:
                if part.motion is None:
                    segments += fits[part.key]
                else:
                    segments += [
                        _transformed_segment(s, part.motion) for s in fits[part.key]
                    ]
            chain = crv.RationalBezierChain(*segments)
            chain.enforce_continuity()
            chains.append(chain)
        fitted.append(chains)
    ref = [[s.n_points for s in chain.get_segments()] for chain in fitted[0]]
    for chains in fitted[1:]:
        if [[s.n_points for s in chain.get_segments()] for chain in chains] != ref:
            raise NotImplementedError(
                "A profile segment changes type along the width (line vs. arc), its "
                "control point count differs between slices. This isn't supported "
                "yet."
            )
    return fitted


def _transformed_segment(
    segment: crv.RationalBezier, transform: crv.AffineTransform
) -> crv.RationalBezier:
    """Copy of a rational Bezier with its control points mapped (exact if affine)."""
    return crv.RationalBezier(transform(segment.points), segment.weights.copy())


def _transformed_chain(
    chain: crv.RationalBezierChain, transform: crv.AffineTransform
) -> crv.RationalBezierChain:
    return crv.RationalBezierChain(
        *[_transformed_segment(s, transform) for s in chain.get_segments()]
    )
