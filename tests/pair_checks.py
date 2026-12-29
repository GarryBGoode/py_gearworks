"""Measurements on gears and their solids, for the matrix of pairs in test_26.

`measure_play` turns two gears together through one pitch. At every step it measures how
far gear 1 could still turn on its own until the teeth touch, in both directions: the
smallest arc between facing flanks at equal distance from its axis. Negative if the
teeth overlap. So gears without backlash have 0 on both sides all the time, otherwise
the two sides add up to the backlash. The outlines come from the exact sections, or from
the faces of finished solids. Nothing of `py_gearworks.mesh` is used, it is what gets
checked.

`volume_deviation` compares the volume of a solid with the exact sections.

An outline is an array of short straight edges, shape (n, 2, 3), in the frame of the
gear (without its placement) and in real size. The material is on the left of every
edge, seen from +z.
"""

from dataclasses import dataclass, replace
from functools import lru_cache

import build123d as bd
import numpy as np
from scipy.spatial import cKDTree

import py_gearworks.curves as crv
from py_gearworks.defs import PI
from py_gearworks.engine import Placement
from py_gearworks.output import cad

EDGE_LENGTH = 0.01
"""Of an exact outline, in modules. The error is about EDGE_LENGTH**2 / 8 / radius of
curvature: 1e-5 where that is about 1."""
FACE_EDGES = 40
"""Edges on each face of a solid."""
TEETH_NEAR = 8
"""Teeth on both sides of the mesh that are looked at."""
CONTACT_GAP = 1e-4
"""Flanks this close to touching count as in contact, in modules."""


@dataclass
class Play:
    """What `measure_play` returns. Arcs on a circle of gear 1, in modules."""

    ahead: np.ndarray
    """Shape (steps,). How far gear 1 can turn in the positive direction."""
    behind: np.ndarray
    """Shape (steps,). How far it can turn in the negative direction."""
    contact_ratio: float
    """Pairs of teeth that touch when gear 1 is turned until it stops, on average.

    The smaller one of the two directions. Counted, so it can be off by 1 / steps.
    """


def measure_play(gear1, gear2, w1, w2, radius1, parts=None, steps=12) -> Play:
    """Turn two gears through one pitch and measure the play at every step.

    Parameters
    ----------
    gear1, gear2 : PresetGear
        In their places. Gear 1 has external teeth, gear 2 can be a ring or a rack.
    w1, w2 : float
        Sections of the gears that touch each other.
    radius1 : float
        Radius of the circle on gear 1 where the arcs are measured, real length.
    parts : tuple of Part or None
        Solids of the gears, in their places, to measure those. None: exact outlines.
    steps : int
    """
    part1, part2 = (None, None) if parts is None else parts
    kappa2 = gear2.section.domain.bend.kappa
    apex = _apex(gear1)
    pitch = 2 * PI / gear1.number_of_teeth
    towards1, towards2 = _mesh_directions(gear1, gear2)
    outline1 = _outline(gear1, w1, part1, towards1)
    outline2 = _outline(gear2, w2, part2, towards2)
    relative = gear1.placement.invert() * gear2.placement

    def polar(points):
        """Angle around gear 1 from the mesh, and what stays when gear 1 turns."""
        x, y, z = np.moveaxis(_rotated(points, -towards1), -1, 0)
        distance = np.hypot(x, y)
        if apex is not None:
            distance = np.arctan2(distance, apex - z)
        return np.stack([np.arctan2(y, x), distance], axis=-1)

    # Gear 2 turns the other way, but a ring the same way. A rack faces gear 1, so its
    # +y is the other way too.
    sign = 1 if kappa2 < 0 else -1
    # any tooth close to the mesh
    tooth0 = (gear1.section_at(w1).placement.yaw - towards1) % pitch
    gaps = []
    for step in np.arange(steps) / steps - 0.5:
        edges1 = polar(_turned(gear1, outline1, step))
        points2 = _turned(gear2, outline2, sign * step).reshape(-1, 3)
        edges2 = polar(relative(points2)).reshape(-1, 2, 2)
        gaps.append(_gaps(edges1, edges2, pitch, tooth0 + step * pitch))
    gaps = np.array(gaps) * radius1 / gear1.module  # shape (steps, 2, teeth)
    play = gaps.min(axis=2)
    touching = gaps < play.min(axis=0)[:, None] + CONTACT_GAP
    ratios = touching.sum(axis=2).mean(axis=0)
    return Play(play[:, 0], play[:, 1], float(ratios.min()))


def _mesh_directions(gear1, gear2):
    """Where the teeth meet, seen from each gear: angle, or position along a rack."""
    kappa2 = gear2.section.domain.bend.kappa
    directions = []
    for gear, mate in ((gear1, gear2), (gear2, gear1)):
        relative = gear.placement.invert() * mate.placement
        x, y, _ = relative.translation
        if gear.section.domain.bend.kappa == 0:
            directions.append(y)
            continue
        if _apex(gear) is not None:
            # the axis of the mate leans over to the side where it isn't
            x, y, _ = -relative.rotation_matrix()[:, 2]
        elif kappa2 == 0:
            x, y, _ = -relative.rotation_matrix()[:, 0]
        elif kappa2 < 0 and gear is gear1:
            x, y = -x, -y
        directions.append(np.arctan2(y, x))
    if kappa2 < 0:
        # both centers are on the same side of the mesh
        relative = gear2.placement.invert() * gear1.placement
        directions[1] = np.arctan2(relative.y, relative.x)
    return directions


def _gaps(edges1, edges2, pitch, tooth0):
    """Smallest angle between facing flanks, for each tooth of gear 1 near the mesh.

    Shape (2, teeth), gear 1 turning in the positive and the negative direction. The
    edges are (angle, distance), shape (n, 2, 2). tooth0 is the angle of a tooth.
    """
    # across the seam of the angle
    edges1, edges2 = (e[np.ptp(e[..., 0], axis=1) < PI] for e in (edges1, edges2))
    # only where both gears are
    edges2 = edges2[edges2[..., 1].min(axis=1) <= edges1[..., 1].max()]
    edges1 = edges1[edges1[..., 1].max(axis=1) >= edges2[..., 1].min()]
    reach = np.abs(edges2[..., 0]).max() + pitch
    edges1 = edges1[np.abs(edges1[:, 0, 0]) <= reach]

    # Material on the left: it ends in the positive direction at an edge that goes
    # inwards, and starts at one that goes outwards.
    ends1, starts1 = _split(edges1)
    ends2, starts2 = _split(edges2)
    gaps = np.full((2, 2 * TEETH_NEAR + 1), np.inf)
    for side, (own, own_other, mate, mate_other) in enumerate(
        ((ends1, starts1, starts2, ends2), (starts1, ends1, ends2, starts2))
    ):
        direction = 1 if side == 0 else -1
        for points, facing, other, sign in (
            (own, mate, mate_other, direction),
            (mate, own, own_other, -direction),
        ):
            points = _vertices(points)
            gap = _free_angle(points, facing, other, sign)
            reached = np.isfinite(gap)
            points, gap = points[reached], gap[reached]
            # on gear 1: the point itself, or where it would touch
            angle = points[:, 0] if sign == direction else points[:, 0] + sign * gap
            # a flank is about a quarter pitch from the middle of its tooth
            tooth = np.round((angle - tooth0) / pitch - direction / 4).astype(int)
            near = np.abs(tooth) <= TEETH_NEAR
            tooth = (tooth[near] + TEETH_NEAR) % gaps.shape[1]
            np.minimum.at(gaps[side], tooth, gap[near])
    return gaps


def _vertices(edges):
    """End points of the edges, without the ones where the next edge starts."""
    is_end = np.ones(len(edges), dtype=bool)
    is_end[:-1] = np.any(edges[:-1, 1] != edges[1:, 0], axis=1)
    return np.concatenate([edges[:, 0], edges[is_end, 1]])


def _split(edges):
    """Edges where the material ends, and where it starts, in the direction of angle."""
    run = edges[:, 1, 1] - edges[:, 0, 1]
    return edges[run < -1e-12], edges[run > 1e-12]


def _free_angle(points, facing, other, direction):
    """How far points can move until they get into the material of the other gear.

    Negative for points that are in it: how far they have to move back.

    Parameters
    ----------
    points : np.ndarray
        Shape (n, 2), angle and distance.
    facing, other : np.ndarray
        Edges of the other gear where a point goes in, and where it comes out.
    direction : int
        1 or -1.
    """
    order = np.argsort(points[:, 1])
    levels = points[order, 1]

    def nearest(edges, func, start):
        """Per point: func of the angles to the edges at its distance."""
        low, high = np.sort(edges[..., 1], axis=1).T
        first = np.searchsorted(levels, low, side="left")
        counts = np.searchsorted(levels, high, side="right") - first
        i_edge = np.repeat(np.arange(len(edges)), counts)
        within = np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts)
        i_point = order[np.repeat(first, counts) + within]
        a, b = edges[i_edge, 0], edges[i_edge, 1]
        t = (points[i_point, 1] - a[:, 1]) / (b[:, 1] - a[:, 1])
        angle = direction * (a[:, 0] + t * (b[:, 0] - a[:, 0]) - points[i_point, 0])
        result = np.full(len(points), start)
        keep = angle >= 0 if start > 0 else angle < 0
        func.at(result, i_point[keep], angle[keep])
        return result

    ahead = nearest(facing, np.minimum, np.inf)
    entry = nearest(facing, np.maximum, -np.inf)
    way_out = nearest(other, np.maximum, -np.inf)
    is_inside = entry > way_out
    # a corner that is in contact on its other side, that is not for this direction
    on_other_side = nearest(other, np.minimum, np.inf) < -entry
    return np.where(is_inside, np.where(on_other_side, np.inf, entry), ahead)


# --- outlines ---------------------------------------------------------------------


def _outline(gear, w, part, towards):
    """Outline of the teeth near the mesh, exact or from a solid."""
    if part is None:
        lines = _exact_lines(gear, w, towards)
    else:
        lines = _solid_lines(gear, w, part, towards)
    # Exactly the same points where the lines meet. With a step between them, however
    # small, a point at that distance could seem to be on the wrong side of the outline.
    ends = np.array([line[-1] for line in lines])
    starts = np.array([line[0] for line in lines])
    distance, i_end = cKDTree(ends).query(starts)
    for line, d, i in zip(lines, distance, i_end, strict=True):
        if d < 1e-4 * gear.scale:
            line[0] = ends[i]
    return np.concatenate([_edges(line) for line in lines])


def _exact_lines(gear, w, towards):
    section = gear.section_at(w)
    lines = [line * gear.scale for line in _tooth_lines(section)]
    teeth = gear.section.domain.range
    if gear.section.domain.bend.kappa == 0:
        first, last = np.ceil(teeth.start), np.floor(teeth.end)
        nearest = round((towards - section.placement.y * gear.scale) / PI / gear.scale)
        numbers = np.arange(nearest - TEETH_NEAR, nearest + TEETH_NEAR + 1)
        numbers = numbers[(numbers >= first) & (numbers <= last)]
    else:
        z = gear.number_of_teeth
        # tooth 0 of a ring is on the -x side
        tooth0 = section.placement.yaw
        tooth0 += PI if gear.section.domain.bend.kappa < 0 else 0
        nearest = round((towards - tooth0) / (2 * PI / z))
        numbers = np.arange(-TEETH_NEAR, TEETH_NEAR + 1) + nearest
        if len(numbers) > z:
            numbers = np.arange(z)
    return [_turned(gear, line, k) for k in numbers for line in lines]


def _tooth_lines(section):
    """Points along the outline from the start of tooth 0 to the start of the next one.

    An array for each curve, in the frame of the gear at unit module.
    """
    unplaced = replace(section, placement=Placement(), scale=1.0)
    return [section.transform()(line) for line in _unplaced_tooth_lines(unplaced)]


@lru_cache(maxsize=32)
def _unplaced_tooth_lines(section):
    lines = []
    for curve in _members(section.profile().profile()):
        if curve.active and curve.length > 1e-9:
            n = max(int(np.ceil(curve.length / EDGE_LENGTH)), 8)
            lines.append(curve(np.linspace(0, 1, n + 1)))
    return lines


def _members(curve):
    if isinstance(curve, crv.CurveChain):
        return [m for member in curve.get_segments() for m in _members(member)]
    return [curve]


def _edges(points):
    return np.stack([points[:-1], points[1:]], axis=1)


def _turned(gear, points, pitches):
    """Points turned around the axis of their gear, or moved along the rack."""
    if gear.section.domain.bend.kappa == 0:
        return points + [0, pitches * PI * gear.scale, 0]
    return _rotated(points, pitches * 2 * PI / gear.number_of_teeth)


def _rotated(points, angle):
    c, s = np.cos(angle), np.sin(angle)
    return points @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])


def _apex(gear):
    """Height of the apex of a bevel gear, None for the others."""
    domain = gear.section.domain
    return domain.apex_height * gear.scale if domain.gamma else None


def _solid_lines(gear, w, part, towards):
    """Cut the side faces with the plane or sphere of the section at w."""
    section = gear.section_at(w)
    domain = section.domain
    apex = _apex(gear)
    if apex is None:
        target = section.placement.z * gear.scale
    else:
        target = section.scale * abs(domain.radius_sphere) * gear.scale

    def level(points):
        if apex is None:
            return points[..., 2]
        return np.linalg.norm(points - [0, 0, apex], axis=-1)

    def up(point):
        """Where the outline is seen from: above, or the apex."""
        return np.array([0, 0, 1]) if apex is None else [0, 0, apex] - point

    def is_near(points):
        if domain.bend.kappa == 0:
            distance = np.abs(points[:, 1] - towards)
            return distance.min() < TEETH_NEAR * PI * gear.scale
        angle = np.arctan2(points[:, 1], points[:, 0]) - towards
        distance = np.abs((angle + PI) % (2 * PI) - PI)
        return distance.min() < TEETH_NEAR * 2 * PI / gear.number_of_teeth

    local = part.moved(cad.to_location(gear.placement.invert()))
    lines = []
    for face in local.faces():
        if face.geom_type in (bd.GeomType.PLANE, bd.GeomType.SPHERE):
            continue
        line = _cut(face, level, up, target, is_near, 1e-7 * gear.scale)
        if line is not None:
            lines.append(line)
    return lines


def _cut(face, level, up, target, is_near, tol):
    """Points on a side face at one level. None if it isn't near or doesn't reach it.

    One parameter of the face goes along the profile, the other one along the width,
    which is solved for.
    """
    surface = face.geom_adaptor()
    u0, u1, v0, v1 = face._uv_bounds()

    def at(u, v):
        points = [
            surface.Value(float(a), float(b))
            for a, b in zip(u0 + u * (u1 - u0), v0 + v * (v1 - v0), strict=True)
        ]
        return np.array([(p.X(), p.Y(), p.Z()) for p in points])

    corners = at(np.array([0, 1, 0]), np.array([0, 0, 1]))
    if not is_near(corners):
        return None
    levels = level(corners)
    u_is_width = abs(levels[1] - levels[0]) > abs(levels[2] - levels[0])

    def on_line(along, across):
        return at(across, along) if u_is_width else at(along, across)

    along = np.linspace(0, 1, FACE_EDGES + 1)
    a, b = np.zeros_like(along), np.ones_like(along)
    level_a, level_b = (level(on_line(along, x)) - target for x in (a, b))
    if np.any(level_a * level_b > 0):
        return None
    for _ in range(20):
        # secant method, the levels are nearly linear
        change = level_b - level_a
        change[change == 0] = np.inf
        a, b = b, b - level_b * (b - a) / change
        points = on_line(along, b)
        level_a, level_b = level_b, level(points) - target
        if np.abs(level_b).max() < tol:
            break
    else:
        raise RuntimeError("Can't cut a side face of the solid.")

    # material on the left, so the outward normal is on the right
    i = FACE_EDGES // 2
    normal = np.array(tuple(face.normal_at(bd.Vector(*points[i]))))
    right = np.cross(points[i + 1] - points[i - 1], up(points[i]))
    return points if normal @ right > 0 else points[::-1]


# --- volume -----------------------------------------------------------------------


def volume_deviation(gear, part):
    """Difference of the volume of a solid from the exact one, as a layer on its teeth.

    In modules: 1e-4 means that the tooth surfaces are 1e-4 modules too high on average.
    """
    if gear.nominal.varies_profile:
        nodes, weights = np.polynomial.legendre.leggauss(3)
        # stations: where chamfers and herringbone halves start
        ends = np.array(gear.width_law.stations)
        half = np.diff(ends)[:, None] / 2
        w = (ends[:-1, None] + half * (nodes + 1)).ravel()
        weights = (half * weights).ravel()
        sizes = [_section_size(gear.section_at(x)) for x in w]
    else:
        w, weights = np.array([0.5]), np.array([1.0])
        sizes = [_section_size(gear.section_at(0.5))]
    areas, lengths = np.array(sizes).T

    bottom, top = gear.section_at(0.0), gear.section_at(1.0)
    domain = bottom.domain
    if domain.gamma == 0:
        width = top.placement.z - bottom.placement.z
        volume = np.sum(areas * weights) * width
        surface = np.sum(lengths * weights) * width
    else:
        # Sectors of spheres around the apex. The part inside of the h_o circle is flat
        # at both ends, a cone instead of a sector.
        radius = abs(domain.radius_sphere)
        radii = np.array([gear.section_at(x).scale for x in w]) * radius
        r0, r1 = bottom.scale * radius, top.scale * radius
        if len(w) == 1:
            volume = areas[0] * abs(r0**3 - r1**3) / 3
        else:
            volume = np.sum(areas * weights * radii**2) * abs(r0 - r1)
        r_o = domain.axis_distance(domain.h_limits.h_o)
        height = np.sqrt(radius**2 - r_o**2)
        cap = 2 * PI * (1 - height / radius)
        cone = PI * r_o**2 * height / 3
        volume += (cone - cap * radius**3 / 3) * abs(bottom.scale**3 - top.scale**3)
        surface = np.mean(lengths) * abs(r0 - r1)
    return (part.volume / gear.scale**3 - volume) / surface


def _section_size(section):
    """Area and length of the outline, unit module. Bevel gears: solid angle, seen from
    the apex."""
    domain = section.domain
    if domain.bend.kappa == 0:
        # with the ends and the back of the rack
        edges = [
            _edges(curve(np.linspace(0, 1, 101)))
            for loop in section.boundary()
            for curve in loop.get_segments()
            if curve.active
        ]
        edges, repeats = np.concatenate(edges), 1
    else:
        edges = np.concatenate([_edges(line) for line in _tooth_lines(section)])
        repeats = abs(domain.bend.z_equiv)
    a, b = edges[:, 0], edges[:, 1]
    length = np.linalg.norm(b - a, axis=1).sum()
    if domain.gamma:
        radius = abs(domain.radius_sphere) * section.scale
        apex = domain.apex_height
        height = (apex - (a[:, 2] + b[:, 2]) / 2) / radius
        angle = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
        angle = np.arctan2(angle, a[:, 0] * b[:, 0] + a[:, 1] * b[:, 1])
        return np.sum((1 - height) * angle) * repeats, length * repeats
    area = np.sum(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) / 2 * repeats
    if domain.bend.kappa < 0:
        # the loop runs around the material: clockwise around the hole
        area += PI * domain.axis_distance(domain.h_limits.h_o) ** 2
    return area, length * repeats
