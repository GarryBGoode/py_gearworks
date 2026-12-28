"""build123d / OCP solids from the rational Bezier data of an engine Gear.

Cylindrical and conic gears, sectors and racks. The end faces lie on the carrier
surfaces of the first and last section, planes or spheres, and are bounded by the end
profiles themselves, so nothing is trimmed. The solid is built in the gear frame at
unit module, then scaled and placed by the Gear.
"""

import warnings
from collections.abc import Callable
from dataclasses import dataclass, replace

import build123d as bd
import numpy as np
from OCP.BRep import BRep_Builder
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.Geom import Geom_SphericalSurface
from OCP.gp import gp_Ax3, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.ShapeFix import ShapeFix_Edge
from OCP.TopoDS import TopoDS, TopoDS_Face

import py_gearworks.curves as crv
from py_gearworks.conv_build123d import (
    make_planar_face,
    make_wire_ordered,
    solid_from_faces,
)
from py_gearworks.defs import DELTA, PI
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Gear
from py_gearworks.engine.section import GearSection
from py_gearworks.fit_defs import recommend_n_points
from py_gearworks.mesh import GearMesh, reference_curves
from py_gearworks.mesh.tooth_form import INVOLUTE_SIDES
from py_gearworks.output.spline import GearSplineData, WidthSampling, fit_gear

PRISMATIC_TOL = 1e-9
"""Profiles equal within this (module units) along the width: extrude instead."""


def build_part(
    gear: Gear,
    sampling: WidthSampling,
    curve_options=None,
    surface_options=None,
) -> bd.Part:
    """Build a gear as a build123d Part, in world coordinates.

    Parameters
    ----------
    gear : Gear
    sampling : WidthSampling
        Stations and control rows along the width, usually from a preset.
    curve_options : fit_defs.CurveFitOptions, optional
    surface_options : fit_defs.SurfaceFitOptions, optional

    Returns
    -------
    bd.Part
    """
    data = fit_gear(gear, sampling, curve_options, surface_options)
    solid = gear_solid(data)
    return bd.Part() + to_world(solid, gear)


def gear_solid(data: GearSplineData) -> bd.Solid:
    """Solid of the gear in the gear frame, unit module."""
    bottom, top = end_faces(data, 0), end_faces(data, -1)
    if not _is_conic(data.sections[0][0]) and is_prismatic(data):
        height = _end_z(data, -1) - _end_z(data, 0)
        prism = BRepPrimAPI_MakePrism(bottom[0].wrapped, gp_Vec(0, 0, height))
        solid = bd.Solid(TopoDS.Solid(prism.Shape()))
    else:
        solid = solid_from_faces(
            [*side_faces(data), *bottom, *top],
            ref_face=bottom[0],
            outward=_bottom_outward(data),
        )
    if not is_valid(solid):
        warnings.warn("The gear solid is not valid.", RuntimeWarning, stacklevel=2)
    return solid


def is_valid(shape: bd.Shape) -> bool:
    """Shape validity; a method in older build123d versions, a property in newer."""
    valid = shape.is_valid
    return bool(valid() if callable(valid) else valid)


def to_world(shape: bd.Shape, gear: Gear) -> bd.Shape:
    """Scale a gear-frame shape by the gear scale, then move it by the placement."""
    return to_location(gear.placement) * shape.scale(gear.scale)


def to_location(placement: Placement) -> bd.Location:
    """Return a placement as a build123d Location."""
    matrix = placement.transformation_matrix()
    trsf = gp_Trsf()
    trsf.SetValues(*matrix[0], *matrix[1], *matrix[2])
    return bd.Location(trsf)


def is_prismatic(data: GearSplineData, tol: float = PRISMATIC_TOL) -> bool:
    """Check whether every slice has the bottom profile, only shifted in z.

    Then the gear is an extrusion of its bottom face. A herringbone twists back to
    its start, so the inner slices are compared too, not only the ends.
    """
    for loop in data.loops:
        ref = loop.profiles[0][0]
        for row in loop.profiles:
            for chain in row:
                if not np.allclose(chain.points[:, :2], ref.points[:, :2], atol=tol):
                    return False
                if not np.allclose(chain.weights, ref.weights, atol=tol):
                    return False
    return True


def side_faces(data: GearSplineData) -> list[bd.Face]:
    """Faces of the side surfaces of every loop."""
    faces = []
    for loop in data.loops:
        for surface in loop.surfaces:
            for patch in surface.get_patches():
                rows = [[bd.Vector(*p) for p in row] for row in patch["points"]]
                faces.append(
                    bd.Face.make_bezier_surface(rows, patch["weights"].tolist())
                )
    return faces


# --- end faces --------------------------------------------------------------------


def end_faces(data: GearSplineData, end: int) -> list[bd.Face]:
    """Faces closing the gear at w = 0 (end=0) or w = 1 (end=-1)."""
    if _is_conic(data.sections[end][end]):
        return spherical_end_faces(data, end)
    return [planar_end_face(data, end)]


def _is_conic(section: GearSection) -> bool:
    """Return True if the carrier surface of the section is a sphere."""
    return bool(np.isfinite(section.domain.radius_sphere))


def _point_at_h(section: GearSection, h: float) -> np.ndarray:
    """Gear-frame point at height h, p = 0, without the section's yaw."""
    unturned = replace(section, placement=replace(section.placement, yaw=0.0))
    domain = section.domain
    return unturned.transform()(domain.hpv_to_xyz_center(np.array([h, 0.0, 0.0])))


def _sphere(section: GearSection) -> tuple[np.ndarray, float]:
    """Center and radius of a conic section's carrier sphere, gear frame."""
    domain = section.domain
    center = section.transform()(domain.bend.u2c(domain.center_sphere))
    return center, abs(section.scale * domain.radius_sphere)


def _bottom_outward(data: GearSplineData) -> Callable[[bd.Vector], bd.Vector]:
    """Outward direction of the w = 0 end at a point of its carrier surface."""
    section = data.sections[0][0]
    away = _point_at_h(section, 0.0) - _point_at_h(data.sections[-1][-1], 0.0)
    if not _is_conic(section):
        return lambda p: bd.Vector(0, 0, away[2])
    center, _ = _sphere(section)
    sign = float(np.sign(np.dot(away, _point_at_h(section, 0.0) - center)))
    return lambda p: (p - bd.Vector(*center)) * sign


def planar_end_face(data: GearSplineData, end: int) -> bd.Face:
    """Planar end face at w = 0 (end=0) or w = 1 (end=-1).

    The loop reaching farthest from the axis is the outer wire, the others are
    holes (the teeth of an inside ring).
    """
    chains = [loop.end_profile(end) for loop in data.loops]
    z = _end_z(data, end)
    wires = [make_wire_ordered(_edges(chain)) for chain in chains]
    reach = [np.linalg.norm(chain.points[:, :2], axis=1).max() for chain in chains]
    i_outer = int(np.argmax(reach))
    inner = [wire for i, wire in enumerate(wires) if i != i_outer]
    return make_planar_face(z, wires[i_outer], inner_wires=inner)


def _edges(chain: crv.RationalBezierChain) -> list[bd.Edge]:
    return [
        bd.Edge.make_bezier(
            *[bd.Vector(*p) for p in segment.points], weights=segment.weights.tolist()
        )
        for segment in chain.get_segments()
    ]


def _end_z(data: GearSplineData, end: int) -> float:
    """Return the z of a planar end profile."""
    return float(data.loops[0].end_profile(end).points[:, 2].mean())


def spherical_end_faces(data: GearSplineData, end: int) -> list[bd.Face]:
    """End faces of a conic gear, on the sphere of its first or last section.

    The end profile lies on the sphere (within the profile fit error), so it is the
    boundary of the face as it is.

    A sector is one face. A complete gear is a ring around the pole of the sphere,
    between the teeth and the h_o circle. It is split into two halves, so that
    neither contains a pole or the seam of the sphere. Outside teeth get a flat disc
    in the h_o circle in addition; an inside ring has its rim there.
    """
    section = data.sections[end][end]
    domain = section.domain
    center, radius = _sphere(section)
    sign = np.sign(domain.bend.kappa)
    p_o = _point_at_h(section, domain.h_limits.h_o)
    lat_o = _latitude(p_o, center)
    # Loops have the material on their left seen from +z. Seen from outside of the
    # sphere that is towards its +z pole, if they run in +longitude direction.
    is_reversed = sign * (lat_o - _latitude(_point_at_h(section, 0.0), center)) < 0

    teeth = _Loop.from_chain(data.loops[0].end_profile(end))
    if not domain.is_complete():
        longitudes = np.unwrap(_longitude(teeth.vertices))
        middle = (longitudes.min() + longitudes.max()) / 2
        return [_sphere_face(teeth.edges, center, radius, middle, is_reversed)]

    # the halves are joined at vertices nearest to h_o: roots, no tooth in the way
    distance = np.abs(_latitude(teeth.vertices, center) - lat_o)
    roots = np.flatnonzero(distance < distance.min() + 1e-6)
    disc = []
    if len(data.loops) == 1:
        first = _longitude(teeth.vertices[roots[0]])
        turn = (_longitude(teeth.vertices[roots]) - first) % (2 * PI)
        k = int(np.argmin(np.abs(turn - PI)))
        cuts = (roots[0], roots[k])
        inner = _Loop.circle(np.hypot(p_o[0], p_o[1]), p_o[2], (first, first + turn[k]))
        inner_cuts = (0, 1)
        disc = [make_planar_face(p_o[2], make_wire_ordered(inner.edges))]
        # the ring is outside of the circle: run it the other way around
        inner = inner.reversed()
    else:
        inner = _Loop.from_chain(data.loops[1].end_profile(end))
        inner_cuts = (0, len(inner.edges) // 2)
        cuts = tuple(
            roots[
                np.argmin(
                    np.linalg.norm(teeth.vertices[roots] - inner.vertices[j], axis=1)
                )
            ]
            for j in inner_cuts
        )
    if cuts[0] == cuts[1]:
        raise NotImplementedError(
            "The end face of this conic gear can't be split into two halves: its "
            "outline has a single vertex at root level."
        )

    faces = []
    for a, b in ((0, 1), (1, 0)):
        start, stop = teeth.vertices[cuts[a]], teeth.vertices[cuts[b]]
        edges = [
            *teeth.run(cuts[a], cuts[b]),
            _great_arc(stop, inner.vertices[inner_cuts[b]], center),
            *inner.run(inner_cuts[b], inner_cuts[a]),
            _great_arc(inner.vertices[inner_cuts[a]], start, center),
        ]
        # the toothed loop runs in +p direction: -longitude for an inside ring
        turn = (sign * (_longitude(stop) - _longitude(start))) % (2 * PI)
        middle = _longitude(start) + sign * turn / 2
        faces.append(_sphere_face(edges, center, radius, middle, is_reversed))
    return faces + disc


@dataclass(frozen=True)
class _Loop:
    """Closed loop of edges; vertices[i], shape (n, 3), is the start of edges[i]."""

    edges: list[bd.Edge]
    vertices: np.ndarray

    @classmethod
    def from_chain(cls, chain: crv.RationalBezierChain) -> "_Loop":
        starts = [segment.points[0] for segment in chain.get_segments()]
        return cls(_edges(chain), np.array(starts))

    @classmethod
    def circle(cls, radius: float, z: float, longitudes) -> "_Loop":
        """Circle around the z axis in +longitude direction, split at two places."""

        def point(angle):
            return np.array([radius * np.cos(angle), radius * np.sin(angle), z])

        a, b = longitudes
        ends = ((a, b), (b, a + 2 * PI))
        edges = [
            bd.Edge.make_three_point_arc(
                tuple(point(p)), tuple(point((p + q) / 2)), tuple(point(q))
            )
            for p, q in ends
        ]
        return cls(edges, np.array([point(a), point(b)]))

    def reversed(self) -> "_Loop":
        """Return the loop run backwards, starting at the same vertex."""
        edges = [
            bd.Edge(TopoDS.Edge(edge.wrapped.Reversed())) for edge in self.edges[::-1]
        ]
        return _Loop(edges, np.roll(self.vertices[::-1], 1, axis=0))

    def run(self, i: int, j: int) -> list[bd.Edge]:
        """Edges from vertex i to vertex j, wrapping around the end of the list."""
        n = len(self.edges)
        return [self.edges[(i + k) % n] for k in range((j - i) % n)]


def _sphere_face(
    edges: list[bd.Edge],
    center: np.ndarray,
    radius: float,
    middle: float,
    is_reversed: bool,
) -> bd.Face:
    """Face on a sphere inside a closed loop of edges that lie on it.

    Parameters
    ----------
    edges : list[bd.Edge]
        Head to tail, not going around a pole of the sphere (its axis is z).
    center : np.ndarray
    radius : float
    middle : float
        Longitude of the middle of the face. The seam is put opposite to it.
    is_reversed : bool
        False if the face is on the left of the edges, seen from outside.
    """
    wire = make_wire_ordered(edges).wrapped
    if is_reversed:
        wire = TopoDS.Wire(wire.Reversed())
    x_dir = gp_Dir(-float(np.cos(middle)), -float(np.sin(middle)), 0)
    axes = gp_Ax3(gp_Pnt(*center), gp_Dir(0, 0, 1), x_dir)
    builder = BRep_Builder()
    face = TopoDS_Face()
    builder.MakeFace(face, Geom_SphericalSurface(axes, radius), 1e-7)
    # The edges need their curves in the parameter plane of the sphere. The distance
    # of the fitted edges from the sphere goes into the edge tolerances.
    fix = ShapeFix_Edge()
    for edge in bd.Wire(wire).edges():
        fix.FixAddPCurve(edge.wrapped, face, False, 1e-7)
        fix.FixSameParameter(edge.wrapped, face)
    builder.Add(face, wire)
    return bd.Face(face)


def _great_arc(a: np.ndarray, b: np.ndarray, center: np.ndarray) -> bd.Edge:
    """Shorter great circle arc from a to b on the sphere around center."""
    direction = (a + b) / 2 - center
    middle = center + direction * np.linalg.norm(a - center) / np.linalg.norm(direction)
    return bd.Edge.make_three_point_arc(tuple(a), tuple(middle), tuple(b))


def _longitude(points: np.ndarray):
    """Angle around the z axis, points of shape (3,) or (N, 3)."""
    return np.arctan2(points[..., 1], points[..., 0])


def _latitude(points: np.ndarray, center: np.ndarray):
    """Angle above the XY plane through center, points of shape (3,) or (N, 3)."""
    d = points - center
    return np.arctan2(d[..., 2], np.hypot(d[..., 0], d[..., 1]))


# --- boundary edges ---------------------------------------------------------------


def boundary_wires(gear: Gear, w: float, curve_options=None) -> list[bd.Wire]:
    """Return the outline of the gear at width parameter w as wires, world frame.

    Lines and arcs become native build123d lines and arcs, see `boundary_edges()`.
    The toothed loop comes first, then the rim loops (the outside of an inside
    ring).
    """
    return [bd.Wire(edges) for edges in boundary_edges(gear, w, curve_options)]


def boundary_edges(gear: Gear, w: float, curve_options=None) -> list[list[bd.Edge]]:
    """Return the outline of the gear at width parameter w as edges, world frame.

    One list per loop, in loop order. Unlike the solid's edges (rational Bezier
    edges of the side surfaces), lines and arcs of the outline become build123d
    lines, arcs and circles. Everything else is fitted with
    ``crv.convert_curve_ratbezier``. The section transforms are similarities, so a
    line or an arc stays one in the world frame.

    Parameters
    ----------
    gear : Gear
    w : float
        Width parameter in [0, 1].
    curve_options : fit_defs.CurveFitOptions, optional
        Settings of the fit of the other curves.

    Returns
    -------
    list[list[bd.Edge]]
    """
    return [
        [_edge(curve, curve_options) for curve in _active_members(loop)]
        for loop in gear.boundary_at(w)
    ]


def curve_edges(curve: crv.Curve, curve_options=None) -> list[bd.Edge]:
    """Return a curve as edges, one for each member of a chain.

    Lines, arcs and circles stay what they are, see `boundary_edges()`.
    """
    return [_edge(member, curve_options) for member in _active_members(curve)]


def contact_curves(mesh: GearMesh, w: float | None = None) -> bd.Compound:
    """Curves that show the contact of two gears in one section, world frame.

    For viewing or as construction lines in CAD.

    Parameters
    ----------
    mesh : GearMesh
        With gears in their places.
    w : float or None
        Position along the width of gear 1, 0 to 1. None: middle of the common width.
        Slightly below 0 or above 1 puts the curves next to the gears, easier to see.

    Returns
    -------
    bd.Compound
        One child for each curve, with a label and a color: the path of contact and the
        line of action (involute teeth only) of both flank sides, then the reference
        curves of both gears, see `mesh.reference_curves`.
    """
    sides = ("primary", "secondary")
    curves = {}
    if isinstance(mesh.gear1.section.primary_side, INVOLUTE_SIDES):
        for side, curve in zip(sides, mesh.line_of_action(w), strict=True):
            curves[f"line_of_action_{side}"] = (curve, "orange")
    for side, curve in zip(sides, mesh.path_of_contact(w), strict=True):
        curves[f"path_of_contact_{side}"] = (curve, "red")
    colors = {"tip": "blue", "pitch": "gray", "root": "green", "base": "purple"}
    gears = (mesh.gear1, mesh.gear2)
    for number, (gear, w_gear) in enumerate(
        zip(gears, mesh.section_positions(w), strict=True), start=1
    ):
        for name, curve in reference_curves(gear, w_gear).items():
            curves[f"{name}_{number}"] = (curve, colors[name])

    children = []
    for label, (curve, color) in curves.items():
        child = bd.Compound(curve_edges(curve))
        child.label, child.color = label, bd.Color(color)
        children.append(child)
    return bd.Compound(label="contact", children=children)


def _active_members(curve: crv.Curve) -> list[crv.Curve]:
    """Active, non-degenerate members of a curve or chain, nested chains flattened."""
    if isinstance(curve, crv.CurveChain):
        return [m for member in curve.get_segments() for m in _active_members(member)]
    return [curve] if curve.active and curve.length > DELTA else []


def _base_curve(curve: crv.Curve) -> crv.Curve:
    """Unwrap affine TransformedCurve wrappers, which keep lines and arcs."""
    while isinstance(curve, crv.TransformedCurve) and isinstance(
        curve.transform, crv.AffineTransform
    ):
        curve = curve.target_curve
    return curve


def _edge(curve: crv.Curve, curve_options=None) -> bd.Edge:
    """build123d edge of one outline curve: line, arc or circle if it is one."""
    base = _base_curve(curve)
    if isinstance(base, crv.LineCurve):
        return bd.Edge.make_line(tuple(curve(0)), tuple(curve(1)))
    if isinstance(base, crv.ArcCurve):
        start, end = curve(0), curve(1)
        if np.linalg.norm(end - start) > DELTA:
            return bd.Edge.make_three_point_arc(
                tuple(start), tuple(curve(0.5)), tuple(end)
            )
        # full circle, starting at curve(0) and running like the curve
        center = _circumcenter(start, curve(1 / 3), curve(2 / 3))
        normal = np.cross(start - center, curve(0.25) - center)
        plane = bd.Plane(
            origin=tuple(center), x_dir=tuple(start - center), z_dir=tuple(normal)
        )
        return bd.Edge.make_circle(float(np.linalg.norm(start - center)), plane)
    fitted = crv.convert_curve_ratbezier(
        curve, n_points=recommend_n_points(curve), options=curve_options
    )
    return bd.Edge.make_bezier(
        *[bd.Vector(*p) for p in fitted.points], weights=fitted.weights.tolist()
    )


def _circumcenter(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Center of the circle through three points in 3D."""
    ab, ac = b - a, c - a
    n = np.cross(ab, ac)
    return a + (np.cross(n, ab) * np.dot(ac, ac) + np.cross(ac, n) * np.dot(ab, ab)) / (
        2 * np.dot(n, n)
    )
