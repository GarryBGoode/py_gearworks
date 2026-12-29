"""Fast builders for wires, faces and solids, with OCCT directly."""

from collections.abc import Callable

import build123d as bd

from py_gearworks._occt import (
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakeSolid,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Sewing,
    ShapeFix_Face,
    ShapeFix_Solid,
    TopAbs_SHELL,
    TopoDS,
    gp_Dir,
    gp_Pln,
    gp_Pnt,
)


def make_wire_ordered(edges: list[bd.Edge]) -> bd.Wire:
    """Join edges that are already ordered head-to-tail into a Wire.

    Skips the edge sorting and cleaning of bd.Wire(), falls back to it on failure.
    """
    wire_builder = BRepBuilderAPI_MakeWire()
    for edge in edges:
        wire_builder.Add(edge.wrapped)
    if wire_builder.IsDone():
        return bd.Wire(wire_builder.Wire())
    return bd.Wire(edges)


def make_planar_face(z: float, outer_wire: bd.Wire, inner_wires=()) -> bd.Face:
    """Make a face on the XY plane offset to z.

    Skips the planarity search and wire fixing of bd.Face(), since the plane is known.
    """
    plane = gp_Pln(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1))
    face_builder = BRepBuilderAPI_MakeFace(plane, outer_wire.wrapped, True)
    if not inner_wires:
        return bd.Face(face_builder.Face())
    for inner_wire in inner_wires:
        face_builder.Add(inner_wire.wrapped)
    # inner wires need to be oriented opposite to outer wire
    face_fix = ShapeFix_Face(face_builder.Face())
    face_fix.FixOrientation()
    face_fix.Perform()
    return bd.Face(TopoDS.Face(face_fix.Result()))


def solid_from_faces(
    faces: list[bd.Face],
    ref_face: bd.Face,
    outward: Callable[[bd.Vector], bd.Vector],
) -> bd.Solid:
    """Sew faces into a closed Solid.

    Its orientation is set via ref_face, whose outward direction at a point p is known
    to be outward(p). This avoids the costly point classification of ShapeFix_Solid.

    Raises
    ------
    RuntimeError
        If the faces don't form a single closed shell.
    """
    sewing = BRepBuilderAPI_Sewing()
    for face in faces:
        sewing.Add(face.wrapped)
    sewing.Perform()
    sewed_shape = sewing.SewedShape()
    if sewed_shape.ShapeType() != TopAbs_SHELL or sewing.NbFreeEdges() > 0:
        # debug data, visualize e.g. with ocp_vscode show(sewed, free_edges)
        free_edges = [
            bd.Edge(sewing.FreeEdge(i)) for i in range(1, sewing.NbFreeEdges() + 1)
        ]
        multiple_edges = [
            bd.Edge(sewing.MultipleEdge(i))
            for i in range(1, sewing.NbMultipleEdges() + 1)
        ]
        if sewed_shape.ShapeType() == TopAbs_SHELL:
            sewed = bd.Shell(TopoDS.Shell(sewed_shape))
        else:
            sewed = bd.Compound(sewed_shape)
        error = RuntimeError(
            "Sewing faces did not result in a closed shell, "
            f"found {len(free_edges)} free edges, "
            f"{len(multiple_edges)} multiple edges."
        )
        error.free_edges = free_edges
        error.multiple_edges = multiple_edges
        error.sewed_shape = sewed
        raise error
    shell = TopoDS.Shell(sewed_shape)
    solid = BRepBuilderAPI_MakeSolid(shell).Solid()

    ref_sewn = sewing.Modified(ref_face.wrapped)
    for face in bd.Solid(solid).faces():
        if face.wrapped.IsSame(ref_sewn):
            normal = face.normal_at(0.5, 0.5)
            if normal.dot(outward(face.position_at(0.5, 0.5))) < 0:
                solid.Reverse()
            return bd.Solid(solid)

    # reference face not found, fall back to the slow but robust method
    return bd.Solid(ShapeFix_Solid().SolidFromShell(shell))
