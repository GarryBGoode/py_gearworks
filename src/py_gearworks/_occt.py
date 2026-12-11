# Copyright 2026 Gergely Bencsik
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
# http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""The Open CASCADE names py_gearworks uses directly, taken from whichever Python
binding the installed build123d is built on.

build123d is moving from OCP (cadquery-ocp) to nanocct. Both bind the same OCCT
classes, and shapes from one binding cannot be passed to the other, so the binding
is chosen to match build123d's own, not by what happens to be installed.

The calls py_gearworks makes (constructors, Build/Perform, Modified, the TopoDS
casts) have the same signature in both bindings. What differs is only where some
names live, which is handled here:

- TopoDS casts: a class with static methods in OCP, a module of functions in nanocct.
- List of shapes: TopTools_ListOfShape (OCP 7.x), OCP.collections.List_TopoDS_Shape
  (OCP 8.x), NCollection_List[TopoDS_Shape] (nanocct).
"""

import build123d as bd

#: "OCP" or "nanocct": the top-level package of build123d's gp_Vec
#: (OCP reports e.g. "OCP.OCP.gp", nanocct "nanocct.gp").
BINDING = type(bd.Vector(0, 0, 0).wrapped).__module__.partition(".")[0]

if BINDING == "nanocct":
    from nanocct.BRepAlgoAPI import BRepAlgoAPI_BuilderAlgo
    from nanocct.BRepBuilderAPI import (
        BRepBuilderAPI_MakeFace,
        BRepBuilderAPI_MakeSolid,
        BRepBuilderAPI_MakeWire,
        BRepBuilderAPI_Sewing,
    )
    from nanocct.BRepPrimAPI import BRepPrimAPI_MakePrism
    from nanocct.ShapeFix import ShapeFix_Face, ShapeFix_Solid
    from nanocct.TopAbs import TopAbs_SHELL
    import nanocct.TopoDS as TopoDS
    from nanocct.TopoDS import TopoDS_Shape
    from nanocct.NCollection import NCollection_List
    from nanocct.gp import gp_Ax3, gp_Dir, gp_Pln, gp_Pnt, gp_Sphere, gp_Vec

    def new_shape_list():
        """An empty OCCT list of shapes (TopTools_ListOfShape)."""
        return NCollection_List[TopoDS_Shape]()

elif BINDING == "OCP":
    from OCP.BRepAlgoAPI import BRepAlgoAPI_BuilderAlgo
    from OCP.BRepBuilderAPI import (
        BRepBuilderAPI_MakeFace,
        BRepBuilderAPI_MakeSolid,
        BRepBuilderAPI_MakeWire,
        BRepBuilderAPI_Sewing,
    )
    from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
    from OCP.ShapeFix import ShapeFix_Face, ShapeFix_Solid
    from OCP.TopAbs import TopAbs_SHELL
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Ax3, gp_Dir, gp_Pln, gp_Pnt, gp_Sphere, gp_Vec

    try:
        # OCP >= 8.0 (OCCT 8) moved the NCollection list bindings to OCP.collections
        from OCP.collections import List_TopoDS_Shape as _ShapeList
    except ImportError:
        from OCP.TopTools import TopTools_ListOfShape as _ShapeList

    def new_shape_list():
        """An empty OCCT list of shapes (TopTools_ListOfShape)."""
        return _ShapeList()

else:
    raise ImportError(
        f"py_gearworks does not recognize the OCCT binding of build123d "
        f"{bd.__version__} ({BINDING!r}); OCP and nanocct are supported."
    )

__all__ = [
    "BINDING",
    "BRepAlgoAPI_BuilderAlgo",
    "BRepBuilderAPI_MakeFace",
    "BRepBuilderAPI_MakeSolid",
    "BRepBuilderAPI_MakeWire",
    "BRepBuilderAPI_Sewing",
    "BRepPrimAPI_MakePrism",
    "ShapeFix_Face",
    "ShapeFix_Solid",
    "TopAbs_SHELL",
    "TopoDS",
    "gp_Ax3",
    "gp_Dir",
    "gp_Pln",
    "gp_Pnt",
    "gp_Sphere",
    "gp_Vec",
    "new_shape_list",
]
