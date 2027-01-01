"""From a gear to a machine part: hub, bore, keyway and export."""

from build123d import Align, Box, Cylinder, ExportDXF, export_step
from ocp_vscode import show

from py_gearworks import *

gear = SpurGear(
    number_of_teeth=20,
    module=2,
    width=10,
    # moved in x, and turned around the X axis so that the gear stands upright
    placement=Placement(x=50, roll=90 * DEG2RAD),
)

# locations on the axis of the gear: 0 is the bottom face, 1 is the top face
bottom = gear.center_location(0)
top = gear.center_location(1)

# these start at their location and extend along the axis of the gear
from_bottom = (Align.CENTER, Align.CENTER, Align.MIN)
hub = top * Cylinder(radius=10, height=8, align=from_bottom)
bore = bottom * Cylinder(radius=5, height=18, align=from_bottom)

# 3 mm wide, its bottom is 6.4 mm from the axis, in the direction of a tooth
keyway = bottom * Box(6.4, 3, 18, align=(Align.MIN, Align.CENTER, Align.MIN))

gear_part = gear.build_part() + hub - bore - keyway

export_step(gear_part, "gear.step")

# The outline for a laser cutter. It has to be in the XY plane, so no placement here.
flat_gear = SpurGear(number_of_teeth=20, module=2)
exporter = ExportDXF()
exporter.add_shape(flat_gear.boundary_wires())
exporter.write("gear_outline.dxf")

show(gear_part)
