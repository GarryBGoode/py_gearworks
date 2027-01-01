"""Two spiral bevel gears."""

from ocp_vscode import show

from py_gearworks import *

pair = BevelGearPair(
    number_of_teeth=(13, 32),
    module=2,
    width=10,
    shaft_angle=90 * DEG2RAD,
    direction=UP,  # from gear 1 to the meshing teeth
    spiral_angle=30 * DEG2RAD,  # of gear 1, gear 2 gets the opposite
    trace_curvature=0.1,  # module / radius, 0 makes the teeth straight
)
gear_part_1, gear_part_2 = pair.build_parts()

show(gear_part_1, gear_part_2)
