"""Two straight bevel gears."""

from ocp_vscode import show

from py_gearworks import *

pair = BevelGearPair(
    number_of_teeth=(13, 32),
    module=2,
    width=10,
    shaft_angle=90 * DEG2RAD,
    direction=UP,  # from gear 1 to the meshing teeth
)
gear_part_1, gear_part_2 = pair.build_parts()

show(gear_part_1, gear_part_2)
