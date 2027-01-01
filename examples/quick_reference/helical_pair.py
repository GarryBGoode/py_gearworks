"""Two helical gears."""

from ocp_vscode import show

from py_gearworks import *

pair = HelicalGearPair(
    number_of_teeth=(12, 24),
    module=2,
    width=16,
    helix_angle=20 * DEG2RAD,  # of gear 1, gear 2 gets the opposite
)
gear_part_1, gear_part_2 = pair.build_parts()

show(gear_part_1, gear_part_2)
