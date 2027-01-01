"""Two cycloid gears."""

from ocp_vscode import show

from py_gearworks import *

pair = CycloidGearPair(number_of_teeth=(12, 24), module=2, width=5)
gear_part_1, gear_part_2 = pair.build_parts()

show(gear_part_1, gear_part_2)
