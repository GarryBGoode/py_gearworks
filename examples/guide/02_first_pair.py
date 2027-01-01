"""A first pair of gears: two spur gears in mesh."""

from ocp_vscode import show

from py_gearworks import *

pair = SpurGearPair(
    number_of_teeth=(12, 24),  # a tuple has one value for each gear
    module=2,  # mm, a single value is for both gears
    width=(10, 8),  # mm
    direction=RIGHT,  # gear 2 is to the right of gear 1
)

print(f"Center distance: {pair.center_distance:.3f} mm")
# there is backlash by default: the teeth are a bit thinner than the theoretical ones
print(f"Backlash: {pair.backlash.circumferential:.3f} mm")

# build123d Parts, already in their places
gear_part_1, gear_part_2 = pair.build_parts()

show(gear_part_1, gear_part_2)
