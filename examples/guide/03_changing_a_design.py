"""Changing a pair of gears: inputs are in targets, results are on the pair."""

from ocp_vscode import show

from py_gearworks import *

pair = SpurGearPair(number_of_teeth=(12, 24), module=2, width=10)
print("First design")
print(f"  Center distance: {pair.center_distance:.3f} mm")

# parts of the first design
first_part_1, first_part_2 = pair.build_parts()

# profile shift makes the small gear stronger, the center distance follows
pair.targets.profile_shift = (0.3, 0)
print("Gear 1 shifted")
print(f"  Center distance: {pair.center_distance:.3f} mm")

# the shafts have to be 37 mm apart: calculate the profile shift of gear 2 for that
pair.targets.center_distance = 37
pair.targets.profile_shift = (0.3, None)
print("Center distance given")
print(f"  Center distance: {pair.center_distance:.3f} mm")
print(f"  Profile shift of gear 2, target: {pair.targets.profile_shift[1]}")
print(f"  Profile shift of gear 2, result: {pair.profile_shift[1]:.3f}")

# the first parts don't change, so build new ones, next to them
pair.targets.placement = Placement(y=-60)
new_part_1, new_part_2 = pair.build_parts()

show(first_part_1, first_part_2, new_part_1, new_part_2)
