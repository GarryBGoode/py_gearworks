"""Cycloid gears: teeth drawn by rolling circles."""

from ocp_vscode import show

from py_gearworks import *

# the default rolling circles, with a radius of 2 modules in both gears
default_pair = CycloidGearPair(
    number_of_teeth=(12, 24),
    module=2,
    width=5,
)

# a quarter of the number of teeth makes the root part of the teeth straight
radial_pair = CycloidGearPair(
    number_of_teeth=(12, 24),
    module=2,
    width=5,
    rolling_radius=(12 / 4, 24 / 4),  # modules
    placement=Placement(y=-60),
)

print("Default rolling circles")
print(f"  Center distance: {default_pair.center_distance:.3f} mm")
print(f"  Backlash: {default_pair.backlash.circumferential:.3f} mm")
print(f"  Contact ratio: {default_pair.contact.transverse_ratio():.2f}")
print("Larger rolling circles")
print(f"  Center distance: {radial_pair.center_distance:.3f} mm")
print(f"  Backlash: {radial_pair.backlash.circumferential:.3f} mm")
print(f"  Contact ratio: {radial_pair.contact.transverse_ratio():.2f}")

default_part_1, default_part_2 = default_pair.build_parts()
radial_part_1, radial_part_2 = radial_pair.build_parts()

show(default_part_1, default_part_2, radial_part_1, radial_part_2)
