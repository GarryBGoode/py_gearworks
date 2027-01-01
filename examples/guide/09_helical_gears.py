"""Helical and herringbone gears."""

from ocp_vscode import show

from py_gearworks import *

spur_pair = SpurGearPair(number_of_teeth=(12, 24), module=2, width=16)

helical_pair = HelicalGearPair(
    number_of_teeth=(12, 24),
    module=2,  # the normal module, measured perpendicular to the teeth
    width=16,
    helix_angle=20 * DEG2RAD,  # of gear 1, gear 2 gets the opposite
    placement=Placement(y=-60),
)

herringbone_pair = HelicalGearPair(
    number_of_teeth=(12, 24),
    module=2,
    width=16,
    helix_angle=20 * DEG2RAD,
    herringbone=True,
    placement=Placement(y=-120),
)

print(f"Center distance, spur: {spur_pair.center_distance:.3f} mm")
print(f"Center distance, helical: {helical_pair.center_distance:.3f} mm")
print(f"Center distance, herringbone: {herringbone_pair.center_distance:.3f} mm")

gear1, gear2 = helical_pair.gears()
print(f"Helix angle of gear 1: {gear1.nominal.helix_angle * RAD2DEG:.0f} degrees")
print(f"Helix angle of gear 2: {gear2.nominal.helix_angle * RAD2DEG:.0f} degrees")
print(f"Transverse module: {gear1.scale:.4f} mm")

# how many pairs of teeth are in contact on average
print(f"Contact ratio, spur: {spur_pair.contact.total_ratio():.2f}")
print(f"Contact ratio, helical: {helical_pair.contact.total_ratio():.2f}")
print(f"Contact ratio, herringbone: {herringbone_pair.contact.total_ratio():.2f}")

spur_part_1, spur_part_2 = spur_pair.build_parts()
helical_part_1, helical_part_2 = helical_pair.build_parts()
herringbone_part_1, herringbone_part_2 = herringbone_pair.build_parts()

show(
    spur_part_1,
    spur_part_2,
    helical_part_1,
    helical_part_2,
    herringbone_part_1,
    herringbone_part_2,
)
