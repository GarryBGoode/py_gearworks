"""Backlash and center distance of a pair with profile shift."""

from ocp_vscode import show

from py_gearworks import *

# full teeth without backlash: the exact center distance is calculated
tight_pair = SpurGearPair(
    number_of_teeth=(12, 24),
    module=2,
    profile_shift=(0.4, 0),
    thinning=0,  # the teeth are not made thinner
    backlash=0,
)
print(f"No backlash: center distance {tight_pair.center_distance:.3f} mm")

# the simple estimate, 36 mm + 0.4 * module, is a bit too far apart
estimated_pair = SpurGearPair(
    number_of_teeth=(12, 24),
    module=2,
    profile_shift=(0.4, 0),
    thinning=0,
    center_distance=36.8,
    backlash=None,  # not prescribed, it is what the center distance gives
)
print(f"Center distance 36.8 mm: backlash {estimated_pair.backlash.normal:.3f} mm")

# way 1: the teeth are given, the gears move apart
moved_pair = SpurGearPair(
    number_of_teeth=(12, 24),
    module=2,
    profile_shift=(0.4, 0),
    thinning=0,
    backlash=0.2,
    backlash_type="normal",  # 0.2 mm between the teeth
)
print(f"Moved apart: center distance {moved_pair.center_distance:.3f} mm")

# way 2: the center distance is given, the teeth get thinner
thinner_pair = SpurGearPair(
    number_of_teeth=(12, 24),
    module=2,
    profile_shift=(0.4, 0),
    thinning=None,  # calculated
    center_distance=36.7,
    backlash=0.2,
    backlash_type="normal",
)
print(f"Thinner teeth: thinning {thinner_pair.thinning[0]:.4f} modules")

# way 3: the center distance and the thinning are given, a profile shift is calculated
shifted_pair = SpurGearPair(
    number_of_teeth=(12, 24),
    module=2,
    profile_shift=(0.4, None),  # calculated for gear 2
    thinning=0,
    center_distance=36.7,
    backlash=0.2,
    backlash_type="normal",
)
print(f"Shifted: profile shift of gear 2 is {shifted_pair.profile_shift[1]:.3f}")

# the result can be read in every unit
backlash = moved_pair.backlash
print(f"normal: {backlash.normal:.4f} mm")
print(f"along_line_of_action: {backlash.along_line_of_action:.4f} mm")
print(f"circumferential: {backlash.circumferential:.4f} mm")
print(f"coefficient: {backlash.coefficient:.4f} modules")
print(f"angle1: {backlash.angle1:.4f} rad")
print(f"angle2: {backlash.angle2:.4f} rad")
print(f"radial: {backlash.radial:.4f} mm")

gear_part_1, gear_part_2 = moved_pair.build_parts()

show(gear_part_1, gear_part_2)
