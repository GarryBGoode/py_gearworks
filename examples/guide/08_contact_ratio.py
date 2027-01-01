"""Contact ratio: how many pairs of teeth are in contact on average."""

from ocp_vscode import show

from py_gearworks import *

# an undercut pinion
undercut_pair = SpurGearPair(
    number_of_teeth=(8, 24),
    module=2,
    width=5,
    thinning=0,
    backlash=0,
)
undercut_ratio = undercut_pair.contact.transverse_ratio()
print(f"No profile shift: contact ratio {undercut_ratio:.2f}")

# the same with profile shift on the pinion
shifted_pair = SpurGearPair(
    number_of_teeth=(8, 24),
    module=2,
    width=5,
    profile_shift=(0.5, 0),
    thinning=0,
    backlash=0,
)
shifted_ratio = shifted_pair.contact.transverse_ratio()
print(f"Profile shift 0.5: contact ratio {shifted_ratio:.2f}")

# backlash from moving the gears apart costs contact ratio
apart_pair = SpurGearPair(
    number_of_teeth=(8, 24),
    module=2,
    width=5,
    profile_shift=(0.5, 0),
    thinning=0,
    backlash=0.3,
    backlash_type="normal",
)
apart_ratio = apart_pair.contact.transverse_ratio()
print(f"With 0.3 mm backlash: contact ratio {apart_ratio:.2f}")

gear_part_1, gear_part_2 = shifted_pair.build_parts()

# where the teeth touch, and the circles of the gears. The top face is at w=1, a bit
# more puts the curves above it
contact_curves = shifted_pair.build_contact_curves(w=1.01)

show(gear_part_1, gear_part_2, contact_curves.compound())
