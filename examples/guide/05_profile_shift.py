"""Profile shift on a gear with few teeth."""

from ocp_vscode import show

from py_gearworks import *

# without profile shift: the root of the teeth is undercut
gear1 = SpurGear(number_of_teeth=8)

# profile shift moves the teeth outwards, which leaves less undercut
gear2 = SpurGear(number_of_teeth=8, profile_shift=0.3, placement=Placement(x=12))

# more shift: almost no undercut, but the tips get pointed
gear3 = SpurGear(number_of_teeth=8, profile_shift=0.6, placement=Placement(x=24))

# tip_reduction lowers a pointed tip, so it gets wider
gear4 = SpurGear(
    number_of_teeth=8,
    profile_shift=0.6,
    tip_reduction=0.3,
    placement=Placement(x=36),
)

print(f"Tip radius without shift: {gear1.tip_radius():.3f} mm")
print(f"Tip radius with 0.3 shift: {gear2.tip_radius():.3f} mm")
print(f"Tip radius with 0.6 shift: {gear3.tip_radius():.3f} mm")
print(f"Tip radius with 0.6 shift, lowered tip: {gear4.tip_radius():.3f} mm")

part1 = gear1.build_part()
part2 = gear2.build_part()
part3 = gear3.build_part()
part4 = gear4.build_part()

show(part1, part2, part3, part4)
