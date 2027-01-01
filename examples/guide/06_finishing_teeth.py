"""Fillets, chamfers and crowning on the teeth."""

from ocp_vscode import show

from py_gearworks import *

# sharp tips, and the root that a rack cutter makes
gear1 = SpurGear(number_of_teeth=12, width=4)

# rounded tips
gear2 = SpurGear(number_of_teeth=12, width=4, tip_fillet=0.2, placement=Placement(x=16))

# chamfered tips
gear3 = SpurGear(
    number_of_teeth=12, width=4, tip_chamfer=0.2, placement=Placement(x=32)
)

# a root with fillets of a given radius, instead of the cutter's
# with only 8 teeth, where the difference is easy to see
gear4 = SpurGear(
    number_of_teeth=8, width=4, root_fillet=0.3, placement=Placement(y=-16)
)

# chamfer around the teeth on both end faces
gear5 = SpurGear(
    number_of_teeth=12, width=4, end_chamfer=0.2, placement=Placement(x=16, y=-16)
)

# crowning: the teeth are a bit thinner at both ends
# crowning=0.2 is extreme, only used for visual demonstration here
gear6 = SpurGear(
    number_of_teeth=12, width=4, crowning=0.2, placement=Placement(x=32, y=-16)
)

part1 = gear1.build_part()
part2 = gear2.build_part()
part3 = gear3.build_part()
part4 = gear4.build_part()
part5 = gear5.build_part()
part6 = gear6.build_part()

show(part1, part2, part3, part4, part5, part6)
