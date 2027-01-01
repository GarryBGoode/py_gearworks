"""A rack and its pinion."""

from ocp_vscode import show

from py_gearworks import *

pair = SpurRackPair(
    number_of_teeth=(16, 20),  # pinion, rack
    module=2,
    width=10,
    direction=LEFT,  # the rack is to the left of the pinion
    rim_thickness=2,  # modules, material behind the teeth of the rack
)

print(f"Center distance: {pair.center_distance:.3f} mm")
print(f"Backlash: {pair.backlash.circumferential:.3f} mm")
print(f"Travel for one turn of the pinion: {pair.travel_per_turn:.3f} mm")

# the pinion is at the origin, and the rack is placed on it
pinion_part_1, rack_part_1 = pair.build_parts()

# now the rack is at `placement`, and the pinion has rolled 30 mm along it
pair.targets.placed = "rack"
pair.targets.placement = Placement(x=40)  # of the rack
pair.targets.pinion_travel = 30  # mm
pinion_part_2, rack_part_2 = pair.build_parts()

show(pinion_part_1, rack_part_1, pinion_part_2, rack_part_2)
