"""A pinion inside a ring gear."""

from ocp_vscode import show

from py_gearworks import *

pair = SpurRingPair(
    number_of_teeth=(20, 60),  # pinion, ring
    module=2,
    width=10,
    rim_thickness=2,  # modules, material around the teeth of the ring
)

print(f"Center distance: {pair.center_distance:.3f} mm")
print(f"Backlash: {pair.backlash.circumferential:.3f} mm")

# the pinion is at the origin by default, move it so that the ring is there
pair.targets.placement = Placement(x=-pair.center_distance)

pinion, ring = pair.gears()
print(f"Tip radius of the ring: {ring.tip_radius():.1f} mm")
print(f"Root radius of the ring: {ring.root_radius():.1f} mm")

pinion_part, ring_part = pair.build_parts()

# in a ring, a larger center distance makes the backlash smaller
pair.targets.center_distance = 40.1
pair.targets.backlash = None
print(f"Backlash at 40.1 mm: {pair.backlash.circumferential:.3f} mm")

show(pinion_part, ring_part)
