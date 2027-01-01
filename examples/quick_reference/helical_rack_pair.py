"""A helical pinion and a rack."""

from ocp_vscode import show

from py_gearworks import *

pair = HelicalRackPair(
    number_of_teeth=(16, 20),
    module=2,
    width=16,
    helix_angle=20 * DEG2RAD,  # of the pinion, the rack gets the opposite
    direction=DOWN,  # the rack is below the pinion
)
pinion_part, rack_part = pair.build_parts()

show(pinion_part, rack_part)
