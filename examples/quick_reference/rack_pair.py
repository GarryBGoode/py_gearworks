"""A pinion and a rack."""

from ocp_vscode import show

from py_gearworks import *

pair = SpurRackPair(
    number_of_teeth=(16, 20),
    module=2,
    width=10,
    direction=DOWN,  # the rack is below the pinion
)
pinion_part, rack_part = pair.build_parts()

show(pinion_part, rack_part)
