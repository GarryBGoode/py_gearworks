"""A pinion in a ring gear."""

from ocp_vscode import show

from py_gearworks import *

pair = SpurRingPair(number_of_teeth=(20, 60), module=2, width=10)
pinion_part, ring_part = pair.build_parts()

show(pinion_part, ring_part)
