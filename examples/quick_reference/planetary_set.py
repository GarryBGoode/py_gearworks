"""A planetary set."""

from ocp_vscode import show

from py_gearworks import *

planetary = SpurPlanetarySet(
    number_of_teeth=(24, 18, 60),  # sun, planet, ring
    module=2,
    width=10,
    number_of_planets=4,
)
sun_part, planet_parts, ring_part = planetary.build_parts()

show(sun_part, *planet_parts, ring_part)
