"""A first gear: a spur gear as a build123d Part."""

from ocp_vscode import show

from py_gearworks import *

gear = SpurGear(
    number_of_teeth=20,
    module=2,  # mm
    width=10,  # mm
)

print(f"Pitch radius: {gear.pitch_radius():.1f} mm")
print(f"Tip radius: {gear.tip_radius():.1f} mm")
print(f"Root radius: {gear.root_radius():.1f} mm")

# the gear is only a description until now, this makes the solid
gear_part = gear.build_part()

show(gear_part)
