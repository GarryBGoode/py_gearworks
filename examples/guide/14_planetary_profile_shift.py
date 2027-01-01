"""A planetary set with tooth numbers that don't add up."""

from ocp_vscode import show

from py_gearworks import *

# there is room for planets with (60 - 21) / 2 = 19.5 teeth
planetary = SpurPlanetarySet(
    number_of_teeth=(21, 19, 60),  # sun, planet, ring
    module=2,
    width=10,
    profile_shift=(0, None, 0),  # calculate it for the planets
    rim_thickness=2,
)

print(f"Ratio: {planetary.ratio():.3f}")
print(f"Center distance: {planetary.center_distance:.3f} mm")
print(f"Profile shift of the planets: {planetary.profile_shift[1]:.3f}")

# with a given center distance, two profile shifts have to be calculated
planetary.targets.center_distance = 40.5
planetary.targets.profile_shift = (None, None, 0)
print(f"Center distance: {planetary.center_distance:.3f} mm")
print(f"Profile shift of the sun: {planetary.profile_shift[0]:.3f}")
print(f"Profile shift of the planets: {planetary.profile_shift[1]:.3f}")
print(f"Backlash at the sun: {planetary.sun_planet.backlash.circumferential:.3f} mm")
print(f"Backlash at the ring: {planetary.planet_ring.backlash.circumferential:.3f} mm")

sun, planets, ring = planetary.build_parts()

show(sun, *planets, ring)
