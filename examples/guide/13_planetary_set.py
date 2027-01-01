"""A planetary set: a sun, planets and a ring."""

from ocp_vscode import show

from py_gearworks import *

planetary = SpurPlanetarySet(
    number_of_teeth=(24, 18, 60),  # sun, planet, ring
    module=2,
    width=10,
    number_of_planets=4,
    rim_thickness=2,  # modules, material around the teeth of the ring
)

print(f"Center distance: {planetary.center_distance:.3f} mm")
print(f"Largest number of planets: {planetary.max_number_of_planets}")

# the ring is fixed, the sun drives the carrier (the part that holds the planets)
ratio = planetary.ratio(driver="sun", driven="carrier", fixed="ring")
print(f"Sun to carrier, fixed ring: {ratio:.3f}")

# the carrier is fixed, the sun drives the ring
ratio = planetary.ratio(driver="sun", driven="ring", fixed="carrier")
print(f"Sun to ring, fixed carrier: {ratio:.3f}")

# the speed of every part, if the sun turns at 1000 rpm and the ring is fixed
speeds = planetary.speeds(sun=1000, ring=0)
print(f"Speed of the carrier: {speeds.carrier:.1f} rpm")
print(f"Speed of the planets: {speeds.planet:.1f} rpm")

# planets is a tuple with the four parts
sun, planets, ring = planetary.build_parts()

print(f"Angles of 4 planets: {(planetary.planet_angles * RAD2DEG).round(2)}")
planetary.targets.number_of_planets = 5
print(f"Angles of 5 planets: {(planetary.planet_angles * RAD2DEG).round(2)}")

show(sun, *planets, ring)
