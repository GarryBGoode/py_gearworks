# Copyright 2026 Gergely Bencsik
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#     http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.


from py_gearworks import *
from ocp_vscode import show, Animation
from copy import deepcopy
from build123d import *
import numpy as np
from scipy.spatial.transform import Rotation as scp_Rotation
from scipy.optimize import minimize

from py_gearworks.pairs.planetary import SpurPlanetarySet

# This example is a bit of a playground for testing planetary gears.
# The goal is to create a set with any number of teeth on the sun and ring
# and insert appropriate number of planets.
# Also there's profile shifts.


n_ring = 91
n_sun = 9
n_planet = 40
num_planets = 3
m = 2

planetset = SpurPlanetarySet(
    number_of_teeth=(n_sun, n_planet, n_ring),
    number_of_planets=num_planets,
    module=m,
    width=15,
    bias=1,
    backlash=0.1,
    backlash_type="along_line_of_action",
    thinning=0,
    profile_shift=(0.5, None, 0.0),
    # None values indicate parameters that will be solved for, to satisfy backlash
    # Multiple None shifts will result in equal value after solving for backlash
)

gears = planetset.build_parts()
gear_sun, planets, gear_ring = planetset.gears()
gear_planet = planets[0]

print(
    f"Ratio sun-ring: {planetset.ratio(driver='sun', fixed='carrier', driven='ring')}"
)
print(f"Ratio sun-carrier: {planetset.ratio(driver='sun', driven='carrier')}")
print(f"Profile shift of planets: {planetset.profile_shift[1]}")
print(f"Contact ratio sun-planet: {planetset.sun_planet.contact.transverse_ratio()}")
print(f"Contact ratio planet-ring: {planetset.planet_ring.contact.transverse_ratio()}")

show(gears)


duration = n_ring
n = duration * 30
time_track = np.linspace(0, duration, n + 1)
gear_sun_track = np.linspace(0, gear_sun.pitch_angle * 180 / np.pi, n + 1) * duration
gear_ring_track = np.linspace(0, -gear_ring.pitch_angle * 180 / np.pi, n + 1) * duration
gear_planet_track = (
    np.linspace(0, -gear_planet.pitch_angle * 180 / np.pi, n + 1) * duration
)

# assign the tracks to the gears
animation = Animation()
animation.add_track("/List/sun", "rz", time_track, gear_sun_track)
animation.add_track("/List/ring", "rz", time_track, gear_ring_track)
for i in range(planetset.targets.number_of_planets):
    animation.add_track(
        f"/List/List/planet{i + 1}", "rz", time_track, gear_planet_track
    )
animation.add_track("/List", "rz", time_track, -gear_ring_track)


animation.animate(speed=1)
