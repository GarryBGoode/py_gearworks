# Copyright 2026 Gergely Bencsik
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
# http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.


from build123d import *
from ocp_vscode import *
import numpy as np
from py_gearworks.defs import DOWN, UP, LEFT
from py_gearworks.engine import Placement
from py_gearworks.pairs import BevelGearPair

n1 = 23
n2 = 13

pair = BevelGearPair(
    number_of_teeth=(n1, n2),
    width=5,
    spiral_angle=-np.pi / 6,
    trace_curvature=-0.08,
    profile_shift=(-0.21, 0.21),
    backlash=0.1,
    bias=-1,  # the secondary flanks touch: gear 1 drives anti-clockwise
    direction=LEFT,
    # placement=Placement(x=n1 / 2),
)
gear1, gear2 = pair.gears()


def make_animated_gear(gear, label):
    """Build a gear with a bore, in a Compound that is located on the gear axis.

    build_part() returns the gear in its place, but with a location at the world origin.
    Animations rotate an object around its own location, so the gear is moved back to
    its own frame, and the Compound is moved to the place of the gear.
    """
    location = gear.center_location(0)
    part = gear.build_part() - gear.face_location(1) * Cylinder(2, 10)
    compound = Compound(children=[location.inverse() * part.solid()], label=label)
    compound.location = location
    return compound


a_gear1 = make_animated_gear(gear1, "gear1")
a_gear2 = make_animated_gear(gear2, "gear2")

# 1% below the bottom face for rendering reasons, otherwise the curves partially collide
# with the gear surfaces and render incorrectly
contact_curves = pair.build_contact_curves(-0.01)
path_primary, path_secondary = contact_curves.common.path_of_contact
path_primary.color = Color("red")
path_secondary.color = Color("blue")
circles1, circles2 = contact_curves.circles

print(f"Contact ratio: {pair.contact.transverse_ratio(0):.3f}")

gears = Compound(
    children=[
        a_gear1,
        a_gear2,
        path_primary,
        path_secondary,
        circles1.tip,
        circles1.root,
        circles2.tip,
        circles2.root,
    ],
    label="gears",
)
show(gears)

duration = 2
n = duration * 30
time_track = np.linspace(0, duration, n + 1)
gear1_track = np.linspace(0, gear1.pitch_angle * 180 / np.pi, n + 1) * duration
gear2_track = np.linspace(0, -gear2.pitch_angle * 180 / np.pi, n + 1) * duration
# assign the tracks to the gears
animation = Animation(gears)
animation.add_track("/gears/gear1", "rz", time_track, gear1_track)
animation.add_track("/gears/gear2", "rz", time_track, gear2_track)

# Animations have a limitation that the movement can only be translation or rotation
# along a principal axis - see "rz" above.
# However, if a build123d location is applied to the compound, the animation will
# respect that location - which may include complex translation and re-orientation.
# That is why make_animated_gear() puts the location of the gear on the Compound.


# Start animation
animation.animate(speed=1)


# Used for generating screenshots for documentation via tcv_screenshots
def main():
    from tcv_screenshots import save_model, get_saved_models

    N_saver = 30
    angle_1 = gear1.pitch_angle * 180 / np.pi / N_saver
    angle_2 = gear2.pitch_angle * 180 / np.pi / N_saver
    location_1 = gear1.center_location(0)
    location_2 = gear2.center_location(0)

    for k in range(N_saver):
        b_gear1 = (
            location_1 * Rotation((0, 0, -angle_1 * k)) * location_1.inverse() * a_gear1
        )
        b_gear2 = (
            location_2 * Rotation((0, 0, angle_2 * k)) * location_2.inverse() * a_gear2
        )
        gears = Compound(children=[b_gear1, b_gear2], label="gears")

        save_model(
            gears,
            f"bevelgears_{k:02d}",
            {
                "cadWidth": 800,
                "height": 600,
                "position": (20, -20, 15),
                "target": (0, 0, 5),
                "zoom": 1.5,
            },
        )
    return get_saved_models()
