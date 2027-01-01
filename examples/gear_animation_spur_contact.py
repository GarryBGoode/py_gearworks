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


import py_gearworks as pgw
from build123d import *
from ocp_vscode import *
import numpy as np
from py_gearworks.pairs.involute import SpurGearPair
from py_gearworks.presets import SpurGear
from py_gearworks.engine.domain import Placement

n1 = 7
n2 = 71


pair = SpurGearPair(
    number_of_teeth=(n1, n2),
    width=5,
    profile_shift=(0.45, -0.2),
    module=2.5,
    tip_fillet=0.2,
    bias=1,  # the primary flanks touch, on path_of_contact[0]
)

gear1, gear2 = pair.gears()
gears_list = pair.build_parts()
ref_curves = pair.build_contact_curves(1.01)
path_of_contact = ref_curves.common.path_of_contact[0]
gears = Compound(children=gears_list + (path_of_contact,), label="gears")


show(gears, deviation=0.02, angular_tolerance=0.055)

duration = 4
n = duration * 300
n_pitch = 2
time_track = np.linspace(0, duration, n + 1)
gear1_track = np.linspace(0, -gear1.pitch_angle * 180 / np.pi * n_pitch, n + 1)
gear2_track = np.linspace(0, gear2.pitch_angle * 180 / np.pi * n_pitch, n + 1)
# assign the tracks to the gears
animation = Animation(gears)
animation.add_track("/gears/gear1", "rz", time_track, gear1_track)
animation.add_track("/gears/gear2", "rz", time_track, gear2_track)


# Start animation
animation.animate(speed=1)
