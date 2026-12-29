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

set_port(3939)

gearheight = 10
axis_diameter = 6
port_diameter = 5
gearmodule = 2
wall_thickness = 3
clearence = 0.1

gear1 = pgw.SpurGear(
    number_of_teeth=8,
    module=gearmodule,
    height=gearheight,
    addendum_coefficient=1.0,
    profile_shift=0.3,
    z_anchor=0.5,
)
gear2 = pgw.SpurRingGear(
    number_of_teeth=17,
    module=gearmodule,
    height=gearheight,
    addendum_coefficient=1.2,
    dedendum_coefficient=0.8,
    outside_ring_coefficient=2.2,
    profile_shift=0.3,
    root_fillet=0.1,
    z_anchor=0.5,
    enable_undercut=False,
)


with BuildPart() as gearpart1:
    insert(gear1.build_part())
    with Locations((gear1.center_location_bottom)):
        # notch
        # a rectangular hole on the radius in Y direction
        with Locations((0, axis_diameter / 2, 0)):
            Box(
                length=3,
                width=2,
                height=gearheight,
                mode=Mode.SUBTRACT,
                # location is on the bottom of gear, need to align Z to with MIN
                align=(Align.CENTER, Align.CENTER, Align.MIN),
            )
        # axle hole
        Hole(radius=axis_diameter / 2)

# backlash is specified as a coefficient of module
# clearence is in absolute units, so convert to coefficient of module
gear1.mesh_to(gear2, backlash=clearence / gearmodule, angle_bias=1.0)

gearpart1.part.label = "gear1"
gearpart1.part.location = gear1.center_location_middle


# ring gear needs no modifications
with BuildPart() as gearpart2:
    insert(gear2.build_part())

gearpart2.part.label = "gear2"
# set up rendering colors
gearpart1.part.color = (0.75, 0.75, 0.75)
gearpart2.part.color = (0.6, 0.6, 0.6)


with BuildPart() as housing_base:
    r_outer_gear2 = gear2.max_outside_radius + clearence
    r_outer_wall = r_outer_gear2 + wall_thickness
    # External housing with even-ish wall thickness
    Cylinder(
        radius=r_outer_wall,
        height=gearheight + wall_thickness * 2,
        mode=Mode.ADD,
    )
    Cylinder(radius=r_outer_gear2, height=gearheight, mode=Mode.SUBTRACT)

# split housing base to top and bottom parts
with BuildPart() as housing_bottom:
    insert(housing_base.part.split(tool=Plane.XY, keep=Keep.BOTTOM))
    # axle hole
    with Locations((gear1.center_location_bottom)):
        Hole(radius=axis_diameter / 2)
housing_bottom.part.label = "housing_bottom"

with BuildPart() as crescent:
    with BuildSketch():
        # crescent constructed from ring gear inner (dedendum) circle and
        # gear1 outer (addendum) circle.
        with Locations((gear2.center_location_bottom)):
            Circle(radius=gear2.dedendum_radius - clearence, mode=Mode.ADD)
        with Locations((gear1.center_location_bottom)):
            Circle(radius=gear1.addendum_radius + clearence, mode=Mode.SUBTRACT)
        # cut off the right side sharp tips of crescent
        Rectangle(
            width=gear2.addendum_radius,
            height=2 * gear2.addendum_radius,
            mode=Mode.SUBTRACT,
            align=(Align.MIN, Align.CENTER),
        )
        # fillet for good measure
        fillet(vertices(), radius=1)
    extrude(amount=gearheight / 2, both=True)

crescent.part.label = "crescent"
crescent.part.color = (0.5, 0.5, 0.8)


# indicator sketches
addendum_circle_1 = gear1.build_addendum_circle(z_ratio=1)
addendum_circle_2 = gear2.build_addendum_circle(z_ratio=1)

# dedendum sketches
dedendum_circle_1 = gear1.build_dedendum_circle(z_ratio=1)
dedendum_circle_2 = gear2.build_dedendum_circle(z_ratio=1)


base_circle_1 = gear1.build_base_circle(z_ratio=1)
base_circle_2 = gear2.build_base_circle(z_ratio=1)

# generate lines of contact for the gear pair, and convert to b123d curves for display
# note: pgw.generate_line_of_action() exists, it traces line of action
#  from base circle to base circle

# pgw.generate_line_of_contact() trims line of action to the set of points that are in
#  contact with the gear teeth, and returns the trimmed lines of action
loa1, loa2 = pgw.generate_line_of_contact(gear2, gear1, z_level=1)
# loa1, loa2 are Curve objects, need to convert
line_of_action_1 = pgw.line_to_b123d(loa1)
line_of_action_2 = pgw.line_to_b123d(loa2)
line_of_action_1.label = "line_of_action_1"
line_of_action_2.label = "line_of_action_2"

# coloring
line_of_action_1.color = (1, 0.2, 0.2)
line_of_action_2.color = (1, 0.2, 0.2)
base_circle_1.color = (0, 0, 0)
addendum_circle_1.color = (0, 0, 0)
base_circle_2.color = (0, 0, 0)
addendum_circle_2.color = (0, 0, 0)

# construction of the housing top with channel volumes for oil-flow
channel_thickness = 3
# blocker width is aligned with the distance between the ends of the 2 lines of action
# this is not official pump design advice
blocker_width = max(
    (line_of_action_1 @ 1 - line_of_action_2 @ 1).length,
    (line_of_action_1 @ 0 - line_of_action_2 @ 0).length,
)

with BuildPart() as housing_top:
    insert(housing_base.part.split(tool=Plane.XY, keep=Keep.TOP))

    # main cavity + horizontal blocker
    # the center_location_top is a location object that moves and rotates with the gear,
    # but we only need the position here
    with Locations(Location(gear2.center_location_top.position)):
        Cylinder(
            radius=r_outer_wall,
            height=channel_thickness + wall_thickness,
            mode=Mode.ADD,
            align=(Align.CENTER, Align.CENTER, Align.MIN),
        )
        Cylinder(
            radius=gear2.addendum_radius,
            height=channel_thickness,
            mode=Mode.SUBTRACT,
            align=(Align.CENTER, Align.CENTER, Align.MIN),
        )
        # horizontal blocker
        Box(
            length=gear2.addendum_radius * 2,
            width=blocker_width,
            height=channel_thickness,
            mode=Mode.ADD,
            align=(Align.CENTER, Align.CENTER, Align.MIN),
        )
    # axle support
    # top location is aligned with gear rotation, but only using position here
    with Locations(Location(gear1.center_location_top.position)):
        r = axis_diameter / 2 + wall_thickness
        Cylinder(
            radius=r,
            height=channel_thickness,
            mode=Mode.ADD,
            align=(Align.CENTER, Align.CENTER, Align.MIN),
        )
        Box(
            length=2 * r,
            width=2 * r,
            height=channel_thickness,
            mode=Mode.ADD,
            align=(Align.MAX, Align.CENTER, Align.MIN),
        )
    with BuildSketch(Location(gear2.center_location_top.position)):
        Circle(radius=gear2.addendum_radius, mode=Mode.ADD)
        Rectangle(
            width=gear2.addendum_radius,
            height=gear2.addendum_radius * 2,
            align=(Align.MAX, Align.CENTER),
            mode=Mode.INTERSECT,
        )
    extrude(amount=channel_thickness)
    r_hole = (gear1.addendum_radius + gear2.dedendum_radius) / 2
    ax_offs = (gear1.center - gear2.center)[0]
    with Locations([(ax_offs / 2, r_hole, 0), (ax_offs / 2, -r_hole, 0)]):
        Hole(radius=port_diameter / 2)

    with Locations(Location(gear1.center_location_top)):
        # axle pocket, should not go all the way through
        Cylinder(
            radius=axis_diameter / 2,
            height=channel_thickness,
            mode=Mode.SUBTRACT,
            align=(Align.CENTER, Align.CENTER, Align.MIN),
        )
housing_top.part.label = "housing_top"

# necessary collector for animation
anim_collector = Compound(
    children=(
        [
            gearpart1.part,
            gearpart2.part,
            housing_bottom.part,
            crescent.part,
            housing_top.part,
            line_of_action_1,
            line_of_action_2,
            addendum_circle_1,
            dedendum_circle_2,
        ]
    ),
    label="assembly",
)

# display the assembly and animate the gears
show(anim_collector, deviation=0.1)


# animation setup
# seconds of animation
duration = 2
# 30 frames per second
n = duration * 30
time_track = np.linspace(0, duration, n + 1)
# gear rotation tracks, using pitch angle to get the correct rotation
# animation will shift 1 pitch per second, forming a perfect animation loop
# animation rotation 'rz' needs degrees, so convert from radians to degrees
gear1_track = np.linspace(0, gear1.pitch_angle * 180 / np.pi, n + 1) * duration
gear2_track = np.linspace(0, gear2.pitch_angle * 180 / np.pi, n + 1) * duration
animation1 = Animation(anim_collector)
animation1.add_track("/assembly/gear1", "rz", time_track, gear1_track)
animation1.add_track("/assembly/gear2", "rz", time_track, gear2_track)

animation1.animate(speed=1)
