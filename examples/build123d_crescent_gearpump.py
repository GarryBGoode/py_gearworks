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

"""An internal gear pump, with parts that are made from the curves of the gears."""

import numpy as np
from build123d import (
    Align,
    Box,
    Circle,
    Cylinder,
    PolarLocations,
    Polygon,
    Pos,
    Rectangle,
    extrude,
    fillet,
)
from ocp_vscode import show

from py_gearworks import *
from py_gearworks.output.animation import animate_gears

# Lengths are in mm
module = 2
width = 10
profile_shift = 0.3  # of the pinion, modules. The ring has the opposite.
radial_clearance = 0.05  # around the ring, and between the teeth and the crescent
axial_clearance = 0.02  # on each side of the gears
sealed_teeth = 5  # of the pinion, on the crescent
shaft_diameter = 10
seal_diameter, seal_width = 22, 7  # shaft seal
port_diameter = 8
pocket_depth = 4  # of the inlet and the outlet in the cover
wall = 4
rim = 10  # wall around the ring gear, with the bolts in it
bolt_hole, number_of_bolts = 5.5, 6

from_bottom = (Align.CENTER, Align.CENTER, Align.MIN)

# ---- Gears ----
pair = SpurRingPair(
    number_of_teeth=(13, 20),  # pinion, ring
    module=module,
    width=width,
    profile_shift=(profile_shift, -profile_shift),
    addendum_coefficient=(1, 0.8),  # shorter ring teeth, to avoid a collision
    rim_thickness=2,  # modules
    direction=LEFT,  # the teeth mesh on the right side
    bias=-1,  # the teeth touch on the side where the pinion drives counterclockwise
)
center_distance = pair.center_distance
pinion_teeth, ring_teeth = pair.targets.number_of_teeth
pressure_angle = pair.working_pressure_angle

# The axis of the ring is at the origin. The gears are turned so that two pairs of teeth
# touch, at the same distance from the pitch point: half a tooth pitch before and after it.
# The secondary sides of the teeth touch with this bias.
crossing_side = pair.contact.crossings().secondary
turn = (0.5 + crossing_side.phase_offset) * crossing_side.turn_per_phase
pair.targets.placement = Placement(x=center_distance)
pair = pair.turned(turn)
pinion, ring = pair.gears()
pinion_blank, ring_part = pair.build_parts()

# The bore and the keyway are cut with the axis of the pinion at the origin. Then the
# part is moved to its place, so the animation turns it around its own axis.
pinion_location = pinion.center_location(0)
pinion_part = pinion_location.inverse() * pinion_blank
pinion_part -= Cylinder(shaft_diameter / 2, width, align=from_bottom)
pinion_part -= Box(
    shaft_diameter / 2 + 1.4, 3, width, align=(Align.MIN, Align.CENTER, Align.MIN)
)
pinion_part = pinion_location * pinion_part
pinion_part.label = "gear1"
pinion_part.color = "lightblue"
ring_part.color = "lightgreen"


# ---- Shapes from the gears ----
pinion_axis = Pos(center_distance, 0)

# The sector where the crescent seals the teeth, seen from the pinion
angle = sealed_teeth * pinion.pitch_angle / 2
far = 3 * ring.root_radius()
sector = pinion_axis * Polygon(
    (0, 0),
    (-far * np.cos(angle), far * np.sin(angle)),
    (-far, 0),
    (-far * np.cos(angle), -far * np.sin(angle)),
    align=None,
)

# The crescent fills the space between the tip circles
crescent = Circle(ring.tip_radius() - radial_clearance)
crescent -= pinion_axis * Circle(pinion.tip_radius() + radial_clearance)
crescent &= sector
crescent = fillet(crescent.vertices(), 0.5)

# The land separates the inlet and the outlet where the teeth mesh. The contacts are
# one base pitch apart on the path of contact, and the edges of the land go through
# them. On a narrower land the oil leaks back, on a wider one it is trapped between the
# teeth.
base_pitch = pinion.pitch_angle * pinion.circles().base.radius
land_width = base_pitch * np.cos(pressure_angle)
land = Rectangle(far, land_width, align=(Align.MIN, Align.CENTER))

# The inlet and the outlet open the tooth spaces everywhere else
pockets = Circle(ring.root_radius()) - pinion_axis * Circle(pinion.root_radius())
pockets = pockets - sector - land
pockets = fillet(pockets.vertices(), 0.5)

# ---- Housing ----
ring_pocket_radius = ring.circles().outside.radius + radial_clearance
body_radius = ring_pocket_radius + rim
bolts = PolarLocations(ring_pocket_radius + rim / 2, number_of_bolts)
bottom = -axial_clearance  # of the ring pocket
top = width + axial_clearance  # where the cover starts
bore_depth = 10

body_bottom = bottom - bore_depth - wall
body = Pos(0, 0, body_bottom) * Cylinder(
    body_radius, top - body_bottom, align=from_bottom
)
body -= Pos(0, 0, bottom) * Cylinder(
    ring_pocket_radius, top - bottom, align=from_bottom
)


body -= Pos(center_distance, 0, bottom - bore_depth) * Cylinder(
    shaft_diameter / 2, bore_depth, align=from_bottom
)
body -= [
    Pos(0, 0, body_bottom)
    * location
    * Cylinder(bolt_hole / 2, top - body_bottom, align=from_bottom)
    for location in bolts
]
body.label = "body"
body.color = "lightgray"

# ---- Crescent body ----
crescent_body = Pos(0, 0, bottom) * extrude(crescent, top - bottom)
crescent_body.color = "orange"
crescent_body.label = "crescent"


cover_thickness = pocket_depth + wall + seal_width
cover = Cylinder(body_radius, cover_thickness, align=from_bottom)
cover -= extrude(pockets, pocket_depth)
cover -= pinion_axis * Cylinder(shaft_diameter / 2, cover_thickness, align=from_bottom)
cover -= Pos(center_distance, 0, pocket_depth + wall) * Cylinder(
    seal_diameter / 2, seal_width, align=from_bottom
)
# the ports are above and below the pinion, in the middle between the root circles
ring_side = np.sqrt(ring.root_radius() ** 2 - center_distance**2)
port_y = (pinion.root_radius() + ring_side) / 2
for y in (port_y, -port_y):
    cover -= Pos(center_distance, y) * Cylinder(
        port_diameter / 2, cover_thickness, align=from_bottom
    )
cover -= [
    location * Cylinder(bolt_hole / 2, cover_thickness, align=from_bottom)
    for location in bolts
]
cover = Pos(0, 0, top) * cover
cover.label = "cover"
cover.color = "lightgray"

# ---- Flow rate ----
# Both gears carry oil to the outlet in the spaces between their teeth
pinion_spaces = PI * pinion.tip_radius() ** 2 * width - pinion_blank.volume
ring_disc = PI * ring.circles().outside.radius ** 2 * width
ring_spaces = ring_disc - ring_part.volume - PI * ring.tip_radius() ** 2 * width
carried = pinion_spaces / pinion_teeth + ring_spaces / ring_teeth

# The space between the two contacts goes back to the inlet, once for every tooth
mesh_space = pinion_axis * Box(
    far, land_width, width, align=(Align.MIN, Align.CENTER, Align.MIN)
)
mesh_space = mesh_space & Cylinder(ring.root_radius() + 0.1, width, align=from_bottom)
mesh_space = mesh_space - pinion_blank - ring_part
returned = sum(s.volume for s in mesh_space.solids())

flow_per_tooth = carried - returned
flow_per_turn = flow_per_tooth * pinion_teeth

print(f"Contact ratio: {pair.contact.transverse_ratio():.2f}")
print(f"Width of the land: {land_width:.2f} mm")
print(f"Flow per tooth: {flow_per_tooth:.1f} mm3")
print(f"Flow per turn of the pinion: {flow_per_turn / 1000:.2f} cm3")
print(f"Flow at 1500 rpm: {flow_per_turn * 1500 / 1e6:.2f} l/min")

# ---- Display ----
curves = pair.build_contact_curves(1)
path_of_contact = curves.common.path_of_contact
show(pinion_part, ring_part, body, crescent_body, cover, *path_of_contact)
animate_gears(pair, teeth=2)
