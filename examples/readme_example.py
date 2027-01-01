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

# This is the example shown in README.md.
# Its content between the SNIPPET START/END markers is kept in sync with the
# README automatically - see scripts/sync_readme_examples.py.

# --8<-- [start:snippet]
from py_gearworks import *
from py_gearworks.pairs import SpurGearPair
from ocp_vscode import show
from build123d import *

# create a pair of spur gears that mesh with each other
# tuples have one value for each gear, single values apply to both
pair = SpurGearPair(
    number_of_teeth=(12, 23),
    module=2,  # mm
    width=4,  # mm
    profile_shift=(0.3, 0.0),
    # gear 1 is at the origin, gear 2 is placed next to it in the -Y direction
    direction=DOWN,
    # the center distance is calculated to reach this backlash
    # "normal" means the gap between the inactive tooth sides, in mm
    backlash=0.2,
    backlash_type="normal",
    # location within the backlash range, -1 to 1. With 1 the primary flanks touch, with
    # -1 the secondary ones
    bias=1,
)
print(f"Center distance: {pair.center_distance:.3f} mm")

# the gears of the pair, already in their meshing position
gear1, gear2 = pair.gears()

# generate build123d Part objects
gear_part_1, gear_part_2 = pair.build_parts()

# center-bores are recommended to be added separately via build123d workflow
# center_location(1) is the center of the top face, as a build123d location object
# (0 is the bottom face, 0.5 is the middle)
# location * Hole means placement of Hole at that location (build123d syntax)
hole_obj_1 = gear1.center_location(1) * Hole(radius=2, depth=4)
gear_part_1 = gear_part_1.cut(hole_obj_1)
hole_obj_2 = gear2.center_location(1) * Hole(radius=2, depth=4)
gear_part_2 = gear_part_2.cut(hole_obj_2)

# export to STEP files (build123d export function)
# note: export retains positioning, gear 2 will not be at origin
export_step(gear_part_1, "gear1.step")
export_step(gear_part_2, "gear2.step")

# export to DXF files (build123d export function)
# boundary_wires returns a list, external gears have a single outline
gear_wire_1 = gear1.boundary_wires()[0]
gear_wire_2 = gear2.boundary_wires()[0]

exporter = ExportDXF(unit=Unit.MM, line_weight=0.5)
exporter.add_layer("Layer 1", line_type=LineType.CONTINUOUS)
exporter.add_shape(gear_wire_1, layer="Layer 1")
exporter.add_shape(gear_wire_2, layer="Layer 1")
exporter.write("gears.dxf")

# visualize parts
show(gear_part_1, gear_part_2)
# --8<-- [end:snippet]
