"""Gear calculations.

Modules:

- basic_gearmath: simple conversions between ways to describe a gear (normal and
  transverse values, cone angles).
- meshing: gear pairs (mesh distance, backlash, placement).
- backlash: backlash of gear pairs for the new engine.
- contact: base circles and limits of contact.
- planetary: speeds, ratios and planet positions of planetary sets.

The names below are also exported from the top level of py_gearworks. The rest of
basic_gearmath, backlash, contact and planetary are imported from their modules.
"""

from py_gearworks.gearmath.basic_gearmath import cone_angle_from_teeth
from py_gearworks.gearmath.meshing import (
    backlash_from_ax_distance,
    calc_bevel_gear_placement_vector,
    calc_involute_mesh_distance,
    calc_mesh_angle,
    calc_mesh_orientation,
    calc_nominal_mesh_distance,
)

__all__ = [
    "backlash_from_ax_distance",
    "calc_bevel_gear_placement_vector",
    "calc_involute_mesh_distance",
    "calc_mesh_angle",
    "calc_mesh_orientation",
    "calc_nominal_mesh_distance",
    "cone_angle_from_teeth",
]
