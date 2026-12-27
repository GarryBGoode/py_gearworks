"""Gear calculations.

Modules:

- basic_gearmath: simple conversions between ways to describe a gear (normal and
  transverse values, cone angles), default limits and domains.
- meshing: gear pairs (mesh distance, backlash, placement).

The names below are also exported from the top level of py_gearworks. The rest of
basic_gearmath serves the new engine, and is imported from its module.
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
