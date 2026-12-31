"""Gear calculations.

Modules:

- basic_gearmath: simple conversions between ways to describe a gear (normal and
  transverse values, cone angles).
- backlash: backlash of gear pairs.
- contact: base circles and limits of contact.
- planetary: speeds, ratios and planet positions of planetary sets.

cone_angle_from_teeth is also exported from the top level of py_gearworks. The rest is
imported from the modules.
"""

from py_gearworks.gearmath.basic_gearmath import cone_angle_from_teeth

__all__ = [
    "cone_angle_from_teeth",
]
