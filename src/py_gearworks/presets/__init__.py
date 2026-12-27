"""Presets on the new engine: gears from nominal parameters.

Not exported from the package top level yet; the old wrapper classes stay the
default.

InvoluteGear and InvoluteRack are intermediate presets: InvoluteGear stays until there
is a preset for inside rings.
"""

from py_gearworks.presets.bevel import BevelGear, BevelNominal
from py_gearworks.presets.common import PresetGear, ToothNominal
from py_gearworks.presets.cylindrical import CylindricalNominal, HelicalGear, SpurGear
from py_gearworks.presets.involute import CornerMode, InvoluteGear, InvoluteNominal
from py_gearworks.presets.rack import InvoluteRack, RackNominal

__all__ = [
    "BevelGear",
    "BevelNominal",
    "CornerMode",
    "CylindricalNominal",
    "HelicalGear",
    "InvoluteGear",
    "InvoluteNominal",
    "InvoluteRack",
    "PresetGear",
    "RackNominal",
    "SpurGear",
    "ToothNominal",
]
