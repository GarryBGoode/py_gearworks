"""Presets on the new engine: gears from nominal parameters.

Not exported from the package top level yet; the old wrapper classes stay the
default. There is no preset for inside rings yet.
"""

from py_gearworks.presets.bevel import BevelGear, BevelNominal
from py_gearworks.presets.common import (
    HelixNominal,
    InvoluteNominal,
    PresetGear,
    ToothNominal,
)
from py_gearworks.presets.cycloid import CycloidGear, CycloidNominal
from py_gearworks.presets.cylindrical import CylindricalNominal, HelicalGear, SpurGear
from py_gearworks.presets.rack import HelicalRack, RackNominal, SpurRack

__all__ = [
    "BevelGear",
    "BevelNominal",
    "CycloidGear",
    "CycloidNominal",
    "CylindricalNominal",
    "HelicalGear",
    "HelicalRack",
    "HelixNominal",
    "InvoluteNominal",
    "PresetGear",
    "RackNominal",
    "SpurGear",
    "SpurRack",
    "ToothNominal",
]
