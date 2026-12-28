"""Presets on the new engine: gears from nominal parameters.

Not exported from the package top level yet; the old wrapper classes stay the
default.
"""

from py_gearworks.presets.bevel import BevelGear, BevelNominal
from py_gearworks.presets.common import (
    HelixNominal,
    InvoluteNominal,
    PresetGear,
    RingNominal,
    ToothNominal,
)
from py_gearworks.presets.cycloid import (
    CycloidGear,
    CycloidNominal,
    CycloidRingGear,
    CycloidRingNominal,
)
from py_gearworks.presets.cylindrical import CylindricalNominal, HelicalGear, SpurGear
from py_gearworks.presets.rack import HelicalRack, RackNominal, SpurRack
from py_gearworks.presets.ring import (
    HelicalRingGear,
    InvoluteRingNominal,
    SpurRingGear,
)

__all__ = [
    "BevelGear",
    "BevelNominal",
    "CycloidGear",
    "CycloidNominal",
    "CycloidRingGear",
    "CycloidRingNominal",
    "CylindricalNominal",
    "HelicalGear",
    "HelicalRack",
    "HelicalRingGear",
    "HelixNominal",
    "InvoluteNominal",
    "InvoluteRingNominal",
    "PresetGear",
    "RackNominal",
    "RingNominal",
    "SpurGear",
    "SpurRack",
    "SpurRingGear",
    "ToothNominal",
]
