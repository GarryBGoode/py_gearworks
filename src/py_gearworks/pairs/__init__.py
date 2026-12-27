"""Gear pairs: the parameters of two mating gears, which generate both gears.

See REWORK_PLAN 2.5. Not exported from the package top level yet.
"""

from py_gearworks.pairs.base import GearPair, PerGear
from py_gearworks.pairs.bevel import BevelGearPair
from py_gearworks.pairs.cycloid import CycloidGearPair
from py_gearworks.pairs.involute import (
    HelicalGearPair,
    HelicalRackPair,
    SpurGearPair,
    SpurRackPair,
)

__all__ = [
    "BevelGearPair",
    "CycloidGearPair",
    "GearPair",
    "HelicalGearPair",
    "HelicalRackPair",
    "PerGear",
    "SpurGearPair",
    "SpurRackPair",
]
