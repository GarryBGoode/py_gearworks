"""Gear pairs and planetary sets: parameters of mating gears, which generate them.

See REWORK_PLAN 2.5. Not exported from the package top level yet.
"""

from py_gearworks.pairs.base import GearPair, GearParameters, PerGear
from py_gearworks.pairs.bevel import BevelGearPair
from py_gearworks.pairs.cycloid import CycloidGearPair, CycloidRingPair
from py_gearworks.pairs.involute import (
    HelicalGearPair,
    HelicalRackPair,
    HelicalRingPair,
    SpurGearPair,
    SpurRackPair,
    SpurRingPair,
)
from py_gearworks.pairs.planetary import (
    CycloidPlanetarySet,
    HelicalPlanetarySet,
    PlanetarySet,
    SpurPlanetarySet,
)

__all__ = [
    "BevelGearPair",
    "CycloidGearPair",
    "CycloidPlanetarySet",
    "CycloidRingPair",
    "GearPair",
    "GearParameters",
    "HelicalGearPair",
    "HelicalPlanetarySet",
    "HelicalRackPair",
    "HelicalRingPair",
    "PerGear",
    "PlanetarySet",
    "SpurGearPair",
    "SpurPlanetarySet",
    "SpurRackPair",
    "SpurRingPair",
]
