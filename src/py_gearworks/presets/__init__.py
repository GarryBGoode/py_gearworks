"""Presets on the new engine: gears from nominal parameters.

Not exported from the package top level yet; the old wrapper classes stay the
default.
"""

from py_gearworks.presets.involute import CornerMode, InvoluteGear, InvoluteNominal
from py_gearworks.presets.rack import InvoluteRack, RackNominal

__all__ = [
    "CornerMode",
    "InvoluteGear",
    "InvoluteNominal",
    "InvoluteRack",
    "RackNominal",
]
