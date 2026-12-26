"""Tooth side generators (flanks) for the engine.

Each generator implements the ToothSideGen protocol of profile.py: it returns one
tooth side in the unit frame, monotone in h, reaching at least from h_d to h_a.

- base: common items, LinearToothSide.
- involute: involute and octoid sides, with or without undercut.
- cycloid: cycloid side.
"""

from py_gearworks.engine.flanks.base import LinearToothSide
from py_gearworks.engine.flanks.cycloid import CycloidToothSide
from py_gearworks.engine.flanks.involute import (
    InvoluteToothSide,
    InvoluteUndercutToothSide,
    OctoidToothSide,
    OctoidUndercutToothSide,
)

__all__ = [
    "CycloidToothSide",
    "InvoluteToothSide",
    "InvoluteUndercutToothSide",
    "LinearToothSide",
    "OctoidToothSide",
    "OctoidUndercutToothSide",
]
