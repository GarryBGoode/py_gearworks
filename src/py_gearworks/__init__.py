"""Gear geometry: presets, gear pairs and planetary sets, with build123d output.

The top level has what is needed to design and build gears. The rest is imported from
its subpackage: `engine` (gears from tooth sides and width laws), `mesh`, `gearmath`,
`output`, `curves`, `functions`.
"""

from importlib.metadata import PackageNotFoundError, version

from py_gearworks import pairs, presets
from py_gearworks.defs import (
    DEG2RAD,
    DOWN,
    IN,
    LEFT,
    ORIGIN,
    OUT,
    PI,
    RAD2DEG,
    RIGHT,
    UP,
)
from py_gearworks.engine import Placement
from py_gearworks.gearmath import cone_angle_from_teeth
from py_gearworks.pairs import *
from py_gearworks.presets import *

__all__ = [
    "DEG2RAD",
    "DOWN",
    "IN",
    "LEFT",
    "ORIGIN",
    "OUT",
    "PI",
    "Placement",
    "RAD2DEG",
    "RIGHT",
    "UP",
    "cone_angle_from_teeth",
]
__all__ += pairs.__all__
__all__ += presets.__all__

try:
    __version__ = version("py_gearworks")
except PackageNotFoundError:
    __version__ = "unknown version"
