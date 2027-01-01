"""Gears in mesh, two or a planetary set: checks, backlash, placement, contact.

Works on finished gears of any origin, and never changes them. The pairs (pairs/) and
the `mesh_to` of the presets are built on it. Use it directly for gears that are made
from engine parts.
"""

from py_gearworks.mesh.backlash import Backlash, InvoluteBacklash
from py_gearworks.mesh.base import GearMesh
from py_gearworks.mesh.bevel import BevelMesh
from py_gearworks.mesh.contact import CommonCurves, ContactCurves
from py_gearworks.mesh.crossings import CrossingSide, GearCrossings, Sides
from py_gearworks.mesh.cylindrical import CylindricalMesh, RackMesh
from py_gearworks.mesh.lines import CrossingLine, CrossingLines
from py_gearworks.mesh.planetary import PlanetaryMesh

__all__ = [
    "Backlash",
    "BevelMesh",
    "CommonCurves",
    "ContactCurves",
    "CrossingLine",
    "CrossingLines",
    "CrossingSide",
    "CylindricalMesh",
    "GearCrossings",
    "GearMesh",
    "InvoluteBacklash",
    "PlanetaryMesh",
    "RackMesh",
    "Sides",
]
