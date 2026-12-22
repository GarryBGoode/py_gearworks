"""Geometry engine: gears built from tooth sides on a carrier surface (ENGINE_DESIGN).

Modules, in dependency order:

- domain: Placement, ToothRange, Closure, HLimits, Bend, GearDomain.
- profile: tooth side protocols, ProfileSlot, GearProfile, trim, heights, the mod
  mechanism (ModContext, ProfileMod, ProfileMods).
- flanks: tooth side generators.
- profile_mods: profile mods (tip reduction, fillet, chamfer).
- section: GearSection.
- gear: width functions and laws, Gear.
"""

from py_gearworks.engine.domain import (
    Bend,
    Closure,
    GearDomain,
    HLimits,
    Placement,
    ToothRange,
)
from py_gearworks.engine.flanks import InvoluteToothSide, LinearToothSide
from py_gearworks.engine.gear import (
    Gain_WF,
    Gear,
    Offset_WF,
    OverlayLaw,
    Override_WF,
    WidthFunc,
    WidthLaw,
)
from py_gearworks.engine.profile import (
    CORNER_NEIGHBOURS,
    CORNER_SLOTS,
    LAND_SLOTS,
    SIDE_SLOTS,
    DomainToothSideGen,
    GearProfile,
    MirrorToothSideGen,
    ModContext,
    ProfileHeights,
    ProfileMod,
    ProfileMods,
    ProfileSlot,
    ToothSideGen,
)
from py_gearworks.engine.profile_mods import Chamfer, Fillet, TipReduction
from py_gearworks.engine.section import GearSection

__all__ = [
    "Bend",
    "CORNER_NEIGHBOURS",
    "CORNER_SLOTS",
    "Chamfer",
    "Closure",
    "DomainToothSideGen",
    "Fillet",
    "Gain_WF",
    "Gear",
    "GearDomain",
    "GearProfile",
    "GearSection",
    "HLimits",
    "InvoluteToothSide",
    "LAND_SLOTS",
    "LinearToothSide",
    "MirrorToothSideGen",
    "ModContext",
    "Offset_WF",
    "OverlayLaw",
    "Override_WF",
    "Placement",
    "ProfileHeights",
    "ProfileMod",
    "ProfileMods",
    "ProfileSlot",
    "SIDE_SLOTS",
    "TipReduction",
    "ToothRange",
    "ToothSideGen",
    "WidthFunc",
    "WidthLaw",
]
