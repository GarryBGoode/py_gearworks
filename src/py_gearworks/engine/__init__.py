"""Geometry engine: gears built from tooth sides on a carrier surface (ENGINE_DESIGN).

Modules, in dependency order:

- domain: Placement, ToothRange, Closure, HLimits, Bend, GearDomain.
- profile: tooth side protocols, ProfileSlot, GearProfile, trim, heights, the mod
  mechanism (ModContext, ProfileMod, ProfileMods).
- flanks: tooth side generators (base, involute, cycloid).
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
from py_gearworks.engine.flanks import (
    CycloidToothSide,
    InvoluteToothSide,
    InvoluteUndercutToothSide,
    LinearToothSide,
    OctoidToothSide,
    OctoidUndercutToothSide,
)
from py_gearworks.engine.gear import (
    Gain_WF,
    Gear,
    GearCircles,
    Offset_WF,
    OverlayLaw,
    Override_WF,
    WidthFunc,
    WidthLaw,
    straight_extrusion,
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
    "CycloidToothSide",
    "DomainToothSideGen",
    "Fillet",
    "Gain_WF",
    "Gear",
    "GearCircles",
    "GearDomain",
    "GearProfile",
    "GearSection",
    "HLimits",
    "InvoluteToothSide",
    "InvoluteUndercutToothSide",
    "LAND_SLOTS",
    "LinearToothSide",
    "MirrorToothSideGen",
    "OctoidToothSide",
    "OctoidUndercutToothSide",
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
    "straight_extrusion",
]
