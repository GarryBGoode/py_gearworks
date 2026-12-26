"""Cycloid gears on the new engine, in meshing pairs. There is no cycloid preset yet,
so the gears are put together here from engine parts.

Row 1: gear pair, helical pair, pinion with a rack, pinion in an inside ring. All
standard teeth here share one rolling radius, so any two of them could mesh.
Row 2: different rolling radii per pair (radial pinion roots, clock style), and
Roots-type lobes: a 3-lobe pair and a pinion in a ring.
"""

from ocp_vscode import show

from py_gearworks.defs import PI
from py_gearworks.engine import (
    Bend,
    CycloidToothSide,
    Fillet,
    Gear,
    GearDomain,
    GearSection,
    HLimits,
    Offset_WF,
    OverlayLaw,
    Placement,
    ProfileMods,
    ProfileSlot,
    ToothRange,
)
from py_gearworks.output.cad import build_part
from py_gearworks.output.spline import WidthSampling

M = 2.0  # module
WIDTH = 4.0  # face width, in modules
BACKLASH = 0.02  # taken off each tooth's half thickness, in modules

STANDARD = HLimits(h_a=1.0, h_d=-1.25, h_o=-2.5)
# lobes: the limits are beyond the ends of the cycloids (+-0.5), the sides meet there
LOBES = HLimits(h_a=0.6, h_d=-0.6, h_o=-1.2)
FILLETS = ProfileMods.symmetric(
    tip=Fillet(0.05, ProfileSlot.PRIMARY_TIP),
    root=Fillet(0.2, ProfileSlot.PRIMARY_ROOT),
)


def cycloid_gear(
    teeth, kind="gear", ra=2.0, rd=2.0, slant=0.0, limits=STANDARD, mods=FILLETS
) -> Gear:
    """Cycloid gear, inside ring ("ring") or rack ("rack").

    ra, rd: rolling radii of the addendum and dedendum, in modules. slant: shift of
    the teeth along the pitch circle over the width, in modules (helical).
    """
    curvature = {"gear": 2 / teeth, "ring": -2 / teeth, "rack": 0.0}[kind]
    # tooth 0 meshes with the pinion: in the middle of a rack
    first = -(teeth // 2) if kind == "rack" else 0
    domain = GearDomain(ToothRange(first - 0.5, teeth), Bend(curvature), 0.0, limits)
    side = CycloidToothSide(ra, rd)
    if limits is STANDARD:
        # not on lobes: thinner ones wouldn't meet at the tip any more
        side = CycloidToothSide(ra, rd, half_thickness=side.half_thickness - BACKLASH)
    vary = {"placement.z": Offset_WF(lambda w: w * WIDTH)}
    if slant != 0:
        vary["placement.yaw"] = Offset_WF(lambda w: w * slant * curvature)
    return Gear(GearSection(domain, side, mods=mods), OverlayLaw(vary), scale=M)


parts, names = [], []


def add_pair(name, base, pinion, x, y):
    """Place base at x, y and mesh the (external) pinion with its tooth 0."""
    base_bend, bend = base.section.domain.bend, pinion.section.domain.bend
    pitch_x = 0.0 if base_bend.kappa == 0 else base_bend.r
    base.placement = Placement(x=x, y=y)
    # the pinion turned to face the base, with a gap at the pitch point
    pinion.placement = Placement(
        x=x + M * (pitch_x + bend.r), y=y, yaw=bend.motion_center(1).yaw / 2 + PI
    )
    for part_name, gear in ((name, base), (name + " pinion", pinion)):
        helical = "placement.yaw" in gear.width_law.vary
        sampling = WidthSampling((0.0, 1.0), (4 if helical else 2,))
        parts.append(build_part(gear, sampling))
        names.append(part_name)


# row 1: one rolling radius for all
add_pair("gears", cycloid_gear(18), cycloid_gear(10), 0, 0)
add_pair("helical", cycloid_gear(18, slant=1.5), cycloid_gear(10, slant=-1.5), 75, 0)
add_pair("rack", cycloid_gear(9, "rack"), cycloid_gear(12), 145, 0)
add_pair("ring", cycloid_gear(36, "ring"), cycloid_gear(14), 225, 0)

# row 2: mates share circles, ra of one is rd of the other
# rd = a quarter of the tooth count: straight radial roots on both gears
add_pair("clock", cycloid_gear(30, ra=2, rd=7.5), cycloid_gear(8, ra=7.5, rd=2), 0, -90)
# rolling radius 1/4: the cycloids meet at tip and root, no arcs, no fillets
lobes = {"ra": 0.25, "rd": 0.25, "limits": LOBES, "mods": ProfileMods()}
add_pair("lobes", cycloid_gear(3, **lobes), cycloid_gear(3, **lobes), 75, -90)
add_pair(
    "lobe ring", cycloid_gear(12, "ring", **lobes), cycloid_gear(9, **lobes), 110, -90
)

show(*parts, names=names)
