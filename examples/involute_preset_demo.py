"""InvoluteGear preset on the new engine: one gear per corner mode, helical,
herringbone and an inside ring, built through the new spline / CAD output."""

from ocp_vscode import show

from py_gearworks.engine import Placement
from py_gearworks.presets import CornerMode, InvoluteGear

gears = {
    "sharp": InvoluteGear(16, module=2, width=8),
    "fillet": InvoluteGear(
        16,
        module=2,
        width=8,
        corner_mode=CornerMode.FILLET,
        tip_size=0.1,
        root_size=0.3,
    ),
    "chamfer": InvoluteGear(
        16, module=2, width=8, corner_mode=CornerMode.CHAMFER, tip_size=0.1
    ),
    "undercut z8": InvoluteGear(
        8, module=2, width=8, profile_shift=0.0, corner_mode=CornerMode.UNDERCUT
    ),
    "helical": InvoluteGear(
        16, module=2, width=12, helix_angle=0.4, corner_mode=CornerMode.UNDERCUT
    ),
    "herringbone": InvoluteGear(
        16,
        module=2,
        width=16,
        helix_angle=0.5,
        herringbone=True,
        corner_mode=CornerMode.FILLET,
        root_size=0.25,
    ),
    "inside ring": InvoluteGear(
        40, module=1, width=8, inside_ring=True, rim_thickness=3, helix_angle=0.3
    ),
}

parts = []
for k, gear in enumerate(gears.values()):
    gear.placement = Placement(x=50 * (k % 4), y=-50 * (k // 4))
    parts.append(gear.build_part())

show(*parts, names=list(gears))
