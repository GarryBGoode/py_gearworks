"""SpurRack and HelicalRack presets on the new engine.

Row 1: racks with different corners, ends and teeth.
Row 2: racks in mesh with their gears. The gear has the opposite helix angle, and is
turned by half a tooth so that a gap faces the reference tooth of the rack.
"""

from ocp_vscode import show

from py_gearworks.defs import PI
from py_gearworks.engine import Placement
from py_gearworks.presets import HelicalGear, HelicalRack, SpurGear, SpurRack

M = 2.0  # module
SIZE = {"module": M, "width": 12, "anchor": 0.5}

gears = {
    "sharp": SpurRack(7, **SIZE),
    "fillets": SpurRack(7, root_fillet=0.3, tip_fillet=0.1, **SIZE),
    "chamfers, ends": SpurRack(
        5, tip_chamfer=0.1, end_chamfer=0.2, end_length=1, **SIZE
    ),
    "helical": HelicalRack(7, root_fillet=0.3, **SIZE),
    "herringbone": HelicalRack(7, root_fillet=0.3, herringbone=True, **SIZE),
}
for k, rack in enumerate(gears.values()):
    rack.placement = Placement(x=25 * k)

Z = 16
pairs = {
    "spur": (SpurRack(7, **SIZE), SpurGear(Z, **SIZE)),
    "helical": (
        HelicalRack(7, helix_angle=-0.4, **SIZE),
        HelicalGear(Z, helix_angle=0.4, **SIZE),
    ),
    "herringbone": (
        HelicalRack(7, helix_angle=-0.4, herringbone=True, **SIZE),
        HelicalGear(Z, helix_angle=0.4, herringbone=True, **SIZE),
    ),
}
for k, (name, (rack, gear)) in enumerate(pairs.items()):
    x, y = 70 * k, -70
    rack.placement = Placement(x=x, y=y)
    pitch_radius = gear.scale * Z / 2
    gear.placement = Placement(x=x + pitch_radius, y=y, yaw=PI + PI / Z)
    gears[f"{name} pair, rack"] = rack
    gears[f"{name} pair, gear"] = gear

show(*[gear.build_part() for gear in gears.values()], names=list(gears))
