"""InvoluteRack preset on the new engine: straight racks, and racks bent into
sectors of gears and inside rings, built through the new spline / CAD output.

Row 1: straight racks with different corners and toothless ends.
Row 2: the same 6 teeth with growing curvature, pitch points lined up at x=0:
a ring sector, the straight rack, then sectors of ever smaller gears.
Row 3: an undercut sector, and a rack bent until it closes into a full gear, next
to the InvoluteGear it equals.
"""

from ocp_vscode import show

from py_gearworks.engine import Placement
from py_gearworks.presets import CornerMode, InvoluteGear, InvoluteRack

M = 2.0  # module


def lined_up(rack: InvoluteRack, x: float, y: float) -> InvoluteRack:
    """Place a rack so that its pitch point (middle tooth, pitch line) is at x, y.

    The gear frame of a curved rack is centered on its bend, 1 / curvature from the
    pitch line.
    """
    kappa = rack.nominal.curvature
    shift = 0.0 if kappa == 0 else -M / kappa
    rack.placement = Placement(x=x + shift, y=y)
    return rack


parts, names = [], []


def add(name, gear):
    parts.append(gear.build_part())

    names.append(name)
    parts.append(gear.boundary_wires(1))
    names.append(name + " boundary")


# row 1: straight racks
add("sharp", lined_up(InvoluteRack(8, module=M, width=8), 0, 0))
add(
    "fillet",
    lined_up(
        InvoluteRack(
            8,
            module=M,
            width=8,
            corner_mode=CornerMode.FILLET,
            tip_size=0.1,
            root_size=0.3,
        ),
        30,
        0,
    ),
)
add(
    "chamfer, ends",
    lined_up(
        InvoluteRack(
            6,
            module=M,
            width=8,
            end_length=1.0,
            corner_mode=CornerMode.CHAMFER,
            tip_size=0.15,
        ),
        60,
        0,
    ),
)

# row 2: bending the rack, pitch points on x = 0, one rack per row
for k, kappa in enumerate((-0.05, 0.0, 0.04, 0.1, 0.2)):
    rack = InvoluteRack(
        6,
        module=M,
        width=8,
        curvature=kappa,
        corner_mode=CornerMode.FILLET,
        root_size=0.25,
    )
    add(f"curvature {kappa}", lined_up(rack, 0, -70 - 45 * k))

# row 3: undercut sector, and a rack closed into a full gear
add(
    "undercut sector z10",
    lined_up(
        InvoluteRack(
            4,
            module=M,
            width=8,
            curvature=2 / 10,
            end_length=0.5,
            corner_mode=CornerMode.UNDERCUT,
        ),
        60,
        -70,
    ),
)
closed = InvoluteRack(16, module=M, width=8, curvature=2 / 16)
closed.placement = Placement(x=60, y=-150)
add("rack closed to z16", closed)
gear = InvoluteGear(16, module=M, width=8)
gear.placement = Placement(x=60, y=-210)
add("InvoluteGear z16", gear)


show(*parts, names=names)
