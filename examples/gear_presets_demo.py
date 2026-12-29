"""SpurGear, HelicalGear and BevelGear presets on the new engine."""

import numpy as np
from ocp_vscode import show

from py_gearworks.engine import Placement
from py_gearworks.presets import BevelGear, HelicalGear, SpurGear

gears = {
    "spur": SpurGear(16, module=2, width=10, anchor=0.5),
    "spur, undercut": SpurGear(8, module=2, width=10),
    "spur, fillets": SpurGear(16, module=2, width=10, root_fillet=0.3, tip_fillet=0.1),
    "spur, end chamfer": SpurGear(16, module=2, width=10, end_chamfer=0.25),
    "helical": HelicalGear(16, module=2, width=12, profile_shift=0.2),
    "herringbone": HelicalGear(16, module=2, width=20, herringbone=True),
    "bevel": BevelGear(16, module=2, width=6, crowning=0.0, constant_height=True),
    "spiral bevel": BevelGear(
        16,
        module=2,
        width=6,
        spiral_angle=np.radians(35),
        trace_curvature=0.1,
        crowning=0.0,
        constant_height=True,
    ),
}

parts = []
for k, gear in enumerate(gears.values()):
    gear.placement = Placement(x=55 * (k % 4), y=-55 * (k // 4))
    parts.append(gear.build_part())

show(*parts, names=list(gears))
