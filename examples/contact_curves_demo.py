"""Path of contact of different tooth forms, with the circles of the gears.

Red is where the teeth touch, orange the line of action of involute teeth. Tip circles
are blue, pitch circles gray, root circles green, base circles purple, outside
circles brown. Cyan are the operating pitch circles, the ones that roll on each other.
"""

import numpy as np
from ocp_vscode import show

from py_gearworks.engine import Placement
from py_gearworks.pairs import (
    BevelGearPair,
    CycloidGearPair,
    HelicalGearPair,
    SpurRackPair,
    SpurRingPair,
)

M = 2.0  # module
WIDTH = 6.0


def make_pairs():
    return {
        "helical": HelicalGearPair((14, 24), M, WIDTH, helix_angle=np.radians(20)),
        "rack": SpurRackPair((16, 10), M, WIDTH, placement=Placement(x=100)),
        "ring": SpurRingPair((16, 40), M, WIDTH, placement=Placement(x=190)),
        "bevel": BevelGearPair((16, 24), M, WIDTH, placement=Placement(x=270)),
        "cycloid": CycloidGearPair(
            (10, 20),
            M,
            WIDTH,
            rolling_radius=(2.5, 5),
            placement=Placement(x=340),
        ),
    }


if __name__ == "__main__":
    shapes, names, alphas = [], [], []
    for name, pair in make_pairs().items():
        print(f"{name}: contact ratio {pair.contact.transverse_ratio():.3f}")
        # on the end face of the gears, so they are visible
        shapes += [pair.build_contact_curves(w=-0.01).compound(), *pair.build_parts()]
        names += [f"{name}_contact", f"{name}_gear1", f"{name}_gear2"]
        alphas += [1.0, 1, 1]
    show(*shapes, names=names, alphas=alphas)
