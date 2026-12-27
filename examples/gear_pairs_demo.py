"""Gear pairs on the new engine: backlash and placement (pairs/).

From left to right: a spur pair with a prescribed backlash, a helical pair at a given
center distance, a pinion on a rack, and a spiral bevel pair.
"""

import numpy as np
from ocp_vscode import show

from py_gearworks.defs import UP
from py_gearworks.engine import Placement
from py_gearworks.gearmath import cone_angle_from_teeth
from py_gearworks.pairs import BevelPair, CylindricalPair, RackPinion
from py_gearworks.presets import (
    BevelGear,
    HelicalGear,
    HelicalRack,
    SpurGear,
)

M = 2.0  # module
WIDTH = 8.0
BETA = np.radians(20)
SPACING = 70.0


def spur_pair():
    """Set the backlash, the center distance follows."""
    gear1 = SpurGear(12, M, WIDTH, profile_shift=0.4)
    gear2 = SpurGear(24, M, WIDTH)
    pair = CylindricalPair(gear1, gear2)
    pair.backlash.normal = 0.05
    pair.place(UP)
    print(f"Spur pair: center distance {pair.backlash.center_distance:.3f}")
    return gear1, gear2


def helical_pair():
    """Set the center distance, the thinning of the teeth follows."""
    position = Placement(x=SPACING)

    def gears(thinning=0.0):
        return (
            HelicalGear(
                12, M, WIDTH, helix_angle=BETA, thinning=thinning, placement=position
            ),
            HelicalGear(24, M, WIDTH, helix_angle=-BETA, thinning=thinning),
        )

    draft = CylindricalPair(*gears())
    draft.backlash.center_distance = 38.4
    thinning = draft.backlash.thinning_for(circumferential=0.1)

    pair = CylindricalPair(*gears(thinning / 2))
    pair.backlash.center_distance = 38.4
    pair.place(UP)
    play = np.degrees(pair.backlash.angle2)
    print(f"Helical pair: thinning {thinning / 2:.4f}, play {play:.3f} deg")
    return pair.gear1, pair.gear2


def rack_pinion():
    """The pinion rolls along the rack."""
    rack = HelicalRack(
        10, M, WIDTH, helix_angle=-BETA, placement=Placement(x=2 * SPACING)
    )
    pinion = HelicalGear(12, M, WIDTH, helix_angle=BETA)
    pair = RackPinion(pinion, rack)
    pair.backlash.normal = 0.05
    pair.place_pinion(travel=10)
    print(f"Rack: {pair.travel_per_turn:.2f} per turn of the pinion")
    return pinion, rack


def bevel_pair():
    """The cone angles set the shaft angle, the thinning sets the backlash."""
    z1, z2 = 16, 24
    cone1, cone2 = cone_angle_from_teeth(z1, z2, np.radians(60))
    spiral = {"thinning": 0.01, "root_fillet": 0.2}
    gear1 = BevelGear(
        z1,
        M,
        WIDTH,
        cone_angle=cone1,
        spiral_angle=0.5,
        trace_curvature=0.07,
        placement=Placement(x=3 * SPACING),
        **spiral,
    )
    gear2 = BevelGear(
        z2,
        M,
        WIDTH,
        cone_angle=cone2,
        spiral_angle=-0.5,
        trace_curvature=-0.07,
        **spiral,
    )
    pair = BevelPair(gear1, gear2)
    pair.place(UP)
    print(f"Bevel pair: backlash {pair.backlash.circumferential:.3f} at the large end")
    return gear1, gear2


if __name__ == "__main__":
    pairs = [spur_pair(), helical_pair(), rack_pinion(), bevel_pair()]
    show(*[gear.build_part() for pair in pairs for gear in pair])
