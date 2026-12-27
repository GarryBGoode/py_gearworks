"""Gear pairs on the new engine (pairs/): one set of parameters generates both gears.

From left to right: a spur pair with a prescribed backlash, a helical pair with both
backlash and center distance prescribed, a pinion on a rack, a spiral bevel pair, and
a clock-style cycloid pair.
"""

import numpy as np
from ocp_vscode import show

from py_gearworks.defs import UP
from py_gearworks.engine import Placement
from py_gearworks.pairs import (
    BevelGearPair,
    CycloidGearPair,
    HelicalGearPair,
    HelicalRackPair,
    SpurGearPair,
)

M = 2.0  # module
WIDTH = 8.0
BETA = np.radians(20)
SPACING = 70.0


def spur_pair():
    """Set the backlash, the center distance follows. Then change some parameters."""
    pair = SpurGearPair((12, 24), M, WIDTH, backlash=0.025, direction=UP)
    for shift in (0.0, 0.2, 0.4):
        pair.profile_shift[0] = shift
        distance = pair.mesh().backlash.center_distance
        print(f"Spur pair: x1 = {shift}, center distance {distance:.3f}")
    return pair


def helical_pair():
    """Set the backlash and the center distance, the thinning of the teeth follows."""
    pair = HelicalGearPair(
        (12, 24),
        M,
        WIDTH,
        helix_angle=BETA,
        center_distance=38.4,
        backlash=np.radians(0.25),
        backlash_type="angle2",
        direction=UP,
        placement=Placement(x=SPACING),
    )
    mesh = pair.mesh()
    thinning = mesh.gear1.nominal.thinning
    backlash = mesh.backlash.coefficient
    print(f"Helical pair: thinning {thinning:.4f}, backlash {backlash:.4f} modules")
    return pair


def rack_pair():
    """The pinion rolls along the rack."""
    pair = HelicalRackPair(
        (12, 10),
        M,
        WIDTH,
        helix_angle=BETA,
        backlash=0.025,
        fixed="rack",
        travel=10,
        placement=Placement(x=2 * SPACING),
    )
    print(f"Rack: {pair.travel_per_turn:.2f} per turn of the pinion")
    return pair


def bevel_pair():
    """The cone angles follow from the shaft angle, the thinning from the backlash."""
    pair = BevelGearPair(
        (16, 24),
        M,
        WIDTH,
        shaft_angle=np.radians(60),
        spiral_angle=0.5,
        trace_curvature=0.07,
        root_fillet=0.2,
        backlash=0.04,
        direction=UP,
        placement=Placement(x=3 * SPACING),
    )
    print(f"Bevel pair: cone angles {np.degrees(pair.cone_angles).round(2)} deg")
    return pair


def cycloid_pair():
    """Two rolling circles for the pair. These make straight radial roots."""
    return CycloidGearPair(
        (8, 30),
        M,
        WIDTH,
        rolling_radius=(8 / 4, 30 / 4),
        root_fillet=0.2,
        backlash=0.025,
        direction=UP,
        placement=Placement(x=4 * SPACING),
    )


if __name__ == "__main__":
    pairs = [spur_pair(), helical_pair(), rack_pair(), bevel_pair(), cycloid_pair()]
    show(*[part for pair in pairs for part in pair.build_parts()])
