"""Ring gears and planetary sets on the new engine (pairs/).

From left to right: a pinion in a ring, a herringbone planetary set with profile shifts,
and a cycloid set.
"""

import numpy as np
from ocp_vscode import show

from py_gearworks.defs import UP
from py_gearworks.engine import Placement
from py_gearworks.pairs import CycloidPlanetarySet, HelicalPlanetarySet, SpurRingPair

M = 2.0  # module
WIDTH = 10.0


def ring_pair():
    """More backlash is less center distance here."""
    pair = SpurRingPair((17, 40), M, WIDTH, rim_thickness=2, direction=UP)
    for backlash in (0.0, 0.05, 0.1):
        pair.targets.backlash = backlash
        distance = pair.center_distance
        print(f"Ring pair: backlash {backlash}, center distance {distance:.3f}")
    return pair


def helical_set():
    """Planets with a tooth less than the space between sun and ring: shifts fill it."""
    planetary = HelicalPlanetarySet(
        (18, 20, 60),
        M,
        WIDTH,
        helix_angle=np.radians(20),
        herringbone=True,
        profile_shift=(0.4, 0.4, -0.2),
        number_of_planets=4,
        rim_thickness=2,
        placement=Placement(x=120),
    )
    print(f"Helical set: center distance {planetary.center_distance:.3f}")
    print(f"  planets at {np.degrees(planetary.planet_angles).round(2)} deg")
    print(f"  at most {planetary.max_number_of_planets} planets fit")
    print(f"  sun -> carrier, ring fixed: {planetary.ratio():.3f}")
    print(
        f"  sun -> ring, carrier fixed: {planetary.ratio('sun', 'ring', 'carrier'):.3f}"
    )
    print(f"  {planetary.speeds(sun=1000, ring=0)}")
    for name in ("sun_planet", "planet_ring"):
        mesh = getattr(planetary, name)
        backlash, contact = mesh.backlash.normal, mesh.contact.transverse_ratio()
        print(f"  {name}: normal backlash {backlash:.3f}, contact ratio {contact:.3f}")
    return planetary


def cycloid_set():
    """Two rolling circles for the whole set. These make straight radial roots.

    The planets are turned until they touch, so the backlash can be seen on one side.
    """
    return CycloidPlanetarySet(
        (12, 18, 48),
        M,
        WIDTH,
        rolling_radius_sun=12 / 4,
        rolling_radius_planet=18 / 4,
        root_fillet=0.2,
        rim_thickness=2,
        bias=1,
        placement=Placement(x=260),
    )


if __name__ == "__main__":
    parts = [*ring_pair().build_parts()]
    for planetary in (helical_set(), cycloid_set()):
        sun, planets, ring = planetary.build_parts()
        parts += [sun, *planets, ring]
    show(*parts)
