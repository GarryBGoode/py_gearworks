"""Planetary gear sets: speeds, ratios and where the planets fit.

Only tooth counts matter here, so it holds for every tooth form. One sun, one ring, and
planets that mesh with both. Speeds are signed, in any unit, seen from outside.
"""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

MEMBERS = ("sun", "planet", "ring", "carrier")


@dataclass(frozen=True)
class PlanetarySpeeds:
    """Speeds of the members of a planetary set, all in the same unit.

    The speed of the planets is the one about their own axis, seen from outside.
    Relative to the carrier (in their bearings) it is ``planet - carrier``.
    """

    sun: float
    planet: float
    ring: float
    carrier: float


def planetary_speeds(
    z_sun: int,
    z_planet: int,
    z_ring: int,
    *,
    sun: float | None = None,
    ring: float | None = None,
    carrier: float | None = None,
) -> PlanetarySpeeds:
    """Speeds of all members from two of them, by the Willis equation.

    z_sun * sun + z_ring * ring = (z_sun + z_ring) * carrier

    Parameters
    ----------
    z_sun, z_planet, z_ring : int
        Tooth counts, all positive.
    sun, ring, carrier : float or None
        The speeds of exactly two members, 0 for a fixed one.

    Examples
    --------
    >>> planetary_speeds(20, 20, 60, sun=1, ring=0)
    PlanetarySpeeds(sun=1, planet=-0.5, ring=0, carrier=0.25)
    """
    if sum(speed is None for speed in (sun, ring, carrier)) != 1:
        raise ValueError(
            "Give the speeds of exactly two of sun, ring and carrier, 0 for a fixed "
            "one."
        )
    if carrier is None:
        carrier = (z_sun * sun + z_ring * ring) / (z_sun + z_ring)
    elif ring is None:
        ring = ((z_sun + z_ring) * carrier - z_sun * sun) / z_ring
    else:
        sun = ((z_sun + z_ring) * carrier - z_ring * ring) / z_sun
    # an external pair, seen from the carrier
    planet = carrier - (sun - carrier) * z_sun / z_planet
    return PlanetarySpeeds(sun=sun, planet=planet, ring=ring, carrier=carrier)


def planetary_ratio(
    z_sun: int, z_planet: int, z_ring: int, driver: str, driven: str, fixed: str
) -> float:
    """Return the turns of the driver for one turn of the driven member.

    Negative if they turn in opposite directions.

    Parameters
    ----------
    z_sun, z_planet, z_ring : int
    driver, driven, fixed : str
        Three different ones of "sun", "ring" and "carrier". `driven` can be "planet"
        too.

    Examples
    --------
    >>> planetary_ratio(20, 20, 60, driver="sun", driven="carrier", fixed="ring")
    4.0
    >>> planetary_ratio(20, 20, 60, driver="sun", driven="ring", fixed="carrier")
    -3.0
    """
    names = (driver, driven, fixed)
    if (
        len(set(names)) != 3
        or not set(names) <= set(MEMBERS)
        or "planet" in (driver, fixed)
    ):
        raise ValueError(
            'driver, driven and fixed have to be different ones of "sun", "ring" and '
            f'"carrier" (driven can be "planet"), got {names}.'
        )
    speeds = planetary_speeds(z_sun, z_planet, z_ring, **{driver: 1.0, fixed: 0.0})
    return 1 / getattr(speeds, driven)


def planet_positions(z_sun: int, z_ring: int) -> np.ndarray:
    """All angles where a planet fits, if there is one at 0. Shape (z_sun + z_ring,).

    With the sun and the ring held, a planet only fits between their teeth at these
    places on the carrier, in radians.
    """
    count = z_sun + z_ring
    return np.arange(count) * 2 * np.pi / count


def planet_angles(z_sun: int, z_ring: int, number_of_planets: int) -> np.ndarray:
    """Angles of the planets, as evenly spaced as the teeth allow. Shape (N,).

    Exactly even if z_sun + z_ring can be divided by the number of planets. Otherwise
    the closest places where a planet fits, see `planet_positions`. The first is at 0.

    Examples
    --------
    >>> np.degrees(planet_angles(20, 61, 3)).round(3).tolist()
    [0.0, 120.0, 240.0]
    >>> np.degrees(planet_angles(20, 60, 3)).round(3).tolist()
    [0.0, 121.5, 238.5]
    """
    count = z_sun + z_ring
    even = np.arange(number_of_planets) * count / number_of_planets
    return np.round(even) * 2 * np.pi / count


def split_thickness_change(
    at_sun: float,
    at_ring: float,
    free: Sequence[bool],
    lowest: float = -np.inf,
    tolerance: float = 1e-6,
) -> np.ndarray | None:
    """Split what the two meshes of a planetary set need between the three gears.

    The thickness of the planets counts in both meshes: sun + planet = at_sun, and
    planet + ring = at_ring. Where that leaves a choice, the planet gets the value that
    is closest to those of the sun and the ring.

    Parameters
    ----------
    at_sun, at_ring : float
        Total change needed in the sun-planet and in the planet-ring mesh. Any unit.
    free : sequence of bool
        Which of the sun, the planet and the ring can change.
    lowest : float
        Lowest value a free gear can have, e.g. 0 to only allow thinner teeth.
    tolerance : float
        How much a limit can be missed by.

    Returns
    -------
    np.ndarray or None
        Shape (3,): sun, planet, ring. None if it is not possible.

    Examples
    --------
    >>> split_thickness_change(0.1, 0.1, (True, True, True)).round(3).tolist()
    [0.05, 0.05, 0.05]
    >>> split_thickness_change(0.1, 0.2, (True, False, True)).round(3).tolist()
    [0.1, 0.0, 0.2]
    >>> split_thickness_change(0.1, 0.2, (False, True, False)) is None
    True
    """
    low = np.where(free, lowest, 0.0)
    high = np.where(free, np.inf, 0.0)
    # the planet decides the other two
    planet_low = max(low[1], at_sun - high[0], at_ring - high[2])
    planet_high = min(high[1], at_sun - low[0], at_ring - low[2])
    if planet_low > planet_high + tolerance:
        return None
    planet = min(max((at_sun + at_ring) / 4, planet_low), planet_high)
    return np.array([at_sun - planet, planet, at_ring - planet])


def max_number_of_planets(center_distance: float, tip_radius: float) -> int:
    """Most planets that fit next to each other, evenly spaced, without touching.

    Parameters
    ----------
    center_distance : float
        From the sun to the planets.
    tip_radius : float
        Of the planets.

    Examples
    --------
    >>> max_number_of_planets(center_distance=40, tip_radius=22)
    5
    """
    if tip_radius >= center_distance:
        return 1
    return int(np.pi / np.arcsin(tip_radius / center_distance))
