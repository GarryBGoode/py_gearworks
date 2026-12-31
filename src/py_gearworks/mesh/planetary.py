"""PlanetaryMesh: a sun, planets and a ring in mesh."""

import warnings
from collections.abc import Callable, Sequence

import numpy as np
from scipy.optimize import brentq

import py_gearworks.gearmath.planetary as plm
from py_gearworks.defs import RIGHT
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Gear
from py_gearworks.mesh.backlash import InvoluteBacklash
from py_gearworks.mesh.base import direction_angle
from py_gearworks.mesh.cylindrical import CylindricalMesh


class PlanetaryMesh:
    """A sun, identical planets and a ring, involute or cycloid.

    Both meshes, sun-planet and planet-ring, have the same center distance. For involute
    gears it starts where the two have the same circumferential backlash, and can be
    changed. More distance is more backlash at the sun and less at the ring. Cycloid
    gears have a fixed one, so the ring needs z_sun + 2 z_planet teeth.

    As in the other meshes, no gear is changed or moved.

    Parameters
    ----------
    sun : Gear
    planets : sequence of Gear
        At least one, all the same apart from their placements.
    ring : Gear

    Attributes
    ----------
    sun, planets, ring
    sun_planet, planet_ring : CylindricalMesh
        The two meshes of the first planet, with their backlash. The planet is gear 2 in
        the first one, and gear 1 in the second one.

    Examples
    --------
    >>> from py_gearworks.presets import SpurGear, SpurRingGear
    >>> sun, ring = SpurGear(20, module=2), SpurRingGear(60, module=2)
    >>> planets = [SpurGear(20, module=2) for _ in range(4)]
    >>> mesh = PlanetaryMesh(sun, planets, ring)
    >>> for planet, placement in zip(planets, mesh.planet_placements()):
    ...     planet.placement = placement
    >>> ring.placement = mesh.ring_placement()
    >>> round(mesh.center_distance, 6)
    40.0
    """

    def __init__(self, sun: Gear, planets: Sequence[Gear], ring: Gear):
        self.sun = sun
        self.planets = tuple(planets)
        self.ring = ring
        if not self.planets:
            raise ValueError("A planetary set needs at least one planet.")
        self.sun_planet = CylindricalMesh(sun, self.planets[0])
        self.planet_ring = CylindricalMesh(self.planets[0], ring)
        if self.sun_planet.backlash.has_ring or not self.planet_ring.backlash.has_ring:
            raise ValueError(
                "A planetary set needs an external sun, external planets and a ring."
            )
        if isinstance(self.sun_planet.backlash, InvoluteBacklash):
            self.center_distance = self._balanced_center_distance()
        elif not np.isclose(
            self.sun_planet.backlash.center_distance,
            self.planet_ring.backlash.center_distance,
        ):
            z_sun, z_planet, z_ring = self.tooth_counts
            raise ValueError(
                "The center distance of cycloid gears is fixed, so the ring needs "
                f"z_sun + 2 z_planet = {z_sun + 2 * z_planet} teeth, got {z_ring}."
            )

    @property
    def tooth_counts(self) -> tuple[int, int, int]:
        """Tooth counts of the sun, a planet and the ring, all positive."""
        z_sun, z_planet, z_ring = (
            round(abs(gear.section.domain.bend.z_equiv))
            for gear in (self.sun, self.planets[0], self.ring)
        )
        return z_sun, z_planet, z_ring

    @property
    def center_distance(self) -> float:
        """Distance of the planets from the sun, shared by both meshes."""
        return self.sun_planet.backlash.center_distance

    @center_distance.setter
    def center_distance(self, value: float):
        self.sun_planet.backlash.center_distance = value
        self.planet_ring.backlash.center_distance = value

    @property
    def max_number_of_planets(self) -> int:
        """Most planets that fit next to each other, evenly spaced."""
        return plm.max_number_of_planets(self.center_distance, self._planet_tip_radius)

    @property
    def planet_play(self) -> float:
        """Angle a planet can turn while the sun, the ring and the carrier are held.

        Radians. The smaller one of the two meshes: with profile shifts the pitch
        circles that roll on the sun and on the ring are different, so the same backlash
        is a different angle.
        """
        return min(self.sun_planet.backlash.angle2, self.planet_ring.backlash.angle1)

    def planet_angles(self) -> np.ndarray:
        """Angles of the planets from the first one, radians. Shape (N,).

        As evenly spaced as the teeth allow, see gearmath.planetary.planet_angles.
        """
        z_sun, _, z_ring = self.tooth_counts
        return plm.planet_angles(z_sun, z_ring, len(self.planets))

    def planet_placements(self, direction: np.ndarray = RIGHT) -> list[Placement]:
        """Placements of the planets, around the sun where that is now.

        Warns if the planets, or the teeth beside or below the mesh, run into each
        other.

        Parameters
        ----------
        direction : np.ndarray
            Shape (3,). From the sun to the first planet in world coordinates, any
            length. The part along the axis is ignored. If nothing else is left, the X
            axis of the sun.
        """
        self._warn_collisions()
        rotation = self.sun.placement.rotation_matrix()
        angles = direction_angle(self.sun.placement, direction) + self.planet_angles()
        return [
            self.sun_planet.mating_placement(
                rotation @ np.array([np.cos(angle), np.sin(angle), 0.0])
            )
            for angle in angles
        ]

    def ring_placement(self) -> Placement:
        """Placement of the ring, around the first planet where that is now.

        It is around the sun too, and meshes with the other planets, if they are at
        their `planet_placements`.
        """
        to_center = (
            self.sun.placement.translation - self.planets[0].placement.translation
        )
        return self.planet_ring.mating_placement(to_center)

    def _balanced_center_distance(self) -> float:
        """Center distance where both meshes have the same circumferential backlash."""
        sun_planet, planet_ring = self.sun_planet.backlash, self.planet_ring.backlash
        return solve_center_distance(
            sun_planet,
            planet_ring,
            lambda: sun_planet.circumferential - planet_ring.circumferential,
            self.tooth_counts,
        )

    @property
    def _planet_tip_radius(self) -> float:
        planet = self.planets[0]
        # the middle, end chamfers don't count
        domain = planet.section_at(0.5).domain
        return float((domain.r + domain.h_limits.h_a) * planet.scale)

    def _warn_collisions(self) -> None:
        """Warn if neighbouring planets overlap, or tips reach the root of the mate."""
        angles = self.planet_angles()
        gap = np.min(np.diff(angles, append=2 * np.pi))
        distance = 2 * self.center_distance * np.sin(min(gap, np.pi) / 2)
        if len(self.planets) > 1 and distance <= 2 * self._planet_tip_radius:
            warnings.warn(
                f"The {len(self.planets)} planets run into each other.",
                stacklevel=3,
            )
        for mesh, name in (
            (self.sun_planet, "sun and the planets"),
            (self.planet_ring, "planets and the ring"),
        ):
            clearance = _tip_clearance(mesh)
            if clearance < 0:
                z_sun, z_planet, z_ring = self.tooth_counts
                warnings.warn(
                    f"The tips and roots of the {name} overlap by {-clearance:.4g}. "
                    "The profile shifts have to fit the tooth counts: x_sun + "
                    "2 x_planet + x_ring should be about "
                    f"{(z_ring - z_sun) / 2 - z_planet:g}.",
                    stacklevel=3,
                )


def solve_center_distance(
    sun_planet: InvoluteBacklash,
    planet_ring: InvoluteBacklash,
    difference: Callable[[], float],
    tooth_counts: Sequence[int],
) -> float:
    """Center distance where a condition on the two meshes of a planetary set holds.

    Parameters
    ----------
    sun_planet, planet_ring : InvoluteBacklash
        Moved while solving, and left at the result.
    difference : callable
        Is 0 where the condition holds, and grows with the center distance. Calculated
        from the two backlashes where they are.
    tooth_counts : sequence of int
        Sun, planet, ring, for the error message.
    """
    meshes = (sun_planet, planet_ring)

    def difference_at(distance: float) -> float:
        for backlash in meshes:
            backlash.center_distance = distance
        return difference()

    # both meshes exist from here: neither working pressure angle is below 0
    lowest = max(
        backlash.reference_center_distance * np.cos(backlash.pressure_angle)
        for backlash in meshes
    ) * (1 + 1e-12)
    highest = 2 * lowest
    if difference_at(lowest) > 0 or difference_at(highest) < 0:
        z_sun, z_planet, z_ring = tooth_counts
        raise ValueError(
            f"The planets don't fit between the sun and the ring: with {z_sun} and "
            f"{z_ring} teeth on those, they need about {(z_ring - z_sun) / 2:g} "
            f"teeth, got {z_planet}."
        )
    distance = float(brentq(difference_at, lowest, highest, xtol=1e-13))
    difference_at(distance)
    return distance


def _tip_clearance(mesh: CylindricalMesh) -> float:
    """Smallest distance from the tips of a gear to the root of its mate."""
    gear1, gear2 = mesh.gear1, mesh.gear2
    limits1, limits2 = (g.section_at(0.5).domain.h_limits for g in (gear1, gear2))
    backlash = mesh.backlash
    # distance of the pitch circles from each other: they move apart in a ring when the
    # center distance gets smaller
    offset = backlash.center_distance - backlash.reference_center_distance
    if backlash.has_ring:
        offset = -offset
    highest = max(limits1.h_a + limits2.h_d, limits2.h_a + limits1.h_d)
    return float(offset - highest * gear1.scale)
