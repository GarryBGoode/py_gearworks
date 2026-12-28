# Copyright 2026 Gergely Bencsik
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
# http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.


from dataclasses import dataclass
from enum import Enum

import numpy as np

import py_gearworks.gearmath.planetary as plm

# Tooth-count helper for the old gear classes. The calculations are in
# gearmath/planetary.py. Sets on the new engine: pairs/planetary.py.


@dataclass
class PlanetaryRotations:
    """Angular velocities for all members of a planetary gearset.

    Attributes
    ----------
    ring, carry, sun, planet : float
        Angular velocity of the corresponding gearset member. Units are inherited
        from the input speed used to calculate the result.
    """

    ring: float
    carry: float
    sun: float
    planet: float


class PlanetaryGearType(Enum):
    """Selectable members of a planetary gearset."""

    SUN = 1
    PLANET = 2
    RING = 3
    CARRY = 4


class PlanetaryGearset:
    """
    A helper class for managing planetary gearsets.
    This class handles transmission ratios, possible planet locations, and other basic
    data related to planetary gears.
    This class is independent of gear types or tooth profiles, only considers number of
    teeth.
    """

    def __init__(self, n_sun, n_ring, n_planet, num_planets):
        """Initialize a planetary gearset.

        Parameters
        ----------
        n_sun, n_ring, n_planet : int
            Tooth counts of the sun, ring, and each planet gear.
        num_planets : int
            Number of planet gears in the assembly.
        """
        self.n_sun = n_sun
        self.n_ring = n_ring
        self.n_planet = n_planet
        self.num_planets = num_planets

    def get_planet_position_angles(self):
        """Return tooth-aligned candidate planet positions in radians.

        Returns
        -------
        np.ndarray
            Equally spaced angles for the ``n_sun + n_ring`` valid tooth phases.
        """
        return plm.planet_positions(self.n_sun, self.n_ring)

    def min_sun_ratio_from_planets(self):
        """Return the minimum sun-to-ring pitch-radius ratio for planet clearance.

        The result models adjacent planet pitch circles as touching. It is a
        geometric lower bound; addenda and tooth clearance require additional
        design margin.

        Returns
        -------
        float
            Minimum allowable ratio of sun pitch radius to ring pitch radius.
        """

        R_poly = np.sin(np.pi / self.num_planets)
        R_sun = (1 - R_poly) / (1 + R_poly)
        return R_sun

    def max_num_planets(self, addendum_ratio=1.0):
        """Return the maximum evenly spaced planets that fit within the gearset.

        Parameters
        ----------
        addendum_ratio : float, default=1.0
            Addendum height relative to the module used for planet clearance.

        Returns
        -------
        int
            Largest whole number of evenly distributed planet gears that fit.
        """
        # at unit module, with the reference pitch circles touching
        return plm.max_number_of_planets(
            center_distance=(self.n_ring + self.n_sun) / 4,
            tip_radius=self.n_planet / 2 + addendum_ratio,
        )

    def get_planet_angles_distributed(self):
        """
        Returns the angles of the planets distributed (close to) evenly around the sun
        gear, given the number of planets. If even distribution is not possible, the
        closest possible valid distribution is returned. The angles are in radians.
        """
        return plm.planet_angles(self.n_sun, self.n_ring, self.num_planets)

    def get_planet_directions_distributed(self):
        """
        Returns the direction vectors of the planets distributed (close to) evenly around the sun
        gear, given the number of planets. If even distribution is not possible, the
        closest possible valid distribution is returned. The directions are unit vectors in the XY plane.
        """
        angles = self.get_planet_angles_distributed()
        directions = np.column_stack(
            (np.cos(angles), np.sin(angles), np.zeros_like(angles))
        )
        return directions

    def get_ratio(
        self, w=1, driven=PlanetaryGearType.SUN, stationary=PlanetaryGearType.CARRY
    ):
        """Calculate member velocities from a driven and stationary gearset member.

        Parameters
        ----------
        w : float, default=1
            Angular velocity assigned to ``driven``.
        driven : PlanetaryGearType, default=PlanetaryGearType.SUN
            Gearset member supplied with the input velocity.
        stationary : PlanetaryGearType, default=PlanetaryGearType.CARRY
            Gearset member held at zero velocity. It must differ from ``driven``.

        Returns
        -------
        PlanetaryRotations
            Angular velocities of the sun, ring, carrier, and planet members.

        Raises
        ------
        ValueError
            If the driven/stationary combination is not supported.
        """
        members = {
            PlanetaryGearType.SUN: "sun",
            PlanetaryGearType.RING: "ring",
            PlanetaryGearType.CARRY: "carrier",
        }
        if driven not in members:
            raise ValueError("Invalid driven gear type.")
        if stationary not in members or stationary == driven:
            raise ValueError(f"Invalid stationary gear type for driven {driven.name}.")
        speeds = plm.planetary_speeds(
            self.n_sun,
            self.n_planet,
            self.n_ring,
            **{members[driven]: w, members[stationary]: 0},
        )
        return PlanetaryRotations(
            sun=speeds.sun,
            ring=speeds.ring,
            carry=speeds.carrier,
            planet=speeds.planet,
        )
