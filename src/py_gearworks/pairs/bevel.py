"""BevelPair: two bevel gears with intersecting axes."""

import warnings

import numpy as np

from py_gearworks.defs import PI, RIGHT
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Gear
from py_gearworks.pairs.base import (
    GearPair,
    aligned_traces,
    check_bias,
    direction_angle,
    mesh_yaw,
)
from py_gearworks.pairs.tooth_form import bevel_backlash


class BevelPair(GearPair):
    """Two external bevel gears, or a bevel and a crown gear, with a common apex.

    The gears roll on their pitch cones, so the cone angles set the shaft angle, and the
    gears have only one correct position. The backlash comes from the thinning alone. It
    is the one at the large end; the play angles hold for the whole width. Its
    `center_distance` has no meaning for a bevel pair.

    The profile shifts should add up to 0. Otherwise they change the backlash, and
    can't be compensated by moving the gears.

    Parameters
    ----------
    gear1, gear2 : Gear
        Same module, cone distance and matching tooth sides, opposite spiral angles and
        trace curvatures. For the cone angles see `cone_angle_from_teeth`.

    Examples
    --------
    >>> from py_gearworks.gearmath import cone_angle_from_teeth
    >>> from py_gearworks.presets import BevelGear
    >>> cone1, cone2 = cone_angle_from_teeth(20, 40)
    >>> gear1 = BevelGear(20, 2, 8, cone_angle=cone1, thinning=0.02)
    >>> gear2 = BevelGear(40, 2, 8, cone_angle=cone2)
    >>> pair = BevelPair(gear1, gear2)
    >>> round(float(np.degrees(pair.shaft_angle)), 6)
    90.0
    >>> pair.place()
    """

    def __init__(self, gear1: Gear, gear2: Gear):
        _check_bevels(gear1, gear2)
        backlash = bevel_backlash(gear1, gear2)
        super().__init__(gear1, gear2, backlash)

        shifts = [
            getattr(getattr(gear, "nominal", None), "profile_shift", 0.0)
            for gear in (gear1, gear2)
        ]
        if not np.isclose(sum(shifts), 0, rtol=0, atol=1e-6):
            warnings.warn(
                "The profile shifts of a bevel pair should add up to 0, got "
                f"{shifts[0]} and {shifts[1]}. The circumferential backlash is "
                f"{backlash.circumferential:.4g} with them (negative: the teeth "
                "overlap).",
                stacklevel=2,
            )

    @property
    def shaft_angle(self) -> float:
        """Angle between the axes, the sum of the half-cone angles."""
        return self.gear1.section.domain.gamma + self.gear2.section.domain.gamma

    @property
    def apex(self) -> np.ndarray:
        """Common apex of the pitch cones, world coordinates, from gear 1."""
        height = self.gear1.section.domain.apex_height * self.gear1.scale
        return self.gear1.placement(np.array([0.0, 0.0, height]))

    def mating_placement(
        self, direction: np.ndarray = RIGHT, bias: float = 0.0
    ) -> Placement:
        """Placement of gear 2 in mesh with gear 1 where that is now.

        Parameters
        ----------
        direction : np.ndarray
            Shape (3,). From gear 1 to the pitch point in world coordinates, any length.
            The part along the axis of gear 1 is ignored. If nothing else is left, the X
            axis of gear 1.
        bias : float
            Where gear 2 is turned within the backlash: 0 is the middle, 1 and -1 touch
            the teeth of gear 1 after turning in the positive or negative direction.
        """
        check_bias(bias)
        trace1, trace2 = aligned_traces(self.gear1, self.gear2)
        twist1 = trace1 / self.backlash.radius1
        twist2 = trace2 / self.backlash.radius2

        domain1, domain2 = (g.section.domain for g in (self.gear1, self.gear2))
        phi = direction_angle(self.gear1.placement, direction)
        yaw = mesh_yaw(phi - twist1, domain1.bend.pitch_angle, domain2.bend.pitch_angle)
        yaw += twist1 - twist2 + bias * self.backlash.angle2 / 2

        # With both apexes in one point and parallel axes, gear 2 is tilted about the
        # apex, away from the pitch point, until the pitch cones touch.
        apex1, apex2 = (
            d.apex_height * self.backlash.module for d in (domain1, domain2)
        )
        return (
            self.gear1.placement
            * Placement(z=float(apex1), yaw=phi)
            * Placement(pitch=-self.shaft_angle)
            * Placement(z=float(-apex2), yaw=float(yaw - phi))
        )

    def place(self, direction: np.ndarray = RIGHT, bias: float = 0.0) -> None:
        """Move gear 2 into mesh with gear 1, see `mating_placement`."""
        self.gear2.placement = self.mating_placement(direction, bias)


def _check_bevels(gear1: Gear, gear2: Gear) -> None:
    """Raise if the gears can't roll on each other around a common apex."""
    if gear1 is gear2:
        raise ValueError("A pair needs two separate gears, got the same one twice.")
    domains = [gear.section.domain for gear in (gear1, gear2)]
    for domain in domains:
        if domain.gamma == 0:
            raise ValueError(
                "A BevelPair needs two bevel gears, got a cylindrical one."
            )
        if domain.bend.kappa < 0 or not 0 < domain.gamma <= PI / 2 + 1e-9:
            raise NotImplementedError(
                "Bevel pairs need external gears with cone angles of up to 180 deg, "
                f"pointing up. Got a half-cone angle of {domain.gamma} rad."
            )
    if domains[0].gamma + domains[1].gamma > PI - 1e-9:
        raise ValueError("Two crown gears can't roll on each other.")

    distance1, distance2 = (
        domain.radius_sphere * gear.scale
        for domain, gear in zip(domains, (gear1, gear2), strict=True)
    )
    if not np.isclose(distance1, distance2, rtol=1e-6, atol=0):
        raise ValueError(
            "Bevel gears need the same cone distance (pitch radius / sin(half-cone "
            f"angle)) to mesh, got {distance1} and {distance2}. See "
            "cone_angle_from_teeth for matching cone angles."
        )
    nominals = [getattr(gear, "nominal", None) for gear in (gear1, gear2)]
    for name in ("spiral_angle", "trace_curvature"):
        value1, value2 = (getattr(nominal, name, None) for nominal in nominals)
        if None in (value1, value2):
            continue
        if not np.isclose(value1, -value2, rtol=0, atol=1e-6):
            raise ValueError(
                f"Mating bevel gears need opposite signs of {name}, got {value1} and "
                f"{value2}."
            )
