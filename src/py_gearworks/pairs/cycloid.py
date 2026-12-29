"""CycloidGearPair and CycloidRingPair: cycloid teeth on parallel axes."""

from dataclasses import dataclass
from typing import Any, ClassVar, TypeVar

from py_gearworks.mesh import CylindricalMesh, GearMesh
from py_gearworks.pairs.base import PairTargets, PerGear
from py_gearworks.pairs.results import CylindricalResults
from py_gearworks.pairs.stage import GearPair, inputs_of
from py_gearworks.presets import CycloidGear, CycloidRingGear


@dataclass(eq=False, kw_only=True)
class CycloidGearTargets(PairTargets):
    """Inputs of a CycloidGearPair: the ones of a CycloidGear, and the ones of the pair.

    See Also
    --------
    PairTargets, GearParameters : The other attributes.
    """

    rolling_radius: PerGear[float] = PerGear(2.0)
    """Radius of the circle that rolls inside the pitch circle of each gear.

    Module coefficient. It draws the dedendum of this gear and the addendum of the
    other. number_of_teeth / 4 (half the pitch radius) gives straight radial roots on a
    spur gear. One value for all gears, or one for each.
    """
    root_fillet: PerGear[float] = PerGear(0.0)
    """Fillet radius at the root corners, 0 leaves them sharp.

    Module coefficient. One value for all gears, or one for each.
    """
    helix_angle: float = 0.0
    """Helix angle of gear 1 at the pitch circle, radians.

    The sign is the hand of the teeth. Gear 2 has the opposite. 0 is a spur gear.
    """
    herringbone: bool = False
    """True: the helix turns back at the middle of the width, on all gears."""
    anchor: PerGear[float] = PerGear(0.0)
    """Where the reference section is along the width, 0 to 1.

    0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1 put
    it next to the gear. The reference section lies in the XY plane of the gear, with a
    tooth centered on the X axis. It is meant to be the one to mesh with. One value for
    all gears, or one for each.
    """
    axial_offset: float = 0.0
    """Height of the reference section of gear 2 above that of gear 1.

    A real length, see `anchor`.
    """

    GEARS: ClassVar = (CycloidGear, CycloidGear)
    MESH: ClassVar[type[GearMesh]] = CylindricalMesh
    SHARED: ClassVar[tuple[str, ...]] = ("module", "herringbone")
    OPPOSITE: ClassVar[tuple[str, ...]] = ("helix_angle",)

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        parameters = super()._gear_parameters(i)
        parameters["rolling_radius_d"] = self.rolling_radius[i]
        parameters["rolling_radius_a"] = self.rolling_radius[1 - i]
        return parameters

    @classmethod
    def _per_gear_names(cls) -> list[str]:
        # not a parameter of the gears
        return [name for name in super()._per_gear_names() if name != "rolling_radius"]

    @classmethod
    def _read_nominals(cls, nominal1, nominal2) -> dict[str, Any]:
        radii = (nominal1.rolling_radius_d, nominal2.rolling_radius_d)
        return super()._read_nominals(nominal1, nominal2) | {"rolling_radius": radii}

    def _place(self, mesh: CylindricalMesh) -> None:
        mesh.gear1.placement = self.placement
        mesh.gear2.placement = mesh.mating_placement(
            self.direction, self.bias, self.axial_offset
        )


TargetsT = TypeVar("TargetsT", bound=CycloidGearTargets)


class CycloidPair(CylindricalResults, GearPair[TargetsT]):
    """Two gears with cycloid teeth. The base of the cycloid pairs.

    See Also
    --------
    CylindricalResults, GearPair : The results.
    """


class CycloidGearPair(CycloidPair[CycloidGearTargets]):
    """Two external cycloid gears with straight, helical or herringbone teeth.

    The parameters are the inputs described in CycloidGearTargets: the ones of a
    CycloidGear, with one or two values, and the ones that belong to the pair. They are
    kept in `targets`, see `GearStage`.

    The difference to a single gear is in the rolling circles: there are two in a pair,
    and each of them draws the dedendum of one gear and the addendum of the other.

    The center distance is fixed, so `backlash` is reached with thinner teeth.

    Examples
    --------
    >>> pair = CycloidGearPair((8, 30), 2, 5, rolling_radius=(2, 7.5))
    >>> pinion, wheel = (gear.nominal for gear in pair.gears())
    >>> pinion.rolling_radius_a, pinion.rolling_radius_d
    (7.5, 2)
    >>> wheel.rolling_radius_a, wheel.rolling_radius_d
    (2, 7.5)
    """

    TARGETS: ClassVar = CycloidGearTargets

    @inputs_of(CycloidGearTargets)
    def __init__(self, targets: CycloidGearTargets):
        super().__init__(targets)


@dataclass(eq=False, kw_only=True)
class CycloidRingTargets(CycloidGearTargets):
    """Inputs of a CycloidRingPair: the ones of both presets and of the pair.

    See Also
    --------
    CycloidGearTargets, PairTargets, GearParameters : The other attributes.
    """

    rolling_radius: PerGear[float] = PerGear(2.0)
    """Radii of the two rolling circles, module coefficients.

    The first one rolls inside both pitch circles: it draws the dedendum of the pinion
    and the addendum of the ring. The second one rolls on the outside of both: it draws
    the addendum of the pinion and the dedendum of the ring. If they add up to more than
    the center distance, the tooth tips collide.
    """
    helix_angle: float = 0.0
    """Helix angle of both gears at the pitch circle, radians.

    The sign is the hand of the teeth, a pinion and its ring have the same. 0 is a spur
    gear.
    """
    rim_thickness: float = 1.0
    """Material outside of the dedendum of the ring.

    Module coefficient, larger than its end_chamfer.
    """

    GEARS: ClassVar = (CycloidGear, CycloidRingGear)
    SHARED: ClassVar[tuple[str, ...]] = ("module", "helix_angle", "herringbone")
    OPPOSITE: ClassVar[tuple[str, ...]] = ()

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        own = {"rim_thickness": self.rim_thickness} if i else {}
        return super()._gear_parameters(i) | own

    @classmethod
    def _read_nominals(cls, nominal1, nominal2) -> dict[str, Any]:
        own = {"rim_thickness": nominal2.rim_thickness}
        return super()._read_nominals(nominal1, nominal2) | own


class CycloidRingPair(CycloidPair[CycloidRingTargets]):
    """A cycloid pinion in a ring gear, straight, helical or herringbone.

    The parameters are the inputs described in CycloidRingTargets: the ones of a
    CycloidGear and a CycloidRingGear, and the ones that belong to the pair. They are
    kept in `targets`, see `GearStage`.

    The center distance is fixed, so `backlash` is reached with thinner teeth.
    `direction` points from the pinion to the center of the ring, so the teeth meet on
    the opposite side of the pinion.

    Examples
    --------
    >>> pair = CycloidRingPair((12, 40), 2, 5, rolling_radius=(3, 2))
    >>> pinion, ring = (gear.nominal for gear in pair.gears())
    >>> pinion.rolling_radius_d == ring.rolling_radius_a == 3
    True
    """

    TARGETS: ClassVar = CycloidRingTargets

    @inputs_of(CycloidRingTargets)
    def __init__(self, targets: CycloidRingTargets):
        super().__init__(targets)
