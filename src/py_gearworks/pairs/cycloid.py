"""CycloidGearPair and CycloidRingPair: cycloid teeth on parallel axes."""

from dataclasses import dataclass
from typing import Any, ClassVar

from py_gearworks.mesh import CylindricalMesh, GearMesh
from py_gearworks.pairs.base import GearPair, PerGear
from py_gearworks.presets import CycloidGear, CycloidRingGear


@dataclass(eq=False, kw_only=True)
class CycloidGearPair(GearPair):
    """Two external cycloid gears with straight, helical or herringbone teeth.

    The parameters are the ones of a CycloidGear, with one or two values, and the ones
    that belong to the pair. The difference is in the rolling circles: there are two in
    a pair, and each of them draws the dedendum of one gear and the addendum of the
    other.

    The center distance is fixed, so `backlash` is reached with thinner teeth.

    Attributes
    ----------
    rolling_radius : float, per gear
        Radius of the circle that rolls inside the pitch circle of this gear, module
        coefficient. number_of_teeth / 4 (half the pitch radius) gives straight radial
        roots on a spur gear.
    root_fillet, anchor : float, per gear
        See CycloidNominal.
    helix_angle : float
        Of gear 1, radians. Gear 2 has the opposite.
    herringbone : bool
    axial_offset : float
        Height of the reference section of gear 2 above that of gear 1, real length.

    See Also
    --------
    GearPair : The other attributes.

    Examples
    --------
    >>> pair = CycloidGearPair((8, 30), 2, 5, rolling_radius=(2, 7.5))
    >>> pinion, wheel = (gear.nominal for gear in pair.gears())
    >>> pinion.rolling_radius_a, pinion.rolling_radius_d
    (7.5, 2)
    >>> wheel.rolling_radius_a, wheel.rolling_radius_d
    (2, 7.5)
    """

    rolling_radius: PerGear[float] = PerGear(2.0)
    root_fillet: PerGear[float] = PerGear(0.0)
    helix_angle: float = 0.0
    herringbone: bool = False
    anchor: PerGear[float] = PerGear(0.0)
    axial_offset: float = 0.0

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


@dataclass(eq=False, kw_only=True)
class CycloidRingPair(CycloidGearPair):
    """A cycloid pinion in a ring gear, straight, helical or herringbone.

    The parameters are the ones of a CycloidGear and a CycloidRingGear, and the ones
    that belong to the pair. The center distance is fixed, so `backlash` is reached with
    thinner teeth. `direction` points from the pinion to the center of the ring, so the
    teeth meet on the opposite side of the pinion.

    Attributes
    ----------
    rolling_radius : float, per gear
        Radii of the two rolling circles, module coefficients. The first one rolls
        inside both pitch circles: it draws the dedendum of the pinion and the addendum
        of the ring. The second one rolls on the outside of both: it draws the addendum
        of the pinion and the dedendum of the ring. If they add up to more than the
        center distance, the tooth tips collide.
    helix_angle : float
        Of both gears, radians: they have the same hand.
    rim_thickness : float
        Of the ring, see RingNominal.

    See Also
    --------
    CycloidGearPair, GearPair, GearParameters : The other attributes.

    Examples
    --------
    >>> pair = CycloidRingPair((12, 40), 2, 5, rolling_radius=(3, 2))
    >>> pinion, ring = (gear.nominal for gear in pair.gears())
    >>> pinion.rolling_radius_d == ring.rolling_radius_a == 3
    True
    """

    rim_thickness: float = 1.0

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
