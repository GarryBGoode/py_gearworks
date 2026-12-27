"""CycloidGearPair: two external gears with cycloid teeth on parallel axes."""

from dataclasses import dataclass
from typing import Any, ClassVar

from py_gearworks.mesh import CylindricalMesh, GearMesh
from py_gearworks.pairs.base import GearPair, PerGear
from py_gearworks.presets import CycloidGear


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
