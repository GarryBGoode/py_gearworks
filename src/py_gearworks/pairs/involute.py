"""Pairs with involute teeth: two gears, a pinion and a ring, or a gear and a rack."""

from dataclasses import dataclass
from typing import Any, ClassVar

import py_gearworks.gearmath.basic_gearmath as bgm
from py_gearworks.defs import PI
from py_gearworks.mesh import CylindricalMesh, GearMesh, RackMesh
from py_gearworks.pairs.base import GearPair, PerGear
from py_gearworks.presets import (
    HelicalGear,
    HelicalRack,
    HelicalRingGear,
    SpurGear,
    SpurRack,
    SpurRingGear,
)


@dataclass(eq=False, kw_only=True)
class InvolutePair(GearPair):
    """Shared by the involute pairs.

    Involutes also mesh when they are moved apart, so there are two ways to set the
    backlash. It has a default, pass None to leave it open:

    =============  =================  ================================================
    `backlash`     `center_distance`  result
    =============  =================  ================================================
    None           None               the backlash that `thinning` gives, the center
                                      distance follows the profile shifts
    given          None               the center distance follows
    None           given              the backlash follows
    given          given              the teeth get thinner (or thicker)
    =============  =================  ================================================

    Attributes
    ----------
    pressure_angle : float
        Radians.
    end_chamfer, anchor : float, per gear
        See CylindricalNominal.
    center_distance : float or None
        Real length. For a rack, from the axis of the gear to the pitch line.
    backlash_type : str
        "along_line_of_action" (distance between the inactive flanks, in the transverse
        section, real length) or "normal" (the same perpendicular to the teeth, what a
        feeler gauge measures), besides the ones of GearPair.
    axial_offset : float
        Height of the reference section of gear 2 above that of gear 1, real length.

    See Also
    --------
    GearPair : The other attributes.
    """

    pressure_angle: float = 20 * PI / 180
    end_chamfer: PerGear[float] = PerGear(0.0)
    anchor: PerGear[float] = PerGear(0.0)
    center_distance: float | None = None
    axial_offset: float = 0.0

    SHARED: ClassVar[tuple[str, ...]] = ("module", "pressure_angle")

    @property
    def _thins_for_backlash(self) -> bool:
        return self.backlash is not None and self.center_distance is not None

    def _mesh_with(self, extra_thinning: float) -> GearMesh:
        mesh = super()._mesh_with(extra_thinning)
        if self.center_distance is not None:
            mesh.backlash.center_distance = self.center_distance
        elif self.backlash is not None:
            mesh.backlash.check_type(self.backlash_type)
            setattr(mesh.backlash, self.backlash_type, self.backlash)
        return mesh


@dataclass(eq=False, kw_only=True)
class InvoluteGearPair(InvolutePair):
    """Shared by the pairs of two gears and those of a pinion and a ring.

    Attributes
    ----------
    profile_shift : float, per gear
    root_fillet : float or None, per gear
        See InvoluteNominal.

    See Also
    --------
    InvolutePair, GearPair : The other attributes.
    """

    profile_shift: PerGear[float] = PerGear(0.0)
    root_fillet: PerGear[float | None] = PerGear(None)

    MESH: ClassVar[type[GearMesh]] = CylindricalMesh

    def _place(self, mesh: CylindricalMesh) -> None:
        mesh.gear1.placement = self.placement
        mesh.gear2.placement = mesh.mating_placement(
            self.direction, self.bias, self.axial_offset
        )


@dataclass(eq=False, kw_only=True)
class SpurGearPair(InvoluteGearPair):
    """Two external involute gears with straight teeth.

    The parameters are the ones of a SpurGear, with one or two values, and the ones
    that belong to the pair. See InvoluteGearPair, InvolutePair and GearPair.

    Examples
    --------
    >>> import numpy as np
    >>> pair = SpurGearPair((20, 40), module=2, width=10)
    >>> round(pair.mesh().backlash.center_distance, 4)
    60.269
    >>> pair.profile_shift[0] = 0.3
    >>> round(pair.mesh().backlash.center_distance, 4)
    60.8297
    >>> pair.backlash, pair.backlash_type = np.radians(1), "angle1"
    >>> round(pair.mesh().backlash.coefficient, 4)
    0.1775
    >>> gear1, gear2 = pair.gears()
    >>> parts = pair.build_parts()  # doctest: +SKIP
    """

    GEARS: ClassVar = (SpurGear, SpurGear)


@dataclass(eq=False, kw_only=True)
class HelicalGearPair(InvoluteGearPair):
    """Two external involute gears with helical or herringbone teeth.

    The parameters are the ones of a HelicalGear, with one or two values, and the ones
    that belong to the pair. See InvoluteGearPair, InvolutePair and GearPair.

    Attributes
    ----------
    helix_angle : float
        Of gear 1, radians. Gear 2 has the opposite.
    herringbone : bool

    Examples
    --------
    >>> import numpy as np
    >>> pair = HelicalGearPair((20, 40), 2, 10, helix_angle=np.radians(20))
    >>> [round(float(np.degrees(g.nominal.helix_angle)), 6) for g in pair.gears()]
    [20.0, -20.0]
    """

    helix_angle: float = 30 * PI / 180
    herringbone: bool = False

    GEARS: ClassVar = (HelicalGear, HelicalGear)
    SHARED: ClassVar[tuple[str, ...]] = (*InvolutePair.SHARED, "herringbone")
    OPPOSITE: ClassVar[tuple[str, ...]] = ("helix_angle",)


@dataclass(eq=False, kw_only=True)
class InvoluteRingPair(InvoluteGearPair):
    """Shared by SpurRingPair and HelicalRingPair. Gear 1 is the pinion, 2 the ring.

    A larger center distance makes the backlash smaller, the opposite of external gears.
    `direction` points from the pinion to the center of the ring, so the teeth meet on
    the opposite side of the pinion.

    Attributes
    ----------
    profile_shift : float, per gear
        On the ring, positive is inwards and makes its teeth thicker. Shifts that add up
        to 0 keep the center distance.
    root_fillet : float or None, per gear
        See InvoluteNominal. Can't be None for the ring.
    rim_thickness : float
        Of the ring, see RingNominal.

    See Also
    --------
    InvolutePair, GearPair, GearParameters : The other attributes.
    """

    root_fillet: PerGear[float | None] = PerGear((None, 0.0))
    rim_thickness: float = 1.0

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        own = {"rim_thickness": self.rim_thickness} if i else {}
        return super()._gear_parameters(i) | own

    @classmethod
    def _read_nominals(cls, nominal1, nominal2) -> dict[str, Any]:
        own = {"rim_thickness": nominal2.rim_thickness}
        return super()._read_nominals(nominal1, nominal2) | own


@dataclass(eq=False, kw_only=True)
class SpurRingPair(InvoluteRingPair):
    """An involute pinion with straight teeth in a ring gear.

    The parameters are the ones of a SpurGear and a SpurRingGear, and the ones that
    belong to the pair. See InvoluteRingPair, InvolutePair and GearPair.

    Examples
    --------
    >>> pair = SpurRingPair((20, 60), module=2, width=10, backlash=None)
    >>> round(pair.mesh().backlash.center_distance, 4)
    40.0
    >>> pair.backlash = 0.1
    >>> round(pair.mesh().backlash.center_distance, 4)
    39.7154
    >>> pinion, ring = pair.gears()
    """

    GEARS: ClassVar = (SpurGear, SpurRingGear)


@dataclass(eq=False, kw_only=True)
class HelicalRingPair(InvoluteRingPair):
    """An involute pinion with helical or herringbone teeth in a ring gear.

    The parameters are the ones of a HelicalGear and a HelicalRingGear, and the ones
    that belong to the pair. See InvoluteRingPair, InvolutePair and GearPair.

    Attributes
    ----------
    helix_angle : float
        Of both gears, radians: they have the same hand.
    herringbone : bool

    Examples
    --------
    >>> import numpy as np
    >>> pair = HelicalRingPair((20, 60), 2, 10, helix_angle=np.radians(20))
    >>> [round(float(np.degrees(g.nominal.helix_angle)), 6) for g in pair.gears()]
    [20.0, 20.0]
    """

    helix_angle: float = 30 * PI / 180
    herringbone: bool = False

    GEARS: ClassVar = (HelicalGear, HelicalRingGear)
    SHARED: ClassVar[tuple[str, ...]] = (
        *InvolutePair.SHARED,
        "helix_angle",
        "herringbone",
    )


@dataclass(eq=False, kw_only=True)
class InvoluteRackPair(InvolutePair):
    """Shared by SpurRackPair and HelicalRackPair. Gear 1 is the pinion, 2 the rack.

    Attributes
    ----------
    profile_shift : float
        Of the pinion.
    root_fillet : float or None, per gear
        See InvoluteNominal. Can't be None for the rack.
    rim_thickness, end_length : float
        Of the rack, see RackNominal.
    fixed : str
        Which one is at `placement`, "pinion" or "rack". The other one is placed on it,
        and `bias` moves that one.
    teeth : int
        With a fixed pinion: moves the rack by this many teeth in its +Y direction, from
        where its origin is within half a pitch of the pinion.
    travel : float
        With a fixed rack: position of the pinion along the rack, in the +Y direction
        from its origin, real length. The pinion rolls. `direction` has no effect then.

    See Also
    --------
    InvolutePair, GearPair : The other attributes.
    """

    profile_shift: float = 0.0
    root_fillet: PerGear[float | None] = PerGear((None, 0.0))
    rim_thickness: float = 1.0
    end_length: float = 0.0
    fixed: str = "pinion"
    teeth: int = 0
    travel: float = 0.0

    MESH: ClassVar[type[GearMesh]] = RackMesh

    @property
    def ratio(self) -> float:
        """Infinite, a rack doesn't turn. See `travel_per_turn`."""
        return float("inf")

    @property
    def travel_per_turn(self) -> float:
        """How far the rack moves for one turn of the pinion."""
        beta = getattr(self, "helix_angle", 0.0)
        module_t = bgm.transverse_module(self.module, beta)
        return float(PI * module_t * self.number_of_teeth[0])

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        names = ("rim_thickness", "end_length") if i else ("profile_shift",)
        own = {name: getattr(self, name) for name in names}
        return super()._gear_parameters(i) | own

    @classmethod
    def _read_nominals(cls, nominal1, nominal2) -> dict[str, Any]:
        return super()._read_nominals(nominal1, nominal2) | {
            "profile_shift": nominal1.profile_shift,
            "rim_thickness": nominal2.rim_thickness,
            "end_length": nominal2.end_length,
        }

    def _place(self, mesh: RackMesh) -> None:
        if self.fixed == "pinion":
            if self.travel:
                raise ValueError(
                    "The pinion can't travel along the rack while it is fixed, set "
                    'fixed="rack".'
                )
            mesh.pinion.placement = self.placement
            mesh.rack.placement = mesh.mating_rack_placement(
                self.direction, self.bias, self.axial_offset, self.teeth
            )
        elif self.fixed == "rack":
            if self.teeth:
                raise ValueError(
                    "teeth moves the rack, which is fixed. Use travel for the pinion."
                )
            mesh.rack.placement = self.placement
            mesh.pinion.placement = mesh.mating_pinion_placement(
                self.travel, self.bias, -self.axial_offset
            )
        else:
            raise ValueError(f'fixed has to be "pinion" or "rack": {self.fixed!r}.')


@dataclass(eq=False, kw_only=True)
class SpurRackPair(InvoluteRackPair):
    """An external involute gear with straight teeth and its rack.

    The parameters are the ones of a SpurGear and a SpurRack, and the ones that belong
    to the pair. See InvoluteRackPair, InvolutePair and GearPair.

    Examples
    --------
    >>> pair = SpurRackPair((20, 10), module=2, backlash=None)
    >>> pair.fixed, pair.travel = "rack", 10
    >>> pinion, rack = pair.gears()
    >>> round(float(pinion.placement.x), 6), round(float(pinion.placement.y), 6)
    (20.0, 10.0)
    """

    GEARS: ClassVar = (SpurGear, SpurRack)


@dataclass(eq=False, kw_only=True)
class HelicalRackPair(InvoluteRackPair):
    """An external involute gear with helical or herringbone teeth and its rack.

    The parameters are the ones of a HelicalGear and a HelicalRack, and the ones that
    belong to the pair. See InvoluteRackPair, InvolutePair and GearPair.

    Attributes
    ----------
    helix_angle : float
        Of the pinion, radians. The rack has the opposite.
    herringbone : bool

    Examples
    --------
    >>> import numpy as np
    >>> pair = HelicalRackPair((20, 10), 2, 10, helix_angle=np.radians(20))
    >>> round(pair.travel_per_turn, 3)
    133.729
    """

    helix_angle: float = 30 * PI / 180
    herringbone: bool = False

    GEARS: ClassVar = (HelicalGear, HelicalRack)
    SHARED: ClassVar[tuple[str, ...]] = (*InvolutePair.SHARED, "herringbone")
    OPPOSITE: ClassVar[tuple[str, ...]] = ("helix_angle",)
