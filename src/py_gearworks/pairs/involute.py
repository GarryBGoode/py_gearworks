"""Pairs with involute teeth: two gears, a pinion and a ring, or a gear and a rack."""

from dataclasses import dataclass
from typing import Any, ClassVar, Literal, TypeVar, cast

from py_gearworks.defs import PI
from py_gearworks.mesh import CylindricalMesh, GearMesh, RackMesh
from py_gearworks.pairs.base import DEFAULT_BACKLASH, PairTargets, PerGear
from py_gearworks.pairs.results import InvoluteResults
from py_gearworks.pairs.stage import GearPair, inputs_of
from py_gearworks.presets import (
    HelicalGear,
    HelicalRack,
    HelicalRingGear,
    SpurGear,
    SpurRack,
    SpurRingGear,
)


@dataclass(eq=False, kw_only=True)
class InvoluteTargets(PairTargets):
    """Inputs shared by the involute pairs.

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

    See Also
    --------
    PairTargets, GearParameters : The other attributes.
    """

    pressure_angle: float = 20 * PI / 180
    """Pressure angle of all gears, radians. In the normal section of helical teeth."""
    end_chamfer: PerGear[float] = PerGear(0.0)
    """Chamfer around the teeth at both end faces, 0 for none.

    Module coefficient. One value for all gears, or one for each.
    """
    anchor: PerGear[float] = PerGear(0.0)
    """Where the reference section is along the width, 0 to 1.

    0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1 put
    it next to the gear. The reference section lies in the XY plane of the gear, with a
    tooth centered on the X axis. It is meant to be the one to mesh with. One value for
    all gears, or one for each.
    """
    backlash: float | None = DEFAULT_BACKLASH
    """The backlash to reach, `backlash_type` says what it measures.

    None: what the other parameters give. The center distance changes to reach it. If
    `center_distance` is given too, the teeth get thinner instead. See the table in
    `InvoluteTargets`.
    """
    center_distance: float | None = None
    """Center distance, a real length.

    None: it follows from the profile shifts and `backlash`. For a rack, from the axis
    of the gear to the pitch line. If `backlash` is given too, the teeth get thinner to
    reach it.
    """
    axial_offset: float = 0.0
    """Height of the reference section of gear 2 above that of gear 1.

    A real length, see `anchor`.
    """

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


TargetsT = TypeVar("TargetsT", bound=InvoluteTargets)


class InvolutePair(InvoluteResults, GearPair[TargetsT]):
    """Two gears with involute teeth. The base of the involute pairs.

    See Also
    --------
    InvoluteResults, GearPair : The results.
    """


@dataclass(eq=False, kw_only=True)
class InvoluteGearTargets(InvoluteTargets):
    """Inputs shared by the pairs of two gears and those of a pinion and a ring.

    See Also
    --------
    InvoluteTargets, PairTargets, GearParameters : The other attributes.
    """

    profile_shift: PerGear[float] = PerGear(0.0)
    """Profile shift coefficient x.

    Positive moves the teeth outwards and makes them thicker, which also reduces
    undercut. One value for all gears, or one for each.
    """
    root_fillet: PerGear[float | None] = PerGear(None)
    """Root fillet radius, module coefficient, or None for a generated root.

    None: the root a rack cutter generates, with undercut on small gears. A radius: a
    plain flank down to the root with a fillet, 0 leaves the corner sharp. No undercut
    then, small gears may interfere with their mate.
    One value for all gears, or one for each.
    """

    MESH: ClassVar[type[GearMesh]] = CylindricalMesh

    def _place(self, mesh: CylindricalMesh) -> None:
        mesh.gear1.placement = self.placement
        mesh.gear2.placement = mesh.mating_placement(
            self.direction, self.bias, self.axial_offset
        )


@dataclass(eq=False, kw_only=True)
class SpurGearTargets(InvoluteGearTargets):
    """Inputs of a SpurGearPair: the ones of a SpurGear, and the ones of the pair.

    See Also
    --------
    InvoluteGearTargets, InvoluteTargets, PairTargets, GearParameters : The attributes.
    """

    GEARS: ClassVar = (SpurGear, SpurGear)


class SpurGearPair(InvolutePair[SpurGearTargets]):
    """Two external involute gears with straight teeth.

    The parameters are the inputs described in SpurGearTargets: the ones of a SpurGear,
    with one or two values, and the ones that belong to the pair. They are kept in
    `targets`, and can be changed there. Everything else on the pair is a result.

    `backlash` and `center_distance` depend on each other, see the table in
    `InvoluteTargets`.

    Examples
    --------
    >>> import numpy as np
    >>> pair = SpurGearPair((20, 40), module=2, width=10)
    >>> round(pair.center_distance, 4)
    60.269
    >>> pair.targets.profile_shift[0] = 0.3
    >>> round(pair.center_distance, 4)
    60.8297
    >>> pair.targets.backlash = np.radians(1)
    >>> pair.targets.backlash_type = "angle1"
    >>> round(pair.backlash.coefficient, 4)
    0.1775
    >>> gear1, gear2 = pair.gears()
    >>> parts = pair.build_parts()  # doctest: +SKIP
    """

    TARGETS: ClassVar = SpurGearTargets

    @inputs_of(SpurGearTargets)
    def __init__(self, targets: SpurGearTargets):
        super().__init__(targets)


@dataclass(eq=False, kw_only=True)
class HelicalGearTargets(InvoluteGearTargets):
    """Inputs of a HelicalGearPair: the ones of a HelicalGear, and the ones of the pair.

    See Also
    --------
    InvoluteGearTargets, InvoluteTargets, PairTargets, GearParameters : The other
        attributes.
    """

    helix_angle: float = 30 * PI / 180
    """Helix angle of gear 1 at the pitch circle, radians.

    The sign is the hand of the teeth. Gear 2 has the opposite.
    """
    herringbone: bool = False
    """True: the helix turns back at the middle of the width, on all gears."""

    GEARS: ClassVar = (HelicalGear, HelicalGear)
    SHARED: ClassVar[tuple[str, ...]] = (*InvoluteTargets.SHARED, "herringbone")
    OPPOSITE: ClassVar[tuple[str, ...]] = ("helix_angle",)


class HelicalGearPair(InvolutePair[HelicalGearTargets]):
    """Two external involute gears with helical or herringbone teeth.

    The parameters are the inputs described in HelicalGearTargets: the ones of a
    HelicalGear, with one or two values, and the ones that belong to the pair. They are
    kept in `targets`, see `GearStage`.

    Examples
    --------
    >>> import numpy as np
    >>> pair = HelicalGearPair((20, 40), 2, 10, helix_angle=np.radians(20))
    >>> [round(float(np.degrees(g.nominal.helix_angle)), 6) for g in pair.gears()]
    [20.0, -20.0]
    """

    TARGETS: ClassVar = HelicalGearTargets

    @inputs_of(HelicalGearTargets)
    def __init__(self, targets: HelicalGearTargets):
        super().__init__(targets)


@dataclass(eq=False, kw_only=True)
class InvoluteRingTargets(InvoluteGearTargets):
    """Inputs shared by SpurRingPair and HelicalRingPair.

    Gear 1 is the pinion, gear 2 the ring.
    A larger center distance makes the backlash smaller, the opposite of external gears.
    `direction` points from the pinion to the center of the ring, so the teeth meet on
    the opposite side of the pinion.

    See Also
    --------
    InvoluteGearTargets, InvoluteTargets, PairTargets, GearParameters : The other
        attributes.
    """

    profile_shift: PerGear[float] = PerGear(0.0)
    """Profile shift coefficients x of the pinion and the ring.

    Positive makes the teeth thicker on both. It moves the teeth of the pinion outwards
    and those of the ring inwards. Shifts that add up to 0 keep the center distance. One
    value for all gears, or one for each.
    """
    root_fillet: PerGear[float | None] = PerGear((None, 0.0))
    """Root fillet radius, module coefficient.

    None for the pinion: the root a rack cutter generates, with undercut on small gears.
    A radius gives a plain flank down to the root with a fillet, 0 leaves the corner
    sharp. Can't be None for the ring.
    """
    rim_thickness: float = 1.0
    """Material outside of the dedendum of the ring.

    Module coefficient, larger than its end_chamfer.
    """

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        own = {"rim_thickness": self.rim_thickness} if i else {}
        return super()._gear_parameters(i) | own

    @classmethod
    def _read_nominals(cls, nominal1, nominal2) -> dict[str, Any]:
        own = {"rim_thickness": nominal2.rim_thickness}
        return super()._read_nominals(nominal1, nominal2) | own


@dataclass(eq=False, kw_only=True)
class SpurRingTargets(InvoluteRingTargets):
    """Inputs of a SpurRingPair: the ones of both presets and of the pair.

    See Also
    --------
    InvoluteRingTargets, InvoluteTargets, PairTargets, GearParameters : The other
        attributes.
    """

    GEARS: ClassVar = (SpurGear, SpurRingGear)


class SpurRingPair(InvolutePair[SpurRingTargets]):
    """An involute pinion with straight teeth in a ring gear.

    The parameters are the inputs described in SpurRingTargets: the ones of a SpurGear
    and a SpurRingGear, and the ones that belong to the pair. They are kept in
    `targets`, see `GearStage`.

    Examples
    --------
    >>> pair = SpurRingPair((20, 60), module=2, width=10, backlash=None)
    >>> round(pair.center_distance, 4)
    40.0
    >>> pair.targets.backlash = 0.1
    >>> round(pair.center_distance, 4)
    39.7154
    >>> pinion, ring = pair.gears()
    """

    TARGETS: ClassVar = SpurRingTargets

    @inputs_of(SpurRingTargets)
    def __init__(self, targets: SpurRingTargets):
        super().__init__(targets)


@dataclass(eq=False, kw_only=True)
class HelicalRingTargets(InvoluteRingTargets):
    """Inputs of a HelicalRingPair: the ones of both presets and of the pair.

    See Also
    --------
    InvoluteRingTargets, InvoluteTargets, PairTargets, GearParameters : The other
        attributes.
    """

    helix_angle: float = 30 * PI / 180
    """Helix angle of both gears at the pitch circle, radians.

    The sign is the hand of the teeth, a pinion and its ring have the same.
    """
    herringbone: bool = False
    """True: the helix turns back at the middle of the width, on all gears."""

    GEARS: ClassVar = (HelicalGear, HelicalRingGear)
    SHARED: ClassVar[tuple[str, ...]] = (
        *InvoluteTargets.SHARED,
        "helix_angle",
        "herringbone",
    )


class HelicalRingPair(InvolutePair[HelicalRingTargets]):
    """An involute pinion with helical or herringbone teeth in a ring gear.

    The parameters are the inputs described in HelicalRingTargets: the ones of a
    HelicalGear and a HelicalRingGear, and the ones that belong to the pair. They are
    kept in `targets`, see `GearStage`.

    Examples
    --------
    >>> import numpy as np
    >>> pair = HelicalRingPair((20, 60), 2, 10, helix_angle=np.radians(20))
    >>> [round(float(np.degrees(g.nominal.helix_angle)), 6) for g in pair.gears()]
    [20.0, 20.0]
    """

    TARGETS: ClassVar = HelicalRingTargets

    @inputs_of(HelicalRingTargets)
    def __init__(self, targets: HelicalRingTargets):
        super().__init__(targets)


@dataclass(eq=False, kw_only=True)
class InvoluteRackTargets(InvoluteTargets):
    """Inputs shared by SpurRackPair and HelicalRackPair.

    Gear 1 is the pinion, gear 2 the rack.

    See Also
    --------
    InvoluteTargets, PairTargets, GearParameters : The other attributes.
    """

    profile_shift: float = 0.0
    """Profile shift coefficient x of the pinion.

    Positive moves its teeth outwards and makes them thicker, which also reduces
    undercut.
    """
    root_fillet: PerGear[float | None] = PerGear((None, 0.0))
    """Root fillet radius, module coefficient.

    None for the pinion: the root a rack cutter generates, with undercut on small gears.
    A radius gives a plain flank down to the root with a fillet, 0 leaves the corner
    sharp. Can't be None for the rack.
    """
    rim_thickness: float = 1.0
    """Material below the dedendum, down to the back of the rack.

    Module coefficient, larger than end_chamfer.
    """
    end_length: float = 0.0
    """Toothless length at both ends of the rack at root level, in tooth pitches."""
    fixed: Literal["pinion", "rack"] = "pinion"
    """Which one is at `placement`, "pinion" or "rack".

    The other one is placed on it, and `bias` moves that one.
    """
    teeth: int = 0
    """Moves the rack by this many teeth in its +Y direction.

    Only with a fixed pinion. From where the origin of the rack is within half a pitch
    of the pinion.
    """
    travel: float = 0.0
    """Position of the pinion along the rack, a real length.

    Only with a fixed rack. In the +Y direction of the rack, from its origin. The pinion
    rolls. `direction` has no effect then.
    """

    MESH: ClassVar[type[GearMesh]] = RackMesh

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


RackTargetsT = TypeVar("RackTargetsT", bound=InvoluteRackTargets)


class InvoluteRackPair(InvolutePair[RackTargetsT]):
    """An involute pinion and a rack. The base of the rack pairs.

    The `ratio` is infinite, a rack doesn't turn.

    See Also
    --------
    InvolutePair, GearPair : The other results.
    """

    @property
    def travel_per_turn(self) -> float:
        """How far the rack moves for one turn of the pinion."""
        return float(cast(RackMesh, self._mesh).travel_per_turn)


@dataclass(eq=False, kw_only=True)
class SpurRackTargets(InvoluteRackTargets):
    """Inputs of a SpurRackPair: the ones of both presets and of the pair.

    See Also
    --------
    InvoluteRackTargets, InvoluteTargets, PairTargets, GearParameters : The other
        attributes.
    """

    GEARS: ClassVar = (SpurGear, SpurRack)


class SpurRackPair(InvoluteRackPair[SpurRackTargets]):
    """An external involute gear with straight teeth and its rack.

    The parameters are the inputs described in SpurRackTargets: the ones of a SpurGear
    and a SpurRack, and the ones that belong to the pair. They are kept in `targets`,
    see `GearStage`.

    Examples
    --------
    >>> pair = SpurRackPair((20, 10), module=2, backlash=None)
    >>> pair.targets.fixed, pair.targets.travel = "rack", 10
    >>> pinion, rack = pair.gears()
    >>> round(float(pinion.placement.x), 6), round(float(pinion.placement.y), 6)
    (20.0, 10.0)
    """

    TARGETS: ClassVar = SpurRackTargets

    @inputs_of(SpurRackTargets)
    def __init__(self, targets: SpurRackTargets):
        super().__init__(targets)


@dataclass(eq=False, kw_only=True)
class HelicalRackTargets(InvoluteRackTargets):
    """Inputs of a HelicalRackPair: the ones of both presets and of the pair.

    See Also
    --------
    InvoluteRackTargets, InvoluteTargets, PairTargets, GearParameters : The other
        attributes.
    """

    helix_angle: float = 30 * PI / 180
    """Helix angle of the pinion at the pitch circle, radians.

    The sign is the hand of the teeth. The rack has the opposite.
    """
    herringbone: bool = False
    """True: the helix turns back at the middle of the width, on all gears."""

    GEARS: ClassVar = (HelicalGear, HelicalRack)
    SHARED: ClassVar[tuple[str, ...]] = (*InvoluteTargets.SHARED, "herringbone")
    OPPOSITE: ClassVar[tuple[str, ...]] = ("helix_angle",)


class HelicalRackPair(InvoluteRackPair[HelicalRackTargets]):
    """An external involute gear with helical or herringbone teeth and its rack.

    The parameters are the inputs described in HelicalRackTargets: the ones of a
    HelicalGear and a HelicalRack, and the ones that belong to the pair. They are kept
    in `targets`, see `GearStage`.

    Examples
    --------
    >>> import numpy as np
    >>> pair = HelicalRackPair((20, 10), 2, 10, helix_angle=np.radians(20))
    >>> round(pair.travel_per_turn, 3)
    133.729
    """

    TARGETS: ClassVar = HelicalRackTargets

    @inputs_of(HelicalRackTargets)
    def __init__(self, targets: HelicalRackTargets):
        super().__init__(targets)
