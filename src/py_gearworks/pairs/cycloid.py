"""CycloidGearPair and CycloidRingPair: cycloid teeth on parallel axes.

The Parameters sections are written by scripts/sync_parameter_docs.py. To change them,
edit the docstrings under the fields and run it.
"""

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

    Parameters
    ----------
    number_of_teeth : int, or one for each gear
        Whole numbers, at least 1. One value for all gears, or one for each.
    module : float, default 1.0
        Size of the teeth: the module, in mm.
    width : float, or one for each gear, default 1.0
        Face width in mm, not a module coefficient.
    addendum_coefficient : float, or one for each gear, default 1.0
        Tooth height above the pitch circle, module coefficient.
    dedendum_coefficient : float, or one for each gear, default 1.2
        Tooth depth below the pitch circle, module coefficient.
    thinning : float or None, or one for each gear, default None
        Arc taken off each side of the teeth for backlash, module coefficient.
    tip_fillet : float, or one for each gear, default 0.0
        Fillet radius at the tip corners, module coefficient. 0 for none.
    tip_chamfer : float, or one for each gear, default 0.0
        Chamfer length at the tip corners, module coefficient. 0 for none.
    tip_reduction : float, or one for each gear, default 0.1
        Lowers the tip of pointed teeth, module coefficient.
    crowning : float, or one for each gear, default 0.0
        How much the flanks recede at both ends of the width, module coefficient.
    backlash : float or None, default 0.1
        The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...
    backlash_type : BacklashType, default "coefficient"
        What `backlash` measures: a module coefficient, mm or radians.
    placement : Placement, default Placement()
        Position (mm) and orientation (radians) of the first gear.
    direction : np.ndarray, default RIGHT
        Where the second gear is, seen from the first one.
    turn : float, default 0.0
        How far the gears have turned from `placement`, in tooth pitches.
    bias : float, default 0.0
        Where gear 2 is within the backlash, -1 to 1.
    rolling_radius : float, or one for each gear, default 2.0
        Radius of the circle rolling inside each pitch circle, module coefficient.
    root_fillet : float, or one for each gear, default 0.0
        Fillet radius at the root corners, module coefficient. 0: sharp corners.
    helix_angle : float, default 0.0
        Helix angle of gear 1 at the pitch circle, radians.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.

    See Also
    --------
    PairTargets, GearParameters : The other attributes.
    """

    rolling_radius: PerGear[float] = PerGear(2.0)
    """Radius of the circle rolling inside each pitch circle, module coefficient.

    It draws the dedendum of this gear and the addendum of the
    other. number_of_teeth / 4 (half the pitch radius) gives straight radial roots on a
    spur gear. One value for all gears, or one for each.
    """
    root_fillet: PerGear[float] = PerGear(0.0)
    """Fillet radius at the root corners, module coefficient. 0: sharp corners.

    One value for all gears, or one for each.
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
    """Height of the reference section of gear 2 above that of gear 1, in mm.

    See `anchor` for the reference section.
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

    The parameters are the inputs listed below: the ones of a CycloidGear, with one or
    two values, and the ones that belong to the pair. They are kept in `targets`, see
    `GearStage`.

    The difference to a single gear is in the rolling circles: there are two in a pair,
    and each of them draws the dedendum of one gear and the addendum of the other.

    The center distance is fixed, so `backlash` is reached with thinner teeth.

    Parameters
    ----------
    number_of_teeth : int, or one for each gear
        Whole numbers, at least 1. One value for all gears, or one for each.
    module : float, default 1.0
        Size of the teeth: the module, in mm.
        All gears have the same one. The normal module for helical teeth, the transverse
        one at the large end for bevel gears. Inputs that are module coefficients are
        multiplied by it: 0.1 at module 2 is 0.2 mm.
    width : float, or one for each gear, default 1.0
        Face width in mm, not a module coefficient.
        Along the pitch cone for bevel gears. One value for all gears, or one for each.
    addendum_coefficient : float, or one for each gear, default 1.0
        Tooth height above the pitch circle, module coefficient.
        Before any profile shift. One value for all gears, or one for each.
    dedendum_coefficient : float, or one for each gear, default 1.2
        Tooth depth below the pitch circle, module coefficient.
        Before any profile shift. One value for all gears, or one for each.
    thinning : float or None, or one for each gear, default None
        Arc taken off each side of the teeth for backlash, module coefficient.
        None: calculated if `backlash` needs it, otherwise 0. Several gears with None
        get the same where that is possible. It is never negative then. A number is kept
        as it is, 0 too.

        Measured on the pitch circle: the half thickness is pi / 4 - thinning, in
        modules. On helical teeth the number is the same in the normal section (normal
        module) and in the transverse section (transverse module). Negative makes the
        teeth thicker. The sides cross lower on thinner teeth, so pointed teeth get
        shorter too. One value for all gears, or one for each.
    tip_fillet : float, or one for each gear, default 0.0
        Fillet radius at the tip corners, module coefficient. 0 for none.
        One value for all gears, or one for each.
    tip_chamfer : float, or one for each gear, default 0.0
        Chamfer length at the tip corners, module coefficient. 0 for none.
        Measured along each side of the corner. Not together with tip_fillet. One value
        for all gears, or one for each.
    tip_reduction : float, or one for each gear, default 0.1
        Lowers the tip of pointed teeth, module coefficient.
        It ends up this much below where the sides cross. Negative values do nothing,
        with a warning. One value for all gears, or one for each.
    crowning : float, or one for each gear, default 0.0
        How much the flanks recede at both ends of the width, module coefficient.
        Lead crowning, measured along the normal of each flank. One value for all gears,
        or one for each.
    backlash : float or None, default 0.1
        The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...
        None: what the other parameters give. Otherwise it is reached with thinner
        teeth, on the gears with `thinning` None.
    backlash_type : BacklashType, default "coefficient"
        What `backlash` measures: a module coefficient, mm or radians.
        Always the total play, from touching on one side of the teeth to touching on the
        other.

        - "coefficient": arc on the operating pitch circles, module coefficient. 0.1 at
          module 2 is 0.2 mm, in the normal section of helical teeth.
        - "circumferential": the same arc in mm, in the transverse section.
        - "along_line_of_action": gap between the inactive flanks in mm, in the
          transverse section. Involute teeth only.
        - "normal": the same gap in mm, perpendicular to the teeth, as a feeler gauge
          measures it. Involute teeth only.
        - "angle1": how far gear 1 can turn while gear 2 is held, radians. Pairs only.
        - "angle2": how far gear 2 can turn while gear 1 is held, radians. Pairs only,
          and not for a rack.
    placement : Placement, default Placement()
        Position (mm) and orientation (radians) of the first gear.
        The others are placed relative to it. For a rack pair, see `placed`.
    direction : np.ndarray, default RIGHT
        Where the second gear is, seen from the first one.
        Shape (3,), in world coordinates, any length. It points from the center of the
        first gear to the center of the second one. For bevel gears it points to the
        pitch point, for a planetary set to the first planet.
    turn : float, default 0.0
        How far the gears have turned from `placement`, in tooth pitches.
        Every gear by the same number of teeth, around its own axis. The axes stand
        still, in a planetary set that is the carrier. The first gear turns towards its
        +p for positive values: anti-clockwise, seen from +Z. A rack moves along its
        teeth. See `turned` of the pair or set for other parts that stand still.
    bias : float, default 0.0
        Where gear 2 is within the backlash, -1 to 1.
        0 is the middle. With 1 the primary flanks of both gears touch, with -1 the
        secondary ones. The primary flank of an external tooth is its clockwise side,
        seen from +Z.
    rolling_radius : float, or one for each gear, default 2.0
        Radius of the circle rolling inside each pitch circle, module coefficient.
        It draws the dedendum of this gear and the addendum of the other.
        number_of_teeth / 4 (half the pitch radius) gives straight radial roots on a
        spur gear. One value for all gears, or one for each.
    root_fillet : float, or one for each gear, default 0.0
        Fillet radius at the root corners, module coefficient. 0: sharp corners.
        One value for all gears, or one for each.
    helix_angle : float, default 0.0
        Helix angle of gear 1 at the pitch circle, radians.
        The sign is the hand of the teeth. Gear 2 has the opposite. 0 is a spur gear.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
        See `anchor` for the reference section.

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

    Parameters
    ----------
    number_of_teeth : int, or one for each gear
        Whole numbers, at least 1. One value for all gears, or one for each.
    module : float, default 1.0
        Size of the teeth: the module, in mm.
    width : float, or one for each gear, default 1.0
        Face width in mm, not a module coefficient.
    addendum_coefficient : float, or one for each gear, default 1.0
        Tooth height above the pitch circle, module coefficient.
    dedendum_coefficient : float, or one for each gear, default 1.2
        Tooth depth below the pitch circle, module coefficient.
    thinning : float or None, or one for each gear, default None
        Arc taken off each side of the teeth for backlash, module coefficient.
    tip_fillet : float, or one for each gear, default 0.0
        Fillet radius at the tip corners, module coefficient. 0 for none.
    tip_chamfer : float, or one for each gear, default 0.0
        Chamfer length at the tip corners, module coefficient. 0 for none.
    tip_reduction : float, or one for each gear, default 0.1
        Lowers the tip of pointed teeth, module coefficient.
    crowning : float, or one for each gear, default 0.0
        How much the flanks recede at both ends of the width, module coefficient.
    backlash : float or None, default 0.1
        The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...
    backlash_type : BacklashType, default "coefficient"
        What `backlash` measures: a module coefficient, mm or radians.
    placement : Placement, default Placement()
        Position (mm) and orientation (radians) of the first gear.
    direction : np.ndarray, default RIGHT
        Where the second gear is, seen from the first one.
    turn : float, default 0.0
        How far the gears have turned from `placement`, in tooth pitches.
    bias : float, default 0.0
        Where gear 2 is within the backlash, -1 to 1.
    rolling_radius : float, or one for each gear, default 2.0
        Radii of the two rolling circles, module coefficients.
    root_fillet : float, or one for each gear, default 0.0
        Fillet radius at the root corners, module coefficient. 0: sharp corners.
    helix_angle : float, default 0.0
        Helix angle of both gears at the pitch circle, radians.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.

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
    """Material outside of the dedendum of the ring, module coefficient.

    Has to be positive.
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

    The parameters are the inputs listed below: the ones of a CycloidGear and a
    CycloidRingGear, and the ones that belong to the pair. They are kept in `targets`,
    see `GearStage`.

    The center distance is fixed, so `backlash` is reached with thinner teeth.
    `direction` points from the pinion to the center of the ring, so the teeth meet on
    the opposite side of the pinion.

    Parameters
    ----------
    number_of_teeth : int, or one for each gear
        Whole numbers, at least 1. One value for all gears, or one for each.
    module : float, default 1.0
        Size of the teeth: the module, in mm.
        All gears have the same one. The normal module for helical teeth, the transverse
        one at the large end for bevel gears. Inputs that are module coefficients are
        multiplied by it: 0.1 at module 2 is 0.2 mm.
    width : float, or one for each gear, default 1.0
        Face width in mm, not a module coefficient.
        Along the pitch cone for bevel gears. One value for all gears, or one for each.
    addendum_coefficient : float, or one for each gear, default 1.0
        Tooth height above the pitch circle, module coefficient.
        Before any profile shift. One value for all gears, or one for each.
    dedendum_coefficient : float, or one for each gear, default 1.2
        Tooth depth below the pitch circle, module coefficient.
        Before any profile shift. One value for all gears, or one for each.
    thinning : float or None, or one for each gear, default None
        Arc taken off each side of the teeth for backlash, module coefficient.
        None: calculated if `backlash` needs it, otherwise 0. Several gears with None
        get the same where that is possible. It is never negative then. A number is kept
        as it is, 0 too.

        Measured on the pitch circle: the half thickness is pi / 4 - thinning, in
        modules. On helical teeth the number is the same in the normal section (normal
        module) and in the transverse section (transverse module). Negative makes the
        teeth thicker. The sides cross lower on thinner teeth, so pointed teeth get
        shorter too. One value for all gears, or one for each.
    tip_fillet : float, or one for each gear, default 0.0
        Fillet radius at the tip corners, module coefficient. 0 for none.
        One value for all gears, or one for each.
    tip_chamfer : float, or one for each gear, default 0.0
        Chamfer length at the tip corners, module coefficient. 0 for none.
        Measured along each side of the corner. Not together with tip_fillet. One value
        for all gears, or one for each.
    tip_reduction : float, or one for each gear, default 0.1
        Lowers the tip of pointed teeth, module coefficient.
        It ends up this much below where the sides cross. Negative values do nothing,
        with a warning. One value for all gears, or one for each.
    crowning : float, or one for each gear, default 0.0
        How much the flanks recede at both ends of the width, module coefficient.
        Lead crowning, measured along the normal of each flank. One value for all gears,
        or one for each.
    backlash : float or None, default 0.1
        The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...
        None: what the other parameters give. Otherwise it is reached with thinner
        teeth, on the gears with `thinning` None.
    backlash_type : BacklashType, default "coefficient"
        What `backlash` measures: a module coefficient, mm or radians.
        Always the total play, from touching on one side of the teeth to touching on the
        other.

        - "coefficient": arc on the operating pitch circles, module coefficient. 0.1 at
          module 2 is 0.2 mm, in the normal section of helical teeth.
        - "circumferential": the same arc in mm, in the transverse section.
        - "along_line_of_action": gap between the inactive flanks in mm, in the
          transverse section. Involute teeth only.
        - "normal": the same gap in mm, perpendicular to the teeth, as a feeler gauge
          measures it. Involute teeth only.
        - "angle1": how far gear 1 can turn while gear 2 is held, radians. Pairs only.
        - "angle2": how far gear 2 can turn while gear 1 is held, radians. Pairs only,
          and not for a rack.
    placement : Placement, default Placement()
        Position (mm) and orientation (radians) of the first gear.
        The others are placed relative to it. For a rack pair, see `placed`.
    direction : np.ndarray, default RIGHT
        Where the second gear is, seen from the first one.
        Shape (3,), in world coordinates, any length. It points from the center of the
        first gear to the center of the second one. For bevel gears it points to the
        pitch point, for a planetary set to the first planet.
    turn : float, default 0.0
        How far the gears have turned from `placement`, in tooth pitches.
        Every gear by the same number of teeth, around its own axis. The axes stand
        still, in a planetary set that is the carrier. The first gear turns towards its
        +p for positive values: anti-clockwise, seen from +Z. A rack moves along its
        teeth. See `turned` of the pair or set for other parts that stand still.
    bias : float, default 0.0
        Where gear 2 is within the backlash, -1 to 1.
        0 is the middle. With 1 the primary flanks of both gears touch, with -1 the
        secondary ones. The primary flank of an external tooth is its clockwise side,
        seen from +Z.
    rolling_radius : float, or one for each gear, default 2.0
        Radii of the two rolling circles, module coefficients.
        The first one rolls inside both pitch circles: it draws the dedendum of the
        pinion and the addendum of the ring. The second one rolls on the outside of
        both: it draws the addendum of the pinion and the dedendum of the ring. If they
        add up to more than the center distance, the tooth tips collide.
    root_fillet : float, or one for each gear, default 0.0
        Fillet radius at the root corners, module coefficient. 0: sharp corners.
        One value for all gears, or one for each.
    helix_angle : float, default 0.0
        Helix angle of both gears at the pitch circle, radians.
        The sign is the hand of the teeth, a pinion and its ring have the same. 0 is a
        spur gear.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
        See `anchor` for the reference section.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.
        Has to be positive.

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
