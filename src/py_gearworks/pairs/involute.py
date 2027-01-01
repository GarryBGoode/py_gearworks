"""Pairs with involute teeth: two gears, a pinion and a ring, or a gear and a rack.

The Parameters sections are written by scripts/sync_parameter_docs.py. To change them,
edit the docstrings under the fields and run it.
"""

from dataclasses import dataclass
from typing import Any, ClassVar, Literal, Self, TypeVar, cast

import py_gearworks.gearmath.backlash as blm
from py_gearworks.defs import PI
from py_gearworks.mesh import CylindricalMesh, GearMesh, InvoluteBacklash, RackMesh
from py_gearworks.pairs.base import (
    DEFAULT_BACKLASH,
    DEFAULT_THINNING,
    PairTargets,
    PerGear,
    filled,
    is_free,
)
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
from py_gearworks.presets.common import PresetGear


@dataclass(eq=False, kw_only=True)
class InvoluteTargets(PairTargets):
    """Inputs shared by the involute pairs.

    Numbers are kept as they are, None is calculated. Involutes also mesh when they are
    moved apart, so there are three ways to reach a backlash:

    =============  =================  ================================================
    `backlash`     `center_distance`  result
    =============  =================  ================================================
    None           None               the backlash that `thinning` gives, the center
                                      distance follows the profile shifts
    given          None               the center distance follows
    None           given              the backlash follows
    given          given              the profile shifts that are None follow. Without
                                      any, the teeth get thinner where `thinning` is
                                      None
    =============  =================  ================================================

    `backlash` and `thinning` have defaults that belong together: the teeth are thinner
    by as much as the backlash needs at the nominal center distance. So a given
    `center_distance` needs one of them to be None. If the teeth would have to get
    thicker than without thinning, that is an error: it takes a profile shift.

    See Also
    --------
    PairTargets, GearParameters : The other attributes.
    """

    pressure_angle: float = 20 * PI / 180
    """Pressure angle of all gears, radians. In the normal section of helical teeth."""
    end_chamfer: PerGear[float] = PerGear(0.0)
    """Chamfer around the teeth at both end faces, module coefficient.

    Leg length, 0 for none. One value for all gears, or one for each.
    """
    anchor: PerGear[float] = PerGear(0.0)
    """Where the reference section is along the width, 0 to 1.

    0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1 put
    it next to the gear. The reference section lies in the XY plane of the gear, with a
    tooth centered on the X axis. It is meant to be the one to mesh with. One value for
    all gears, or one for each.
    """
    thinning: PerGear[float | None] = PerGear(DEFAULT_THINNING)
    """Arc taken off each side of the teeth for backlash, module coefficient.

    The default gives the default `backlash` at the nominal center distance. A number is
    kept as it is, 0 too: then the center distance changes for another backlash. None:
    calculated if `backlash` and `center_distance` are given, otherwise 0. Two gears
    with None get the same. It is never negative then.

    Measured on the pitch circle: the half thickness is pi / 4 - thinning, in modules.
    On helical teeth the number is the same in the normal section (normal module) and in
    the transverse section (transverse module). Negative makes the teeth thicker. The
    sides cross lower on thinner teeth, so pointed teeth get shorter too. One value for
    all gears, or one for each.
    """
    backlash: float | None = DEFAULT_BACKLASH
    """The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...

    None: what the other parameters give. The center distance changes to reach it. If
    `center_distance` is given too, the profile shifts that are None change, or the
    teeth get thinner where `thinning` is None. See the table in `InvoluteTargets`.
    """
    center_distance: float | None = None
    """Center distance in mm.

    None: it follows from the profile shifts and `backlash`. For a rack, from the axis
    of the gear to the pitch line. If `backlash` is given too, the profile shifts or the
    teeth change to reach it.
    """
    axial_offset: float = 0.0
    """Height of the reference section of gear 2 above that of gear 1, in mm.

    See `anchor` for the reference section.
    """

    SHARED: ClassVar[tuple[str, ...]] = ("module", "pressure_angle")

    CALCULATED: ClassVar[tuple[str, ...]] = ("thinning", "profile_shift")

    def _unplaced_mesh(self) -> GearMesh:
        mesh = super()._unplaced_mesh()
        if self.center_distance is not None:
            mesh.backlash.center_distance = self.center_distance
        elif self.backlash is not None:
            mesh.backlash.check_type(self.backlash_type)
            setattr(mesh.backlash, self.backlash_type, self.backlash)
        return mesh

    def _solved(self) -> Self:
        # one value for a gear and a rack, a list for two gears
        profile_shift = self.profile_shift  # type: ignore[attr-defined]
        shifts = is_free(profile_shift)
        if any(shifts):
            if self.backlash is None or self.center_distance is None:
                raise ValueError(
                    "A profile_shift of None is calculated from backlash and "
                    "center_distance, give both."
                )
            solved = self._draft()
            total = blm.equivalent_profile_shift(
                self._missing_thinning(), self.pressure_angle
            )
            solved.profile_shift = filled(profile_shift, total / sum(shifts))
            return solved
        if self.center_distance is None:
            return self._draft()
        return super()._solved()

    def _draft_backlash(self) -> InvoluteBacklash:
        # not from a mesh: the draft may not have a center distance without backlash
        backlash = InvoluteBacklash.from_gears(*self._make_gears())
        backlash.center_distance = self.center_distance
        return backlash

    def _ways_out(self, missing: float) -> list[str]:
        ways = ["a profile_shift", "center_distance", *super()._ways_out(missing)]
        # less thinning is enough if the teeth were made thinner than necessary
        given = sum(value for value in self.thinning if value is not None)
        if missing < 0 and given >= -missing:
            ways.insert(2, "thinning")
        return ways


TargetsT = TypeVar("TargetsT", bound=InvoluteTargets)


class InvolutePair(InvoluteResults, GearPair[TargetsT]):
    """Two gears with involute teeth. The base of the involute pairs.

    See Also
    --------
    InvoluteResults, GearPair : The results.
    """

    @property
    def profile_shift(self) -> tuple[float, ...]:
        """Profile shifts of both gears, only of the pinion for a rack pair.

        Module coefficients. The ones in `targets`, or what was calculated for None.
        """
        mesh = self._mesh
        return tuple(
            gear.nominal.profile_shift
            for gear in (mesh.gear1, mesh.gear2)
            if hasattr(gear.nominal, "profile_shift")
        )


@dataclass(eq=False, kw_only=True)
class InvoluteGearTargets(InvoluteTargets):
    """Inputs shared by the pairs of two gears and those of a pinion and a ring.

    See Also
    --------
    InvoluteTargets, PairTargets, GearParameters : The other attributes.
    """

    profile_shift: PerGear[float | None] = PerGear(0.0)
    """Profile shift x, module coefficient.

    Positive moves the teeth outwards and makes them thicker, which also reduces
    undercut. None: calculated from `backlash` and `center_distance`, the same on both
    gears if both are None. One value for all gears, or one for each.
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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    center_distance : float or None, default None
        Center distance in mm.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shift x, module coefficient.
    root_fillet : float or None, or one for each gear, default None
        Root fillet radius, module coefficient, or None for a generated root.

    See Also
    --------
    InvoluteGearTargets, InvoluteTargets, PairTargets, GearParameters : The attributes.
    """

    GEARS: ClassVar = (SpurGear, SpurGear)


class SpurGearPair(InvolutePair[SpurGearTargets]):
    """Two external involute gears with straight teeth.

    The parameters are the inputs listed below: the ones of a SpurGear, with one or two
    values, and the ones that belong to the pair. They are kept in `targets`, and can be
    changed there. Everything else on the pair is a result.

    `backlash` and `center_distance` depend on each other, see the table in
    `InvoluteTargets`.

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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
        Arc taken off each side of the teeth for backlash, module coefficient.
        The default gives the default `backlash` at the nominal center distance. A
        number is kept as it is, 0 too: then the center distance changes for another
        backlash. None: calculated if `backlash` and `center_distance` are given,
        otherwise 0. Two gears with None get the same. It is never negative then.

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
        None: what the other parameters give. The center distance changes to reach it.
        If `center_distance` is given too, the profile shifts that are None change, or
        the teeth get thinner where `thinning` is None. See the table in
        `InvoluteTargets`.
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
        Leg length, 0 for none. One value for all gears, or one for each.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each.
    center_distance : float or None, default None
        Center distance in mm.
        None: it follows from the profile shifts and `backlash`. For a rack, from the
        axis of the gear to the pitch line. If `backlash` is given too, the profile
        shifts or the teeth change to reach it.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
        See `anchor` for the reference section.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shift x, module coefficient.
        Positive moves the teeth outwards and makes them thicker, which also reduces
        undercut. None: calculated from `backlash` and `center_distance`, the same on
        both gears if both are None. One value for all gears, or one for each.
    root_fillet : float or None, or one for each gear, default None
        Root fillet radius, module coefficient, or None for a generated root.
        None: the root a rack cutter generates, with undercut on small gears. A radius:
        a plain flank down to the root with a fillet, 0 leaves the corner sharp. No
        undercut then, small gears may interfere with their mate. One value for all
        gears, or one for each.

    Examples
    --------
    >>> import numpy as np
    >>> pair = SpurGearPair((20, 40), module=2, width=10)
    >>> round(pair.center_distance, 4)
    60.0
    >>> pair.targets.profile_shift[0] = 0.3
    >>> round(pair.center_distance, 4)
    60.5771
    >>> pair.targets.backlash = np.radians(1)
    >>> pair.targets.backlash_type = "angle1"
    >>> round(pair.backlash.coefficient, 4)
    0.1768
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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    center_distance : float or None, default None
        Center distance in mm.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shift x, module coefficient.
    root_fillet : float or None, or one for each gear, default None
        Root fillet radius, module coefficient, or None for a generated root.
    helix_angle : float, default 30 * PI / 180
        Helix angle of gear 1 at the pitch circle, radians.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.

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

    The parameters are the inputs listed below: the ones of a HelicalGear, with one or
    two values, and the ones that belong to the pair. They are kept in `targets`, see
    `GearStage`.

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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
        Arc taken off each side of the teeth for backlash, module coefficient.
        The default gives the default `backlash` at the nominal center distance. A
        number is kept as it is, 0 too: then the center distance changes for another
        backlash. None: calculated if `backlash` and `center_distance` are given,
        otherwise 0. Two gears with None get the same. It is never negative then.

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
        None: what the other parameters give. The center distance changes to reach it.
        If `center_distance` is given too, the profile shifts that are None change, or
        the teeth get thinner where `thinning` is None. See the table in
        `InvoluteTargets`.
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
        Leg length, 0 for none. One value for all gears, or one for each.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each.
    center_distance : float or None, default None
        Center distance in mm.
        None: it follows from the profile shifts and `backlash`. For a rack, from the
        axis of the gear to the pitch line. If `backlash` is given too, the profile
        shifts or the teeth change to reach it.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
        See `anchor` for the reference section.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shift x, module coefficient.
        Positive moves the teeth outwards and makes them thicker, which also reduces
        undercut. None: calculated from `backlash` and `center_distance`, the same on
        both gears if both are None. One value for all gears, or one for each.
    root_fillet : float or None, or one for each gear, default None
        Root fillet radius, module coefficient, or None for a generated root.
        None: the root a rack cutter generates, with undercut on small gears. A radius:
        a plain flank down to the root with a fillet, 0 leaves the corner sharp. No
        undercut then, small gears may interfere with their mate. One value for all
        gears, or one for each.
    helix_angle : float, default 30 * PI / 180
        Helix angle of gear 1 at the pitch circle, radians.
        The sign is the hand of the teeth. Gear 2 has the opposite.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.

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

    profile_shift: PerGear[float | None] = PerGear(0.0)
    """Profile shifts x of the pinion and the ring, module coefficients.

    Positive makes the teeth thicker on both. It moves the teeth of the pinion outwards
    and those of the ring inwards. Shifts that add up to 0 keep the center distance.
    None: calculated from `backlash` and `center_distance`, the same on both gears if
    both are None. One value for all gears, or one for each.
    """
    root_fillet: PerGear[float | None] = PerGear((None, 0.0))
    """Root fillet radius, module coefficient.

    None for the pinion: the root a rack cutter generates, with undercut on small gears.
    A radius gives a plain flank down to the root with a fillet, 0 leaves the corner
    sharp. Can't be None for the ring.
    """
    rim_thickness: float = 1.0
    """Material outside of the dedendum of the ring, module coefficient.

    Larger than its end_chamfer.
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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    center_distance : float or None, default None
        Center distance in mm.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shifts x of the pinion and the ring, module coefficients.
    root_fillet : float or None, or one for each gear, default (None, 0.0)
        Root fillet radius, module coefficient.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.

    See Also
    --------
    InvoluteRingTargets, InvoluteTargets, PairTargets, GearParameters : The other
        attributes.
    """

    GEARS: ClassVar = (SpurGear, SpurRingGear)


class SpurRingPair(InvolutePair[SpurRingTargets]):
    """An involute pinion with straight teeth in a ring gear.

    The parameters are the inputs listed below: the ones of a SpurGear and a
    SpurRingGear, and the ones that belong to the pair. They are kept in `targets`, see
    `GearStage`.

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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
        Arc taken off each side of the teeth for backlash, module coefficient.
        The default gives the default `backlash` at the nominal center distance. A
        number is kept as it is, 0 too: then the center distance changes for another
        backlash. None: calculated if `backlash` and `center_distance` are given,
        otherwise 0. Two gears with None get the same. It is never negative then.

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
        None: what the other parameters give. The center distance changes to reach it.
        If `center_distance` is given too, the profile shifts that are None change, or
        the teeth get thinner where `thinning` is None. See the table in
        `InvoluteTargets`.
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
        Leg length, 0 for none. One value for all gears, or one for each.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each.
    center_distance : float or None, default None
        Center distance in mm.
        None: it follows from the profile shifts and `backlash`. For a rack, from the
        axis of the gear to the pitch line. If `backlash` is given too, the profile
        shifts or the teeth change to reach it.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
        See `anchor` for the reference section.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shifts x of the pinion and the ring, module coefficients.
        Positive makes the teeth thicker on both. It moves the teeth of the pinion
        outwards and those of the ring inwards. Shifts that add up to 0 keep the center
        distance. None: calculated from `backlash` and `center_distance`, the same on
        both gears if both are None. One value for all gears, or one for each.
    root_fillet : float or None, or one for each gear, default (None, 0.0)
        Root fillet radius, module coefficient.
        None for the pinion: the root a rack cutter generates, with undercut on small
        gears. A radius gives a plain flank down to the root with a fillet, 0 leaves the
        corner sharp. Can't be None for the ring.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.
        Larger than its end_chamfer.

    Examples
    --------
    >>> pair = SpurRingPair((20, 60), module=2, width=10, thinning=0, backlash=0)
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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    center_distance : float or None, default None
        Center distance in mm.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shifts x of the pinion and the ring, module coefficients.
    root_fillet : float or None, or one for each gear, default (None, 0.0)
        Root fillet radius, module coefficient.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.
    helix_angle : float, default 30 * PI / 180
        Helix angle of both gears at the pitch circle, radians.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.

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

    The parameters are the inputs listed below: the ones of a HelicalGear and a
    HelicalRingGear, and the ones that belong to the pair. They are kept in `targets`,
    see `GearStage`.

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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
        Arc taken off each side of the teeth for backlash, module coefficient.
        The default gives the default `backlash` at the nominal center distance. A
        number is kept as it is, 0 too: then the center distance changes for another
        backlash. None: calculated if `backlash` and `center_distance` are given,
        otherwise 0. Two gears with None get the same. It is never negative then.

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
        None: what the other parameters give. The center distance changes to reach it.
        If `center_distance` is given too, the profile shifts that are None change, or
        the teeth get thinner where `thinning` is None. See the table in
        `InvoluteTargets`.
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
        Leg length, 0 for none. One value for all gears, or one for each.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each.
    center_distance : float or None, default None
        Center distance in mm.
        None: it follows from the profile shifts and `backlash`. For a rack, from the
        axis of the gear to the pitch line. If `backlash` is given too, the profile
        shifts or the teeth change to reach it.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
        See `anchor` for the reference section.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shifts x of the pinion and the ring, module coefficients.
        Positive makes the teeth thicker on both. It moves the teeth of the pinion
        outwards and those of the ring inwards. Shifts that add up to 0 keep the center
        distance. None: calculated from `backlash` and `center_distance`, the same on
        both gears if both are None. One value for all gears, or one for each.
    root_fillet : float or None, or one for each gear, default (None, 0.0)
        Root fillet radius, module coefficient.
        None for the pinion: the root a rack cutter generates, with undercut on small
        gears. A radius gives a plain flank down to the root with a fillet, 0 leaves the
        corner sharp. Can't be None for the ring.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.
        Larger than its end_chamfer.
    helix_angle : float, default 30 * PI / 180
        Helix angle of both gears at the pitch circle, radians.
        The sign is the hand of the teeth, a pinion and its ring have the same.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.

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

    profile_shift: float | None = 0.0
    """Profile shift x of the pinion, module coefficient.

    Positive moves its teeth outwards and makes them thicker, which also reduces
    undercut. None: calculated from `backlash` and `center_distance`.
    """
    root_fillet: PerGear[float | None] = PerGear((None, 0.0))
    """Root fillet radius, module coefficient.

    None for the pinion: the root a rack cutter generates, with undercut on small gears.
    A radius gives a plain flank down to the root with a fillet, 0 leaves the corner
    sharp. Can't be None for the rack.
    """
    rim_thickness: float = 1.0
    """Material between the dedendum and the back of the rack, module coefficient.

    Larger than end_chamfer.
    """
    end_length: float = 0.0
    """Toothless length at both ends of the rack, in tooth pitches.

    At root level. One pitch is pi * module, with the transverse module on helical
    teeth.
    """
    placed: Literal["pinion", "rack"] = "pinion"
    """Which one is at `placement`, "pinion" or "rack".

    The other one is placed on it, and `bias` moves that one.
    """
    rack_tooth_offset: int = 0
    """Moves the rack by this many teeth in its +Y direction.

    Only if the pinion is `placed`. From where the origin of the rack is within half a
    pitch of the pinion.
    """
    pinion_travel: float = 0.0
    """Position of the pinion along the rack, in mm.

    Only if the rack is `placed`. In the +Y direction of the rack, from its origin. The
    pinion rolls. `direction` has no effect then.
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
        if self.placed == "pinion":
            if self.pinion_travel:
                raise ValueError(
                    "pinion_travel moves the pinion, which is at `placement`. Set "
                    'placed="rack".'
                )
            mesh.pinion.placement = self.placement
            mesh.rack.placement = mesh.mating_rack_placement(
                self.direction, self.bias, self.axial_offset, self.rack_tooth_offset
            )
        elif self.placed == "rack":
            if self.rack_tooth_offset:
                raise ValueError(
                    "rack_tooth_offset moves the rack, which is at `placement`. "
                    "Use pinion_travel for the pinion."
                )
            mesh.rack.placement = self.placement
            mesh.pinion.placement = mesh.mating_pinion_placement(
                self.pinion_travel, self.bias, -self.axial_offset
            )
        else:
            raise ValueError(f'placed has to be "pinion" or "rack": {self.placed!r}.')


RackTargetsT = TypeVar("RackTargetsT", bound=InvoluteRackTargets)


class InvoluteRackPair(InvolutePair[RackTargetsT]):
    """An involute pinion and a rack. The base of the rack pairs.

    The `ratio` is infinite, a rack doesn't turn.

    See Also
    --------
    InvolutePair, GearPair : The other results.
    """

    def _can_be_fixed(self) -> dict[str, PresetGear]:
        pinion, rack = self.gears()
        return {"pinion": pinion, "rack": rack}

    @property
    def travel_per_turn(self) -> float:
        """How far the rack moves for one turn of the pinion."""
        return float(cast(RackMesh, self._mesh).travel_per_turn)


@dataclass(eq=False, kw_only=True)
class SpurRackTargets(InvoluteRackTargets):
    """Inputs of a SpurRackPair: the ones of both presets and of the pair.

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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    center_distance : float or None, default None
        Center distance in mm.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
    profile_shift : float or None, default 0.0
        Profile shift x of the pinion, module coefficient.
    root_fillet : float or None, or one for each gear, default (None, 0.0)
        Root fillet radius, module coefficient.
    rim_thickness : float, default 1.0
        Material between the dedendum and the back of the rack, module coefficient.
    end_length : float, default 0.0
        Toothless length at both ends of the rack, in tooth pitches.
    placed : {"pinion", "rack"}, default "pinion"
        Which one is at `placement`, "pinion" or "rack".
    rack_tooth_offset : int, default 0
        Moves the rack by this many teeth in its +Y direction.
    pinion_travel : float, default 0.0
        Position of the pinion along the rack, in mm.

    See Also
    --------
    InvoluteRackTargets, InvoluteTargets, PairTargets, GearParameters : The other
        attributes.
    """

    GEARS: ClassVar = (SpurGear, SpurRack)


class SpurRackPair(InvoluteRackPair[SpurRackTargets]):
    """An external involute gear with straight teeth and its rack.

    The parameters are the inputs listed below: the ones of a SpurGear and a SpurRack,
    and the ones that belong to the pair. They are kept in `targets`, see `GearStage`.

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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
        Arc taken off each side of the teeth for backlash, module coefficient.
        The default gives the default `backlash` at the nominal center distance. A
        number is kept as it is, 0 too: then the center distance changes for another
        backlash. None: calculated if `backlash` and `center_distance` are given,
        otherwise 0. Two gears with None get the same. It is never negative then.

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
        None: what the other parameters give. The center distance changes to reach it.
        If `center_distance` is given too, the profile shifts that are None change, or
        the teeth get thinner where `thinning` is None. See the table in
        `InvoluteTargets`.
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
        Leg length, 0 for none. One value for all gears, or one for each.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each.
    center_distance : float or None, default None
        Center distance in mm.
        None: it follows from the profile shifts and `backlash`. For a rack, from the
        axis of the gear to the pitch line. If `backlash` is given too, the profile
        shifts or the teeth change to reach it.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
        See `anchor` for the reference section.
    profile_shift : float or None, default 0.0
        Profile shift x of the pinion, module coefficient.
        Positive moves its teeth outwards and makes them thicker, which also reduces
        undercut. None: calculated from `backlash` and `center_distance`.
    root_fillet : float or None, or one for each gear, default (None, 0.0)
        Root fillet radius, module coefficient.
        None for the pinion: the root a rack cutter generates, with undercut on small
        gears. A radius gives a plain flank down to the root with a fillet, 0 leaves the
        corner sharp. Can't be None for the rack.
    rim_thickness : float, default 1.0
        Material between the dedendum and the back of the rack, module coefficient.
        Larger than end_chamfer.
    end_length : float, default 0.0
        Toothless length at both ends of the rack, in tooth pitches.
        At root level. One pitch is pi * module, with the transverse module on helical
        teeth.
    placed : {"pinion", "rack"}, default "pinion"
        Which one is at `placement`, "pinion" or "rack".
        The other one is placed on it, and `bias` moves that one.
    rack_tooth_offset : int, default 0
        Moves the rack by this many teeth in its +Y direction.
        Only if the pinion is `placed`. From where the origin of the rack is within half
        a pitch of the pinion.
    pinion_travel : float, default 0.0
        Position of the pinion along the rack, in mm.
        Only if the rack is `placed`. In the +Y direction of the rack, from its origin.
        The pinion rolls. `direction` has no effect then.

    Examples
    --------
    >>> pair = SpurRackPair((20, 10), module=2, backlash=None)
    >>> pair.targets.placed, pair.targets.pinion_travel = "rack", 10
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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    center_distance : float or None, default None
        Center distance in mm.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
    profile_shift : float or None, default 0.0
        Profile shift x of the pinion, module coefficient.
    root_fillet : float or None, or one for each gear, default (None, 0.0)
        Root fillet radius, module coefficient.
    rim_thickness : float, default 1.0
        Material between the dedendum and the back of the rack, module coefficient.
    end_length : float, default 0.0
        Toothless length at both ends of the rack, in tooth pitches.
    placed : {"pinion", "rack"}, default "pinion"
        Which one is at `placement`, "pinion" or "rack".
    rack_tooth_offset : int, default 0
        Moves the rack by this many teeth in its +Y direction.
    pinion_travel : float, default 0.0
        Position of the pinion along the rack, in mm.
    helix_angle : float, default 30 * PI / 180
        Helix angle of the pinion at the pitch circle, radians.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.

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

    The parameters are the inputs listed below: the ones of a HelicalGear and a
    HelicalRack, and the ones that belong to the pair. They are kept in `targets`, see
    `GearStage`.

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
    thinning : float or None, or one for each gear, default DEFAULT_THINNING
        Arc taken off each side of the teeth for backlash, module coefficient.
        The default gives the default `backlash` at the nominal center distance. A
        number is kept as it is, 0 too: then the center distance changes for another
        backlash. None: calculated if `backlash` and `center_distance` are given,
        otherwise 0. Two gears with None get the same. It is never negative then.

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
        None: what the other parameters give. The center distance changes to reach it.
        If `center_distance` is given too, the profile shifts that are None change, or
        the teeth get thinner where `thinning` is None. See the table in
        `InvoluteTargets`.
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
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
        Leg length, 0 for none. One value for all gears, or one for each.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each.
    center_distance : float or None, default None
        Center distance in mm.
        None: it follows from the profile shifts and `backlash`. For a rack, from the
        axis of the gear to the pitch line. If `backlash` is given too, the profile
        shifts or the teeth change to reach it.
    axial_offset : float, default 0.0
        Height of the reference section of gear 2 above that of gear 1, in mm.
        See `anchor` for the reference section.
    profile_shift : float or None, default 0.0
        Profile shift x of the pinion, module coefficient.
        Positive moves its teeth outwards and makes them thicker, which also reduces
        undercut. None: calculated from `backlash` and `center_distance`.
    root_fillet : float or None, or one for each gear, default (None, 0.0)
        Root fillet radius, module coefficient.
        None for the pinion: the root a rack cutter generates, with undercut on small
        gears. A radius gives a plain flank down to the root with a fillet, 0 leaves the
        corner sharp. Can't be None for the rack.
    rim_thickness : float, default 1.0
        Material between the dedendum and the back of the rack, module coefficient.
        Larger than end_chamfer.
    end_length : float, default 0.0
        Toothless length at both ends of the rack, in tooth pitches.
        At root level. One pitch is pi * module, with the transverse module on helical
        teeth.
    placed : {"pinion", "rack"}, default "pinion"
        Which one is at `placement`, "pinion" or "rack".
        The other one is placed on it, and `bias` moves that one.
    rack_tooth_offset : int, default 0
        Moves the rack by this many teeth in its +Y direction.
        Only if the pinion is `placed`. From where the origin of the rack is within half
        a pitch of the pinion.
    pinion_travel : float, default 0.0
        Position of the pinion along the rack, in mm.
        Only if the rack is `placed`. In the +Y direction of the rack, from its origin.
        The pinion rolls. `direction` has no effect then.
    helix_angle : float, default 30 * PI / 180
        Helix angle of the pinion at the pitch circle, radians.
        The sign is the hand of the teeth. The rack has the opposite.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.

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
