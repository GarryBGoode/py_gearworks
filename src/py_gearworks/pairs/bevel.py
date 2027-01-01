"""BevelGearPair: two bevel gears with intersecting axes.

The Parameters sections are written by scripts/sync_parameter_docs.py. To change them,
edit the docstrings under the fields and run it.
"""

from dataclasses import dataclass
from typing import Any, ClassVar, Self

import numpy as np

from py_gearworks.defs import PI
from py_gearworks.gearmath import cone_angle_from_teeth
from py_gearworks.mesh import BevelMesh, GearMesh
from py_gearworks.pairs.base import PairTargets, PerGear, filled
from py_gearworks.pairs.stage import GearPair, inputs_of
from py_gearworks.presets import BevelGear


@dataclass(eq=False, kw_only=True)
class BevelGearTargets(PairTargets):
    """Inputs of a BevelGearPair: the ones of a BevelGear, and the ones of the pair.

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
    shaft_angle : float, default PI / 2
        Angle between the axes, radians.
    pressure_angle : float, default 20 * PI / 180
        Normal pressure angle at the middle of the width, radians.
    spiral_angle : float, default 0.0
        Spiral angle of gear 1 at the middle of the width, radians.
    trace_curvature : float, default 0.0
        Curvature of the tooth trace of gear 1, as module / radius (no unit).
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shift x, module coefficient.
    root_fillet : float or None, or one for each gear, default None
        Root fillet radius, module coefficient, or None for a generated root.

    See Also
    --------
    PairTargets, GearParameters : The other attributes.
    """

    shaft_angle: float = PI / 2
    """Angle between the axes, radians.

    The cone angles follow from it and the numbers of teeth.
    """
    pressure_angle: float = 20 * PI / 180
    """Normal pressure angle at the middle of the width, radians.

    It only differs from the transverse one with a spiral angle.
    """
    spiral_angle: float = 0.0
    """Spiral angle of gear 1 at the middle of the width, radians.

    Gear 2 has the opposite.
    """
    trace_curvature: float = 0.0
    """Curvature of the tooth trace of gear 1, as module / radius (no unit).

    On the unrolled pitch cone. 0 is a straight line: a straight bevel, or a skew bevel
    with a spiral angle. Spiral bevels normally have it with the sign of the spiral
    angle. Gear 2 has the opposite.
    """
    profile_shift: PerGear[float | None] = PerGear(0.0)
    """Profile shift x, module coefficient.

    Positive moves the teeth outwards and makes them thicker, which also reduces
    undercut. The two should add up to 0. None: the opposite of the other gear's, so
    (0.3, None) is 0.3 and -0.3. 0 if both are None. One value for all gears, or one for
    each.
    """
    root_fillet: PerGear[float | None] = PerGear(None)
    """Root fillet radius, module coefficient, or None for a generated root.

    None: the root a rack cutter generates, with undercut on small gears. A radius: a
    plain flank down to the root with a fillet, 0 leaves the corner sharp. No undercut
    then, small gears may interfere with their mate.
    One value for all gears, or one for each.
    """

    GEARS: ClassVar = (BevelGear, BevelGear)
    MESH: ClassVar[type[GearMesh]] = BevelMesh
    SHARED: ClassVar[tuple[str, ...]] = ("module", "pressure_angle")
    OPPOSITE: ClassVar[tuple[str, ...]] = ("spiral_angle", "trace_curvature")

    def _cone_angles(self) -> np.ndarray:
        return cone_angle_from_teeth(*self.number_of_teeth, self.shaft_angle)

    def _draft(self) -> Self:
        draft = super()._draft()
        given = sum(shift for shift in self.profile_shift if shift is not None)
        draft.profile_shift = filled(self.profile_shift, 0.0 - given)
        return draft

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        cone_angle = float(self._cone_angles()[i])
        return super()._gear_parameters(i) | {"cone_angle": cone_angle}

    @classmethod
    def _read_nominals(cls, nominal1, nominal2) -> dict[str, Any]:
        shaft_angle = (nominal1.cone_angle + nominal2.cone_angle) / 2
        return super()._read_nominals(nominal1, nominal2) | {"shaft_angle": shaft_angle}

    def _place(self, mesh: BevelMesh) -> None:
        mesh.gear1.placement = self.placement
        mesh.gear2.placement = mesh.mating_placement(self.direction, self.bias)


class BevelGearPair(GearPair[BevelGearTargets]):
    """Two bevel gears with straight, skew or spiral teeth.

    The parameters are the inputs listed below: the ones of a BevelGear, with one or two
    values, and the ones that belong to the pair. They are kept in `targets`, see
    `GearStage`.

    The cone angles come from the shaft angle and the numbers of teeth.

    The gears have only one correct position, so `backlash` is reached with thinner
    teeth. It is the one at the large end. `direction` points from gear 1 to the pitch
    point.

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
    shaft_angle : float, default PI / 2
        Angle between the axes, radians.
        The cone angles follow from it and the numbers of teeth.
    pressure_angle : float, default 20 * PI / 180
        Normal pressure angle at the middle of the width, radians.
        It only differs from the transverse one with a spiral angle.
    spiral_angle : float, default 0.0
        Spiral angle of gear 1 at the middle of the width, radians.
        Gear 2 has the opposite.
    trace_curvature : float, default 0.0
        Curvature of the tooth trace of gear 1, as module / radius (no unit).
        On the unrolled pitch cone. 0 is a straight line: a straight bevel, or a skew
        bevel with a spiral angle. Spiral bevels normally have it with the sign of the
        spiral angle. Gear 2 has the opposite.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shift x, module coefficient.
        Positive moves the teeth outwards and makes them thicker, which also reduces
        undercut. The two should add up to 0. None: the opposite of the other gear's, so
        (0.3, None) is 0.3 and -0.3. 0 if both are None. One value for all gears, or one
        for each.
    root_fillet : float or None, or one for each gear, default None
        Root fillet radius, module coefficient, or None for a generated root.
        None: the root a rack cutter generates, with undercut on small gears. A radius:
        a plain flank down to the root with a fillet, 0 leaves the corner sharp. No
        undercut then, small gears may interfere with their mate. One value for all
        gears, or one for each.

    Examples
    --------
    >>> pair = BevelGearPair((20, 40), module=2, width=8, backlash=0.05)
    >>> np.degrees(pair.cone_angles).round(2)
    array([ 53.13, 126.87])
    >>> pair.targets.shaft_angle = np.radians(60)
    >>> gear1, gear2 = pair.gears()
    """

    TARGETS: ClassVar = BevelGearTargets

    @inputs_of(BevelGearTargets)
    def __init__(self, targets: BevelGearTargets):
        super().__init__(targets)

    @property
    def profile_shift(self) -> tuple[float, float]:
        """Profile shifts of both gears, module coefficients.

        The ones in `targets`, or what was calculated for None.
        """
        mesh = self._mesh
        return mesh.gear1.nominal.profile_shift, mesh.gear2.nominal.profile_shift

    @property
    def cone_angles(self) -> np.ndarray:
        """Shape (2,). Full angles of the pitch cones, radians."""
        mesh = self._mesh
        return np.array([gear.nominal.cone_angle for gear in (mesh.gear1, mesh.gear2)])
