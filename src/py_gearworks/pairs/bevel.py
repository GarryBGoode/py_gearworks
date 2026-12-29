"""BevelGearPair: two bevel gears with intersecting axes."""

from dataclasses import dataclass
from typing import Any, ClassVar

import numpy as np

from py_gearworks.defs import PI
from py_gearworks.gearmath import cone_angle_from_teeth
from py_gearworks.mesh import BevelMesh, GearMesh
from py_gearworks.pairs.base import PairTargets, PerGear
from py_gearworks.pairs.stage import GearPair, inputs_of
from py_gearworks.presets import BevelGear


@dataclass(eq=False, kw_only=True)
class BevelGearTargets(PairTargets):
    """Inputs of a BevelGearPair: the ones of a BevelGear, and the ones of the pair.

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
    """Curvature of the tooth trace of gear 1 on the unrolled pitch cone.

    In module / radius. 0 is a straight line: a straight bevel, or a skew bevel with a
    spiral angle. Spiral bevels normally have it with the sign of the spiral angle. Gear
    2 has the opposite.
    """
    profile_shift: PerGear[float] = PerGear(0.0)
    """Profile shift coefficient x.

    Positive moves the teeth outwards and makes them thicker, which also reduces
    undercut. The two should add up to 0. One value for all gears, or one for each.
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

    The parameters are the inputs described in BevelGearTargets: the ones of a
    BevelGear, with one or two values, and the ones that belong to the pair. They are
    kept in `targets`, see `GearStage`.

    The cone angles come from the shaft angle and the numbers of teeth.

    The gears have only one correct position, so `backlash` is reached with thinner
    teeth. It is the one at the large end. `direction` points from gear 1 to the pitch
    point.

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
    def cone_angles(self) -> np.ndarray:
        """Shape (2,). Full angles of the pitch cones, radians."""
        mesh = self._mesh
        return np.array([gear.nominal.cone_angle for gear in (mesh.gear1, mesh.gear2)])
