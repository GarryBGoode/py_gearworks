"""BevelGearPair: two bevel gears with intersecting axes."""

from dataclasses import dataclass
from typing import Any, ClassVar

import numpy as np

from py_gearworks.defs import PI
from py_gearworks.gearmath import cone_angle_from_teeth
from py_gearworks.mesh import BevelMesh, GearMesh
from py_gearworks.pairs.base import GearPair, PerGear
from py_gearworks.presets import BevelGear


@dataclass(eq=False, kw_only=True)
class BevelGearPair(GearPair):
    """Two bevel gears with straight, skew or spiral teeth.

    The parameters are the ones of a BevelGear, with one or two values, and the ones
    that belong to the pair. The cone angles come from the shaft angle and the numbers
    of teeth.

    The gears have only one correct position, so `backlash` is reached with thinner
    teeth. It is the one at the large end. `direction` points from gear 1 to the pitch
    point.

    Attributes
    ----------
    shaft_angle : float
        Angle between the axes, radians.
    pressure_angle : float
        Radians.
    spiral_angle, trace_curvature : float
        Of gear 1, see BevelNominal. Gear 2 has the opposite.
    profile_shift : float, per gear
        The two should add up to 0.
    root_fillet : float or None, per gear
        See InvoluteNominal.

    See Also
    --------
    GearPair : The other attributes.

    Examples
    --------
    >>> pair = BevelGearPair((20, 40), module=2, width=8, backlash=0.05)
    >>> np.degrees(pair.cone_angles).round(2)
    array([ 53.13, 126.87])
    >>> pair.shaft_angle = np.radians(60)
    >>> gear1, gear2 = pair.gears()
    """

    shaft_angle: float = PI / 2
    pressure_angle: float = 20 * PI / 180
    spiral_angle: float = 0.0
    trace_curvature: float = 0.0
    profile_shift: PerGear[float] = PerGear(0.0)
    root_fillet: PerGear[float | None] = PerGear(None)

    GEARS: ClassVar = (BevelGear, BevelGear)
    MESH: ClassVar[type[GearMesh]] = BevelMesh
    SHARED: ClassVar[tuple[str, ...]] = ("module", "pressure_angle")
    OPPOSITE: ClassVar[tuple[str, ...]] = ("spiral_angle", "trace_curvature")

    @property
    def cone_angles(self) -> np.ndarray:
        """Shape (2,). Full angles of the pitch cones, radians."""
        return cone_angle_from_teeth(*self.number_of_teeth, self.shaft_angle)

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        cone_angle = float(self.cone_angles[i])
        return super()._gear_parameters(i) | {"cone_angle": cone_angle}

    @classmethod
    def _read_nominals(cls, nominal1, nominal2) -> dict[str, Any]:
        shaft_angle = (nominal1.cone_angle + nominal2.cone_angle) / 2
        return super()._read_nominals(nominal1, nominal2) | {"shaft_angle": shaft_angle}

    def _place(self, mesh: BevelMesh) -> None:
        mesh.gear1.placement = self.placement
        mesh.gear2.placement = mesh.mating_placement(self.direction, self.bias)
