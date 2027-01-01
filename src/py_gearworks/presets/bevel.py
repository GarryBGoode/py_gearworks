"""BevelGear: straight, skew and spiral bevel gears with octoid flanks."""

from dataclasses import dataclass

import numpy as np

import py_gearworks.gearmath.basic_gearmath as bgm
from py_gearworks.defs import PI, RIGHT
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.flanks import OctoidToothSide, OctoidUndercutToothSide
from py_gearworks.engine.gear import Gear
from py_gearworks.mesh import BevelMesh
from py_gearworks.paramaps import (
    PitchSurface,
    crowning_paramap,
    profile_shift_paramap,
    spiral_bevel_paramap,
    constant_height_paramap,
)
from py_gearworks.presets.common import (
    InvoluteNominal,
    PresetGear,
    gear_domain,
    tooth_section,
)


@dataclass(frozen=True)
class BevelNominal(InvoluteNominal):
    """Nominal parameters of a BevelGear, see also InvoluteNominal.

    The module is the transverse one at the bottom (w = 0): the large end, or the small
    end with a negative cone angle. All coefficients are relative to it. The width is
    measured along the pitch cone.
    The pressure angle is the normal one, at the middle of the width: it only differs
    from the transverse one with a spiral angle.
    """

    cone_angle: float = PI / 2
    """Full angle of the pitch cone, radians.

    The cone angles of a pair add up to twice the shaft angle. PI is a crown gear.
    Negative: the cone points down, with the apex below the gear. `BevelMesh` doesn't
    support that yet.
    """
    spiral_angle: float = 0.0
    """Spiral angle at the middle of the width, radians.

    A mating gear has the opposite sign.
    """
    trace_curvature: float = 0.0
    """Curvature of the tooth trace on the unrolled pitch cone, no unit.

    As module / radius. 0 is a straight line: a straight bevel, or a skew bevel with a
    spiral angle. Spiral bevels normally have it with the sign of the spiral angle, a
    mating gear has the opposite sign.
    """

    def __post_init__(self):
        super().__post_init__()
        if not 0 < abs(self.cone_angle) <= PI:
            raise NotImplementedError(
                "Cone angles are supported up to +-180 deg (in radians), without 0, "
                f"got {self.cone_angle}. 0 is a SpurGear. Above 180 deg the teeth "
                "would be inside of the cone, which is not supported yet."
            )
        if not abs(self.spiral_angle) < PI / 2:
            raise ValueError(
                f"spiral_angle has to be within +-90 deg (in radians): "
                f"{self.spiral_angle}."
            )

    @property
    def gamma(self) -> float:
        """Half-cone angle."""
        return self.cone_angle / 2


class BevelGear(PresetGear):
    """Bevel gear with straight, skew or circular spiral teeth, octoid flanks.

    The parameters are kept in ``nominal``. Lengths are module coefficients, except the
    width. The teeth taper towards the apex, and the end faces are spherical.

    Parameters
    ----------
    number_of_teeth : int
        Whole number, at least 1.
    module : float
        Size of the teeth in mm. The transverse module at the bottom (w = 0): the large
        end, or the small end with a negative cone angle. Module coefficients are
        multiplied by it.
    width : float
        Face width along the pitch cone in mm, not a module coefficient.
    cone_angle : float
        Full angle of the pitch cone, radians. The cone angles of a pair add up to twice
        the shaft angle. PI is a crown gear. Negative: the cone points down, with the
        apex below the gear. `BevelMesh` doesn't support that yet.
    spiral_angle : float
        Spiral angle at the middle of the width, radians. A mating gear has the opposite
        sign.
    trace_curvature : float
        Curvature of the tooth trace on the unrolled pitch cone, as module / radius (no
        unit). 0 is a straight line: a straight bevel, or a skew bevel with a spiral
        angle. Spiral bevels normally have it with the sign of the spiral angle, a
        mating gear has the opposite sign.
    pressure_angle : float
        Normal pressure angle at the middle of the width, radians. It only differs from
        the transverse one with a spiral angle.
    profile_shift : float
        Profile shift x, module coefficient. Positive moves the teeth outwards and makes
        them thicker, which also reduces undercut. The shifts of a pair should add up to
        0.
    addendum_coefficient : float
        Tooth height above the pitch circle, before any profile shift. Module
        coefficient.
    dedendum_coefficient : float
        Tooth depth below the pitch circle, before any profile shift. Module
        coefficient.
    thinning : float
        Arc length on the pitch circle taken off each side of the teeth, for backlash.
        Module coefficient: the half thickness is pi / 4 - thinning. Negative makes the
        teeth thicker. The sides cross lower on thinner teeth, so pointed teeth get
        shorter too.
    root_fillet : float or None
        None: the root a rack cutter generates, with undercut on small gears. A radius
        (module coefficient): a plain flank down to the root with a fillet, 0 leaves the
        corner sharp. No undercut then, small gears may interfere with their mate.
    tip_fillet : float
        Fillet radius at the tip corners, 0 for none. Module coefficient.
    tip_chamfer : float
        Chamfer length along each side of the tip corners, 0 for none. Module
        coefficient. Not together with tip_fillet.
    tip_reduction : float
        Lowers the tip of pointed teeth this much below where the sides cross. Module
        coefficient. Negative values do nothing, with a warning.
    crowning : float
        Lead crowning: how much each flank recedes at both ends of the width. Measured
        along its normal. Module coefficient.
    constant_height : bool
        True: the teeth have the same height along the whole width, instead of getting
        lower towards the apex. Experimental: the surface fit isn't reliable yet, the
        solid can deviate visibly.
    placement : Placement or None
        Position (mm) and orientation (radians) of the gear. None: at the origin, with
        its axis along Z.

    Examples
    --------
    >>> gear = BevelGear(20, module=2, width=8, spiral_angle=0.6, trace_curvature=0.07)
    >>> round(float(gear.section_at(1).scale), 4)  # the small end
    0.7172
    >>> part = gear.build_part()  # doctest: +SKIP
    """

    def __init__(
        self,
        number_of_teeth: int,
        *,
        module: float = 1.0,
        width: float = 1.0,
        cone_angle: float = PI / 2,
        spiral_angle: float = 0.0,
        trace_curvature: float = 0.0,
        pressure_angle: float = 20 * PI / 180,
        profile_shift: float = 0.0,
        addendum_coefficient: float = 1.0,
        dedendum_coefficient: float = 1.2,
        thinning: float = 0.0,
        root_fillet: float | None = None,
        tip_fillet: float = 0.0,
        tip_chamfer: float = 0.0,
        tip_reduction: float = 0.1,
        crowning: float = 0.0,
        constant_height: bool = False,
        placement: Placement | None = None,
    ):
        nominal = BevelNominal(
            number_of_teeth=number_of_teeth,
            module=module,
            width=width,
            cone_angle=cone_angle,
            spiral_angle=spiral_angle,
            trace_curvature=trace_curvature,
            pressure_angle=pressure_angle,
            profile_shift=profile_shift,
            addendum_coefficient=addendum_coefficient,
            dedendum_coefficient=dedendum_coefficient,
            thinning=thinning,
            root_fillet=root_fillet,
            tip_fillet=tip_fillet,
            tip_chamfer=tip_chamfer,
            tip_reduction=tip_reduction,
            crowning=crowning,
        )
        beta = spiral_angle
        alpha_t = bgm.transverse_pressure_angle(pressure_angle, beta)
        PS = PitchSurface.cone(2 / number_of_teeth, nominal.gamma, width / module)
        section = tooth_section(
            nominal,
            gear_domain(nominal, nominal.gamma),
            OctoidToothSide,
            OctoidUndercutToothSide,
            alpha=alpha_t,
        )
        law = (
            PS.gen_paramap()
            + spiral_bevel_paramap(beta, PS, trace_curvature)
            + profile_shift_paramap(profile_shift, alpha_t, nominal.generated_root)
            # crowning / cos(alpha_n) is an arc across the teeth, / cos(beta) puts it
            # on the pitch circle
            + crowning_paramap(crowning / np.cos(beta), pressure_angle, PS)
        )
        if constant_height:
            law += constant_height_paramap(PS)
        super().__init__(nominal, PS, section, law, module, placement)

    def mesh_to(
        self, other: Gear, direction: np.ndarray = RIGHT, bias: float = 0.0
    ) -> None:
        """Move this gear into mesh with another bevel gear, which stays in place.

        A shortcut for a `BevelMesh`, see there for what the gears need. The backlash
        comes from the thinning of the gears only.

        Parameters
        ----------
        other : Gear
            The bevel gear to mesh with.
        direction : np.ndarray
            Shape (3,). From the other gear to the pitch point, world coordinates.
        bias : float
            Where this gear is turned within the backlash, -1 to 1. With 1 the primary
            flanks of both gears touch, with -1 the secondary ones.
        """
        self.placement = BevelMesh(other, self).mating_placement(direction, bias)
