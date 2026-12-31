"""SpurRingGear and HelicalRingGear: involute gears with internal teeth."""

from dataclasses import dataclass

import numpy as np

from py_gearworks.defs import PI
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Offset_WF, OverlayLaw
from py_gearworks.presets.common import RingNominal
from py_gearworks.presets.cylindrical import CylindricalGear, CylindricalNominal


@dataclass(frozen=True)
class InvoluteRingNominal(RingNominal, CylindricalNominal):
    """Nominal parameters of a SpurRingGear or HelicalRingGear.

    The same parameters as those of the external gears, in the normal system, with these
    differences:

    - profile_shift is positive towards the tips of the ring, so inwards. It makes the
      teeth thicker, as on an external gear (the sign of ISO 21771 for internal gears;
      the old ring gears have the opposite one). Shifts that add up to 0 keep the center
      distance of a pair.
    - root_fillet can't be None: a ring has no generated root yet. The default is sharp.

    See Also
    --------
    ToothNominal, HelixNominal, RingNominal, InvoluteNominal, CylindricalNominal : The
        attributes.
    """

    root_fillet: float = 0.0
    """Fillet radius at the root corners, 0 leaves them sharp.

    Module coefficient. Can't be None: the generated root is not supported here.
    """

    def __post_init__(self):
        super().__post_init__()
        if self.root_fillet is None:
            raise NotImplementedError(
                "The generated root of a ring gear is not supported yet, root_fillet "
                "can't be None. Use 0 or a radius."
            )


class InvoluteRingGear(CylindricalGear):
    """Shared by the involute ring gears."""

    def __init__(self, nominal: InvoluteRingNominal, placement: Placement | None):
        super().__init__(nominal, placement)
        # A positive shift moves the dedendum away from the rim. The rim follows last,
        # it has to stay outside of the dedendum at every step.
        shift = nominal.profile_shift * np.cos(nominal.helix_angle)
        if shift > 0:
            rim = Offset_WF(lambda w: shift)
            self.width_law += OverlayLaw({"domain.h_limits.h_o": rim})


class SpurRingGear(InvoluteRingGear):
    """Involute ring gear (internal teeth) with straight teeth.

    The parameters are kept in ``nominal``. Lengths are module coefficients, except the
    width.

    Parameters
    ----------
    number_of_teeth : int
        Whole number, at least 1.
    module : float
        Size of the teeth in mm: pitch diameter / number of teeth. Mating gears need the
        same one. Module coefficients are multiplied by it.
    width : float
        Face width in mm, not a module coefficient.
    pressure_angle : float
        Pressure angle, radians. Mating gears need the same one.
    profile_shift : float
        Profile shift x, module coefficient. Positive is towards the tips of the ring,
        so inwards. It makes the teeth thicker, as on an external gear. Shifts that add
        up to 0 keep the center distance of a pair.
    addendum_coefficient : float
        Tooth height inside the pitch circle, towards the tips of the ring, before any
        profile shift. Module coefficient.
    dedendum_coefficient : float
        Tooth depth outside the pitch circle, before any profile shift. Module
        coefficient.
    rim_thickness : float
        Material outside of the dedendum. Module coefficient, larger than end_chamfer.
    thinning : float
        Arc length on the pitch circle taken off each side of the teeth, for backlash.
        Module coefficient: the half thickness is pi / 4 - thinning. Negative makes the
        teeth thicker. The sides cross lower on thinner teeth, so pointed teeth get
        shorter too.
    root_fillet : float
        Fillet radius at the root corners, 0 leaves them sharp. Module coefficient.
        Can't be None: the generated root is not supported here.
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
    end_chamfer : float
        Leg length of the chamfer around the teeth at both end faces, 0 for none. Module
        coefficient.
    anchor : float
        Where the reference section is along the width, 0 to 1. 0 is the bottom face,
        0.5 the middle, 1 the top face. Values outside of 0 to 1 put it next to the
        gear. The reference section lies in the XY plane of the gear, with a tooth
        centered on the X axis, on the -X side. It is meant to be the one to mesh with.
    placement : Placement or None
        Position (mm) and orientation (radians) of the gear. None: at the origin, with
        its axis along Z.

    Examples
    --------
    >>> from py_gearworks.presets import SpurGear
    >>> ring = SpurRingGear(60, module=2, width=10, rim_thickness=2)
    >>> pinion = SpurGear(20, module=2, width=10)
    >>> pinion.mesh_to(ring)
    >>> round(float(pinion.placement.x), 6)
    40.0
    >>> part = ring.build_part()  # doctest: +SKIP
    """

    def __init__(
        self,
        number_of_teeth: int,
        *,
        module: float = 1.0,
        width: float = 1.0,
        pressure_angle: float = 20 * PI / 180,
        profile_shift: float = 0.0,
        addendum_coefficient: float = 1.0,
        dedendum_coefficient: float = 1.2,
        rim_thickness: float = 1.0,
        thinning: float = 0.0,
        root_fillet: float = 0.0,
        tip_fillet: float = 0.0,
        tip_chamfer: float = 0.0,
        tip_reduction: float = 0.1,
        crowning: float = 0.0,
        end_chamfer: float = 0.0,
        anchor: float = 0.0,
        placement: Placement | None = None,
    ):
        nominal = InvoluteRingNominal(
            number_of_teeth=number_of_teeth,
            module=module,
            width=width,
            pressure_angle=pressure_angle,
            profile_shift=profile_shift,
            addendum_coefficient=addendum_coefficient,
            dedendum_coefficient=dedendum_coefficient,
            rim_thickness=rim_thickness,
            thinning=thinning,
            root_fillet=root_fillet,
            tip_fillet=tip_fillet,
            tip_chamfer=tip_chamfer,
            tip_reduction=tip_reduction,
            crowning=crowning,
            end_chamfer=end_chamfer,
            anchor=anchor,
        )
        super().__init__(nominal, placement)


class HelicalRingGear(InvoluteRingGear):
    """Involute ring gear (internal teeth) with helical or herringbone teeth.

    The parameters are kept in ``nominal``. Lengths are coefficients of the normal
    module, except the width. The mating pinion has the same helix angle: both have the
    same hand.

    Parameters
    ----------
    number_of_teeth : int
        Whole number, at least 1.
    module : float
        Size of the teeth in mm. The normal module, measured perpendicular to the teeth.
        Mating gears need the same one. Module coefficients are multiplied by it.
    width : float
        Face width in mm, not a module coefficient.
    helix_angle : float
        Helix angle at the pitch circle, radians. The sign is the hand: the mating
        pinion has the same.
    herringbone : bool
        True: the helix turns back at the middle of the width.
    pressure_angle : float
        Pressure angle in the normal section, radians. Mating gears need the same one.
    profile_shift : float
        Profile shift x, module coefficient. Positive is towards the tips of the ring,
        so inwards. It makes the teeth thicker, as on an external gear. Shifts that add
        up to 0 keep the center distance of a pair.
    addendum_coefficient : float
        Tooth height inside the pitch circle, towards the tips of the ring, before any
        profile shift. Module coefficient.
    dedendum_coefficient : float
        Tooth depth outside the pitch circle, before any profile shift. Module
        coefficient.
    rim_thickness : float
        Material outside of the dedendum. Module coefficient, larger than end_chamfer.
    thinning : float
        Arc length on the pitch circle taken off each side of the teeth, for backlash.
        Module coefficient: the half thickness is pi / 4 - thinning. On helical teeth
        the number is the same in the normal section (normal module) and in the
        transverse section (transverse module). Negative makes the teeth thicker. The
        sides cross lower on thinner teeth, so pointed teeth get shorter too.
    root_fillet : float
        Fillet radius at the root corners, 0 leaves them sharp. Module coefficient.
        Can't be None: the generated root is not supported here.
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
    end_chamfer : float
        Leg length of the chamfer around the teeth at both end faces, 0 for none. Module
        coefficient.
    anchor : float
        Where the reference section is along the width, 0 to 1. 0 is the bottom face,
        0.5 the middle, 1 the top face. Values outside of 0 to 1 put it next to the
        gear. The reference section lies in the XY plane of the gear, with a tooth
        centered on the X axis, on the -X side. It is meant to be the one to mesh with.
    placement : Placement or None
        Position (mm) and orientation (radians) of the gear. None: at the origin, with
        its axis along Z.

    Examples
    --------
    >>> from py_gearworks.presets import HelicalGear
    >>> ring = HelicalRingGear(60, module=2, width=10, helix_angle=np.radians(20))
    >>> pinion = HelicalGear(20, module=2, width=10, helix_angle=np.radians(20))
    >>> pinion.mesh_to(ring)
    >>> round(float(pinion.placement.x), 4)
    42.5671
    >>> part = ring.build_part()  # doctest: +SKIP
    """

    def __init__(
        self,
        number_of_teeth: int,
        *,
        module: float = 1.0,
        width: float = 1.0,
        helix_angle: float = 30 * PI / 180,
        herringbone: bool = False,
        pressure_angle: float = 20 * PI / 180,
        profile_shift: float = 0.0,
        addendum_coefficient: float = 1.0,
        dedendum_coefficient: float = 1.2,
        rim_thickness: float = 1.0,
        thinning: float = 0.0,
        root_fillet: float = 0.0,
        tip_fillet: float = 0.0,
        tip_chamfer: float = 0.0,
        tip_reduction: float = 0.1,
        crowning: float = 0.0,
        end_chamfer: float = 0.0,
        anchor: float = 0.0,
        placement: Placement | None = None,
    ):
        nominal = InvoluteRingNominal(
            number_of_teeth=number_of_teeth,
            module=module,
            width=width,
            helix_angle=helix_angle,
            herringbone=herringbone,
            pressure_angle=pressure_angle,
            profile_shift=profile_shift,
            addendum_coefficient=addendum_coefficient,
            dedendum_coefficient=dedendum_coefficient,
            rim_thickness=rim_thickness,
            thinning=thinning,
            root_fillet=root_fillet,
            tip_fillet=tip_fillet,
            tip_chamfer=tip_chamfer,
            tip_reduction=tip_reduction,
            crowning=crowning,
            end_chamfer=end_chamfer,
            anchor=anchor,
        )
        super().__init__(nominal, placement)
