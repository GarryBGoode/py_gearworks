"""CycloidGear and CycloidRingGear: cylindrical gears with cycloid teeth."""

from dataclasses import dataclass
from typing import ClassVar

import numpy as np

import py_gearworks.gearmath.basic_gearmath as bgm
from py_gearworks.defs import PI, RIGHT
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.flanks import CycloidToothSide
from py_gearworks.engine.gear import Gear
from py_gearworks.engine.section import GearSection
from py_gearworks.mesh import CylindricalMesh
from py_gearworks.paramaps import PitchSurface, crowning_paramap, helical_paramap
from py_gearworks.presets.common import (
    HelixNominal,
    PresetGear,
    RingNominal,
    tooth_mods,
)


@dataclass(frozen=True)
class CycloidNominal(HelixNominal):
    """Nominal parameters of a CycloidGear.

    Everything is in the normal system: module and all coefficients.

    See Also
    --------
    ToothNominal, HelixNominal : The other attributes.
    """

    rolling_radius_a: float = 2.0
    """Radius of the rolling circle that draws the addendum, module coefficient.

    It is the dedendum circle of the mate.
    """
    rolling_radius_d: float = 2.0
    """Radius of the rolling circle that draws the dedendum, module coefficient.

    It is the addendum circle of the mate. number_of_teeth / 4 (half the pitch radius)
    gives straight radial roots on a spur gear.
    """
    root_fillet: float = 0.0
    """Fillet radius at the root corners, 0 leaves them sharp. Module coefficient."""

    INNER_CIRCLE: ClassVar[str] = "rolling_radius_d"
    """The rolling circle that is inside the pitch circle."""

    def __post_init__(self):
        super().__post_init__()
        if self.root_fillet is None or self.root_fillet < 0:
            raise ValueError(
                "Cycloid gears have no generated root, root_fillet has to be 0 or a "
                f"radius: {self.root_fillet}."
            )
        if self.rolling_radius_a <= 0 or self.rolling_radius_d <= 0:
            raise ValueError(
                "Rolling radii have to be positive: "
                f"{self.rolling_radius_a}, {self.rolling_radius_d}."
            )
        pitch_radius = self.number_of_teeth / 2 / np.cos(self.helix_angle)
        inner_radius = getattr(self, self.INNER_CIRCLE)
        if inner_radius >= pitch_radius:
            raise ValueError(
                f"{self.INNER_CIRCLE} ({inner_radius}) has to be smaller than the "
                f"pitch radius ({pitch_radius:.4g} modules), the circle rolls inside "
                "the pitch circle."
            )


@dataclass(frozen=True)
class CycloidRingNominal(RingNominal, CycloidNominal):
    """Nominal parameters of a CycloidRingGear.

    On a ring, the addendum circle is the one that rolls inside the pitch circle, and
    the dedendum circle rolls on the outside.

    See Also
    --------
    ToothNominal, HelixNominal, RingNominal, CycloidNominal : The attributes.
    """

    INNER_CIRCLE: ClassVar[str] = "rolling_radius_a"


class CylindricalCycloidGear(PresetGear):
    """Translates a CycloidNominal into the parts of a Gear.

    Shared by CycloidGear and CycloidRingGear, which differ in the domain of their
    nominal parameters.
    """

    def __init__(self, nominal: CycloidNominal, placement: Placement | None):
        beta = nominal.helix_angle
        scale = nominal.transverse_module
        domain = nominal.domain
        pitch = PitchSurface.cylinder(
            domain.bend.kappa, nominal.width / scale, nominal.anchor
        )
        side = CycloidToothSide(
            bgm.transverse_coefficient(nominal.rolling_radius_a, beta),
            bgm.transverse_coefficient(nominal.rolling_radius_d, beta),
            half_thickness=PI / 4 - nominal.thinning,
        )
        mods = tooth_mods(nominal, unit=np.cos(beta))
        section = GearSection(domain=domain, primary_side=side, mods=mods)
        law = (
            pitch.gen_paramap()
            + helical_paramap(nominal.trace_angle, pitch, nominal.herringbone)
            # the pressure angle is 0 on the pitch circle
            + crowning_paramap(nominal.crowning, 0.0, pitch)
        )
        super().__init__(nominal, pitch, section, law, scale, placement)

    def mesh_to(
        self,
        other: Gear,
        direction: np.ndarray = RIGHT,
        bias: float = 0.0,
        axial_offset: float = 0.0,
    ) -> None:
        """Move this gear into mesh with another cycloid gear, which stays in place.

        A shortcut for a `CylindricalMesh`. The center distance is fixed, so the
        backlash comes from the thinning of the gears only.

        Parameters
        ----------
        other : Gear
            The cycloid gear to mesh with.
        direction : np.ndarray
            Shape (3,). From the center of the other gear to this one, world
            coordinates.
        bias : float
            Where this gear is turned within the backlash, -1 to 1. With 1 the primary
            flanks of both gears touch, with -1 the secondary ones.
        axial_offset : float
            Height of the reference section of this gear above that of the other, in mm.
        """
        mesh = CylindricalMesh(other, self)
        self.placement = mesh.mating_placement(direction, bias, axial_offset)


class CycloidGear(CylindricalCycloidGear):
    """External cycloid gear with straight, helical or herringbone teeth.

    The parameters are kept in ``nominal``. Lengths are coefficients of the normal
    module, except the width.

    The rolling circles have to match those of the mate, a `CycloidGearPair` takes care
    of that.

    Parameters
    ----------
    number_of_teeth : int
        Whole number, at least 1.
    module : float
        Size of the teeth in mm. With a helix angle it is the normal module, measured
        perpendicular to the teeth. Mating gears need the same one. Module coefficients
        are multiplied by it.
    width : float
        Face width in mm, not a module coefficient.
    rolling_radius_a : float
        Radius of the rolling circle that draws the addendum, module coefficient. It is
        the dedendum circle of the mate.
    rolling_radius_d : float
        Radius of the rolling circle that draws the dedendum, module coefficient. It is
        the addendum circle of the mate. number_of_teeth / 4 (half the pitch radius)
        gives straight radial roots on a spur gear.
    helix_angle : float
        Helix angle at the pitch circle, radians. The sign is the hand: mating external
        gears have opposite signs, a ring has the sign of its pinion. 0 is a spur gear.
    herringbone : bool
        True: the helix turns back at the middle of the width.
    addendum_coefficient : float
        Tooth height above the pitch circle, before any profile shift. Module
        coefficient.
    dedendum_coefficient : float
        Tooth depth below the pitch circle, before any profile shift. Module
        coefficient.
    thinning : float
        Arc length on the pitch circle taken off each side of the teeth, for backlash.
        Module coefficient: the half thickness is pi / 4 - thinning. On helical teeth
        the number is the same in the normal section (normal module) and in the
        transverse section (transverse module). Negative makes the teeth thicker. The
        sides cross lower on thinner teeth, so pointed teeth get shorter too.
    root_fillet : float
        Fillet radius at the root corners, 0 leaves them sharp. Module coefficient.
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
    anchor : float
        Where the reference section is along the width, 0 to 1. 0 is the bottom face,
        0.5 the middle, 1 the top face. Values outside of 0 to 1 put it next to the
        gear. The reference section lies in the XY plane of the gear, with a tooth
        centered on the X axis. It is meant to be the one to mesh with.
    placement : Placement or None
        Position (mm) and orientation (radians) of the gear. None: at the origin, with
        its axis along Z.

    Examples
    --------
    >>> gear = CycloidGear(20, module=2, width=10, rolling_radius_d=5)
    >>> mate = CycloidGear(30, module=2, width=10, rolling_radius_a=5)
    >>> mate.mesh_to(gear)
    >>> round(float(mate.placement.x), 6)
    50.0
    >>> part = gear.build_part()  # doctest: +SKIP
    """

    def __init__(
        self,
        number_of_teeth: int,
        *,
        module: float = 1.0,
        width: float = 1.0,
        rolling_radius_a: float = 2.0,
        rolling_radius_d: float = 2.0,
        helix_angle: float = 0.0,
        herringbone: bool = False,
        addendum_coefficient: float = 1.0,
        dedendum_coefficient: float = 1.2,
        thinning: float = 0.0,
        root_fillet: float = 0.0,
        tip_fillet: float = 0.0,
        tip_chamfer: float = 0.0,
        tip_reduction: float = 0.1,
        crowning: float = 0.0,
        anchor: float = 0.0,
        placement: Placement | None = None,
    ):
        nominal = CycloidNominal(
            number_of_teeth=number_of_teeth,
            module=module,
            width=width,
            rolling_radius_a=rolling_radius_a,
            rolling_radius_d=rolling_radius_d,
            helix_angle=helix_angle,
            herringbone=herringbone,
            addendum_coefficient=addendum_coefficient,
            dedendum_coefficient=dedendum_coefficient,
            thinning=thinning,
            root_fillet=root_fillet,
            tip_fillet=tip_fillet,
            tip_chamfer=tip_chamfer,
            tip_reduction=tip_reduction,
            crowning=crowning,
            anchor=anchor,
        )
        super().__init__(nominal, placement)


class CycloidRingGear(CylindricalCycloidGear):
    """Cycloid ring gear (internal teeth), straight, helical or herringbone.

    The parameters are kept in ``nominal``. Lengths are coefficients of the normal
    module, except the width.

    The rolling circles have to match those of the pinion, a `CycloidRingPair` takes
    care of that.

    Parameters
    ----------
    number_of_teeth : int
        Whole number, at least 1.
    module : float
        Size of the teeth in mm. With a helix angle it is the normal module, measured
        perpendicular to the teeth. Mating gears need the same one. Module coefficients
        are multiplied by it.
    width : float
        Face width in mm, not a module coefficient.
    rolling_radius_a : float
        Radius of the rolling circle that draws the addendum, module coefficient. It
        rolls inside the pitch circle, and draws the dedendum of the pinion.
    rolling_radius_d : float
        Radius of the rolling circle that draws the dedendum, module coefficient. It
        rolls on the outside of the pitch circle, and draws the addendum of the pinion.
    helix_angle : float
        Helix angle at the pitch circle, radians. The sign is the hand: the mating
        pinion has the same. 0 is a spur gear.
    herringbone : bool
        True: the helix turns back at the middle of the width.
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
    >>> pinion = CycloidGear(12, module=2, width=10, rolling_radius_d=3)
    >>> ring = CycloidRingGear(40, module=2, width=10, rolling_radius_a=3)
    >>> pinion.mesh_to(ring)
    >>> round(float(pinion.placement.x), 6)
    28.0
    >>> part = ring.build_part()  # doctest: +SKIP
    """

    def __init__(
        self,
        number_of_teeth: int,
        *,
        module: float = 1.0,
        width: float = 1.0,
        rolling_radius_a: float = 2.0,
        rolling_radius_d: float = 2.0,
        helix_angle: float = 0.0,
        herringbone: bool = False,
        addendum_coefficient: float = 1.0,
        dedendum_coefficient: float = 1.2,
        rim_thickness: float = 1.0,
        thinning: float = 0.0,
        root_fillet: float = 0.0,
        tip_fillet: float = 0.0,
        tip_chamfer: float = 0.0,
        tip_reduction: float = 0.1,
        crowning: float = 0.0,
        anchor: float = 0.0,
        placement: Placement | None = None,
    ):
        nominal = CycloidRingNominal(
            number_of_teeth=number_of_teeth,
            module=module,
            width=width,
            rolling_radius_a=rolling_radius_a,
            rolling_radius_d=rolling_radius_d,
            helix_angle=helix_angle,
            herringbone=herringbone,
            addendum_coefficient=addendum_coefficient,
            dedendum_coefficient=dedendum_coefficient,
            rim_thickness=rim_thickness,
            thinning=thinning,
            root_fillet=root_fillet,
            tip_fillet=tip_fillet,
            tip_chamfer=tip_chamfer,
            tip_reduction=tip_reduction,
            crowning=crowning,
            anchor=anchor,
        )
        super().__init__(nominal, placement)
