"""SpurRack and HelicalRack: straight racks, the mates of SpurGear and HelicalGear."""

from dataclasses import dataclass

import numpy as np

import py_gearworks.curves as crv
from py_gearworks.defs import PI, RIGHT
from py_gearworks.engine.domain import (
    Bend,
    Closure,
    GearDomain,
    HLimits,
    Placement,
    ToothRange,
)
from py_gearworks.engine.gear import Gear, GearCircles
from py_gearworks.mesh import RackMesh
from py_gearworks.presets.cylindrical import CylindricalGear, CylindricalNominal


@dataclass(frozen=True)
class RackNominal(CylindricalNominal):
    """Nominal parameters of a SpurRack or HelicalRack, see also CylindricalNominal.

    The same parameters as those of the gears, in the normal system, with these
    differences:

    - helix_angle is the slant of the teeth. As in a pair of external gears, a rack and
      its mating gear have opposite signs.
    - root_fillet can't be None: a rack has no generated root. The default is sharp.
    - profile_shift has to be 0. On a rack it is the same as moving it along X.
    """

    root_fillet: float = 0.0
    """Fillet radius at the root corners, 0 leaves them sharp.

    Module coefficient. Can't be None: the generated root is not supported here.
    """
    rim_thickness: float = 1.0
    """Material below the dedendum, down to the back of the rack.

    Module coefficient, larger than end_chamfer.
    """
    end_length: float = 0.0
    """Toothless length at both ends of the rack at root level, in tooth pitches."""

    def __post_init__(self):
        super().__post_init__()
        if self.root_fillet is None:
            raise ValueError("A rack has no generated root, root_fillet can't be None.")
        if self.profile_shift:
            raise ValueError(
                "A profile shift on a rack is the same as moving it, use the placement."
            )
        if self.rim_thickness <= self.end_chamfer:
            raise ValueError(
                f"rim_thickness has to be positive and larger than end_chamfer: "
                f"{self.rim_thickness}, {self.end_chamfer}."
            )
        if self.end_length < 0:
            raise ValueError(f"end_length can't be negative: {self.end_length}.")

    @property
    def domain(self) -> GearDomain:
        """Domain of the transverse section.

        A tooth is centered on the origin. With an even count, the extra tooth goes to
        +Y.
        """
        n = self.number_of_teeth
        unit = np.cos(self.helix_angle)
        h_d = -self.dedendum_coefficient * unit
        return GearDomain(
            range=ToothRange(0.5 - (n // 2 + n % 2), n),
            bend=Bend(0.0),
            gamma=0.0,
            h_limits=HLimits(
                h_a=self.addendum_coefficient * unit,
                h_d=h_d,
                h_o=h_d - self.rim_thickness * unit,
            ),
            closure=Closure(self.end_length, self.end_length),
        )


class InvoluteRack(CylindricalGear):
    """Shared by the racks: a CylindricalGear that meshes as a rack."""

    def circles(  # type: ignore[override]
        self, w: float | None = None
    ) -> GearCircles[crv.LineCurve]:
        """Tip, pitch, root and outside lines at w, world coordinates. `base` is None.

        Parameters
        ----------
        w : float or None
            Position along the width, 0 at the bottom, 1 at the top. None:
            `reference_w`, the anchor.
        """
        return super().circles(w)  # type: ignore[return-value]

    def mesh_to(
        self,
        other: Gear,
        direction: np.ndarray = RIGHT,
        backlash: float | None = None,
        bias: float = 0.0,
        axial_offset: float = 0.0,
        teeth: int = 0,
    ) -> None:
        """Move this rack into mesh with a gear, which stays in place.

        A shortcut for a `RackMesh`, see there for what the gear and rack need, and
        for moving the gear instead.

        Parameters
        ----------
        other : Gear
            The gear to mesh with, not a rack or a ring.
        direction : np.ndarray
            Shape (3,). From the gear to this rack, world coordinates.
        backlash : float or None
            Module coefficient of the circumferential backlash, the same as the
            `backlash` of the pairs: the arc that the rack can move on its pitch line
            while the gear is held still, divided by the module. 0.1 at module 2 is a
            play of 0.2 mm (on helical teeth in the normal section, like the module).
            The distance is set to reach it, the teeth don't change.
            None: what the thinning gives.

            For another definition, e.g. in mm or radians, use the `backlash` of a
            `RackMesh`.
        bias : float
            Where this rack is moved within the backlash, -1 to 1. With 1 the primary
            flanks of both touch, with -1 the secondary ones.
        axial_offset : float
            Height of the reference section of this rack above that of the gear, in mm.
        teeth : int
            Moves the rack by this many teeth in its +Y direction.
        """
        mesh = RackMesh(other, self)
        if backlash is not None:
            mesh.backlash.coefficient = backlash
        self.placement = mesh.mating_rack_placement(
            direction, bias, axial_offset, teeth
        )


class SpurRack(InvoluteRack):
    """Rack with straight teeth, the mate of a SpurGear.

    The parameters are kept in ``nominal``. Lengths are module coefficients, except the
    width.

    The pitch line is the Y axis and the teeth point to +X, with a tooth centered on
    the X axis.

    Parameters
    ----------
    number_of_teeth : int
        Length of the rack in teeth. Whole number, at least 1.
    module : float
        Size of the teeth in mm: tooth pitch / pi. The mating gear needs the same one.
        Module coefficients are multiplied by it.
    width : float
        Face width in mm, not a module coefficient.
    pressure_angle : float
        Pressure angle, radians. Mating gears need the same one.
    addendum_coefficient : float
        Tooth height above the pitch line. Module coefficient.
    dedendum_coefficient : float
        Tooth depth below the pitch line. Module coefficient.
    rim_thickness : float
        Material below the dedendum, down to the back of the rack. Module coefficient,
        larger than end_chamfer.
    end_length : float
        Toothless length at both ends of the rack at root level, in tooth pitches. One
        pitch is pi * module.
    thinning : float
        Length on the pitch line taken off each side of the teeth, for backlash. Module
        coefficient: the half thickness is pi / 4 - thinning. Negative makes the teeth
        thicker. The sides cross lower on thinner teeth, so pointed teeth get shorter
        too.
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
        rack. The reference section lies in the XY plane of the rack, with a tooth
        centered on the X axis. It is meant to be the one to mesh with.
    placement : Placement or None
        Position (mm) and orientation (radians) of the rack. None: the pitch line is the
        Y axis and the teeth point to +X.

    Examples
    --------
    >>> rack = SpurRack(10, module=2, width=10, root_fillet=0.3)
    >>> part = rack.build_part()  # doctest: +SKIP
    """

    def __init__(
        self,
        number_of_teeth: int,
        *,
        module: float = 1.0,
        width: float = 1.0,
        pressure_angle: float = 20 * PI / 180,
        addendum_coefficient: float = 1.0,
        dedendum_coefficient: float = 1.2,
        rim_thickness: float = 1.0,
        end_length: float = 0.0,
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
        nominal = RackNominal(
            number_of_teeth=number_of_teeth,
            module=module,
            width=width,
            pressure_angle=pressure_angle,
            addendum_coefficient=addendum_coefficient,
            dedendum_coefficient=dedendum_coefficient,
            rim_thickness=rim_thickness,
            end_length=end_length,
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


class HelicalRack(InvoluteRack):
    """Rack with slanted or herringbone teeth, the mate of a HelicalGear.

    The parameters are kept in ``nominal``. Lengths are coefficients of the normal
    module, except the width. The mating gear has the opposite helix angle and the same
    module.

    Placed like a SpurRack: a tooth is centered on the X axis at the anchor. The ends of
    the rack are slanted with the teeth.

    Parameters
    ----------
    number_of_teeth : int
        Length of the rack in teeth. Whole number, at least 1.
    module : float
        Size of the teeth in mm. The normal module, measured perpendicular to the teeth.
        The mating gear needs the same one. Module coefficients are multiplied by it.
    width : float
        Face width in mm, not a module coefficient.
    helix_angle : float
        Slant of the teeth, radians. The mating gear has the opposite sign.
    herringbone : bool
        True: the helix turns back at the middle of the width.
    pressure_angle : float
        Pressure angle in the normal section, radians. Mating gears need the same one.
    addendum_coefficient : float
        Tooth height above the pitch line. Module coefficient.
    dedendum_coefficient : float
        Tooth depth below the pitch line. Module coefficient.
    rim_thickness : float
        Material below the dedendum, down to the back of the rack. Module coefficient,
        larger than end_chamfer.
    end_length : float
        Toothless length at both ends of the rack at root level, in tooth pitches. One
        pitch is pi * module, with the transverse module.
    thinning : float
        Length on the pitch line taken off each side of the teeth, for backlash. Module
        coefficient: the half thickness is pi / 4 - thinning. On helical teeth the
        number is the same in the normal section (normal module) and in the transverse
        section (transverse module). Negative makes the teeth thicker. The sides cross
        lower on thinner teeth, so pointed teeth get shorter too.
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
        rack. The reference section lies in the XY plane of the rack, with a tooth
        centered on the X axis. It is meant to be the one to mesh with.
    placement : Placement or None
        Position (mm) and orientation (radians) of the rack. None: the pitch line is the
        Y axis and the teeth point to +X.

    Examples
    --------
    >>> from py_gearworks.presets import HelicalGear
    >>> rack = HelicalRack(10, module=2, width=10, helix_angle=np.radians(-30))
    >>> gear = HelicalGear(20, module=2, width=10, helix_angle=np.radians(30))
    >>> bool(rack.scale == gear.scale)
    True
    >>> part = rack.build_part()  # doctest: +SKIP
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
        addendum_coefficient: float = 1.0,
        dedendum_coefficient: float = 1.2,
        rim_thickness: float = 1.0,
        end_length: float = 0.0,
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
        nominal = RackNominal(
            number_of_teeth=number_of_teeth,
            module=module,
            width=width,
            helix_angle=helix_angle,
            herringbone=herringbone,
            pressure_angle=pressure_angle,
            addendum_coefficient=addendum_coefficient,
            dedendum_coefficient=dedendum_coefficient,
            rim_thickness=rim_thickness,
            end_length=end_length,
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
