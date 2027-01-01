"""SpurGear and HelicalGear: external cylindrical involute gears."""

import warnings
from dataclasses import dataclass, replace

import numpy as np

import py_gearworks.gearmath.basic_gearmath as bgm
from py_gearworks.defs import PI, RIGHT
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.flanks import InvoluteToothSide, InvoluteUndercutToothSide
from py_gearworks.engine.gear import Gear
from py_gearworks.fit_defs import SurfaceFitOptions
from py_gearworks.mesh import CylindricalMesh
from py_gearworks.output.spline import WidthSampling
from py_gearworks.paramaps import (
    PitchSurface,
    crowning_paramap,
    end_chamfer_paramap,
    helical_paramap,
    profile_shift_paramap,
)
from py_gearworks.presets.common import (
    HelixNominal,
    InvoluteNominal,
    PresetGear,
    tooth_section,
)


@dataclass(frozen=True)
class CylindricalNominal(InvoluteNominal, HelixNominal):
    """Nominal parameters of a SpurGear or HelicalGear.

    Everything is in the normal system: module, pressure angle and all coefficients.

    See Also
    --------
    ToothNominal, InvoluteNominal, HelixNominal : The other attributes.
    """

    end_chamfer: float = 0.0
    """Chamfer around the teeth at both end faces, 0 for none.

    Leg length, module coefficient.
    """

    @property
    def varies_profile(self) -> bool:
        """True if the profile shape changes along the width."""
        return bool(self.crowning or self.end_chamfer)


def limit_cutter_depth(nominal: CylindricalNominal) -> CylindricalNominal:
    """Limit the dedendum of a generated root to what a rack cutter can reach.

    The teeth of a cutter get narrower towards their tips. Where they come to a point,
    the cutter ends, and so does the root it generates. The engine doesn't check this:
    the dedendum of the domain and the cutter tip are separate parameters there.

    Returns
    -------
    CylindricalNominal
        The same one if the dedendum is within the limit or the root isn't generated,
        otherwise a limited copy, with a warning.
    """
    if not nominal.generated_root:
        return nominal
    # The cutter tooth fills the gap of the gear, so it is thicker if the teeth are
    # thinned. A profile shift moves the cutter without changing its depth.
    limit = bgm.pointed_rack_height(PI / 4 + nominal.thinning, nominal.pressure_angle)
    if nominal.dedendum_coefficient <= limit:
        return nominal
    warnings.warn(
        f"dedendum_coefficient {nominal.dedendum_coefficient:.4g} is deeper than a "
        f"rack cutter can reach, its teeth come to a point at {limit:.4g} modules. The "
        "dedendum is limited to that.",
        stacklevel=4,
    )
    return replace(nominal, dedendum_coefficient=float(limit))


class CylindricalGear(PresetGear):
    """Translates a CylindricalNominal into the parts of a Gear.

    Shared by the cylindrical gears, ring gears and racks, which differ in the domain of
    their nominal parameters.

    The dedendum of a generated root is limited to the depth where the teeth of the rack
    cutter come to a point, with a warning. ``nominal`` has the limited value.
    """

    def __init__(self, nominal: CylindricalNominal, placement: Placement | None):
        nominal = limit_cutter_depth(nominal)
        beta = nominal.helix_angle
        scale = nominal.transverse_module
        alpha_t = bgm.transverse_pressure_angle(nominal.pressure_angle, beta)
        shift_t = bgm.transverse_coefficient(nominal.profile_shift, beta)
        chamfer_t = bgm.transverse_coefficient(nominal.end_chamfer, beta)

        domain = nominal.domain
        pitch = PitchSurface.cylinder(
            domain.bend.kappa, nominal.width / scale, nominal.anchor
        )
        section = tooth_section(
            nominal,
            domain,
            InvoluteToothSide,
            InvoluteUndercutToothSide,
            alpha=alpha_t,
            unit=np.cos(beta),
        )
        undercut = nominal.generated_root
        law = (
            pitch.gen_paramap()
            + helical_paramap(nominal.trace_angle, pitch, nominal.herringbone)
            + profile_shift_paramap(shift_t, alpha_t, undercut)
            # normal values on purpose: crowning / cos(alpha_n) is an arc length on
            # the pitch circle, whose coefficient is the same in the transverse section
            + crowning_paramap(nominal.crowning, nominal.pressure_angle, pitch)
            + end_chamfer_paramap(chamfer_t, alpha_t, pitch, undercut)
        )
        super().__init__(nominal, pitch, section, law, scale, placement)

    def width_sampling(
        self, surface_options: SurfaceFitOptions | None = None
    ) -> WidthSampling:
        """Stations and control rows along the width, see PresetGear.

        End chamfers are ruled surfaces (2 rows): with more rows they sometimes don't
        sew. That ignores the helix within the chamfer.
        """
        sampling = super().width_sampling(surface_options)
        if self.nominal.end_chamfer:
            w_chamfer = self.nominal.end_chamfer * self.nominal.module
            w_chamfer /= self.nominal.width
            rows = [
                2 if (w0 + w1) / 2 < w_chamfer or (w0 + w1) / 2 > 1 - w_chamfer else n
                for (w0, w1), n in zip(
                    sampling.segments(), sampling.n_points_vert, strict=True
                )
            ]
            sampling = WidthSampling(sampling.stations, tuple(rows))
        return sampling

    def mesh_to(
        self,
        other: Gear,
        direction: np.ndarray = RIGHT,
        backlash: float | None = None,
        bias: float = 0.0,
        axial_offset: float = 0.0,
    ) -> None:
        """Move this gear into mesh with another gear, which stays in place.

        A shortcut for a `CylindricalMesh`, see there for what the gears need. To design
        two gears together, use one of the pairs, e.g. a `SpurGearPair`.

        Parameters
        ----------
        other : Gear
            The gear to mesh with. Not a rack: use the `mesh_to` of the rack, or a
            `SpurRackPair`.
        direction : np.ndarray
            Shape (3,). From the center of the other gear to this one, world
            coordinates.
        backlash : float or None
            Module coefficient of the circumferential backlash, the same as the
            `backlash` of the pairs: the arc that one gear can move on its operating
            pitch circle while the other is held still, divided by the module. 0.1 at
            module 2 is a play of 0.2 mm (on helical gears in the normal section, like
            the module). The distance is set to reach it, the teeth don't change.
            None: what the thinning of the gears gives.

            For another definition, e.g. in mm or radians, use the `backlash` of a
            `CylindricalMesh`.
        bias : float
            Where this gear is turned within the backlash, -1 to 1. With 1 the primary
            flanks of both gears touch, with -1 the secondary ones.
        axial_offset : float
            Height of the reference section of this gear above that of the other, in mm.
        """
        mesh = CylindricalMesh(other, self)
        if backlash is not None:
            mesh.backlash.coefficient = backlash
        self.placement = mesh.mating_placement(direction, bias, axial_offset)


class SpurGear(CylindricalGear):
    """External involute gear with straight teeth.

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
        Profile shift x, module coefficient. Positive moves the teeth outwards and makes
        them thicker, which also reduces undercut.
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
    end_chamfer : float
        Leg length of the chamfer around the teeth at both end faces, 0 for none. Module
        coefficient.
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
    >>> gear = SpurGear(20, module=2, width=10, profile_shift=0.2, tip_fillet=0.1)
    >>> float(gear.section_at(0).domain.h_limits.h_a)
    1.2
    >>> part = gear.build_part()  # doctest: +SKIP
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
        thinning: float = 0.0,
        root_fillet: float | None = None,
        tip_fillet: float = 0.0,
        tip_chamfer: float = 0.0,
        tip_reduction: float = 0.1,
        crowning: float = 0.0,
        end_chamfer: float = 0.0,
        anchor: float = 0.0,
        placement: Placement | None = None,
    ):
        nominal = CylindricalNominal(
            number_of_teeth=number_of_teeth,
            module=module,
            width=width,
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
            end_chamfer=end_chamfer,
            anchor=anchor,
        )
        super().__init__(nominal, placement)


class HelicalGear(CylindricalGear):
    """External involute gear with helical or herringbone teeth.

    The parameters are kept in ``nominal``. Lengths are coefficients of the normal
    module, except the width. ``scale`` is the transverse module, module /
    cos(helix_angle).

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
        Helix angle at the pitch circle, radians. The sign is the hand: mating external
        gears have opposite signs, a ring has the sign of its pinion. 0 is a spur gear.
    herringbone : bool
        True: the helix turns back at the middle of the width.
    pressure_angle : float
        Pressure angle in the normal section, radians. Mating gears need the same one.
    profile_shift : float
        Profile shift x, module coefficient. Positive moves the teeth outwards and makes
        them thicker, which also reduces undercut.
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
    end_chamfer : float
        Leg length of the chamfer around the teeth at both end faces, 0 for none. Module
        coefficient.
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
    >>> gear = HelicalGear(20, module=2, width=10, helix_angle=np.radians(30))
    >>> round(float(gear.scale), 4)
    2.3094
    >>> part = gear.build_part()  # doctest: +SKIP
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
        thinning: float = 0.0,
        root_fillet: float | None = None,
        tip_fillet: float = 0.0,
        tip_chamfer: float = 0.0,
        tip_reduction: float = 0.1,
        crowning: float = 0.0,
        end_chamfer: float = 0.0,
        anchor: float = 0.0,
        placement: Placement | None = None,
    ):
        nominal = CylindricalNominal(
            number_of_teeth=number_of_teeth,
            module=module,
            width=width,
            helix_angle=helix_angle,
            herringbone=herringbone,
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
            end_chamfer=end_chamfer,
            anchor=anchor,
        )
        super().__init__(nominal, placement)
