"""SpurGear and HelicalGear: external cylindrical involute gears."""

from dataclasses import dataclass

import numpy as np

import py_gearworks.gearmath.basic_gearmath as bgm
from py_gearworks.defs import PI, RIGHT
from py_gearworks.engine.domain import GearDomain, Placement
from py_gearworks.engine.flanks import InvoluteToothSide, InvoluteUndercutToothSide
from py_gearworks.engine.gear import Gear
from py_gearworks.output.spline import WidthSampling
from py_gearworks.pairs import CylindricalPair
from py_gearworks.paramaps import (
    PitchSurface,
    crowning_paramap,
    end_chamfer_paramap,
    helical_paramap,
    profile_shift_paramap,
)
from py_gearworks.presets.common import (
    PresetGear,
    ToothNominal,
    gear_domain,
    tooth_section,
)


@dataclass(frozen=True)
class CylindricalNominal(ToothNominal):
    """Nominal parameters of a SpurGear or HelicalGear, see also ToothNominal.

    Everything is in the normal system: module, pressure angle and all coefficients.

    Attributes
    ----------
    helix_angle : float
        Helix angle at the pitch circle, radians. The sign is the hand: mating
        external gears have opposite signs. 0 is a spur gear.
    herringbone : bool
        The helix turns back at the middle of the width.
    end_chamfer : float
        Chamfer around the teeth at both end faces, 0 for none.
    anchor : float
        Where the reference section is along the width: 0 is the bottom face, 0.5 the
        middle, 1 the top face. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with.
    """

    helix_angle: float = 0.0
    herringbone: bool = False
    end_chamfer: float = 0.0
    anchor: float = 0.0

    def __post_init__(self):
        super().__post_init__()
        if not abs(self.helix_angle) < PI / 2:
            raise ValueError(
                f"helix_angle has to be within +-90 deg (in radians): "
                f"{self.helix_angle}."
            )
        if not 0 <= self.anchor <= 1:
            raise ValueError(f"anchor has to be between 0 and 1: {self.anchor}.")

    @property
    def varies_profile(self) -> bool:
        """True if the profile shape changes along the width."""
        return bool(self.crowning or self.end_chamfer)

    @property
    def transverse_module(self) -> float:
        """Module of the section perpendicular to the axis."""
        return bgm.transverse_module(self.module, self.helix_angle)

    @property
    def domain(self) -> GearDomain:
        """Domain of the transverse section, before the profile shift."""
        return gear_domain(self, unit=np.cos(self.helix_angle))


class CylindricalGear(PresetGear):
    """Translates a CylindricalNominal into the parts of a Gear.

    Shared by the cylindrical gears and the racks, which differ in the domain of their
    nominal parameters.
    """

    def __init__(self, nominal: CylindricalNominal, placement: Placement | None):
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
            + helical_paramap(beta, pitch, nominal.herringbone)
            + profile_shift_paramap(shift_t, alpha_t, undercut)
            # normal values on purpose: crowning / cos(alpha_n) is an arc length on
            # the pitch circle, whose coefficient is the same in the transverse section
            + crowning_paramap(nominal.crowning, nominal.pressure_angle, pitch)
            + end_chamfer_paramap(chamfer_t, alpha_t, pitch, undercut)
        )
        super().__init__(nominal, pitch, section, law, scale, placement)

    def width_sampling(self, surface_options=None) -> WidthSampling:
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

        A shortcut for a `CylindricalPair`, see there for what the gears need. Make the
        pair yourself to set the backlash in another way, or to read it.

        Parameters
        ----------
        other : Gear
            Not a rack: use the `mesh_to` of the rack, or `RackPinion.place_pinion`.
        direction : np.ndarray
            Shape (3,). From the other gear to this one, world coordinates.
        backlash : float or None
            Distance between the inactive flanks along the line of action, a real length
            (not a module coefficient). None: what the thinning of the gears gives.
        bias : float
            Where this gear is turned within the backlash, -1 to 1.
        axial_offset : float
            Height of the reference section of this gear above that of the other.
        """
        pair = CylindricalPair(other, self)
        if backlash is not None:
            pair.backlash.line_of_action = backlash
        pair.place(direction, bias, axial_offset)


class SpurGear(CylindricalGear):
    """External involute gear with straight teeth.

    The parameters are described in ToothNominal and CylindricalNominal, they are kept
    in ``nominal``. Lengths are module coefficients, except the width.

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
        module: float = 1.0,
        width: float = 1.0,
        *,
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

    The parameters are described in ToothNominal and CylindricalNominal, they are kept
    in ``nominal``. Lengths are coefficients of the normal module, except the width.
    ``scale`` is the transverse module, module / cos(helix_angle).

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
        module: float = 1.0,
        width: float = 1.0,
        *,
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
