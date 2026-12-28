"""Shared parts of the presets: tooth parameters, base section, building."""

from dataclasses import dataclass

import numpy as np

import py_gearworks.gearmath.basic_gearmath as bgm
from py_gearworks.defs import PI
from py_gearworks.engine.domain import (
    Bend,
    GearDomain,
    HLimits,
    Placement,
    ToothRange,
    default_h_o,
)
from py_gearworks.engine.gear import Gear, WidthLaw
from py_gearworks.engine.profile import ProfileMods, ProfileSlot, ToothSideGen
from py_gearworks.engine.profile_mods import Chamfer, Fillet, TipReduction
from py_gearworks.engine.section import GearSection
from py_gearworks.fit_defs import CurveFitOptions
from py_gearworks.output.spline import WidthSampling, placement_sampling
from py_gearworks.paramaps import PitchSurface

CROWNING_EXTRA_ROWS = 1
"""Control rows added for crowning, on top of what the placement needs.
Straight teeth get 3 this way: 2 are a ruled surface, which loses the crowning."""

VARYING_PROFILE_FIT = CurveFitOptions(xtol=1e-9, ftol=1e-9, gtol=1e-9, max_nfev=300)
"""Profile curve fit for a profile that changes along the width. With the default
tolerances the slices stop at slightly different weights, which breaks the loft."""


@dataclass(frozen=True)
class ToothNominal:
    """Nominal parameters that all presets share, for any tooth form.

    Lengths are module coefficients, except the width.

    Attributes
    ----------
    number_of_teeth : int
    module : float
    width : float
        Face width, a literal length (not a module coefficient).
    addendum_coefficient, dedendum_coefficient : float
        Tooth depths above and below the pitch circle, before any profile shift.
    thinning : float
        Arc length on the pitch circle taken off each side of the teeth, for
        backlash: the half thickness is pi / 4 - thinning. Negative makes the teeth
        thicker.
    tip_fillet : float
        Fillet radius at the tip corners, 0 for none.
    tip_chamfer : float
        Chamfer length at the tip corners, 0 for none. Not together with tip_fillet.
    tip_reduction : float
        Lowers the tip of pointed teeth this much below where the sides cross.
    crowning : float
        Lead crowning: how much each flank recedes at both ends of the width, along
        its normal.
    """

    number_of_teeth: int
    module: float = 1.0
    width: float = 1.0
    addendum_coefficient: float = 1.0
    dedendum_coefficient: float = 1.2
    thinning: float = 0.0
    tip_fillet: float = 0.0
    tip_chamfer: float = 0.0
    tip_reduction: float = 0.1
    crowning: float = 0.0

    def __post_init__(self):
        if int(self.number_of_teeth) != self.number_of_teeth:
            raise NotImplementedError(
                f"Only whole tooth counts are supported, got {self.number_of_teeth}."
            )
        if self.number_of_teeth < 1:
            raise ValueError(f"number_of_teeth has to be >= 1: {self.number_of_teeth}.")
        if self.module <= 0 or self.width <= 0:
            raise ValueError(
                f"module and width have to be positive: {self.module}, {self.width}."
            )
        for name in ("tip_fillet", "tip_chamfer", "tip_reduction"):
            _check_not_negative(self, name)
        if self.tip_fillet and self.tip_chamfer:
            raise ValueError(
                "The tip can have a tip_fillet or a tip_chamfer, not both."
            )
        if self.thinning >= PI / 4:
            raise ValueError(
                f"thinning of {self.thinning} leaves nothing of the tooth, it has to "
                "be below pi / 4 on each side."
            )

    @property
    def varies_profile(self) -> bool:
        """True if the profile shape changes along the width."""
        return bool(self.crowning)


@dataclass(frozen=True)
class InvoluteNominal(ToothNominal):
    """Nominal parameters of teeth with a pressure angle: involute and octoid.

    Attributes
    ----------
    pressure_angle : float
        Radians.
    profile_shift : float
        Profile shift coefficient x.
    root_fillet : float or None
        None: the root a rack cutter generates, with undercut on small gears.
        A radius: a plain flank down to the root with a fillet, 0 leaves the corner
        sharp. No undercut then, small gears may interfere with their mate.

    See Also
    --------
    ToothNominal : The other attributes.
    """

    pressure_angle: float = 20 * PI / 180
    profile_shift: float = 0.0
    root_fillet: float | None = None

    def __post_init__(self):
        super().__post_init__()
        if not 0 < self.pressure_angle < PI / 2:
            raise ValueError(
                f"pressure_angle has to be between 0 and 90 deg (in radians): "
                f"{self.pressure_angle}."
            )
        _check_not_negative(self, "root_fillet")

    @property
    def generated_root(self) -> bool:
        """True if the tooth sides are undercut generators."""
        return self.root_fillet is None


@dataclass(frozen=True)
class HelixNominal(ToothNominal):
    """Nominal parameters of teeth on a cylinder, for any tooth form.

    Attributes
    ----------
    helix_angle : float
        Helix angle at the pitch circle, radians. The sign is the hand: mating
        external gears have opposite signs, a ring has the sign of its pinion. 0 is a
        spur gear.
    herringbone : bool
        The helix turns back at the middle of the width.
    anchor : float
        Where the reference section is along the width: 0 is the bottom face, 0.5 the
        middle, 1 the top face. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with.

    See Also
    --------
    ToothNominal : The other attributes.
    """

    helix_angle: float = 0.0
    herringbone: bool = False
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
    def transverse_module(self) -> float:
        """Module of the section perpendicular to the axis."""
        return bgm.transverse_module(self.module, self.helix_angle)

    @property
    def trace_angle(self) -> float:
        """Slant of the teeth towards +p, along the width. Opposite on mating gears."""
        return self.helix_angle

    @property
    def domain(self) -> GearDomain:
        """Domain of the transverse section, before the profile shift."""
        return gear_domain(self, unit=np.cos(self.helix_angle))


@dataclass(frozen=True)
class RingNominal(HelixNominal):
    """Nominal parameters of ring gears (internal teeth), for any tooth form.

    The other parameters mean the same as on an external gear, seen from the teeth of
    the ring: the addendum points inwards, to the tips of the ring, the dedendum
    outwards. The reference section has a tooth centered on the X axis, on the -X side:
    it points to +X.

    Attributes
    ----------
    rim_thickness : float
        Material outside of the dedendum, module coefficient.

    See Also
    --------
    ToothNominal, HelixNominal : The other attributes.
    """

    rim_thickness: float = 1.0

    def __post_init__(self):
        super().__post_init__()
        end_chamfer = getattr(self, "end_chamfer", 0.0)
        if self.rim_thickness <= end_chamfer:
            raise ValueError(
                "rim_thickness has to be positive and larger than end_chamfer: "
                f"{self.rim_thickness}, {end_chamfer}."
            )
        tip_radius = self.number_of_teeth / 2 / np.cos(self.helix_angle)
        tip_radius -= self.addendum_coefficient + getattr(self, "profile_shift", 0.0)
        if tip_radius <= 0:
            raise ValueError(
                f"The teeth of a ring with {self.number_of_teeth} teeth would reach "
                "its center. Use more teeth or a smaller addendum."
            )

    @property
    def trace_angle(self) -> float:
        """Slant of the teeth towards +p, which is clockwise on a ring."""
        return -self.helix_angle

    @property
    def domain(self) -> GearDomain:
        """Domain of the transverse section, before the profile shift."""
        z = self.number_of_teeth
        unit = np.cos(self.helix_angle)
        h_d = -self.dedendum_coefficient * unit
        # the shift moves the dedendum later, h_o has to stay below it
        shift = min(getattr(self, "profile_shift", 0.0), 0.0)
        return GearDomain(
            range=ToothRange(-0.5, z),
            bend=Bend(-2 / z),
            gamma=0.0,
            h_limits=HLimits(
                h_a=self.addendum_coefficient * unit,
                h_d=h_d,
                h_o=h_d + (shift - self.rim_thickness) * unit,
            ),
        )


def _check_not_negative(nominal: ToothNominal, name: str) -> None:
    value = getattr(nominal, name)
    if value is not None and value < 0:
        raise ValueError(f"{name} can't be negative: {value}.")


def gear_domain(
    nominal: ToothNominal, gamma: float = 0.0, unit: float = 1.0
) -> GearDomain:
    """Return the domain of a complete external gear, before the profile shift.

    Parameters
    ----------
    nominal : ToothNominal
    gamma : float
        Half-cone angle.
    unit : float
        Nominal module over the module of the section, see `tooth_section`.
    """
    h_d = -nominal.dedendum_coefficient * unit
    # the shift moves the dedendum later, h_o has to stay below it
    shift = getattr(nominal, "profile_shift", 0.0)
    h_d_lowest = h_d + min(shift * unit, 0.0)
    return GearDomain.create_external(
        nominal.number_of_teeth,
        gamma,
        h_a=nominal.addendum_coefficient * unit,
        h_d=h_d,
        h_o=default_h_o(nominal.number_of_teeth, h_d_lowest),
    )


def tooth_mods(nominal: ToothNominal, unit: float = 1.0) -> ProfileMods:
    """Return the fillets, chamfers and tip reduction of a preset.

    Parameters
    ----------
    nominal : ToothNominal
    unit : float
        Nominal module over the module of the section, see `tooth_section`.
    """
    tip = root = reduction = None
    if nominal.tip_fillet:
        tip = Fillet(nominal.tip_fillet * unit, ProfileSlot.PRIMARY_TIP)
    elif nominal.tip_chamfer:
        tip = Chamfer(nominal.tip_chamfer * unit, ProfileSlot.PRIMARY_TIP)
    if nominal.root_fillet:
        root = Fillet(nominal.root_fillet * unit, ProfileSlot.PRIMARY_ROOT)
    if nominal.tip_reduction:
        reduction = TipReduction(nominal.tip_reduction * unit)
    return ProfileMods.symmetric(tip=tip, root=root, addendum=reduction)


def tooth_section(
    nominal: InvoluteNominal,
    domain: GearDomain,
    plain_side: type[ToothSideGen],
    generated_side: type[ToothSideGen],
    alpha: float,
    unit: float = 1.0,
) -> GearSection:
    """Return the base section of an involute preset, before the profile shift.

    Parameters
    ----------
    nominal : InvoluteNominal
    domain : GearDomain
    plain_side, generated_side : type
        Tooth side generator without and with a generated root.
    alpha : float
        Pressure angle in the section, the transverse one.
    unit : float
        Nominal module over the module of the section: cos(beta) if the nominal module
        is the normal one.
    """
    # an arc-length coefficient is the same in the normal and transverse section
    half_thickness = PI / 4 - nominal.thinning
    if nominal.generated_root:
        side = generated_side(
            pressure_angle=alpha,
            half_thickness=half_thickness,
            cutter_tip_h=domain.h_limits.h_d,
        )
    else:
        side = plain_side(pressure_angle=alpha, half_thickness=half_thickness)
    mods = tooth_mods(nominal, unit)
    return GearSection(domain=domain, primary_side=side, mods=mods)


class PresetGear(Gear):
    """Gear made from nominal parameters, with what it needs to build itself.

    The nominal parameters are a record of how the gear was made: changing the Gear
    fields afterwards doesn't update them.

    The width law can be extended, e.g. with a paramap:
    ``gear.width_law += paramap(..., gear.pitch_surface)``. Paramaps work at the unit
    module of the section, which is `scale` (the transverse module). If the addition
    changes the profile shape along the width, pass a `WidthSampling` with enough rows
    to `build_part`.

    Attributes
    ----------
    nominal : ToothNominal
    pitch_surface : PitchSurface
    """

    def __init__(
        self,
        nominal: ToothNominal,
        pitch_surface: PitchSurface,
        section: GearSection,
        width_law: WidthLaw,
        scale: float,
        placement: Placement | None = None,
    ):
        self.nominal = nominal
        self.pitch_surface = pitch_surface
        super().__init__(
            section=section,
            width_law=width_law,
            scale=scale,
            placement=Placement() if placement is None else placement,
        )

    @property
    def pressure_angle_t(self) -> float:
        """Pressure angle of the base section, the transverse one."""
        return self.section.primary_side.pressure_angle

    def width_sampling(self, surface_options=None) -> WidthSampling:
        """Stations and control rows along the width.

        The initial guess, `placement_sampling`, follows the placement and scale of
        the actual width law. The nominal parameters it can't see update it here.
        Presets with more of those override this method and update the result.
        """
        stations = getattr(self.width_law, "stations", (0.0, 1.0))
        sampling = placement_sampling(self, stations, surface_options=surface_options)
        if self.nominal.crowning:
            sampling = sampling.with_extra_rows(CROWNING_EXTRA_ROWS)
        return sampling

    def build_part(
        self,
        sampling: WidthSampling | None = None,
        curve_options=None,
        surface_options=None,
    ):
        """Build the gear as a build123d Part, in world coordinates.

        sampling None: `width_sampling()`. curve_options None: the default fit, or
        VARYING_PROFILE_FIT if the nominal parameters vary the profile.
        """
        # local import: build123d / OCP only when building
        from py_gearworks.output.cad import build_part

        if sampling is None:
            sampling = self.width_sampling(surface_options)
        if curve_options is None and self.nominal.varies_profile:
            curve_options = VARYING_PROFILE_FIT
        return build_part(self, sampling, curve_options, surface_options)

    def boundary_wires(self, w: float = 0.0, curve_options=None):
        """Outline at width parameter w as build123d wires, world frame.

        Lines and arcs are native build123d lines and arcs, not Bezier curves.
        """
        from py_gearworks.output.cad import boundary_wires

        return boundary_wires(self, w, curve_options)
