"""Shared parts of the presets: tooth parameters, base section, building."""

import re
import warnings
from dataclasses import dataclass, replace
from pathlib import Path
from typing import TYPE_CHECKING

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
from py_gearworks.engine.profile_mods import (
    Chamfer,
    Fillet,
    TipReduction,
    root_fillet_factor,
)
from py_gearworks.engine.section import GearSection
from py_gearworks.fit_defs import CurveFitOptions, SurfaceFitOptions
from py_gearworks.output.spline import WidthSampling, placement_sampling
from py_gearworks.paramaps import PitchSurface

if TYPE_CHECKING:  # build123d / OCP only when building
    from py_gearworks.output.cad import CircleEdges

CROWNING_EXTRA_ROWS = 1
"""Control rows added for crowning, on top of what the placement needs.
Straight teeth get 3 this way: 2 are a ruled surface, which loses the crowning."""

MIN_ROOT_LAND = 0.01
"""Root land left between two root fillets that are limited, at unit module. With next
to nothing left (1e-7) the solids are not valid."""

VARYING_PROFILE_FIT = CurveFitOptions(xtol=1e-9, ftol=1e-9, gtol=1e-9, max_nfev=300)
"""Profile curve fit for a profile that changes along the width. With the default
tolerances the slices stop at slightly different weights, which breaks the loft."""


@dataclass(frozen=True)
class ToothNominal:
    """Nominal parameters that all presets share, for any tooth form.

    Lengths are module coefficients, except the width.
    """

    number_of_teeth: int
    """Whole number, at least 1."""
    module: float = 1.0
    """Size of the teeth: the module, in mm.

    Which section it belongs to depends on the preset.
    """
    width: float = 1.0
    """Face width in mm, not a module coefficient."""
    addendum_coefficient: float = 1.0
    """Tooth height above the pitch circle, before any profile shift.

    Module coefficient.
    """
    dedendum_coefficient: float = 1.2
    """Tooth depth below the pitch circle, before any profile shift.

    Module coefficient.
    """
    thinning: float = 0.0
    """Arc length on the pitch circle taken off each side of the teeth, for backlash.

    Module coefficient: the half thickness is pi / 4 - thinning. Negative makes the
    teeth thicker. The sides cross lower on thinner teeth, so pointed teeth get shorter
    too.
    """
    tip_fillet: float = 0.0
    """Fillet radius at the tip corners, 0 for none. Module coefficient."""
    tip_chamfer: float = 0.0
    """Chamfer length along each side of the tip corners, 0 for none.

    Module coefficient. Not together with tip_fillet.
    """
    tip_reduction: float = 0.1
    """Lowers the tip of pointed teeth this much below where the sides cross.

    Module coefficient. Negative values do nothing, with a warning.
    """
    crowning: float = 0.0
    """Lead crowning: how much each flank recedes at both ends of the width.

    Measured along its normal. Module coefficient.
    """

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
        for name in ("tip_fillet", "tip_chamfer"):
            _check_not_negative(self, name)
        if self.tip_fillet and self.tip_chamfer:
            raise ValueError(
                "The tip can have a tip_fillet or a tip_chamfer, not both."
            )

    @property
    def varies_profile(self) -> bool:
        """True if the profile shape changes along the width."""
        return bool(self.crowning)


@dataclass(frozen=True)
class InvoluteNominal(ToothNominal):
    """Nominal parameters of teeth with a pressure angle: involute and octoid.

    See Also
    --------
    ToothNominal : The other attributes.
    """

    pressure_angle: float = 20 * PI / 180
    """Pressure angle, radians. Mating gears need the same one."""
    profile_shift: float = 0.0
    """Profile shift x, module coefficient.

    Positive moves the teeth outwards and makes them thicker, which also reduces
    undercut.
    """
    root_fillet: float | None = None
    """Root fillet radius, module coefficient, or None for a generated root.

    None: the root a rack cutter generates, with undercut on small gears. A radius: a
    plain flank down to the root with a fillet, 0 leaves the corner sharp. No undercut
    then, small gears may interfere with their mate.
    """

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

    See Also
    --------
    ToothNominal : The other attributes.
    """

    helix_angle: float = 0.0
    """Helix angle at the pitch circle, radians.

    The sign is the hand: mating external gears have opposite signs, a ring has the sign
    of its pinion. 0 is a spur gear.
    """
    herringbone: bool = False
    """True: the helix turns back at the middle of the width."""
    anchor: float = 0.0
    """Where the reference section is along the width, 0 to 1.

    0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1 put
    it next to the gear. The reference section lies in the XY plane of the gear, with a
    tooth centered on the X axis. It is meant to be the one to mesh with.
    """

    def __post_init__(self):
        super().__post_init__()
        if not abs(self.helix_angle) < PI / 2:
            raise ValueError(
                f"helix_angle has to be within +-90 deg (in radians): "
                f"{self.helix_angle}."
            )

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

    See Also
    --------
    ToothNominal, HelixNominal : The other attributes.
    """

    rim_thickness: float = 1.0
    """Material outside of the dedendum. Module coefficient, larger than end_chamfer."""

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


def scale_root_fillets(section: GearSection, factor: float) -> GearSection:
    """Return the section with its root fillet radii multiplied by a factor."""
    mods = section.mods
    primary, secondary = mods.primary_root, mods.secondary_root
    mods = replace(
        mods,
        primary_root=replace(primary, radius=primary.radius * factor),
        secondary_root=replace(secondary, radius=secondary.radius * factor),
    )
    return replace(section, mods=mods)


def root_fillets_fit_factor(gear: Gear) -> float:
    """Return the largest factor up to 1 that makes the root fillets of a gear fit.

    Looks at the stations of the width law and at the middle. Sections that differ only
    in size and place are checked once.
    """
    factor = 1.0
    checked = []
    for w in sorted({0.5, *gear.width_law.stations}):
        section = replace(gear.section_at(w), placement=Placement(), scale=1.0)
        if section in checked:
            continue
        checked.append(section)
        section = scale_root_fillets(section, factor)
        with warnings.catch_warnings():
            # what the sections warn about comes again when they are used
            warnings.simplefilter("ignore")
            factor *= root_fillet_factor(
                section.trim(), section.mod_context(), section.mods, MIN_ROOT_LAND
            )
        if factor == 0:
            break
    return factor


class PresetGear(Gear):
    """Gear made from nominal parameters, with what it needs to build itself.

    The nominal parameters are a record of how the gear was made: changing the Gear
    fields afterwards doesn't update them.

    A root fillet that doesn't fit between the teeth is limited to the largest one that
    does, with a warning. ``nominal`` has the limited value.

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
        self._limit_root_fillet()

    def _limit_root_fillet(self) -> None:
        """Limit the root fillet to what fits, in the section and in `nominal`."""
        wanted = getattr(self.nominal, "root_fillet", None)
        if not wanted:
            return
        factor = root_fillets_fit_factor(self)
        if factor == 1:
            return
        self.nominal = replace(self.nominal, root_fillet=wanted * factor)
        self.section = scale_root_fillets(self.section, factor)
        warnings.warn(
            f"root_fillet {wanted:.4g} doesn't fit between the teeth, it is limited to "
            f"{wanted * factor:.4g}. A fillet can take up to half of the root land and "
            "half of the flank.",
            skip_file_prefixes=(str(Path(__file__).parent),),
        )

    @property
    def number_of_teeth(self) -> int:
        """Nominal number of teeth, positive for rings too."""
        return self.nominal.number_of_teeth

    @property
    def module(self) -> float:
        """Nominal module. The normal one for helical teeth, `scale` is transverse."""
        return self.nominal.module

    @property
    def width(self) -> float:
        """Nominal face width. Along the pitch cone for bevel gears."""
        return self.nominal.width

    @property
    def standard_label(self) -> str:
        """Label of the built Part by default: type and tooth number.

        E.g. ``spur_gear_z20`` for a SpurGear with 20 teeth.
        """
        kind = re.sub(r"(?<!^)(?=[A-Z])", "_", type(self).__name__).lower()
        return f"{kind}_z{self.number_of_teeth}"

    @property
    def reference_w(self) -> float:
        """The anchor, where the gear is at its own placement. 0 without an anchor."""
        return self.pitch_surface.anchor

    @property
    def pressure_angle_t(self) -> float:
        """Pressure angle of the base section, the transverse one."""
        return self.section.primary_side.pressure_angle

    def width_sampling(
        self, surface_options: SurfaceFitOptions | None = None
    ) -> WidthSampling:
        """Stations and control rows along the width.

        The initial guess, `placement_sampling`, follows the placement and scale of
        the actual width law. The nominal parameters it can't see update it here.
        Presets with more of those override this method and update the result.

        Parameters
        ----------
        surface_options : SurfaceFitOptions or None
            Accuracy of the tooth surfaces along the width. None: the default fit.
        """
        stations = getattr(self.width_law, "stations", (0.0, 1.0))
        sampling = placement_sampling(self, stations, surface_options=surface_options)
        if self.nominal.crowning:
            sampling = sampling.with_extra_rows(CROWNING_EXTRA_ROWS)
        return sampling

    def build_part(
        self,
        sampling: WidthSampling | None = None,
        curve_options: CurveFitOptions | None = None,
        surface_options: SurfaceFitOptions | None = None,
        label: str | None = None,
    ):
        """Build the gear as a build123d Part, in world coordinates.

        Parameters
        ----------
        sampling : WidthSampling or None
            Where the gear is sliced along the width. None: `width_sampling()`.
        curve_options : CurveFitOptions or None
            Accuracy of the profile curves. None: the default fit, or
            VARYING_PROFILE_FIT if the nominal parameters vary the profile.
        surface_options : SurfaceFitOptions or None
            Accuracy of the tooth surfaces along the width. None: the default fit.
        label : str or None
            Label of the Part, its name in viewers and in the paths of animations. None:
            `standard_label`, e.g. ``spur_gear_z20``.
        """
        # local import: build123d / OCP only when building
        from py_gearworks.output.cad import build_part

        if sampling is None:
            sampling = self.width_sampling(surface_options)
        if curve_options is None and self.nominal.varies_profile:
            curve_options = VARYING_PROFILE_FIT
        if label is None:
            label = self.standard_label
        return build_part(self, sampling, curve_options, surface_options, label)

    def boundary_wires(
        self, w: float | None = None, curve_options: CurveFitOptions | None = None
    ):
        """Outline at width parameter w as build123d wires, world frame.

        Lines and arcs are native build123d lines and arcs, not Bezier curves.

        Parameters
        ----------
        w : float or None
            Position along the width, 0 at the bottom, 1 at the top. None:
            `reference_w`, the anchor.
        curve_options : CurveFitOptions or None
            Accuracy of the profile curves. None: the default fit.
        """
        from py_gearworks.output.cad import boundary_wires

        return boundary_wires(self, self.reference_w if w is None else w, curve_options)

    def build_circles(self, w: float | None = None) -> "CircleEdges":
        """`circles` as build123d edges: ``gear.build_circles(0).tip``.

        ``build_circles(0).compound()`` has all of them together.

        Parameters
        ----------
        w : float or None
            Position along the width, 0 at the bottom, 1 at the top. None:
            `reference_w`, the anchor. Slightly below 0 or above 1 puts them next to
            the gear, easier to see.
        """
        from py_gearworks.output.cad import circle_edges

        return circle_edges(self.circles(w))

    def center_location(self, w: float | None = None):
        """`center_placement` as a build123d Location, to place bores and parts with.

        w is 0 at the bottom and 1 at the top. w None: `reference_w`, the anchor.

        Examples
        --------
        >>> from py_gearworks.presets import SpurGear
        >>> gear = SpurGear(16, module=2, width=10, anchor=0.5)
        >>> [gear.center_location(w).position.Z for w in (None, 0, 1)]
        [0.0, -5.0, 5.0]
        """
        from py_gearworks.output.cad import to_location

        return to_location(self.center_placement(w))

    def face_location(self, w: float | None = None):
        """`face_placement` as a build123d Location: on the flat face of a bevel gear.

        w is 0 at the bottom and 1 at the top. w None: `reference_w`, the anchor.
        """
        from py_gearworks.output.cad import to_location

        return to_location(self.face_placement(w))
