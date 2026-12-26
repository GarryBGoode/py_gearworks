"""InvoluteRack: involute rack on the new engine, optionally bent into a sector.

An intermediate preset like InvoluteGear: building only, no meshing, straight teeth.
A rack is the incomplete-gear case of the engine: a ToothRange that doesn't go
around, closed by constant-p ends and the h_o line at the back. With a curvature it
is a sector of an external gear (curvature > 0) or of an inside ring (< 0).
"""

from dataclasses import dataclass

import numpy as np

from py_gearworks.defs import PI
from py_gearworks.engine.domain import (
    Bend,
    Closure,
    GearDomain,
    HLimits,
    Placement,
    ToothRange,
)
from py_gearworks.engine.gear import Gear, straight_extrusion
from py_gearworks.engine.section import GearSection
from py_gearworks.output.spline import WidthSampling
from py_gearworks.presets.involute import (
    CornerMode,
    check_corner_sizes,
    corner_section,
)


@dataclass(frozen=True)
class RackNominal:
    """Nominal parameters of an InvoluteRack. Lengths at unit module, except width.

    Attributes
    ----------
    number_of_teeth : int
        Whole teeth, each from gap middle to gap middle.
    module : float
        Scale of the rack.
    width : float
        Face width, a literal length (not a module coefficient).
    pressure_angle : float
        Pressure angle, radians.
    profile_shift : float
        Profile shift coefficient x: the teeth move out by x and get thicker on the
        pitch line, as on a shifted gear.
    addendum_coefficient, dedendum_coefficient : float
        Tooth depths above and below the pitch line, before the profile shift.
    rim_thickness : float
        Depth of material below the dedendum, the back of the rack.
    curvature : float
        Signed curvature of the pitch line at unit module, 1 / pitch radius. 0 is a
        straight rack, > 0 a sector of an external gear with z = 2 / curvature,
        < 0 a sector of an inside ring. The teeth stay involute for that z.
    end_length : float
        Toothless length at each end, in pitches, at root level.
    corner_mode : CornerMode
        UNDERCUT only on a sector of an external gear (curvature > 0).
    tip_size, root_size : float
        Fillet radius or chamfer length at the tip and root corners (corner_mode).
    tip_reduction : float
        Lowers the tip of pointed teeth this much below where the sides cross.
    """

    number_of_teeth: int
    module: float = 1.0
    width: float = 1.0
    pressure_angle: float = 20 * PI / 180
    profile_shift: float = 0.0
    addendum_coefficient: float = 1.0
    dedendum_coefficient: float = 1.2
    rim_thickness: float = 1.0
    curvature: float = 0.0
    end_length: float = 0.0
    corner_mode: CornerMode = CornerMode.SHARP
    tip_size: float = 0.0
    root_size: float = 0.0
    tip_reduction: float = 0.1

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
        if self.rim_thickness <= 0:
            raise ValueError(f"rim_thickness has to be positive: {self.rim_thickness}.")
        if self.end_length < 0:
            raise ValueError(f"end_length can't be negative: {self.end_length}.")
        check_corner_sizes(self)
        if self.corner_mode is CornerMode.UNDERCUT and self.curvature <= 0:
            raise NotImplementedError(
                "UNDERCUT needs a sector of an external gear (curvature > 0): a rack "
                "cutter doesn't undercut a rack, and rings are cut by pinion cutters."
            )

    @property
    def h_limits(self) -> HLimits:
        """Signed limits: addendum, dedendum and the back (h_o)."""
        h_a = self.addendum_coefficient + self.profile_shift
        h_d = -(self.dedendum_coefficient - self.profile_shift)
        return HLimits(h_a=h_a, h_d=h_d, h_o=h_d - self.rim_thickness)

    @property
    def half_thickness(self) -> float:
        """Half tooth thickness on the pitch line, in p (arc length)."""
        return PI / 4 + self.profile_shift * np.tan(self.pressure_angle)

    @property
    def unit_width(self) -> float:
        """Face width at unit module."""
        return self.width / self.module

    @property
    def tooth_range(self) -> ToothRange:
        """Teeth around phase 0, gap middle to gap middle.

        As in the old wrapper: a tooth is centered on the origin, with an even count
        the extra tooth goes to +p.
        """
        n = self.number_of_teeth
        return ToothRange(-int(np.ceil(n / 2)) + 0.5, n)


def rack_section(nominal: RackNominal) -> GearSection:
    """Return the base section of an InvoluteRack.

    Raises ValueError (from GearDomain) if a curved rack doesn't fit on its circle
    or reaches the axis.
    """
    domain = GearDomain(
        range=nominal.tooth_range,
        bend=Bend(nominal.curvature),
        gamma=0.0,
        h_limits=nominal.h_limits,
        closure=Closure(nominal.end_length, nominal.end_length),
    )
    return corner_section(domain, nominal)


class InvoluteRack(Gear):
    """Involute rack, or a sector with curvature, on the new engine. Building only.

    Parameters are those of RackNominal, plus the placement. The gear frame is the
    center frame: for a curved rack its origin is the center of the bend, at
    1 / curvature from the pitch line. The pitch line of a straight rack is the Y
    axis, the teeth point to +X.

    Examples
    --------
    >>> rack = InvoluteRack(10, module=2, width=10, curvature=0.05)
    >>> part = rack.build_part()  # doctest: +SKIP
    """

    def __init__(
        self,
        number_of_teeth: int,
        module: float = 1.0,
        width: float = 1.0,
        pressure_angle: float = 20 * PI / 180,
        profile_shift: float = 0.0,
        addendum_coefficient: float = 1.0,
        dedendum_coefficient: float = 1.2,
        rim_thickness: float = 1.0,
        curvature: float = 0.0,
        end_length: float = 0.0,
        corner_mode: CornerMode = CornerMode.SHARP,
        tip_size: float = 0.0,
        root_size: float = 0.0,
        tip_reduction: float = 0.1,
        placement: Placement | None = None,
    ):
        self.nominal = RackNominal(
            number_of_teeth=number_of_teeth,
            module=module,
            width=width,
            pressure_angle=pressure_angle,
            profile_shift=profile_shift,
            addendum_coefficient=addendum_coefficient,
            dedendum_coefficient=dedendum_coefficient,
            rim_thickness=rim_thickness,
            curvature=curvature,
            end_length=end_length,
            corner_mode=corner_mode,
            tip_size=tip_size,
            root_size=root_size,
            tip_reduction=tip_reduction,
        )
        super().__init__(
            section=rack_section(self.nominal),
            width_law=straight_extrusion(self.nominal.unit_width),
            scale=module,
            placement=Placement() if placement is None else placement,
        )

    def width_sampling(self, surface_options=None) -> WidthSampling:
        """One ruled segment: the teeth are straight."""
        return WidthSampling()

    def build_part(self, curve_options=None, surface_options=None):
        """Build the rack as a build123d Part, in world coordinates."""
        # local import: build123d / OCP only when building
        from py_gearworks.output.cad import build_part

        return build_part(
            self,
            self.width_sampling(surface_options),
            curve_options=curve_options,
            surface_options=surface_options,
        )

    def boundary_wires(self, w: float = 0.0, curve_options=None):
        """Outline at width parameter w as build123d wires, world frame.

        Lines and arcs are native build123d lines and arcs, not Bezier curves.
        """
        from py_gearworks.output.cad import boundary_wires

        return boundary_wires(self, w, curve_options)
