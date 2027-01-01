"""Path of contact of two transverse sections, for every tooth form.

Each tooth form has a theoretical path, the curve on which conjugate flanks of any
length would touch. For involutes it is the line of action. The real path of contact is
the part of it that the flanks of both gears reach.

Everything here is in the mesh frame: gear 1 is centered on the Z axis, and X points out
of its teeth at the pitch point. The curves are the ones of the primary flanks, from the
root to the tip of gear 1. The other flanks have their mirror image across the XZ
plane.
"""

from collections.abc import Callable
from dataclasses import dataclass
from typing import Generic, TypeVar

import numpy as np
from scipy.optimize import brentq

import py_gearworks.curves as crv
from py_gearworks.defs import (
    LABEL_CYCLOID_FLANK,
    LABEL_INVOLUTE_FLANK,
    LABEL_OCTOID_FLANK,
    OUT,
    PI,
    UP,
)
from py_gearworks.engine.domain import GearDomain
from py_gearworks.engine.flanks import CycloidToothSide
from py_gearworks.engine.gear import GearCircles
from py_gearworks.engine.profile import (
    GearProfile,
    ProfileHeights,
    ProfileSlot,
    ToothSideGen,
    profile_heights,
)
from py_gearworks.engine.section import GearSection
from py_gearworks.gearmath.contact import (
    base_tangent_angle,
    octoid_contact_limit,
)
from py_gearworks.mesh.backlash import Backlash, InvoluteBacklash
from py_gearworks.mesh.tooth_form import INVOLUTE_SIDES

C = TypeVar("C")
D = TypeVar("D")

FLANK_LABELS = (LABEL_INVOLUTE_FLANK, LABEL_OCTOID_FLANK, LABEL_CYCLOID_FLANK)
"""Parts of a tooth side that can be in contact: no fillets, chamfers or undercut."""


@dataclass(frozen=True)
class CommonCurves(Generic[C, D]):
    """Contact curves that depend on both gears."""

    operating_pitch: tuple[C, C]
    """Circles of gear 1 and gear 2 that roll on each other.

    They touch at the pitch point. The same as the reference pitch circles, unless an
    involute pair has another center distance than the reference one. A rack has a line.
    """
    path_of_contact: tuple[D, D]
    """Where the primary and the secondary flanks touch, from root to tip of gear 1."""
    line_of_action: tuple[D, D] | None
    """The lines that the paths of contact are on, between the base circles.

    For the primary and the secondary flanks. None if the teeth are not involutes.
    """


@dataclass(frozen=True)
class ContactCurves(Generic[C, D]):
    """Curves that show the contact of two gears in one section, world coordinates."""

    circles: tuple[GearCircles[C], GearCircles[C]]
    """Tip, pitch, root, outside and base circles of gear 1 and gear 2."""
    common: CommonCurves[C, D]
    """Operating pitch circles, path of contact and line of action."""


@dataclass(frozen=True)
class SectionShape:
    """Tooth profile of a section. It doesn't depend on where the section is."""

    profile: GearProfile
    """Of the reference tooth, in the unit frame."""
    heights: ProfileHeights

    @classmethod
    def read(cls, section: GearSection) -> "SectionShape":
        """Generate the profile of a section."""
        profile = section.profile_unit()
        return cls(profile, profile_heights(profile, section.domain))


@dataclass
class SectionInMesh:
    """A gear section where it is in the mesh.

    Attributes
    ----------
    section : GearSection
    scale : float
        Module of the section, real length.
    to_mesh : AffineTransform
        From the center frame of the section to the mesh frame, for a gear that isn't
        turned.
    turned : float
        How far the gear is turned (a rack: moved) from there, in teeth towards +p.
    shape : SectionShape
        Of the section. Sections with the same profile can share it, that saves time.
    """

    section: GearSection
    scale: float
    to_mesh: crv.AffineTransform
    shape: SectionShape
    turned: float = 0.0

    @property
    def domain(self) -> GearDomain:
        """Domain of the section."""
        return self.section.domain

    @property
    def tip_radius(self) -> float:
        """Distance of the tip from the axis of a cylindrical gear, real length."""
        return abs(self.domain.r + self.shape.heights.h_tip) * self.scale

    def flank_range(self, slot: ProfileSlot) -> tuple[float, float]:
        """Lowest and highest h of the part of a tooth side that can be in contact."""
        heights = self.shape.heights
        ranges = [heights.label_range(slot, label) for label in FLANK_LABELS]
        ranges = [r for r in ranges if r is not None]
        if not ranges:
            raise NotImplementedError(
                "The contact needs an involute, octoid or cycloid flank, this tooth "
                "side has none."
            )
        return min(low for low, _ in ranges), max(high for _, high in ranges)

    def height_of(self, point: np.ndarray) -> float:
        """Height h of a point in the mesh frame."""
        in_center = self.to_mesh.inverse()(point)
        return float(self.domain.xyz_to_hpv_center(in_center)[..., 0])


@dataclass
class TheoreticalPath:
    """Path of contact of flanks without ends.

    Attributes
    ----------
    curve : Curve
        In the mesh frame, primary flanks.
    phase : Callable[[float], float]
        How far the gears turn while a contact goes from the pitch point to the curve
        parameter s, in tooth pitches. Negative before the pitch point.
    """

    curve: crv.Curve
    phase: Callable[[float], float]

    def s_at_phase(self, phase: float) -> float:
        """Curve parameter at a phase, or the end of the curve closest to it."""
        if not np.isfinite(phase):
            return np.nan
        if phase <= self.phase(0.0):
            return 0.0
        if phase >= self.phase(1.0):
            return 1.0
        return float(brentq(lambda s: self.phase(s) - phase, 0.0, 1.0, xtol=1e-14))

    def reach(
        self, gear: SectionInMesh, slot: ProfileSlot, number: int
    ) -> tuple[float, float]:
        """Part of the curve that the flanks of gear 1 or 2 reach, as a range of s.

        Start and end are the same if the flanks are not on the curve at all.
        """
        low, high = (self._s_at(gear, h) for h in gear.flank_range(slot))
        return (low, high) if number == 1 else (high, low)

    def reached(
        self, gear1: SectionInMesh, gear2: SectionInMesh, slot: ProfileSlot
    ) -> tuple[float, float]:
        """Part of the curve that the flanks of both gears reach, as a range of s.

        The end is before the start if they never touch.
        """
        start1, end1 = self.reach(gear1, slot, 1)
        start2, end2 = self.reach(gear2, slot, 2)
        return max(start1, start2), min(end1, end2)

    def _s_at(self, gear: SectionInMesh, h: float) -> float:
        """Curve parameter where a gear has height h, or the end closest to it.

        The height is monotone along the curve: up for gear 1, down for gear 2.
        """

        def error(s):
            return gear.height_of(self.curve(s)) - h

        at_start, at_end = error(0.0), error(1.0)
        if at_start * at_end < 0:
            return float(brentq(error, 0.0, 1.0, xtol=1e-14))
        return 0.0 if abs(at_start) < abs(at_end) else 1.0


@dataclass
class PitchPoint:
    """The pitch point of two sections and the directions there, in the mesh frame.

    Attributes
    ----------
    point : np.ndarray
    out : np.ndarray
        Out of the teeth of gear 1, tangent to the sphere of bevel gears.
    apex : np.ndarray or None
        None for cylindrical gears.
    """

    point: np.ndarray
    out: np.ndarray
    apex: np.ndarray | None = None

    def direction(self, angle: float) -> np.ndarray:
        """Return the normal of the primary flank of gear 1, for a pressure angle."""
        return np.sin(angle) * self.out - np.cos(angle) * UP


def theoretical_path(
    gear1: SectionInMesh, gear2: SectionInMesh, backlash: Backlash, slot: ProfileSlot
) -> TheoreticalPath:
    """Return the theoretical path of contact of the tooth sides in a slot.

    Parameters
    ----------
    gear1, gear2 : SectionInMesh
        Sections that touch each other.
    backlash : Backlash
        Of the pair, for the operating pitch circles and pressure angle.
    slot : ProfileSlot
        PRIMARY or SECONDARY. The curve is always the one of primary flanks, so a
        SECONDARY one has to be mirrored.
    """
    side = _side(gear1, slot)
    pitch_point = find_pitch_point(gear1, backlash)
    if isinstance(side, CycloidToothSide):
        return _cycloid_path(gear1, side, pitch_point)
    if isinstance(side, INVOLUTE_SIDES):
        if isinstance(backlash, InvoluteBacklash):
            return _involute_path(gear1, gear2, backlash, pitch_point)
        return _spherical_involute_path(gear1, gear2, side, pitch_point)
    return _octoid_path(gear1, gear2, side, pitch_point)


def _side(gear: SectionInMesh, slot: ProfileSlot) -> ToothSideGen:
    """Tooth side generator of a slot, the primary one for symmetric teeth."""
    secondary = gear.section.secondary_side
    if slot is ProfileSlot.SECONDARY and secondary is not None:
        return secondary
    return gear.section.primary_side


def find_pitch_point(gear1: SectionInMesh, backlash: Backlash) -> PitchPoint:
    """Return the point where the operating pitch circles touch."""
    domain = gear1.domain
    if domain.gamma == 0:
        radius = backlash.radius1 * backlash.operating_module / backlash.module
        height = gear1.to_mesh.offset[2]
        return PitchPoint(np.array([radius, 0.0, height]), np.array([1.0, 0.0, 0.0]))
    gamma = domain.gamma
    # not with to_mesh: the section of a spiral gear is turned around the axis
    center = gear1.to_mesh.offset
    return PitchPoint(
        point=center + np.array([domain.r, 0.0, 0.0]) * gear1.scale,
        out=np.array([np.cos(gamma), 0.0, np.sin(gamma)]),
        apex=center + np.array([0.0, 0.0, domain.apex_height]) * gear1.scale,
    )


def _involute_path(
    gear1: SectionInMesh,
    gear2: SectionInMesh,
    backlash: InvoluteBacklash,
    pitch_point: PitchPoint,
) -> TheoreticalPath:
    """Line of action, between the points where it touches the base circles.

    With a ring or a rack only the end at the pinion is like that. The other one is on
    the tip circle of the pinion.
    """
    alpha = backlash.working_pressure_angle
    ratio = backlash.operating_module / backlash.module
    # signed distances from the pitch point, towards the tip of gear 1
    start = -backlash.radius1 * ratio * np.sin(alpha)
    end = backlash.radius2 * ratio * np.sin(alpha)

    def base_to_tip(gear, radius):
        base_radius = radius * np.cos(backlash.pressure_angle)
        return np.sqrt(max(gear.tip_radius**2 - base_radius**2, 0.0))

    if backlash.radius1 < 0:
        start = end - base_to_tip(gear2, backlash.radius2)
    elif backlash.has_rack or backlash.has_ring:
        end = start + base_to_tip(gear1, backlash.radius1)

    direction = pitch_point.direction(alpha)
    line = crv.LineCurve(
        pitch_point.point + start * direction, pitch_point.point + end * direction
    )
    base_pitch = PI * gear1.scale * np.cos(backlash.pressure_angle)
    return TheoreticalPath(line, lambda s: (start + s * (end - start)) / base_pitch)


def _spherical_involute_path(
    gear1: SectionInMesh,
    gear2: SectionInMesh,
    side: ToothSideGen,
    pitch_point: PitchPoint,
) -> TheoreticalPath:
    """Line of action on a sphere: a great circle arc, tangent to both base cones."""
    alpha = side.pressure_angle
    start = -base_tangent_angle(gear1.domain.gamma, alpha)
    end = base_tangent_angle(gear2.domain.gamma, alpha)

    radius = pitch_point.point - pitch_point.apex
    axis = np.cross(radius, pitch_point.direction(alpha))
    arc = crv.ArcCurve.from_point_center_angle(
        p0=crv.AffineTransform.rotation(start, axis, pitch_point.apex)(
            pitch_point.point
        ),
        center=pitch_point.apex,
        angle=end - start,
        axis=axis,
    )
    base_pitch = PI * gear1.scale * np.cos(alpha)
    sphere = np.linalg.norm(radius)
    return TheoreticalPath(
        arc, lambda s: float((start + s * (end - start)) * sphere / base_pitch)
    )


def _cycloid_path(
    gear1: SectionInMesh, side: CycloidToothSide, pitch_point: PitchPoint
) -> TheoreticalPath:
    """Half of both rolling circles, they touch at the pitch point.

    The circles roll without slipping, so the arc length is the travel of the pitch
    circles.
    """

    def half_circle(radius, sign):
        """Half of a rolling circle from the pitch point, sign: out of gear 1 or in."""
        if pitch_point.apex is None:
            center = pitch_point.point + sign * radius * pitch_point.out
            axis = OUT
        else:
            # the rolling circle is the base of a cone around `axis`
            to_pitch = pitch_point.point - pitch_point.apex
            sphere = np.linalg.norm(to_pitch)
            sin = radius / sphere
            cos = np.sqrt(1 - sin**2)
            outwards = cos * to_pitch / sphere + sign * sin * pitch_point.out
            center = pitch_point.apex + sphere * cos * outwards
            axis = -outwards
        return crv.ArcCurve.from_point_center_angle(
            p0=pitch_point.point, center=center, angle=PI, axis=axis
        )

    addendum = half_circle(side.rolling_radius_a * gear1.scale, 1)
    dedendum = half_circle(side.rolling_radius_d * gear1.scale, -1).reversed()
    path = crv.CurveChain(dedendum, addendum)
    pitch = PI * gear1.scale
    return TheoreticalPath(path, lambda s: (s * path.length - dedendum.length) / pitch)


def _octoid_path(
    gear1: SectionInMesh,
    gear2: SectionInMesh,
    side: ToothSideGen,
    pitch_point: PitchPoint,
) -> TheoreticalPath:
    """Part of the figure-eight path of octoids where both gears can touch."""
    alpha = side.pressure_angle
    domain = gear1.domain
    sin_gamma = np.sin(domain.gamma)
    # the parameter of the curve is the angle gear 1 turns
    curve = crv.OctoidLineOfContactCurve(
        r=domain.r,
        c_sphere=1 / domain.radius_sphere,
        alpha=alpha,
        t0=-octoid_contact_limit(domain.gamma, alpha) / sin_gamma,
        t1=octoid_contact_limit(gear2.domain.gamma, alpha) / sin_gamma,
    )
    # the curve has the apex on Z, and the pitch point in the direction of X from there
    to_pitch = pitch_point.point - pitch_point.apex
    frame = np.stack(
        [to_pitch / np.linalg.norm(to_pitch), UP, pitch_point.out], axis=-1
    )
    linear = frame * gear1.scale
    placed = curve.transformed(
        crv.AffineTransform(linear, pitch_point.apex - linear @ curve.center)
    )

    def phase(s):
        return float(curve.s2t(s) / domain.bend.pitch_angle)

    return TheoreticalPath(placed, phase)
