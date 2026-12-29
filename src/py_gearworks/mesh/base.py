"""Shared parts of meshes: the base class, tooth phase, tooth trace."""

import warnings
from abc import ABC, abstractmethod

import numpy as np
from scipy.optimize import brentq

import py_gearworks.curves as crv
from py_gearworks.defs import PI, UP
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Gear
from py_gearworks.engine.profile import SIDE_SLOTS, ProfileSlot
from py_gearworks.mesh.backlash import Backlash
from py_gearworks.mesh.contact import (
    CommonCurves,
    ContactCurves,
    SectionInMesh,
    TheoreticalPath,
    find_pitch_point,
    theoretical_path,
)
from py_gearworks.mesh.tooth_form import INVOLUTE_SIDES

TRACE_SAMPLES = 9
"""Heights where the teeth are compared along the common width. Odd: a herringbone apex
is often in the middle."""

TRACE_TOLERANCE = 1e-4
"""Largest accepted mismatch of the tooth traces along the width, in modules."""

PLACEMENT_TOLERANCE = 1e-6
"""Largest accepted distance of a gear from its place in the mesh, in modules."""


class GearMesh(ABC):
    """Two gears in mesh. The base of the mesh classes, one per arrangement.

    A mesh calculates backlash and placements, it doesn't change or move the gears. The
    backlash is read from the gears when the mesh is made: make a new one after changing
    a gear.

    The contact is calculated in one transverse section, for gears that are in their
    places. Every method for it takes a position `w` along the width of gear 1, from 0
    to 1. None is the middle of the common width. Values outside of 0 to 1 continue the
    gears past their end faces, for example to draw curves next to them.

    Attributes
    ----------
    gear1, gear2 : Gear
    backlash : Backlash
        An InvoluteBacklash if the backlash can be adjusted with the center distance.
    """

    def __init__(self, gear1: Gear, gear2: Gear, backlash: Backlash):
        self.gear1 = gear1
        self.gear2 = gear2
        self.backlash = backlash

    @property
    def ratio(self) -> float:
        """Turns of gear 1 for one turn of gear 2: z2 / z1. Infinite for a rack.

        Always positive. In a ring both turn the same way, otherwise the opposite way.
        """
        z1, z2 = (g.section.domain.bend.z_equiv for g in (self.gear1, self.gear2))
        return abs(z2 / z1)

    def transverse_contact_ratio(self, w: float | None = None) -> float:
        """How many pairs of teeth are in contact on average, in one section.

        The angle the gears turn while two teeth touch, over the angle of one tooth.
        Fillets, chamfers and undercut are taken off the flanks. If the two sides of the
        teeth differ, the smaller value. 0 if the flanks don't reach each other.

        Helical and spiral teeth overlap along the width too, that is not included.
        """
        ratios = []
        sections = self._sections(w)
        for slot in SIDE_SLOTS:
            path = theoretical_path(*sections, self.backlash, slot)
            start, end = path.reached(*sections, slot)
            ratios.append(path.pitches(end) - path.pitches(start))
        return float(max(min(ratios), 0.0))

    def path_of_contact(self, w: float | None = None) -> tuple[crv.Curve, crv.Curve]:
        """Where the teeth touch while they go through the mesh, in one section.

        Returns
        -------
        tuple[Curve, Curve]
            For the primary and the secondary flanks, in world coordinates. From the
            root to the tip of gear 1. A line for involute teeth, two arcs for cycloids,
            a curve on a sphere for bevel gears.
        """
        sections = self._sections(w)
        curves = []
        for slot in SIDE_SLOTS:
            path = theoretical_path(*sections, self.backlash, slot)
            start, end = path.reached(*sections, slot)
            if start >= end:
                raise ValueError("The flanks of the gears don't reach each other.")
            curves.append(self._to_world(path.curve.trimmed(start, end), slot))
        return curves[0], curves[1]

    def line_of_action(self, w: float | None = None) -> tuple[crv.Curve, crv.Curve]:
        """Lines that the path of contact of involute teeth is on, in one section.

        They touch the base circles of the gears, and end there. With a ring or a rack
        only the end at the pinion is like that, the other one is on the tip circle of
        the pinion. For spherical involute bevels they are great circle arcs.

        Returns
        -------
        tuple[Curve, Curve]
            For the primary and the secondary flanks, in world coordinates.
        """
        if not isinstance(self.gear1.section.primary_side, INVOLUTE_SIDES):
            raise ValueError(
                "Only involute teeth have a line of action that stays in place. Use "
                "path_of_contact for the others."
            )
        sections = self._sections(w)
        paths: list[TheoreticalPath] = [
            theoretical_path(*sections, self.backlash, slot) for slot in SIDE_SLOTS
        ]
        curves = [
            self._to_world(path.curve, slot)
            for path, slot in zip(paths, SIDE_SLOTS, strict=True)
        ]
        return curves[0], curves[1]

    def operating_pitch_circles(
        self, w: float | None = None
    ) -> tuple[crv.ArcCurve, crv.ArcCurve]:
        """Circles of gear 1 and gear 2 that roll on each other, in one section.

        They touch at the pitch point. Different from the reference pitch circles if an
        involute pair has another center distance than the reference one. With a rack it
        is the line of the rack that moves, and the pinion keeps its reference circle.

        Returns
        -------
        tuple[ArcCurve, ArcCurve]
            In world coordinates. A LineCurve for a rack.
        """
        sections = self._sections(w)
        point = find_pitch_point(sections[0], self.backlash).point
        circle1, circle2 = (
            gear.height_curve_at(section.height_of(point), w_gear)
            for gear, section, w_gear in zip(
                (self.gear1, self.gear2),
                sections,
                self.section_positions(w),
                strict=True,
            )
        )
        return circle1, circle2

    def contact_curves(
        self, w: float | None = None
    ) -> ContactCurves[crv.ArcCurve, crv.Curve]:
        """All curves of the contact in one section, by name."""
        w1, w2 = self.section_positions(w)
        involute = isinstance(self.gear1.section.primary_side, INVOLUTE_SIDES)
        return ContactCurves(
            circles=(self.gear1.circles(w1), self.gear2.circles(w2)),
            common=CommonCurves(
                operating_pitch=self.operating_pitch_circles(w),
                path_of_contact=self.path_of_contact(w),
                line_of_action=self.line_of_action(w) if involute else None,
            ),
        )

    def section_positions(self, w: float | None = None) -> tuple[float, float]:
        """Width parameters of the sections of gear 1 and gear 2 that touch each other.

        Parameters
        ----------
        w : float or None
            Of gear 1. None: the middle of the common width. The section can be past the
            end faces of either gear, see `w_at_position`.
        """
        offset = self._width_offset
        if w is None:
            bottom, top = common_width(self.gear1, self.gear2, offset)
            position = (bottom + top) / 2
            return (
                w_at_position(self.gear1, position),
                w_at_position(self.gear2, position - offset),
            )
        return w, w_at_position(self.gear2, width_position(self.gear1, w) - offset)

    @property
    def _width_offset(self) -> float:
        """The `width_position` on gear 1 where that of gear 2 is 0."""
        return self._mesh_frame()[1].z

    @abstractmethod
    def _mesh_frame(self) -> tuple[Placement, Placement]:
        """Mesh frame (see mesh/contact.py) in the world, and gear 2 in the mesh frame.

        From the current placements. The phase of gear 2 is left out. Raises if the
        axes don't fit the mesh. A wrong center distance is only a warning, the frame
        has the one of the mesh then.
        """

    def _sections(self, w: float | None) -> tuple[SectionInMesh, SectionInMesh]:
        """Sections of the two gears that touch each other."""
        placements = (Placement(), self._mesh_frame()[1])
        gear1, gear2 = (
            SectionInMesh(
                section=(section := gear.section_at(w_gear)),
                scale=section.scale * gear.scale,
                to_mesh=placement.to_affine_transform()
                @ crv.AffineTransform.scaling(gear.scale)
                @ section.transform(),
            )
            for gear, w_gear, placement in zip(
                (self.gear1, self.gear2),
                self.section_positions(w),
                placements,
                strict=True,
            )
        )
        return gear1, gear2

    def _to_world(self, curve: crv.Curve, slot: ProfileSlot) -> crv.Curve:
        """Move a curve of primary flanks in the mesh frame to its place."""
        transform = self._mesh_frame()[0].to_affine_transform()
        if slot is ProfileSlot.SECONDARY:
            transform = transform @ crv.AffineTransform.mirror(UP)
        return curve.transformed(transform)


def check_distance(distance: float, expected: float, module: float) -> None:
    """Warn if the gears are not at the center distance of their mesh."""
    if abs(distance - expected) > PLACEMENT_TOLERANCE * module:
        warnings.warn(
            f"The gears are at a center distance of {distance:.6g}, their mesh has "
            f"{expected:.6g}. The contact is calculated for the distance of the mesh, "
            "so it doesn't match the gears where they are now. Place them with the "
            "mating placement of this mesh.",
            stacklevel=3,
        )


def not_in_mesh() -> ValueError:
    """Error for contact calculations on gears that are somewhere else."""
    return ValueError(
        "The gears are not in mesh where they are now. Place them first, with the "
        "mating placement of this mesh."
    )


def mesh_yaw(phi: float, pitch_angle_1: float, pitch_angle_2: float) -> float:
    """Yaw of gear 2 that puts one of its gaps opposite the teeth of gear 1.

    For gears whose axes are parallel, or tilted towards each other. Counting teeth from
    tooth 0 of each gear, the pitch point is phi / pitch_angle_1 teeth away on gear 1,
    and the two counts have to add up to 1/2.

    Parameters
    ----------
    phi : float
        Where the teeth of gear 1 point at the pitch point, as an angle from its tooth
        0. That is the direction of the pitch point, or the opposite if gear 1 is a
        ring.
    pitch_angle_1, pitch_angle_2 : float
        Angle of one tooth, 2 pi / z. Negative for a ring, where teeth are counted
        clockwise.

    Returns
    -------
    float
        Angle of tooth 0 of gear 2, in the frame phi is measured in. Between -pi and pi.
    """
    yaw = phi + PI - pitch_angle_2 * (0.5 - phi / pitch_angle_1)
    return float((yaw + PI) % (2 * PI) - PI)


def width_position(gear: Gear, w: float) -> float:
    """Where the section at w is along the width, real length.

    Cylindrical gears and racks: height above the gear frame. Bevel gears: distance from
    the reference pitch circle towards the apex, along the pitch cone. Sections of
    mating gears that touch each other have the same position, apart from the offset
    between the gears.
    """
    section = gear.section_at(w)
    domain = gear.section.domain
    if domain.gamma == 0:
        return float(section.placement.z * gear.scale)
    return float((1 - section.scale) * domain.radius_sphere * gear.scale)


def w_at_position(gear: Gear, position: float) -> float:
    """Width parameter at a `width_position`.

    Past the end faces it is below 0 or above 1, extrapolated linearly from the ends.
    """

    def error(w):
        return width_position(gear, w) - position

    bottom, top = error(0.0), error(1.0)
    if bottom >= 0 or top <= 0:
        return float(bottom / (bottom - top))
    return float(brentq(error, 0.0, 1.0, xtol=1e-14))


def tooth_trace(gear: Gear, position: float) -> float:
    """How far the teeth have turned along the reference pitch circle, real length.

    From where they are in the gear frame, towards +p. Mating teeth have opposite traces
    along the whole width.

    Parameters
    ----------
    gear : Gear
    position : float
        Position along the width, see `width_position`.
    """
    placement = gear.section_at(w_at_position(gear, position)).placement
    bend = gear.section.domain.bend
    if bend.kappa == 0:
        return float(placement.y * gear.scale)
    return float(placement.yaw * bend.radius * gear.scale)


def common_width(
    gear1: Gear, gear2: Gear, axial_offset: float = 0.0
) -> tuple[float, float]:
    """Start and end of the width where both gears have teeth.

    As a `width_position` of gear 1. If the gears are apart, the two ends of the gap
    between them, start above end. For the parameters see `aligned_traces`.
    """
    bottom1, top1 = (width_position(gear1, w) for w in (0.0, 1.0))
    bottom2, top2 = (width_position(gear2, w) + axial_offset for w in (0.0, 1.0))
    return max(bottom1, bottom2), min(top1, top2)


def aligned_traces(
    gear1: Gear, gear2: Gear, axial_offset: float = 0.0
) -> tuple[float, float]:
    """Tooth traces of both gears where they are meshed: mid of their common width.

    Or the middle of the gap, if they have no common width. Real lengths at the size of
    gear 1. Warns if the teeth don't follow each other along the common width.

    Parameters
    ----------
    gear1, gear2 : Gear
        Both cylindrical (or a rack), or both bevel gears.
    axial_offset : float
        Where the `width_position` of gear 2 is 0, on gear 1. For cylindrical gears the
        height of the frame of gear 2 above that of gear 1.
    """
    bottom, top = common_width(gear1, gear2, axial_offset)
    heights = np.linspace(bottom, top, TRACE_SAMPLES)
    traces1 = np.array([tooth_trace(gear1, h) for h in heights])
    traces2 = np.array([tooth_trace(gear2, h - axial_offset) for h in heights])
    # bevel gears of different sizes: compare at the same distance from the apex
    traces2 *= gear1.scale / gear2.scale
    if np.ptp(traces1 + traces2) > TRACE_TOLERANCE * gear1.scale:
        warnings.warn(
            "The teeth don't follow each other along the width. Helical and bevel "
            "gears need opposite helix or spiral angles, and herringbone gears "
            "need their apexes at the same height.",
            stacklevel=3,
        )
    middle = TRACE_SAMPLES // 2
    return float(traces1[middle]), float(traces2[middle])


def check_bias(bias: float) -> None:
    """Warn if a bias is outside of the backlash."""
    if abs(bias) > 1:
        warnings.warn(
            f"The teeth overlap with a bias of {bias}, outside of -1 to 1.",
            stacklevel=3,
        )


def direction_angle(placement: Placement, direction: np.ndarray) -> float:
    """Angle of a world direction around the axis of a gear, from its X axis."""
    direction = np.asarray(direction, dtype=float)
    length = np.linalg.norm(direction)
    if length == 0:
        raise ValueError("direction can't be a zero vector.")
    # from the right: into the frame of the gear
    x, y, _ = direction / length @ placement.rotation_matrix()
    if np.hypot(x, y) < 1e-9:
        return 0.0
    return float(np.arctan2(y, x))
