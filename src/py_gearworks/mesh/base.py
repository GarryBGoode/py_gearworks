"""Shared parts of meshes: the base class, tooth phase, tooth trace."""

import warnings

import numpy as np
from scipy.optimize import brentq

from py_gearworks.defs import PI
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Gear
from py_gearworks.mesh.backlash import Backlash

TRACE_SAMPLES = 9
"""Heights where the teeth are compared along the common width. Odd: a herringbone apex
is often in the middle."""

TRACE_TOLERANCE = 1e-4
"""Largest accepted mismatch of the tooth traces along the width, in modules."""


class GearMesh:
    """Two gears in mesh. The base of the mesh classes, one per arrangement.

    A mesh calculates backlash and placements, it doesn't change or move the gears. The
    backlash is read from the gears when the mesh is made: make a new one after changing
    a gear.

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
    mating gears that touch each other have the same position.
    """
    section = gear.section_at(w)
    domain = gear.section.domain
    if domain.gamma == 0:
        return float(section.placement.z * gear.scale)
    return float((1 - section.scale) * domain.radius_sphere * gear.scale)


def tooth_trace(gear: Gear, position: float) -> float:
    """How far the teeth have turned along the reference pitch circle, real length.

    From where they are in the gear frame, towards +p. Mating teeth have opposite traces
    along the whole width.

    Parameters
    ----------
    gear : Gear
    position : float
        Position along the width, see `width_position`. Clipped to the width.
    """

    def error(w):
        return width_position(gear, w) - position

    if error(0.0) >= 0:
        w = 0.0
    elif error(1.0) <= 0:
        w = 1.0
    else:
        w = brentq(error, 0.0, 1.0, xtol=1e-14)
    placement = gear.section_at(w).placement
    bend = gear.section.domain.bend
    if bend.kappa == 0:
        return float(placement.y * gear.scale)
    return float(placement.yaw * bend.radius * gear.scale)


def aligned_traces(
    gear1: Gear, gear2: Gear, axial_offset: float = 0.0
) -> tuple[float, float]:
    """Tooth traces of both gears where they are meshed: mid of their common width.

    Warns if the teeth don't follow each other along the common width.

    Parameters
    ----------
    gear1, gear2 : Gear
        Both cylindrical (or a rack), or both bevel gears.
    axial_offset : float
        Height of the frame of gear 2 above that of gear 1, real length. Cylindrical
        gears only.
    """
    bottom1, top1 = (width_position(gear1, w) for w in (0.0, 1.0))
    bottom2, top2 = (width_position(gear2, w) + axial_offset for w in (0.0, 1.0))
    bottom, top = max(bottom1, bottom2), min(top1, top2)
    if bottom >= top:
        raise ValueError(
            "The gears have no common width to mesh on. Their faces are at "
            f"{bottom1}, {top1} and {bottom2}, {top2}: check the axial_offset and "
            "the anchors of the gears."
        )
    heights = np.linspace(bottom, top, TRACE_SAMPLES)
    traces1 = np.array([tooth_trace(gear1, h) for h in heights])
    traces2 = np.array([tooth_trace(gear2, h - axial_offset) for h in heights])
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
