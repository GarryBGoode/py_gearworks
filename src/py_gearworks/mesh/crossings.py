"""Crossings: where the flanks of each gear cross the path of contact, in one section.

A crossing belongs to one gear. It is a contact point only if the mating flank crosses
at the same place. The position on the path is measured as a phase: how many tooth
pitches the gears turn while a crossing moves there from the pitch point.

The phase is measured on the actual profile of each section, so bias, crowning, end
chamfers and different widths are all in it.
"""

from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from py_gearworks.defs import PI
from py_gearworks.engine.profile import ProfileSlot
from py_gearworks.mesh.contact import SectionInMesh, TheoreticalPath

REACH_TOLERANCE = 1e-9
"""A crossing this far past the end of a flank still counts, in tooth pitches."""

CONTACT_TOLERANCE = 1e-6
"""Flanks with a smaller gap or overlap touch, in modules."""


class Sides[T](NamedTuple):
    """One value for the primary and one for the secondary flanks. Also a tuple."""

    primary: T
    secondary: T


@dataclass(frozen=True)
class GearCrossings:
    """Crossings of the flanks of one gear. One row for each pair of facing teeth.

    NaN where this gear has no crossing, only the other one.
    """

    points: np.ndarray
    """Shape (n, 3), world coordinates."""
    phase: np.ndarray
    """Shape (n,). Place on the path of contact, in tooth pitches from the pitch point.

    Positive towards the tip of gear 1, for both gears.
    """
    tooth: np.ndarray
    """Shape (n,), integers. Number of the tooth, counted from tooth 0 towards +p.

    Also given where the phase is NaN. A rack may not have that tooth then.
    """


@dataclass(frozen=True)
class CrossingSide:
    """Crossings of the primary or the secondary flanks of two gears, in one section.

    A row is a pair of facing teeth, the same one in `gear1`, `gear2` and `gap`. The
    rows are in the order of the phase, from the root to the tip of gear 1. So row 0 is
    another tooth after the gears have turned.
    """

    gear1: GearCrossings
    """Crossings of gear 1."""
    gear2: GearCrossings
    """Crossings of gear 2."""
    gap: np.ndarray
    """Shape (n,). From the flank of gear 1 to that of gear 2 along the path, in mm.

    Negative if the teeth overlap, NaN if only one gear has a crossing.
    """
    phase_offset: float
    """How far gear 1 has to go to bring its nearest crossing to the pitch point.

    In tooth pitches, -0.5 to 0.5. Add a phase to bring the crossing there instead.
    """
    turn_per_phase: int
    """How many teeth gear 1 turns towards +p to move its crossings by a phase of 1.

    Only the direction: -1 on the primary side, 1 on the secondary side. It makes a
    phase into a `turn`, see `GearStage.turned`.
    """


@dataclass(frozen=True)
class GearPhase:
    """Where the teeth of one gear are on the path."""

    phase: float
    """Of tooth 0. It can be far outside of the path."""
    forward: int
    """Change of the phase from one tooth to the next towards +p: 1 or -1."""
    reach: tuple[float, float]
    """Lowest and highest phase that the flanks reach."""

    def teeth_at(self, phases: np.ndarray) -> np.ndarray:
        """Count the teeth from tooth 0 to the ones at these phases, not wrapped."""
        return np.rint((phases - self.phase) * self.forward).astype(int)


def crossing_side(
    path: TheoreticalPath,
    gear1: SectionInMesh,
    gear2: SectionInMesh,
    slot: ProfileSlot,
    exists: tuple[bool, bool] = (True, True),
) -> CrossingSide:
    """Find the crossings of the flanks in a slot. The points are in the mesh frame.

    Parameters
    ----------
    path : TheoreticalPath
        Of this slot. It is always the one of primary flanks, and so are the points: for
        a SECONDARY slot they have to be mirrored.
    gear1, gear2 : SectionInMesh
    slot : ProfileSlot
        PRIMARY or SECONDARY.
    exists : tuple[bool, bool]
        False for a gear that ends before this section.
    """
    forward1 = -1 if slot is ProfileSlot.PRIMARY else 1
    places = (
        gear_phase(path, gear1, slot, 1, forward1),
        gear_phase(path, gear2, slot, 2, -forward1),
    )
    nearest = _to_nearest(places[0].phase)
    behind = _to_nearest(places[1].phase - places[0].phase)

    low = min(place.reach[0] for place in places)
    high = max(place.reach[1] for place in places)
    phase1 = nearest + np.arange(np.floor(low) - 1, np.ceil(high) + 2)
    phases = (phase1, phase1 + behind)

    teeth, crosses = [], []
    for gear, place, phase, here in zip(
        (gear1, gear2), places, phases, exists, strict=True
    ):
        numbers, real = existing_teeth(gear, place.teeth_at(phase), slot)
        start, end = place.reach
        reached = (phase > start - REACH_TOLERANCE) & (phase < end + REACH_TOLERANCE)
        teeth.append(numbers)
        crosses.append(reached & real & here)

    rows = crosses[0] | crosses[1]
    gears, positions = [], []
    for number, phase, crossing in zip(teeth, phases, crosses, strict=True):
        phase = np.where(crossing, phase, np.nan)[rows]
        s = np.array([path.s_at_phase(x) for x in phase])
        points = np.full((len(s), 3), np.nan)
        found = np.isfinite(s)
        if np.any(found):
            points[found] = path.curve(s[found])
        gears.append(GearCrossings(points=points, phase=phase, tooth=number[rows]))
        positions.append(s)
    return CrossingSide(
        gear1=gears[0],
        gear2=gears[1],
        gap=(positions[1] - positions[0]) * path.curve.length,
        phase_offset=-nearest,
        turn_per_phase=forward1,
    )


def gear_phase(
    path: TheoreticalPath,
    gear: SectionInMesh,
    slot: ProfileSlot,
    number: int,
    forward: int,
) -> GearPhase:
    """Measure where the flank of tooth 0 is, in the middle of what the flanks reach.

    Every tooth of a section has the same flank, and the flanks are conjugate: the phase
    is the same wherever it is measured.
    """
    start, end = path.reach(gear, slot, number)
    if start >= end:
        raise ValueError(
            f"The flanks of gear {number} don't reach the path of contact."
        )
    s = (start + end) / 2
    point = path.curve(s)
    if slot is ProfileSlot.SECONDARY:
        point = point * [1, -1, 1]
    domain = gear.domain
    h, p, _ = domain.xyz_to_hpv_center(gear.to_mesh.inverse()(point))
    flank = gear.shape.profile[slot]
    p_flank = domain.p_of_s(flank, domain.s_at_h(flank, float(h)))
    # teeth from the flank to the point, towards +p
    missing = (p - p_flank) / PI - gear.turned
    return GearPhase(
        phase=float(path.phase(s) - forward * missing),
        forward=forward,
        reach=(path.phase(start), path.phase(end)),
    )


def existing_teeth(
    gear: SectionInMesh, count: np.ndarray, slot: ProfileSlot
) -> tuple[np.ndarray, np.ndarray]:
    """Tooth numbers from a count that can go around, and which of them exist."""
    teeth, period = gear.domain.range, abs(gear.domain.bend.z_equiv)
    # the flank is between the middle of the tooth and the gap: a tooth can be halved
    to_flank = -0.25 if slot is ProfileSlot.PRIMARY else 0.25
    flank = count + to_flank
    if np.isfinite(period):
        flank = teeth.start + (flank - teeth.start) % period
    exists = (flank > teeth.start) & (flank < teeth.end)
    return np.rint(flank - to_flank).astype(int), exists


def _to_nearest(phase: float) -> float:
    """Phase of the tooth nearest to 0, -0.5 to 0.5."""
    return float(phase - np.rint(phase))
