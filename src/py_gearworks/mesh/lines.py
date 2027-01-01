"""Crossing lines and contact lines: the crossings of one section, along the width.

Everything is a function of `w`, the position along the width of gear 1. The phase of a
tooth changes along it with the helix or spiral, which is calculated at every `w`. What
is left is small and smooth (crowning, end chamfers) and so are the ends of the flanks.
Those are measured in a few sections between two stations and interpolated.
"""

from collections.abc import Callable
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.interpolate import BarycentricInterpolator
from scipy.optimize import brentq, minimize_scalar

import py_gearworks.curves as crv
from py_gearworks.defs import PI
from py_gearworks.engine.gear import merge_stations
from py_gearworks.engine.profile import ProfileSlot
from py_gearworks.mesh.backlash import Backlash
from py_gearworks.mesh.contact import (
    SectionInMesh,
    TheoreticalPath,
    theoretical_path,
)
from py_gearworks.mesh.crossings import (
    CONTACT_TOLERANCE,
    REACH_TOLERANCE,
    existing_teeth,
    gear_phase,
)

N_NODES = 7
"""Sections measured between two stations."""

N_GRID = 33
"""Places between two stations where a line is looked for, at least."""

GRID_PER_PITCH = 16
"""The same for each tooth pitch that the teeth turn by."""

ROUNDING = 1e-12
"""Smaller differences of a phase are rounding errors."""

STRAIGHT_TOLERANCE = 1e-7
"""Largest distance of a straight line from its points, in modules.

Above what REACH_TOLERANCE changes at the end of a path.
"""


@dataclass(frozen=True)
class CrossingLine:
    """Where the flank of one tooth crosses the paths of contact along the width."""

    tooth: int
    """Number of the tooth, counted from tooth 0 towards +p."""
    curve: crv.Curve
    """World coordinates, towards increasing `w` of gear 1. A LineCurve if straight."""


@dataclass(frozen=True)
class CrossingLines:
    """Crossing lines of the primary or the secondary flanks of two gears.

    In the order of the phase, from the root to the tip of gear 1. The two gears are
    listed on their own, so the lines with the same index don't always face each other.
    """

    gear1: tuple[CrossingLine, ...]
    """Lines on the teeth of gear 1."""
    gear2: tuple[CrossingLine, ...]
    """Lines on the teeth of gear 2."""


@dataclass(frozen=True)
class GearWidth:
    """Width of one gear of a mesh, measured with the `w` of gear 1."""

    stations: tuple[float, ...]
    """The two ends, and the places of sharp changes between them."""
    teeth_turned: Callable[[float], float]
    """How far the helix has turned the teeth at w, in teeth towards +p."""

    @property
    def ends(self) -> tuple[float, float]:
        """Where the gear starts and ends."""
        return self.stations[0], self.stations[-1]


@dataclass(frozen=True)
class MeshWidth:
    """What the lines need to know about a mesh."""

    gears: tuple[GearWidth, GearWidth]
    sections: Callable[[float], tuple[SectionInMesh, SectionInMesh]]
    """Sections of the two gears that touch each other at w."""
    size: Callable[[float], tuple[float, float]]
    """Scale of the section of gear 1 at w, and the height of its center.

    The paths of contact at different w only differ by these.
    """
    backlash: Backlash
    to_world: Callable[[ProfileSlot], crv.AffineTransform]
    """From primary flanks in the mesh frame to flanks of a slot in the world."""


class _ToothPhase:
    """Phase of the teeth of one gear along the width, and the ends of its flanks."""

    def __init__(self, mesh: MeshWidth, slot: ProfileSlot, number: int):
        self.width = mesh.gears[number - 1]
        # to the next tooth towards +p, see CrossingSide.turn_per_phase
        primary = slot is ProfileSlot.PRIMARY
        self.forward = -1 if primary == (number == 1) else 1
        self.slot = slot
        self.paths: dict[float, TheoreticalPath] = {}
        self._parts = []
        reference = None
        stations = self.width.stations
        nodes = (1 - np.cos(PI * np.arange(N_NODES) / (N_NODES - 1))) / 2
        for start, end in zip(stations[:-1], stations[1:], strict=True):
            values = []
            places = start + nodes * (end - start)
            for w in places:
                sections = mesh.sections(w)
                self.section = sections[number - 1]
                path = theoretical_path(*sections, mesh.backlash, slot)
                self.paths[w] = path
                place = gear_phase(path, self.section, slot, number, self.forward)
                rest = place.phase - self.forward * self.width.teeth_turned(w)
                # measured up to whole turns of the gear
                reference = rest if reference is None else reference
                period = abs(self.section.domain.bend.z_equiv)
                if np.isfinite(period):
                    rest -= period * np.rint((rest - reference) / period)
                values.append((rest, *place.reach))
            self._parts.append(BarycentricInterpolator(places, np.array(values)))
        self.at = lru_cache(maxsize=None)(self._at)

    def _at(self, w: float) -> tuple[float, float, float]:
        """Phase of tooth 0, and the lowest and highest phase the flanks reach."""
        inner = self.width.stations[1:-1]
        part = self._parts[int(np.searchsorted(inner, w))]
        rest, start, end = part(w)
        turned = self.forward * self.width.teeth_turned(w)
        return float(rest + turned), float(start), float(end)

    def reached(self, w: float, steps: int) -> float:
        """How far inside the flank a crossing is, in phase. Negative: outside.

        `steps` is how many pitches the tooth is ahead of tooth 0 on the path.
        """
        phase, start, end = self.at(w)
        phase += steps
        return min(phase - start, end - phase) + REACH_TOLERANCE

    def steps(self, places: np.ndarray) -> range:
        """All `steps` whose crossing could be on the flank at these places."""
        phase, start, end = np.array([self.at(w) for w in places]).T
        return range(
            int(np.ceil(np.min(start - phase) - REACH_TOLERANCE)),
            int(np.floor(np.max(end - phase) + REACH_TOLERANCE)) + 1,
        )

    def tooth(self, steps: int) -> tuple[int, bool]:
        """Number of the tooth, and whether the gear has it."""
        count = np.array([steps * self.forward])
        number, exists = existing_teeth(self.section, count, self.slot)
        return int(number[0]), bool(exists[0])


class SlotLines:
    """Crossing and contact lines of the flanks in one slot."""

    def __init__(self, mesh: MeshWidth, slot: ProfileSlot):
        self._mesh = mesh
        self._slot = slot
        self._teeth = (_ToothPhase(mesh, slot, 1), _ToothPhase(mesh, slot, 2))
        paths = self._teeth[0].paths | self._teeth[1].paths
        # the curve of a ring or a rack ends at the tip of the pinion, so it is shorter
        # in an end chamfer
        w, self._path = max(
            paths.items(), key=lambda item: item[1].phase(1.0) - item[1].phase(0.0)
        )
        self._path_size = mesh.size(w)
        self._to_world = mesh.to_world(slot)

    def crossing_lines(self) -> CrossingLines:
        """Crossing lines of both gears, each one along its own width."""
        gears = []
        for teeth in self._teeth:
            stations = teeth.width.stations
            grid = self._grid(stations)
            lines = []
            for steps in teeth.steps(np.concatenate(grid)):
                number, exists = teeth.tooth(steps)
                if not exists:
                    continue

                def inside(w, teeth=teeth, steps=steps):
                    return teeth.reached(w, steps)

                for curve in self._curves(inside, grid, teeth, steps):
                    lines.append(CrossingLine(number, curve))
            gears.append(tuple(lines))
        return CrossingLines(*gears)

    def contact_lines(self, tolerance: float) -> list[crv.Curve]:
        """Parts of the crossing lines where the gap is below a tolerance, in mm."""
        teeth1, teeth2 = self._teeth
        start = max(teeth.width.ends[0] for teeth in self._teeth)
        end = min(teeth.width.ends[1] for teeth in self._teeth)
        if start >= end:
            return []
        stations = merge_stations(
            (start, end),
            (w for t in self._teeth for w in t.width.stations if start < w < end),
        )
        grid = self._grid(stations)
        middle = (start + end) / 2
        # how many pitches the facing tooth of gear 2 is ahead of that of gear 1
        behind = int(np.rint(teeth1.at(middle)[0] - teeth2.at(middle)[0]))
        pitch = PI * self._mesh.backlash.module

        curves = []
        for steps1 in teeth1.steps(np.concatenate(grid)):
            steps2 = steps1 + behind
            if not (teeth1.tooth(steps1)[1] and teeth2.tooth(steps2)[1]):
                continue

            def touching(w, steps1=steps1, steps2=steps2):
                phase1 = teeth1.at(w)[0] + steps1
                phase2 = teeth2.at(w)[0] + steps2
                gap = abs(self._gap(w, phase1, phase2))
                return min(
                    teeth1.reached(w, steps1),
                    teeth2.reached(w, steps2),
                    (tolerance - gap) / pitch,
                )

            curves += self._curves(touching, grid, teeth1, steps1)
        return curves

    def _gap(self, w: float, phase1: float, phase2: float) -> float:
        """Distance of two phases along the path, in mm."""
        s1, s2 = (self._path.s_at_phase(phase) for phase in (phase1, phase2))
        scale = self._mesh.size(w)[0] / self._path_size[0]
        return (s2 - s1) * self._path.curve.length * scale

    def _grid(self, stations: tuple[float, ...]) -> list[np.ndarray]:
        """Places to look for lines, for each part between two stations."""
        grid = []
        for start, end in zip(stations[:-1], stations[1:], strict=True):
            # both gears turn by the same number of teeth
            turned = self._mesh.gears[0].teeth_turned
            turns = abs(turned(end) - turned(start))
            n = max(N_GRID, int(np.ceil(turns * GRID_PER_PITCH)) + 1)
            grid.append(np.linspace(start, end, n))
        return grid

    def _curves(
        self,
        inside: Callable[[float], float],
        grid: list[np.ndarray],
        teeth: _ToothPhase,
        steps: int,
    ) -> list[crv.Curve]:
        """Curves of a tooth where `inside` is not negative."""
        curves, pieces, last_end = [], [], None
        for places in grid:
            for start, end in positive_ranges(inside, places):
                if start != last_end and pieces:
                    curves.append(pieces)
                    pieces = []
                pieces = pieces + self._pieces(teeth, steps, start, end)
                last_end = end
        curves.append(pieces)
        return [
            pieces[0] if len(pieces) == 1 else crv.CurveChain(*pieces)
            for pieces in curves
            if pieces
        ]

    def _pieces(
        self, teeth: _ToothPhase, steps: int, start: float, end: float
    ) -> list[crv.Curve]:
        """Smooth curves of a tooth from one w to another."""

        def phase(w):
            return teeth.at(w)[0] + steps

        ends = [start, end]
        if (
            isinstance(self._path.curve, crv.CurveChain)
            and phase(start) * phase(end) < 0
        ):
            # the two arcs of a cycloid path join at the pitch point
            ends.insert(1, float(brentq(phase, start, end, xtol=1e-14)))

        def point(w):
            s = self._path.s_at_phase(phase(w))
            return self._to_world(self._at_width(self._path.curve(s), w))

        module = self._mesh.backlash.module
        pieces = []
        for a, b in zip(ends[:-1], ends[1:], strict=True):
            points = np.array([point(w) for w in np.linspace(a, b, 5)])
            chord = points[-1] - points[0]
            if np.linalg.norm(chord) < CONTACT_TOLERANCE * module:
                continue
            on_chord = points[0] + np.linspace(0, 1, 5)[:, np.newaxis] * chord
            if np.max(np.abs(points - on_chord)) < STRAIGHT_TOLERANCE * module:
                pieces.append(crv.LineCurve(points[0], points[-1]))
            else:
                pieces.append(crv.Curve(point, t0=a, t1=b, enable_vectorize=True))
        return pieces

    def _at_width(self, point: np.ndarray, w: float) -> np.ndarray:
        """Move a point of the path to another w, in the mesh frame.

        Along the axis, and towards the apex of bevel gears.
        """
        scale, height = self._mesh.size(w)
        path_scale, path_height = self._path_size
        from_center = point - np.array([0.0, 0.0, path_height])
        return from_center * scale / path_scale + np.array([0.0, 0.0, height])


def positive_ranges(
    func: Callable[[float], float], places: np.ndarray
) -> list[tuple[float, float]]:
    """Ranges where a function is not negative, between the first and the last place.

    Parameters
    ----------
    func : Callable[[float], float]
    places : np.ndarray
        Increasing, close enough that the function has at most one peak between three
        of them. Ranges that are shorter than the steps are found too.

    Examples
    --------
    >>> ranges = positive_ranges(lambda x: 1e-6 - (x - 0.33)**2, np.linspace(0, 1, 5))
    >>> [(round(start, 6), round(end, 6)) for start, end in ranges]
    [(0.329, 0.331)]
    """
    places = np.asarray(places, dtype=float)
    values = np.array([func(x) for x in places])
    peaks = []
    for i in range(len(places)):
        before, after = max(i - 1, 0), min(i + 1, len(places) - 1)
        lower, upper = sorted((values[before], values[after]))
        # the same value on both sides: constant, apart from rounding
        if values[i] < 0 and values[i] >= upper and values[i] - lower > ROUNDING:
            peak = minimize_scalar(
                lambda x: -func(x),
                bounds=(places[before], places[after]),
                method="bounded",
                options={"xatol": 1e-9 * (places[-1] - places[0])},
            )
            if -peak.fun >= 0:
                peaks.append(peak.x)
    if peaks:
        places = np.union1d(places, peaks)
        values = np.array([func(x) for x in places])

    ranges = []
    start = float(places[0]) if values[0] >= 0 else None
    for i in range(1, len(places)):
        if (values[i] >= 0) == (values[i - 1] >= 0):
            continue
        edge = float(brentq(func, places[i - 1], places[i], xtol=1e-14))
        if values[i] >= 0:
            start = edge
        else:
            ranges.append((start, edge))
            start = None
    if start is not None:
        ranges.append((start, float(places[-1])))
    return ranges
