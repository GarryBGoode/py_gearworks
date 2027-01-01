"""Planetary sets: a sun, planets and a ring, generated from one set of inputs.

The Parameters sections are written by scripts/sync_parameter_docs.py. To change them,
edit the docstrings under the fields and run it.
"""

import warnings
from collections.abc import Sequence
from dataclasses import KW_ONLY, dataclass
from typing import Any, ClassVar, Literal, Self, TypeVar

import numpy as np

import py_gearworks.gearmath.backlash as blm
import py_gearworks.gearmath.planetary as plm
from py_gearworks.defs import PI
from py_gearworks.engine.domain import Placement
from py_gearworks.fit_defs import CurveFitOptions, SurfaceFitOptions
from py_gearworks.mesh import Backlash, InvoluteBacklash, PlanetaryMesh
from py_gearworks.mesh.base import check_bias, placement_after_turn
from py_gearworks.mesh.planetary import solve_center_distance
from py_gearworks.pairs.base import (
    THICKNESS_TOLERANCE,
    GearParameters,
    PerGear,
    filled,
    is_free,
    missing_thinning,
)
from py_gearworks.pairs.results import CylindricalResults, InvoluteResults
from py_gearworks.pairs.stage import GearStage, inputs_of
from py_gearworks.presets import (
    CycloidGear,
    CycloidRingGear,
    HelicalGear,
    HelicalRingGear,
    SpurGear,
    SpurRingGear,
)
from py_gearworks.presets.common import PresetGear


@dataclass(eq=False)
class PlanetaryTargets(GearParameters):
    """The inputs of a planetary set, and how the gears are generated from them.

    "Per gear" parameters take one value for all, or three values: sun, planet, ring.
    The planets are all the same.

    The planets are spaced as evenly as the teeth allow: exactly if z_sun + z_ring can
    be divided by their number, otherwise at the closest places where they fit.

    `backlash` is the one of both meshes, sun-planet and planet-ring. It is reached with
    thinner teeth, on the gears with `thinning` None. `direction` points from the sun to
    the first planet, and `placement` is the one of the sun.

    See Also
    --------
    GearParameters : The other attributes.
    """

    _: KW_ONLY
    number_of_planets: int = 3
    """Whole number, at least 1."""
    rim_thickness: float = 1.0
    """Material outside of the dedendum of the ring, module coefficient.

    Larger than its end_chamfer.
    """
    anchor: PerGear[float] = PerGear(0.0)
    """Where the reference section is along the width, 0 to 1.

    0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1 put
    it next to the gear. The reference section lies in the XY plane of the gear, with a
    tooth centered on the X axis. It is meant to be the one to mesh with. One value for
    all gears, or one for each. The reference sections of all gears are at the same
    height.
    """
    bias: float = 0.0
    """Where the planets are turned within the backlash, -1 to 1.

    0 is the middle. 1 and -1 turn every planet around its own axis until its teeth
    touch: the primary flanks with 1 (turned clockwise), the secondary ones with -1. The
    sun, the ring and the carrier stay where they are.

    A planet touches the sun and the ring at the same time if its play is the same in
    both meshes. Otherwise it touches the one with less play, see `planet_play` of the
    set.
    """

    def _placed_mesh(self) -> PlanetaryMesh:
        check_bias(self.bias)
        mesh = self._solved()._unplaced_mesh()
        mesh.sun.placement = self.placement
        placements = mesh.planet_placements(self.direction)
        for planet, placement in zip(mesh.planets, placements, strict=True):
            planet.placement = placement
        mesh.ring.placement = mesh.ring_placement()
        # last: the ring is placed on a planet in the middle of its play
        turned = Placement(yaw=-self.bias * mesh.planet_play / 2)
        for planet in mesh.planets:
            planet.placement = planet.placement * turned
        mesh.sun.placement = placement_after_turn(mesh.sun, self.turn)
        for planet in mesh.planets:
            planet.placement = placement_after_turn(planet, -self.turn)
        mesh.ring.placement = placement_after_turn(mesh.ring, self.turn)
        return mesh

    def _unplaced_mesh(self) -> PlanetaryMesh:
        """Generate the gears, not in their places yet. See `_solved` for None."""
        count = self.number_of_planets
        if int(count) != count or count < 1:
            raise ValueError(
                f"number_of_planets has to be a whole number >= 1: {count}."
            )
        planets = [self._make_gear(1) for _ in range(int(count))]
        return PlanetaryMesh(self._make_gear(0), planets, self._make_gear(2))

    def _solved(self) -> Self:
        solved = self._draft()
        if self.backlash is None:
            return solved
        self._check_backlash_type()
        with warnings.catch_warnings():
            # the final gears repeat them if they still hold
            warnings.simplefilter("ignore")
            draft = solved._unplaced_mesh()
        meshes = draft.sun_planet.backlash, draft.planet_ring.backlash
        solved.thinning = filled(self.thinning, self._split_thinning(*meshes))
        return solved

    def _check_backlash_type(self) -> None:
        if self.backlash_type in ("angle1", "angle2"):
            raise ValueError(
                "The two meshes of a planetary set have different play angles, give "
                "the backlash as a coefficient or a length."
            )

    def _missing(self, *meshes: Backlash) -> list[float]:
        """Thinning each mesh needs at its center distance, see `missing_thinning`."""
        return [missing_thinning(m, self.backlash_type, self.backlash) for m in meshes]

    def _split_thinning(self, *meshes: Backlash) -> np.ndarray:
        """Thinning of each gear for the backlash, at a fixed center distance."""
        missing = self._missing(*meshes)
        split = plm.split_thickness_change(
            *missing, is_free(self.thinning), lowest=0.0, tolerance=THICKNESS_TOLERANCE
        )
        if split is None:
            raise self._unreachable(_worst(missing))
        return np.maximum(split, 0.0)

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        own = {"rim_thickness": self.rim_thickness} if i == 2 else {}
        return super()._gear_parameters(i) | own


def _worst(missing: Sequence[float]) -> float:
    """Pick the mesh to report: the one that lacks thickness, if there is one."""
    return min(missing) if min(missing) < -THICKNESS_TOLERANCE else max(missing)


TargetsT = TypeVar("TargetsT", bound=PlanetaryTargets)


class PlanetarySet(GearStage[TargetsT]):
    """A sun, planets and a ring. The base of the planetary classes.

    Works like a pair: the inputs are in `targets`, everything else is a result. What
    belongs to one of the two meshes is in `sun_planet` and `planet_ring`, with the same
    names as on a pair.

    See Also
    --------
    GearStage : How targets and results work.
    PlanetaryTargets : The inputs.
    """

    LABELS = ("sun", "planet", "ring")
    AXES = "carrier"

    def gears(self) -> tuple[PresetGear, tuple[PresetGear, ...], PresetGear]:
        """Generate the gears in their places: sun, planets, ring.

        New ones on every call: changing them doesn't change this object.
        """
        mesh = self._targets._placed_mesh()
        return mesh.sun, mesh.planets, mesh.ring

    def _can_be_fixed(self) -> dict[str, PresetGear]:
        sun, _, ring = self.gears()
        return {"sun": sun, "ring": ring}

    def build_parts(
        self,
        curve_options: CurveFitOptions | None = None,
        surface_options: SurfaceFitOptions | None = None,
        labels: Sequence[str] | None = None,
    ) -> tuple:
        """Build the gears as build123d Parts, in their places.

        Parameters
        ----------
        curve_options : CurveFitOptions or None
            Accuracy of the profile curves. None: the default fit, or a finer one if the
            profile changes along the width.
        surface_options : SurfaceFitOptions or None
            Accuracy of the tooth surfaces along the width. None: the default fit.
        labels : sequence of str or None
            Labels of the Parts, their names in viewers and in the paths of animations.
            Three: sun, planet, ring. The planets get a number after theirs, from 1.
            None: ``("sun", "planet", "ring")``, with ``planet1``, ``planet2``...

        Returns
        -------
        sun : Part
        planets : tuple of Part
            Copies of one part.
        ring : Part
        """
        from py_gearworks.output.cad import to_location

        sun_label, planet_label, ring_label = self._part_labels(labels)
        options = {"curve_options": curve_options, "surface_options": surface_options}
        sun, planets, ring = self.gears()
        placements = [planet.placement for planet in planets]
        planets[0].placement = Placement()
        part = planets[0].build_part(**options)
        planet_parts = tuple(
            part.moved(to_location(placement)) for placement in placements
        )
        for number, planet_part in enumerate(planet_parts, start=1):
            planet_part.label = f"{planet_label}{number}"
        return (
            sun.build_part(**options, label=sun_label),
            planet_parts,
            ring.build_part(**options, label=ring_label),
        )

    @property
    def sun_planet(self) -> CylindricalResults:
        """Results of the mesh of the sun (gear 1) and the first planet (gear 2)."""
        return CylindricalResults(self._mesh.sun_planet)

    @property
    def planet_ring(self) -> CylindricalResults:
        """Results of the mesh of the first planet (gear 1) and the ring (gear 2).

        The planet turns against the sun. So a `turn` from the crossings of this mesh
        needs the opposite sign for the whole set.
        """
        return CylindricalResults(self._mesh.planet_ring)

    @property
    def center_distance(self) -> float:
        """Distance from the sun to the planets, in mm. For both meshes."""
        return self._mesh.center_distance

    @property
    def thinning(self) -> tuple[float, float, float]:
        """Thinning of the teeth of the sun, the planets and the ring.

        Module coefficients. The one in `targets`, or what was calculated for None.
        """
        mesh = self._mesh
        sun, planet, ring = (
            gear.nominal.thinning for gear in (mesh.sun, mesh.planets[0], mesh.ring)
        )
        return sun, planet, ring

    @property
    def planet_play(self) -> float:
        """Angle a planet can turn while the sun, the ring and the carrier are held.

        Radians. The smaller one of the two meshes. A `bias` of 1 is half of it.
        """
        return float(self._mesh.planet_play)

    @property
    def planet_angles(self) -> np.ndarray:
        """Angles of the planets from the first one, radians. Shape (N,)."""
        return self._mesh.planet_angles()

    @property
    def max_number_of_planets(self) -> int:
        """Most planets that fit next to each other, evenly spaced."""
        return self._mesh.max_number_of_planets

    def speeds(
        self,
        *,
        sun: float | None = None,
        ring: float | None = None,
        carrier: float | None = None,
    ) -> plm.PlanetarySpeeds:
        """Speeds of all members from two of them, 0 for a fixed one. In any unit.

        ``speeds(sun=1000, ring=0).carrier`` is the output of the most common drive.

        Parameters
        ----------
        sun, ring, carrier : float or None
            Give exactly two of them, the third one is calculated.
        """
        return plm.planetary_speeds(
            *self._mesh.tooth_counts, sun=sun, ring=ring, carrier=carrier
        )

    def ratio(
        self,
        driver: Literal["sun", "ring", "carrier"] = "sun",
        driven: Literal["sun", "ring", "carrier", "planet"] = "carrier",
        fixed: Literal["sun", "ring", "carrier"] = "ring",
    ) -> float:
        """Return the turns of the driver for one turn of the driven member.

        Negative if they turn in opposite directions.

        Parameters
        ----------
        driver : str
            The member that is driven from outside: "sun", "ring" or "carrier".
        driven : str
            The output: "sun", "ring", "carrier" or "planet".
        fixed : str
            The member that is held still: "sun", "ring" or "carrier".
        """
        return plm.planetary_ratio(*self._mesh.tooth_counts, driver, driven, fixed)


@dataclass(eq=False, kw_only=True)
class InvolutePlanetaryTargets(PlanetaryTargets):
    """Inputs shared by SpurPlanetarySet and HelicalPlanetarySet.

    The ring normally has z_sun + 2 z_planet teeth. Other counts work with profile
    shifts: x_sun + 2 x_planet + x_ring has to be about (z_ring - z_sun) / 2 - z_planet.
    A profile shift of None is calculated, so that both meshes have the `backlash`.

    Numbers are kept as they are, so something has to be left open for the backlash:
    a profile shift, or `thinning`, which can only make the teeth thinner. With a
    profile shift of None, `thinning` is 0 where it is None.

    See Also
    --------
    PlanetaryTargets, GearParameters : The other attributes.
    """

    pressure_angle: float = 20 * PI / 180
    """Pressure angle of all gears, radians. In the normal section of helical teeth."""
    profile_shift: PerGear[float | None] = PerGear(0.0)
    """Profile shifts x, module coefficients.

    Positive makes the teeth thicker. It moves them outwards on the sun and the planets,
    and inwards on the ring. None: calculated for `backlash`, the same on all gears with
    None. With a given `center_distance` it takes two of them, and they can differ. One
    value for all gears, or one for each.
    """
    root_fillet: PerGear[float | None] = PerGear((None, None, 0.0))
    """Root fillet radius, module coefficient.

    None for the sun and the planets: the root a rack cutter generates, with undercut on
    small gears. A radius gives a plain flank down to the root with a fillet, 0 leaves
    the corner sharp. Can't be None for the ring.
    """
    end_chamfer: PerGear[float] = PerGear(0.0)
    """Chamfer around the teeth at both end faces, module coefficient.

    Leg length, 0 for none. One value for all gears, or one for each.
    """
    center_distance: float | None = None
    """Distance from the sun to the planets, in mm.

    None: where both meshes have the same backlash.
    """

    SHARED: ClassVar[tuple[str, ...]] = ("module", "pressure_angle")
    CALCULATED: ClassVar[tuple[str, ...]] = ("thinning", "profile_shift")

    def _unplaced_mesh(self) -> PlanetaryMesh:
        mesh = super()._unplaced_mesh()
        if self.center_distance is not None:
            mesh.center_distance = self.center_distance
        return mesh

    def _solved(self) -> Self:
        solved = self._draft()
        shifts = is_free(self.profile_shift)
        if self.backlash is None:
            if any(shifts):
                raise ValueError(
                    "A profile_shift of None is calculated from backlash, give one."
                )
            return solved
        self._check_backlash_type()
        sun, planet, ring = solved._make_gears()
        meshes = (
            InvoluteBacklash.from_gears(sun, planet),
            InvoluteBacklash.from_gears(planet, ring),
        )
        if self.center_distance is None:
            solved.center_distance, thinning = self._solve_equal_thinning(
                *meshes, shifts if any(shifts) else is_free(self.thinning)
            )
            if not any(shifts):
                thinning = self._checked_thinning(thinning)
        else:
            for backlash in meshes:
                backlash.center_distance = self.center_distance
            thinning = (
                self._split_shifts(*meshes)
                if any(shifts)
                else self._split_thinning(*meshes)
            )
        if any(shifts):
            shift = blm.equivalent_profile_shift(thinning, self.pressure_angle)
            solved.profile_shift = filled(self.profile_shift, shift)
        else:
            solved.thinning = filled(self.thinning, thinning)
        return solved

    def _solve_equal_thinning(
        self, sun_planet: InvoluteBacklash, planet_ring: InvoluteBacklash, free
    ) -> tuple[float, float]:
        """Center distance, and the thinning that the free gears need there.

        The same on each of them. As if all gears were free, if none is.
        """
        sun, planet, ring = free if any(free) else (True, True, True)

        def difference() -> float:
            at_sun, at_ring = self._missing(sun_planet, planet_ring)
            return at_ring * (sun + planet) - at_sun * (planet + ring)

        distance = solve_center_distance(
            sun_planet, planet_ring, difference, self.number_of_teeth
        )
        total = sum(self._missing(sun_planet, planet_ring))
        return distance, total / (sun + 2 * planet + ring)

    def _checked_thinning(self, thinning: float) -> float:
        """Raise if the gears can't have this thinning."""
        lacking = thinning > THICKNESS_TOLERANCE and not any(is_free(self.thinning))
        if thinning < -THICKNESS_TOLERANCE or lacking:
            raise self._unreachable(2 * thinning)
        return max(thinning, 0.0)

    def _split_shifts(self, *meshes: Backlash) -> np.ndarray:
        """Thinning that the calculated profile shifts replace, for each gear."""
        split = plm.split_thickness_change(
            *self._missing(*meshes),
            is_free(self.profile_shift),
            tolerance=THICKNESS_TOLERANCE,
        )
        if split is None:
            raise ValueError(
                "One profile_shift can't set the backlash of both meshes at a given "
                "center_distance. Set a second one or center_distance to None."
            )
        return split

    def _ways_out(self, missing: float) -> list[str]:
        distance = [] if self.center_distance is None else ["center_distance"]
        return ["a profile_shift", *distance, *super()._ways_out(missing)]


InvoluteTargetsT = TypeVar("InvoluteTargetsT", bound=InvolutePlanetaryTargets)


class InvolutePlanetarySet(PlanetarySet[InvoluteTargetsT]):
    """A planetary set with involute teeth. The base of the involute sets.

    See Also
    --------
    PlanetarySet : The other results.
    """

    @property
    def profile_shift(self) -> tuple[float, float, float]:
        """Profile shifts of the sun, the planets and the ring.

        Module coefficients. The ones in `targets`, or what was calculated for None.
        """
        mesh = self._mesh
        sun, planet, ring = (
            gear.nominal.profile_shift
            for gear in (mesh.sun, mesh.planets[0], mesh.ring)
        )
        return sun, planet, ring

    @property
    def sun_planet(self) -> InvoluteResults:
        """Results of the mesh of the sun (gear 1) and the first planet (gear 2)."""
        return InvoluteResults(self._mesh.sun_planet)

    @property
    def planet_ring(self) -> InvoluteResults:
        """Results of the mesh of the first planet (gear 1) and the ring (gear 2).

        The planet turns against the sun. So a `turn` from the crossings of this mesh
        needs the opposite sign for the whole set.
        """
        return InvoluteResults(self._mesh.planet_ring)


@dataclass(eq=False, kw_only=True)
class SpurPlanetaryTargets(InvolutePlanetaryTargets):
    """Inputs of a SpurPlanetarySet: the ones of the presets and of the set.

    Parameters
    ----------
    number_of_teeth : int, or one for each gear
        Whole numbers, at least 1. One value for all gears, or one for each.
    module : float, default 1.0
        Size of the teeth: the module, in mm.
    width : float, or one for each gear, default 1.0
        Face width in mm, not a module coefficient.
    addendum_coefficient : float, or one for each gear, default 1.0
        Tooth height above the pitch circle, module coefficient.
    dedendum_coefficient : float, or one for each gear, default 1.2
        Tooth depth below the pitch circle, module coefficient.
    thinning : float or None, or one for each gear, default None
        Arc taken off each side of the teeth for backlash, module coefficient.
    tip_fillet : float, or one for each gear, default 0.0
        Fillet radius at the tip corners, module coefficient. 0 for none.
    tip_chamfer : float, or one for each gear, default 0.0
        Chamfer length at the tip corners, module coefficient. 0 for none.
    tip_reduction : float, or one for each gear, default 0.1
        Lowers the tip of pointed teeth, module coefficient.
    crowning : float, or one for each gear, default 0.0
        How much the flanks recede at both ends of the width, module coefficient.
    backlash : float or None, default 0.1
        The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...
    backlash_type : BacklashType, default "coefficient"
        What `backlash` measures: a module coefficient, mm or radians.
    placement : Placement, default Placement()
        Position (mm) and orientation (radians) of the first gear.
    direction : np.ndarray, default RIGHT
        Where the second gear is, seen from the first one.
    turn : float, default 0.0
        How far the gears have turned from `placement`, in tooth pitches.
    number_of_planets : int, default 3
        Whole number, at least 1.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    bias : float, default 0.0
        Where the planets are turned within the backlash, -1 to 1.
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shifts x, module coefficients.
    root_fillet : float or None, or one for each gear, default (None, None, 0.0)
        Root fillet radius, module coefficient.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
    center_distance : float or None, default None
        Distance from the sun to the planets, in mm.

    See Also
    --------
    InvolutePlanetaryTargets, PlanetaryTargets, GearParameters : The attributes.
    """

    GEARS: ClassVar = (SpurGear, SpurGear, SpurRingGear)


class SpurPlanetarySet(InvolutePlanetarySet[SpurPlanetaryTargets]):
    """Planetary set of involute gears with straight teeth.

    The parameters are the inputs listed below: the ones of a SpurGear and a
    SpurRingGear, with one or three values, and the ones that belong to the set. They
    are kept in `targets`, see `GearStage`.

    Parameters
    ----------
    number_of_teeth : int, or one for each gear
        Whole numbers, at least 1. One value for all gears, or one for each.
    module : float, default 1.0
        Size of the teeth: the module, in mm.
        All gears have the same one. The normal module for helical teeth, the transverse
        one at the large end for bevel gears. Inputs that are module coefficients are
        multiplied by it: 0.1 at module 2 is 0.2 mm.
    width : float, or one for each gear, default 1.0
        Face width in mm, not a module coefficient.
        Along the pitch cone for bevel gears. One value for all gears, or one for each.
    addendum_coefficient : float, or one for each gear, default 1.0
        Tooth height above the pitch circle, module coefficient.
        Before any profile shift. One value for all gears, or one for each.
    dedendum_coefficient : float, or one for each gear, default 1.2
        Tooth depth below the pitch circle, module coefficient.
        Before any profile shift. One value for all gears, or one for each.
    thinning : float or None, or one for each gear, default None
        Arc taken off each side of the teeth for backlash, module coefficient.
        None: calculated if `backlash` needs it, otherwise 0. Several gears with None
        get the same where that is possible. It is never negative then. A number is kept
        as it is, 0 too.

        Measured on the pitch circle: the half thickness is pi / 4 - thinning, in
        modules. On helical teeth the number is the same in the normal section (normal
        module) and in the transverse section (transverse module). Negative makes the
        teeth thicker. The sides cross lower on thinner teeth, so pointed teeth get
        shorter too. One value for all gears, or one for each.
    tip_fillet : float, or one for each gear, default 0.0
        Fillet radius at the tip corners, module coefficient. 0 for none.
        One value for all gears, or one for each.
    tip_chamfer : float, or one for each gear, default 0.0
        Chamfer length at the tip corners, module coefficient. 0 for none.
        Measured along each side of the corner. Not together with tip_fillet. One value
        for all gears, or one for each.
    tip_reduction : float, or one for each gear, default 0.1
        Lowers the tip of pointed teeth, module coefficient.
        It ends up this much below where the sides cross. Negative values do nothing,
        with a warning. One value for all gears, or one for each.
    crowning : float, or one for each gear, default 0.0
        How much the flanks recede at both ends of the width, module coefficient.
        Lead crowning, measured along the normal of each flank. One value for all gears,
        or one for each.
    backlash : float or None, default 0.1
        The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...
        None: what the other parameters give. Otherwise it is reached with thinner
        teeth, on the gears with `thinning` None.
    backlash_type : BacklashType, default "coefficient"
        What `backlash` measures: a module coefficient, mm or radians.
        Always the total play, from touching on one side of the teeth to touching on the
        other.

        - "coefficient": arc on the operating pitch circles, module coefficient. 0.1 at
          module 2 is 0.2 mm, in the normal section of helical teeth.
        - "circumferential": the same arc in mm, in the transverse section.
        - "along_line_of_action": gap between the inactive flanks in mm, in the
          transverse section. Involute teeth only.
        - "normal": the same gap in mm, perpendicular to the teeth, as a feeler gauge
          measures it. Involute teeth only.
        - "angle1": how far gear 1 can turn while gear 2 is held, radians. Pairs only.
        - "angle2": how far gear 2 can turn while gear 1 is held, radians. Pairs only,
          and not for a rack.
    placement : Placement, default Placement()
        Position (mm) and orientation (radians) of the first gear.
        The others are placed relative to it. For a rack pair, see `placed`.
    direction : np.ndarray, default RIGHT
        Where the second gear is, seen from the first one.
        Shape (3,), in world coordinates, any length. It points from the center of the
        first gear to the center of the second one. For bevel gears it points to the
        pitch point, for a planetary set to the first planet.
    turn : float, default 0.0
        How far the gears have turned from `placement`, in tooth pitches.
        Every gear by the same number of teeth, around its own axis. The axes stand
        still, in a planetary set that is the carrier. The first gear turns towards its
        +p for positive values: anti-clockwise, seen from +Z. A rack moves along its
        teeth. See `turned` of the pair or set for other parts that stand still.
    number_of_planets : int, default 3
        Whole number, at least 1.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.
        Larger than its end_chamfer.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each. The reference sections of all gears are at
        the same height.
    bias : float, default 0.0
        Where the planets are turned within the backlash, -1 to 1.
        0 is the middle. 1 and -1 turn every planet around its own axis until its teeth
        touch: the primary flanks with 1 (turned clockwise), the secondary ones with -1.
        The sun, the ring and the carrier stay where they are.

        A planet touches the sun and the ring at the same time if its play is the same
        in both meshes. Otherwise it touches the one with less play, see `planet_play`
        of the set.
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shifts x, module coefficients.
        Positive makes the teeth thicker. It moves them outwards on the sun and the
        planets, and inwards on the ring. None: calculated for `backlash`, the same on
        all gears with None. With a given `center_distance` it takes two of them, and
        they can differ. One value for all gears, or one for each.
    root_fillet : float or None, or one for each gear, default (None, None, 0.0)
        Root fillet radius, module coefficient.
        None for the sun and the planets: the root a rack cutter generates, with
        undercut on small gears. A radius gives a plain flank down to the root with a
        fillet, 0 leaves the corner sharp. Can't be None for the ring.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
        Leg length, 0 for none. One value for all gears, or one for each.
    center_distance : float or None, default None
        Distance from the sun to the planets, in mm.
        None: where both meshes have the same backlash.

    Examples
    --------
    >>> planetary = SpurPlanetarySet((20, 20, 60), module=2, width=10)
    >>> planetary.ratio()
    4.0
    >>> planetary.speeds(sun=1000, ring=0).carrier
    250.0
    >>> round(planetary.sun_planet.backlash.coefficient, 6)
    0.1
    >>> planetary.targets.number_of_planets = 4
    >>> sun, planets, ring = planetary.gears()
    >>> len(planets), round(float(planets[2].placement.x), 6)
    (4, -40.0)
    >>> sun_part, planet_parts, ring_part = planetary.build_parts()  # doctest: +SKIP
    """

    TARGETS: ClassVar = SpurPlanetaryTargets

    @inputs_of(SpurPlanetaryTargets)
    def __init__(self, targets: SpurPlanetaryTargets):
        super().__init__(targets)


@dataclass(eq=False, kw_only=True)
class HelicalPlanetaryTargets(InvolutePlanetaryTargets):
    """Inputs of a HelicalPlanetarySet: the ones of the presets and of the set.

    Parameters
    ----------
    number_of_teeth : int, or one for each gear
        Whole numbers, at least 1. One value for all gears, or one for each.
    module : float, default 1.0
        Size of the teeth: the module, in mm.
    width : float, or one for each gear, default 1.0
        Face width in mm, not a module coefficient.
    addendum_coefficient : float, or one for each gear, default 1.0
        Tooth height above the pitch circle, module coefficient.
    dedendum_coefficient : float, or one for each gear, default 1.2
        Tooth depth below the pitch circle, module coefficient.
    thinning : float or None, or one for each gear, default None
        Arc taken off each side of the teeth for backlash, module coefficient.
    tip_fillet : float, or one for each gear, default 0.0
        Fillet radius at the tip corners, module coefficient. 0 for none.
    tip_chamfer : float, or one for each gear, default 0.0
        Chamfer length at the tip corners, module coefficient. 0 for none.
    tip_reduction : float, or one for each gear, default 0.1
        Lowers the tip of pointed teeth, module coefficient.
    crowning : float, or one for each gear, default 0.0
        How much the flanks recede at both ends of the width, module coefficient.
    backlash : float or None, default 0.1
        The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...
    backlash_type : BacklashType, default "coefficient"
        What `backlash` measures: a module coefficient, mm or radians.
    placement : Placement, default Placement()
        Position (mm) and orientation (radians) of the first gear.
    direction : np.ndarray, default RIGHT
        Where the second gear is, seen from the first one.
    turn : float, default 0.0
        How far the gears have turned from `placement`, in tooth pitches.
    number_of_planets : int, default 3
        Whole number, at least 1.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    bias : float, default 0.0
        Where the planets are turned within the backlash, -1 to 1.
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shifts x, module coefficients.
    root_fillet : float or None, or one for each gear, default (None, None, 0.0)
        Root fillet radius, module coefficient.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
    center_distance : float or None, default None
        Distance from the sun to the planets, in mm.
    helix_angle : float, default 30 * PI / 180
        Helix angle of the sun at the pitch circle, radians.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.

    See Also
    --------
    InvolutePlanetaryTargets, PlanetaryTargets, GearParameters : The other attributes.
    """

    helix_angle: float = 30 * PI / 180
    """Helix angle of the sun at the pitch circle, radians.

    The sign is the hand of the teeth. The planets and the ring have the opposite.
    """
    herringbone: bool = False
    """True: the helix turns back at the middle of the width, on all gears."""

    GEARS: ClassVar = (HelicalGear, HelicalGear, HelicalRingGear)
    SHARED: ClassVar[tuple[str, ...]] = (
        *InvolutePlanetaryTargets.SHARED,
        "herringbone",
    )
    OPPOSITE: ClassVar[tuple[str, ...]] = ("helix_angle",)


class HelicalPlanetarySet(InvolutePlanetarySet[HelicalPlanetaryTargets]):
    """Planetary set of involute gears with helical or herringbone teeth.

    The parameters are the inputs listed below: the ones of a HelicalGear and a
    HelicalRingGear, with one or three values, and the ones that belong to the set. They
    are kept in `targets`, see `GearStage`.

    Parameters
    ----------
    number_of_teeth : int, or one for each gear
        Whole numbers, at least 1. One value for all gears, or one for each.
    module : float, default 1.0
        Size of the teeth: the module, in mm.
        All gears have the same one. The normal module for helical teeth, the transverse
        one at the large end for bevel gears. Inputs that are module coefficients are
        multiplied by it: 0.1 at module 2 is 0.2 mm.
    width : float, or one for each gear, default 1.0
        Face width in mm, not a module coefficient.
        Along the pitch cone for bevel gears. One value for all gears, or one for each.
    addendum_coefficient : float, or one for each gear, default 1.0
        Tooth height above the pitch circle, module coefficient.
        Before any profile shift. One value for all gears, or one for each.
    dedendum_coefficient : float, or one for each gear, default 1.2
        Tooth depth below the pitch circle, module coefficient.
        Before any profile shift. One value for all gears, or one for each.
    thinning : float or None, or one for each gear, default None
        Arc taken off each side of the teeth for backlash, module coefficient.
        None: calculated if `backlash` needs it, otherwise 0. Several gears with None
        get the same where that is possible. It is never negative then. A number is kept
        as it is, 0 too.

        Measured on the pitch circle: the half thickness is pi / 4 - thinning, in
        modules. On helical teeth the number is the same in the normal section (normal
        module) and in the transverse section (transverse module). Negative makes the
        teeth thicker. The sides cross lower on thinner teeth, so pointed teeth get
        shorter too. One value for all gears, or one for each.
    tip_fillet : float, or one for each gear, default 0.0
        Fillet radius at the tip corners, module coefficient. 0 for none.
        One value for all gears, or one for each.
    tip_chamfer : float, or one for each gear, default 0.0
        Chamfer length at the tip corners, module coefficient. 0 for none.
        Measured along each side of the corner. Not together with tip_fillet. One value
        for all gears, or one for each.
    tip_reduction : float, or one for each gear, default 0.1
        Lowers the tip of pointed teeth, module coefficient.
        It ends up this much below where the sides cross. Negative values do nothing,
        with a warning. One value for all gears, or one for each.
    crowning : float, or one for each gear, default 0.0
        How much the flanks recede at both ends of the width, module coefficient.
        Lead crowning, measured along the normal of each flank. One value for all gears,
        or one for each.
    backlash : float or None, default 0.1
        The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...
        None: what the other parameters give. Otherwise it is reached with thinner
        teeth, on the gears with `thinning` None.
    backlash_type : BacklashType, default "coefficient"
        What `backlash` measures: a module coefficient, mm or radians.
        Always the total play, from touching on one side of the teeth to touching on the
        other.

        - "coefficient": arc on the operating pitch circles, module coefficient. 0.1 at
          module 2 is 0.2 mm, in the normal section of helical teeth.
        - "circumferential": the same arc in mm, in the transverse section.
        - "along_line_of_action": gap between the inactive flanks in mm, in the
          transverse section. Involute teeth only.
        - "normal": the same gap in mm, perpendicular to the teeth, as a feeler gauge
          measures it. Involute teeth only.
        - "angle1": how far gear 1 can turn while gear 2 is held, radians. Pairs only.
        - "angle2": how far gear 2 can turn while gear 1 is held, radians. Pairs only,
          and not for a rack.
    placement : Placement, default Placement()
        Position (mm) and orientation (radians) of the first gear.
        The others are placed relative to it. For a rack pair, see `placed`.
    direction : np.ndarray, default RIGHT
        Where the second gear is, seen from the first one.
        Shape (3,), in world coordinates, any length. It points from the center of the
        first gear to the center of the second one. For bevel gears it points to the
        pitch point, for a planetary set to the first planet.
    turn : float, default 0.0
        How far the gears have turned from `placement`, in tooth pitches.
        Every gear by the same number of teeth, around its own axis. The axes stand
        still, in a planetary set that is the carrier. The first gear turns towards its
        +p for positive values: anti-clockwise, seen from +Z. A rack moves along its
        teeth. See `turned` of the pair or set for other parts that stand still.
    number_of_planets : int, default 3
        Whole number, at least 1.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.
        Larger than its end_chamfer.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each. The reference sections of all gears are at
        the same height.
    bias : float, default 0.0
        Where the planets are turned within the backlash, -1 to 1.
        0 is the middle. 1 and -1 turn every planet around its own axis until its teeth
        touch: the primary flanks with 1 (turned clockwise), the secondary ones with -1.
        The sun, the ring and the carrier stay where they are.

        A planet touches the sun and the ring at the same time if its play is the same
        in both meshes. Otherwise it touches the one with less play, see `planet_play`
        of the set.
    pressure_angle : float, default 20 * PI / 180
        Pressure angle of all gears, radians. In the normal section of helical teeth.
    profile_shift : float or None, or one for each gear, default 0.0
        Profile shifts x, module coefficients.
        Positive makes the teeth thicker. It moves them outwards on the sun and the
        planets, and inwards on the ring. None: calculated for `backlash`, the same on
        all gears with None. With a given `center_distance` it takes two of them, and
        they can differ. One value for all gears, or one for each.
    root_fillet : float or None, or one for each gear, default (None, None, 0.0)
        Root fillet radius, module coefficient.
        None for the sun and the planets: the root a rack cutter generates, with
        undercut on small gears. A radius gives a plain flank down to the root with a
        fillet, 0 leaves the corner sharp. Can't be None for the ring.
    end_chamfer : float, or one for each gear, default 0.0
        Chamfer around the teeth at both end faces, module coefficient.
        Leg length, 0 for none. One value for all gears, or one for each.
    center_distance : float or None, default None
        Distance from the sun to the planets, in mm.
        None: where both meshes have the same backlash.
    helix_angle : float, default 30 * PI / 180
        Helix angle of the sun at the pitch circle, radians.
        The sign is the hand of the teeth. The planets and the ring have the opposite.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.

    Examples
    --------
    >>> planetary = HelicalPlanetarySet((20, 20, 60), 2, 10, helix_angle=np.radians(20))
    >>> round(planetary.center_distance, 4)
    42.5671
    """

    TARGETS: ClassVar = HelicalPlanetaryTargets

    @inputs_of(HelicalPlanetaryTargets)
    def __init__(self, targets: HelicalPlanetaryTargets):
        super().__init__(targets)


@dataclass(eq=False, kw_only=True)
class CycloidPlanetaryTargets(PlanetaryTargets):
    """Inputs of a CycloidPlanetarySet: the ones of the presets and of the set.

    Parameters
    ----------
    number_of_teeth : int, or one for each gear
        Whole numbers, at least 1. One value for all gears, or one for each.
    module : float, default 1.0
        Size of the teeth: the module, in mm.
    width : float, or one for each gear, default 1.0
        Face width in mm, not a module coefficient.
    addendum_coefficient : float, or one for each gear, default 1.0
        Tooth height above the pitch circle, module coefficient.
    dedendum_coefficient : float, or one for each gear, default 1.2
        Tooth depth below the pitch circle, module coefficient.
    thinning : float or None, or one for each gear, default None
        Arc taken off each side of the teeth for backlash, module coefficient.
    tip_fillet : float, or one for each gear, default 0.0
        Fillet radius at the tip corners, module coefficient. 0 for none.
    tip_chamfer : float, or one for each gear, default 0.0
        Chamfer length at the tip corners, module coefficient. 0 for none.
    tip_reduction : float, or one for each gear, default 0.1
        Lowers the tip of pointed teeth, module coefficient.
    crowning : float, or one for each gear, default 0.0
        How much the flanks recede at both ends of the width, module coefficient.
    backlash : float or None, default 0.1
        The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...
    backlash_type : BacklashType, default "coefficient"
        What `backlash` measures: a module coefficient, mm or radians.
    placement : Placement, default Placement()
        Position (mm) and orientation (radians) of the first gear.
    direction : np.ndarray, default RIGHT
        Where the second gear is, seen from the first one.
    turn : float, default 0.0
        How far the gears have turned from `placement`, in tooth pitches.
    number_of_planets : int, default 3
        Whole number, at least 1.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
    bias : float, default 0.0
        Where the planets are turned within the backlash, -1 to 1.
    rolling_radius_planet : float, default 2.0
        Radius of the circle rolling inside the planets, module coefficient.
    rolling_radius_sun : float, default 2.0
        Radius of the circle rolling inside the sun, module coefficient.
    root_fillet : float, or one for each gear, default 0.0
        Fillet radius at the root corners, module coefficient. 0: sharp corners.
    helix_angle : float, default 0.0
        Helix angle of the sun at the pitch circle, radians.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.

    See Also
    --------
    PlanetaryTargets, GearParameters : The other attributes.
    """

    rolling_radius_planet: float = 2.0
    """Radius of the circle rolling inside the planets, module coefficient.

    Inside their pitch circle. It draws the dedendum of the planets, and the addendum of
    the sun and the ring.
    """
    rolling_radius_sun: float = 2.0
    """Radius of the circle rolling inside the sun, module coefficient.

    Inside its pitch circle. It draws the dedendum of the sun and the ring, and the
    addendum of the planets.
    """
    root_fillet: PerGear[float] = PerGear(0.0)
    """Fillet radius at the root corners, module coefficient. 0: sharp corners.

    One value for all gears, or one for each.
    """
    helix_angle: float = 0.0
    """Helix angle of the sun at the pitch circle, radians.

    The sign is the hand of the teeth. The planets and the ring have the opposite. 0 is
    a spur gear.
    """
    herringbone: bool = False
    """True: the helix turns back at the middle of the width, on all gears."""

    GEARS: ClassVar = (CycloidGear, CycloidGear, CycloidRingGear)
    SHARED: ClassVar[tuple[str, ...]] = ("module", "herringbone")
    OPPOSITE: ClassVar[tuple[str, ...]] = ("helix_angle",)

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        addendum, dedendum = self.rolling_radius_planet, self.rolling_radius_sun
        if i == 1:
            addendum, dedendum = dedendum, addendum
        return super()._gear_parameters(i) | {
            "rolling_radius_a": addendum,
            "rolling_radius_d": dedendum,
        }


class CycloidPlanetarySet(PlanetarySet[CycloidPlanetaryTargets]):
    """Planetary set of cycloid gears with straight, helical or herringbone teeth.

    The parameters are the inputs listed below: the ones of a CycloidGear and a
    CycloidRingGear, with one or three values, and the ones that belong to the set. They
    are kept in `targets`, see `GearStage`.

    The center distance is fixed, so the ring needs exactly z_sun + 2 z_planet teeth.
    There are only two rolling circles in the set.

    Parameters
    ----------
    number_of_teeth : int, or one for each gear
        Whole numbers, at least 1. One value for all gears, or one for each.
    module : float, default 1.0
        Size of the teeth: the module, in mm.
        All gears have the same one. The normal module for helical teeth, the transverse
        one at the large end for bevel gears. Inputs that are module coefficients are
        multiplied by it: 0.1 at module 2 is 0.2 mm.
    width : float, or one for each gear, default 1.0
        Face width in mm, not a module coefficient.
        Along the pitch cone for bevel gears. One value for all gears, or one for each.
    addendum_coefficient : float, or one for each gear, default 1.0
        Tooth height above the pitch circle, module coefficient.
        Before any profile shift. One value for all gears, or one for each.
    dedendum_coefficient : float, or one for each gear, default 1.2
        Tooth depth below the pitch circle, module coefficient.
        Before any profile shift. One value for all gears, or one for each.
    thinning : float or None, or one for each gear, default None
        Arc taken off each side of the teeth for backlash, module coefficient.
        None: calculated if `backlash` needs it, otherwise 0. Several gears with None
        get the same where that is possible. It is never negative then. A number is kept
        as it is, 0 too.

        Measured on the pitch circle: the half thickness is pi / 4 - thinning, in
        modules. On helical teeth the number is the same in the normal section (normal
        module) and in the transverse section (transverse module). Negative makes the
        teeth thicker. The sides cross lower on thinner teeth, so pointed teeth get
        shorter too. One value for all gears, or one for each.
    tip_fillet : float, or one for each gear, default 0.0
        Fillet radius at the tip corners, module coefficient. 0 for none.
        One value for all gears, or one for each.
    tip_chamfer : float, or one for each gear, default 0.0
        Chamfer length at the tip corners, module coefficient. 0 for none.
        Measured along each side of the corner. Not together with tip_fillet. One value
        for all gears, or one for each.
    tip_reduction : float, or one for each gear, default 0.1
        Lowers the tip of pointed teeth, module coefficient.
        It ends up this much below where the sides cross. Negative values do nothing,
        with a warning. One value for all gears, or one for each.
    crowning : float, or one for each gear, default 0.0
        How much the flanks recede at both ends of the width, module coefficient.
        Lead crowning, measured along the normal of each flank. One value for all gears,
        or one for each.
    backlash : float or None, default 0.1
        The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...
        None: what the other parameters give. Otherwise it is reached with thinner
        teeth, on the gears with `thinning` None.
    backlash_type : BacklashType, default "coefficient"
        What `backlash` measures: a module coefficient, mm or radians.
        Always the total play, from touching on one side of the teeth to touching on the
        other.

        - "coefficient": arc on the operating pitch circles, module coefficient. 0.1 at
          module 2 is 0.2 mm, in the normal section of helical teeth.
        - "circumferential": the same arc in mm, in the transverse section.
        - "along_line_of_action": gap between the inactive flanks in mm, in the
          transverse section. Involute teeth only.
        - "normal": the same gap in mm, perpendicular to the teeth, as a feeler gauge
          measures it. Involute teeth only.
        - "angle1": how far gear 1 can turn while gear 2 is held, radians. Pairs only.
        - "angle2": how far gear 2 can turn while gear 1 is held, radians. Pairs only,
          and not for a rack.
    placement : Placement, default Placement()
        Position (mm) and orientation (radians) of the first gear.
        The others are placed relative to it. For a rack pair, see `placed`.
    direction : np.ndarray, default RIGHT
        Where the second gear is, seen from the first one.
        Shape (3,), in world coordinates, any length. It points from the center of the
        first gear to the center of the second one. For bevel gears it points to the
        pitch point, for a planetary set to the first planet.
    turn : float, default 0.0
        How far the gears have turned from `placement`, in tooth pitches.
        Every gear by the same number of teeth, around its own axis. The axes stand
        still, in a planetary set that is the carrier. The first gear turns towards its
        +p for positive values: anti-clockwise, seen from +Z. A rack moves along its
        teeth. See `turned` of the pair or set for other parts that stand still.
    number_of_planets : int, default 3
        Whole number, at least 1.
    rim_thickness : float, default 1.0
        Material outside of the dedendum of the ring, module coefficient.
        Larger than its end_chamfer.
    anchor : float, or one for each gear, default 0.0
        Where the reference section is along the width, 0 to 1.
        0 is the bottom face, 0.5 the middle, 1 the top face. Values outside of 0 to 1
        put it next to the gear. The reference section lies in the XY plane of the gear,
        with a tooth centered on the X axis. It is meant to be the one to mesh with. One
        value for all gears, or one for each. The reference sections of all gears are at
        the same height.
    bias : float, default 0.0
        Where the planets are turned within the backlash, -1 to 1.
        0 is the middle. 1 and -1 turn every planet around its own axis until its teeth
        touch: the primary flanks with 1 (turned clockwise), the secondary ones with -1.
        The sun, the ring and the carrier stay where they are.

        A planet touches the sun and the ring at the same time if its play is the same
        in both meshes. Otherwise it touches the one with less play, see `planet_play`
        of the set.
    rolling_radius_planet : float, default 2.0
        Radius of the circle rolling inside the planets, module coefficient.
        Inside their pitch circle. It draws the dedendum of the planets, and the
        addendum of the sun and the ring.
    rolling_radius_sun : float, default 2.0
        Radius of the circle rolling inside the sun, module coefficient.
        Inside its pitch circle. It draws the dedendum of the sun and the ring, and the
        addendum of the planets.
    root_fillet : float, or one for each gear, default 0.0
        Fillet radius at the root corners, module coefficient. 0: sharp corners.
        One value for all gears, or one for each.
    helix_angle : float, default 0.0
        Helix angle of the sun at the pitch circle, radians.
        The sign is the hand of the teeth. The planets and the ring have the opposite. 0
        is a spur gear.
    herringbone : bool, default False
        True: the helix turns back at the middle of the width, on all gears.

    Examples
    --------
    >>> planetary = CycloidPlanetarySet((12, 18, 48), 2, 5, rolling_radius_planet=4.5)
    >>> sun, planets, ring = planetary.gears()
    >>> sun.nominal.rolling_radius_a, ring.nominal.rolling_radius_a
    (4.5, 4.5)
    """

    TARGETS: ClassVar = CycloidPlanetaryTargets

    @inputs_of(CycloidPlanetaryTargets)
    def __init__(self, targets: CycloidPlanetaryTargets):
        super().__init__(targets)
