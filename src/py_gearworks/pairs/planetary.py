"""Planetary sets: a sun, planets and a ring, generated from one set of inputs."""

import warnings
from dataclasses import KW_ONLY, dataclass
from typing import Any, ClassVar, Literal, TypeVar

import numpy as np

import py_gearworks.gearmath.planetary as plm
from py_gearworks.defs import PI
from py_gearworks.engine.domain import Placement
from py_gearworks.fit_defs import CurveFitOptions, SurfaceFitOptions
from py_gearworks.mesh import PlanetaryMesh
from py_gearworks.mesh.base import check_bias
from py_gearworks.pairs.base import GearParameters, PerGear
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
    thinner teeth on all three gears, on top of `thinning`. `direction` points from the
    sun to the first planet, and `placement` is the one of the sun.

    See Also
    --------
    GearParameters : The other attributes.
    """

    _: KW_ONLY
    number_of_planets: int = 3
    """Whole number, at least 1."""
    rim_thickness: float = 1.0
    """Material outside of the dedendum of the ring.

    Module coefficient, larger than its end_chamfer.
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

    0 is the middle. 1 and -1 turn every planet around its own axis, in the positive or
    negative direction, until its teeth touch. The sun, the ring and the carrier stay
    where they are.

    A planet touches the sun and the ring at the same time if its play is the same in
    both meshes. Otherwise it touches the one with less play, see `planet_play` of the
    set.
    """

    def _placed_mesh(self) -> PlanetaryMesh:
        check_bias(self.bias)
        mesh = self._unplaced_mesh()
        mesh.sun.placement = self.placement
        placements = mesh.planet_placements(self.direction)
        for planet, placement in zip(mesh.planets, placements, strict=True):
            planet.placement = placement
        mesh.ring.placement = mesh.ring_placement()
        # last: the ring is placed on a planet in the middle of its play
        turned = Placement(yaw=self.bias * mesh.planet_play / 2)
        for planet in mesh.planets:
            planet.placement = planet.placement * turned
        return mesh

    def _unplaced_mesh(self) -> PlanetaryMesh:
        if self.backlash is None:
            return self._mesh_with(0.0)
        if self.backlash_type in ("angle1", "angle2"):
            raise ValueError(
                "The two meshes of a planetary set have different play angles, give "
                "the backlash as a coefficient or a length."
            )
        with warnings.catch_warnings():
            # the final mesh repeats them if they still hold
            warnings.simplefilter("ignore")
            draft = self._mesh_with(0.0)
        at_sun, at_ring = (
            backlash.thinning_for(
                backlash.to_circumferential(self.backlash_type, self.backlash)
            )
            for backlash in (draft.sun_planet.backlash, draft.planet_ring.backlash)
        )
        # each is the sum of two gears. If they are equal, all gears get the same.
        planet = (at_sun + at_ring) / 4
        return self._mesh_with((at_sun - planet, planet, at_ring - planet))

    def _mesh_with(self, extra_thinning) -> PlanetaryMesh:
        """Mesh of the gears with some thinning added: the same for all, or for each."""
        count = self.number_of_planets
        if int(count) != count or count < 1:
            raise ValueError(
                f"number_of_planets has to be a whole number >= 1: {count}."
            )
        at_sun, at_planet, at_ring = np.broadcast_to(extra_thinning, 3)
        return PlanetaryMesh(
            self._make_gear(0, float(at_sun)),
            [self._make_gear(1, float(at_planet)) for _ in range(int(count))],
            self._make_gear(2, float(at_ring)),
        )

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        own = {"rim_thickness": self.rim_thickness} if i == 2 else {}
        return super()._gear_parameters(i) | own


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

    def gears(self) -> tuple[PresetGear, tuple[PresetGear, ...], PresetGear]:
        """Generate the gears in their places: sun, planets, ring.

        New ones on every call: changing them doesn't change this object.
        """
        mesh = self._targets._placed_mesh()
        return mesh.sun, mesh.planets, mesh.ring

    def build_parts(
        self,
        curve_options: CurveFitOptions | None = None,
        surface_options: SurfaceFitOptions | None = None,
    ) -> tuple:
        """Build the gears as build123d Parts, in their places.

        Parameters
        ----------
        curve_options : CurveFitOptions or None
            Accuracy of the profile curves. None: the default fit, or a finer one if the
            profile changes along the width.
        surface_options : SurfaceFitOptions or None
            Accuracy of the tooth surfaces along the width. None: the default fit.

        Returns
        -------
        sun : Part
        planets : tuple of Part
            Copies of one part.
        ring : Part
        """
        from py_gearworks.output.cad import to_location

        options = {"curve_options": curve_options, "surface_options": surface_options}
        sun, planets, ring = self.gears()
        placements = [planet.placement for planet in planets]
        planets[0].placement = Placement()
        part = planets[0].build_part(**options)
        return (
            sun.build_part(**options),
            tuple(part.moved(to_location(placement)) for placement in placements),
            ring.build_part(**options),
        )

    @property
    def sun_planet(self) -> CylindricalResults:
        """Results of the mesh of the sun (gear 1) and the first planet (gear 2)."""
        return CylindricalResults(self._mesh.sun_planet)

    @property
    def planet_ring(self) -> CylindricalResults:
        """Results of the mesh of the first planet (gear 1) and the ring (gear 2)."""
        return CylindricalResults(self._mesh.planet_ring)

    @property
    def center_distance(self) -> float:
        """Distance from the sun to the planets, a real length. For both meshes."""
        return self._mesh.center_distance

    @property
    def thinning(self) -> tuple[float, float, float]:
        """Thinning of the teeth of the sun, the planets and the ring.

        Module coefficients. The one in `targets`, and what was added to reach the
        backlash.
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

    See Also
    --------
    PlanetaryTargets, GearParameters : The other attributes.
    """

    pressure_angle: float = 20 * PI / 180
    """Pressure angle of all gears, radians. In the normal section of helical teeth."""
    profile_shift: PerGear[float] = PerGear(0.0)
    """Profile shift coefficients x.

    Positive makes the teeth thicker. It moves them outwards on the sun and the planets,
    and inwards on the ring. One value for all gears, or one for each.
    """
    root_fillet: PerGear[float | None] = PerGear((None, None, 0.0))
    """Root fillet radius, module coefficient.

    None for the sun and the planets: the root a rack cutter generates, with undercut on
    small gears. A radius gives a plain flank down to the root with a fillet, 0 leaves
    the corner sharp. Can't be None for the ring.
    """
    end_chamfer: PerGear[float] = PerGear(0.0)
    """Chamfer around the teeth at both end faces, 0 for none.

    Module coefficient. One value for all gears, or one for each.
    """
    center_distance: float | None = None
    """Distance from the sun to the planets, a real length.

    None: where both meshes have the same backlash before the teeth get thinner for
    `backlash`.
    """

    SHARED: ClassVar[tuple[str, ...]] = ("module", "pressure_angle")

    def _mesh_with(self, extra_thinning) -> PlanetaryMesh:
        mesh = super()._mesh_with(extra_thinning)
        if self.center_distance is not None:
            mesh.center_distance = self.center_distance
        return mesh


InvoluteTargetsT = TypeVar("InvoluteTargetsT", bound=InvolutePlanetaryTargets)


class InvolutePlanetarySet(PlanetarySet[InvoluteTargetsT]):
    """A planetary set with involute teeth. The base of the involute sets.

    See Also
    --------
    PlanetarySet : The other results.
    """

    @property
    def sun_planet(self) -> InvoluteResults:
        """Results of the mesh of the sun (gear 1) and the first planet (gear 2)."""
        return InvoluteResults(self._mesh.sun_planet)

    @property
    def planet_ring(self) -> InvoluteResults:
        """Results of the mesh of the first planet (gear 1) and the ring (gear 2)."""
        return InvoluteResults(self._mesh.planet_ring)


@dataclass(eq=False, kw_only=True)
class SpurPlanetaryTargets(InvolutePlanetaryTargets):
    """Inputs of a SpurPlanetarySet: the ones of the presets and of the set.

    See Also
    --------
    InvolutePlanetaryTargets, PlanetaryTargets, GearParameters : The attributes.
    """

    GEARS: ClassVar = (SpurGear, SpurGear, SpurRingGear)


class SpurPlanetarySet(InvolutePlanetarySet[SpurPlanetaryTargets]):
    """Planetary set of involute gears with straight teeth.

    The parameters are the inputs described in SpurPlanetaryTargets: the ones of a
    SpurGear and a SpurRingGear, with one or three values, and the ones that belong to
    the set. They are kept in `targets`, see `GearStage`.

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

    The parameters are the inputs described in HelicalPlanetaryTargets: the ones of a
    HelicalGear and a HelicalRingGear, with one or three values, and the ones that
    belong to the set. They are kept in `targets`, see `GearStage`.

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

    See Also
    --------
    PlanetaryTargets, GearParameters : The other attributes.
    """

    rolling_radius_planet: float = 2.0
    """Radius of the circle that rolls inside the pitch circle of the planets.

    Module coefficient. It draws the dedendum of the planets, and the addendum of the
    sun and the ring.
    """
    rolling_radius_sun: float = 2.0
    """Radius of the circle that rolls inside the pitch circle of the sun.

    Module coefficient. It draws the dedendum of the sun and the ring, and the addendum
    of the planets.
    """
    root_fillet: PerGear[float] = PerGear(0.0)
    """Fillet radius at the root corners, 0 leaves them sharp.

    Module coefficient. One value for all gears, or one for each.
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

    The parameters are the inputs described in CycloidPlanetaryTargets: the ones of a
    CycloidGear and a CycloidRingGear, with one or three values, and the ones that
    belong to the set. They are kept in `targets`, see `GearStage`.

    The center distance is fixed, so the ring needs exactly z_sun + 2 z_planet teeth.
    There are only two rolling circles in the set.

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
