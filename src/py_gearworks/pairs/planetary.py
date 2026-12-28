"""Planetary sets: the parameters of a sun, planets and a ring, which generate them."""

import warnings
from dataclasses import KW_ONLY, dataclass
from typing import Any, ClassVar

import numpy as np

import py_gearworks.gearmath.planetary as plm
from py_gearworks.defs import PI
from py_gearworks.engine.domain import Placement
from py_gearworks.mesh import PlanetaryMesh
from py_gearworks.pairs.base import GearParameters, PerGear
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
class PlanetarySet(GearParameters):
    """The parameters of a planetary set. The base of the planetary classes.

    Works like a pair, with three gears: sun, planet and ring. "Per gear" parameters
    take one value for all, or three values in this order. The planets are all the same.

    The planets are spaced as evenly as the teeth allow: exactly if z_sun + z_ring can
    be divided by their number, otherwise at the closest places where they fit.

    `backlash` is the one of both meshes, sun-planet and planet-ring. It is reached with
    thinner teeth on all three gears, on top of `thinning`. `direction` points from the
    sun to the first planet, and `placement` is the one of the sun.

    Attributes
    ----------
    number_of_planets : int
    rim_thickness : float
        Of the ring, see RingNominal.
    anchor : float, per gear
        See HelixNominal. The reference sections of all gears are at the same height.

    See Also
    --------
    GearParameters : The other attributes, and how to use them.
    """

    _: KW_ONLY
    number_of_planets: int = 3
    rim_thickness: float = 1.0
    anchor: PerGear[float] = PerGear(0.0)

    def mesh(self) -> PlanetaryMesh:
        """Generate the gears in their places, with the calculated values of the set.

        The result has `sun`, `planets` and `ring`, the `center_distance`, and the two
        meshes `sun_planet` and `planet_ring` with their backlash. It is a result:
        changing it doesn't change the set.
        """
        mesh = self._unplaced_mesh()
        mesh.sun.placement = self.placement
        placements = mesh.planet_placements(self.direction)
        for planet, placement in zip(mesh.planets, placements, strict=True):
            planet.placement = placement
        mesh.ring.placement = mesh.ring_placement()
        return mesh

    def gears(self) -> tuple[PresetGear, tuple[PresetGear, ...], PresetGear]:
        """Generate the gears in their places: sun, planets, ring."""
        mesh = self.mesh()
        return mesh.sun, mesh.planets, mesh.ring

    def build_parts(self, curve_options=None, surface_options=None) -> tuple:
        """Generate the gears and build them as build123d Parts, in their places.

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

    def planet_angles(self) -> np.ndarray:
        """Angles of the planets from the first one, radians. Shape (N,)."""
        z_sun, _, z_ring = self.number_of_teeth
        return plm.planet_angles(z_sun, z_ring, self.number_of_planets)

    def speeds(
        self,
        *,
        sun: float | None = None,
        ring: float | None = None,
        carrier: float | None = None,
    ) -> plm.PlanetarySpeeds:
        """Speeds of all members from two of them, 0 for a fixed one. In any unit.

        ``speeds(sun=1000, ring=0).carrier`` is the output of the most common drive.
        """
        return plm.planetary_speeds(
            *self.number_of_teeth, sun=sun, ring=ring, carrier=carrier
        )

    def ratio(
        self, driver: str = "sun", driven: str = "carrier", fixed: str = "ring"
    ) -> float:
        """Return the turns of the driver for one turn of the driven member.

        Negative if they turn in opposite directions. The members are "sun", "ring" and
        "carrier"; `driven` can be "planet" too.
        """
        return plm.planetary_ratio(*self.number_of_teeth, driver, driven, fixed)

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


@dataclass(eq=False, kw_only=True)
class InvolutePlanetarySet(PlanetarySet):
    """Shared by SpurPlanetarySet and HelicalPlanetarySet.

    The ring normally has z_sun + 2 z_planet teeth. Other counts work with profile
    shifts: x_sun + 2 x_planet + x_ring has to be about (z_ring - z_sun) / 2 - z_planet.

    Attributes
    ----------
    pressure_angle : float
        Radians.
    profile_shift : float, per gear
        On the ring, positive is inwards and makes its teeth thicker.
    root_fillet : float or None, per gear
        See InvoluteNominal. Can't be None for the ring.
    end_chamfer : float, per gear
        See CylindricalNominal.
    center_distance : float or None
        From the sun to the planets, real length. None: where both meshes have the same
        backlash before the teeth get thinner for `backlash`.
    backlash_type : str
        "along_line_of_action" or "normal", see InvolutePair, besides the ones of
        GearParameters.

    See Also
    --------
    PlanetarySet, GearParameters : The other attributes.
    """

    pressure_angle: float = 20 * PI / 180
    profile_shift: PerGear[float] = PerGear(0.0)
    root_fillet: PerGear[float | None] = PerGear((None, None, 0.0))
    end_chamfer: PerGear[float] = PerGear(0.0)
    center_distance: float | None = None

    SHARED: ClassVar[tuple[str, ...]] = ("module", "pressure_angle")

    def _mesh_with(self, extra_thinning) -> PlanetaryMesh:
        mesh = super()._mesh_with(extra_thinning)
        if self.center_distance is not None:
            mesh.center_distance = self.center_distance
        return mesh


@dataclass(eq=False, kw_only=True)
class SpurPlanetarySet(InvolutePlanetarySet):
    """Planetary set of involute gears with straight teeth.

    The parameters are the ones of a SpurGear and a SpurRingGear, with one or three
    values, and the ones that belong to the set. See InvolutePlanetarySet and
    PlanetarySet.

    Examples
    --------
    >>> planetary = SpurPlanetarySet((20, 20, 60), module=2, width=10)
    >>> planetary.ratio()
    4.0
    >>> planetary.speeds(sun=1000, ring=0).carrier
    250.0
    >>> planetary.number_of_planets = 4
    >>> sun, planets, ring = planetary.gears()
    >>> len(planets), round(float(planets[2].placement.x), 6)
    (4, -40.0)
    >>> sun_part, planet_parts, ring_part = planetary.build_parts()  # doctest: +SKIP
    """

    GEARS: ClassVar = (SpurGear, SpurGear, SpurRingGear)


@dataclass(eq=False, kw_only=True)
class HelicalPlanetarySet(InvolutePlanetarySet):
    """Planetary set of involute gears with helical or herringbone teeth.

    The parameters are the ones of a HelicalGear and a HelicalRingGear, with one or
    three values, and the ones that belong to the set. See InvolutePlanetarySet and
    PlanetarySet.

    Attributes
    ----------
    helix_angle : float
        Of the sun, radians. The planets and the ring have the opposite.
    herringbone : bool

    Examples
    --------
    >>> planetary = HelicalPlanetarySet((20, 20, 60), 2, 10, helix_angle=np.radians(20))
    >>> round(planetary.mesh().center_distance, 4)
    42.5671
    """

    helix_angle: float = 30 * PI / 180
    herringbone: bool = False

    GEARS: ClassVar = (HelicalGear, HelicalGear, HelicalRingGear)
    SHARED: ClassVar[tuple[str, ...]] = (*InvolutePlanetarySet.SHARED, "herringbone")
    OPPOSITE: ClassVar[tuple[str, ...]] = ("helix_angle",)


@dataclass(eq=False, kw_only=True)
class CycloidPlanetarySet(PlanetarySet):
    """Planetary set of cycloid gears with straight, helical or herringbone teeth.

    The parameters are the ones of a CycloidGear and a CycloidRingGear, with one or
    three values, and the ones that belong to the set, see PlanetarySet. The center
    distance is fixed, so the ring needs exactly z_sun + 2 z_planet teeth.

    There are only two rolling circles in the set.

    Attributes
    ----------
    rolling_radius_planet : float
        Radius of the circle that rolls inside the pitch circle of the planets, module
        coefficient. It draws the dedendum of the planets, and the addendum of the sun
        and the ring.
    rolling_radius_sun : float
        Radius of the circle that rolls inside the pitch circle of the sun, module
        coefficient. It draws the dedendum of the sun and the ring, and the addendum of
        the planets.
    root_fillet : float, per gear
        See CycloidNominal.
    helix_angle : float
        Of the sun, radians. The planets and the ring have the opposite.
    herringbone : bool

    See Also
    --------
    PlanetarySet, GearParameters : The other attributes.

    Examples
    --------
    >>> planetary = CycloidPlanetarySet((12, 18, 48), 2, 5, rolling_radius_planet=4.5)
    >>> sun, planets, ring = planetary.gears()
    >>> sun.nominal.rolling_radius_a, ring.nominal.rolling_radius_a
    (4.5, 4.5)
    """

    rolling_radius_planet: float = 2.0
    rolling_radius_sun: float = 2.0
    root_fillet: PerGear[float] = PerGear(0.0)
    helix_angle: float = 0.0
    herringbone: bool = False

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
