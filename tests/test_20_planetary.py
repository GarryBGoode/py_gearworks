"""Ring gear presets, planetary sets and their calculations."""

import copy
import inspect
import itertools
import warnings

import numpy as np
import pytest
from test_17_mesh import placed, polygon

import py_gearworks.gearmath.planetary as plm
from py_gearworks.defs import UP
from py_gearworks.engine import Placement
from py_gearworks.mesh import PlanetaryMesh
from py_gearworks.output import cad
from py_gearworks.pairs import (
    CycloidPlanetarySet,
    CylindricalResults,
    HelicalPlanetarySet,
    InvoluteResults,
    SpurPlanetarySet,
)
from py_gearworks.presets import (
    CycloidRingGear,
    HelicalRingGear,
    SpurGear,
    SpurRingGear,
)

BETA = np.radians(20)
TILT = Placement(1, 2, 3, roll=0.5, pitch=-0.8, yaw=0.2)

SETS = {
    # even spacing is not possible with 82 / 3
    "spur": lambda **kw: SpurPlanetarySet((21, 20, 61), 2, 5, **kw),
    # a planet with one tooth less, made up with profile shifts
    "shifted": lambda **kw: SpurPlanetarySet(
        (18, 20, 60),
        2,
        5,
        profile_shift=(0.4, 0.4, -0.2),
        number_of_planets=4,
        **kw,
    ),
    "helical": lambda **kw: HelicalPlanetarySet(
        (20, 21, 62), 2, (10, 8, 12), helix_angle=BETA, anchor=0.5, **kw
    ),
    "cycloid": lambda **kw: CycloidPlanetarySet(
        (12, 18, 48),
        2,
        5,
        rolling_radius_planet=4.5,
        rolling_radius_sun=2.5,
        **kw,
    ),
}
every_set = pytest.mark.parametrize("make", SETS.values(), ids=SETS.keys())


# --- ring presets -----------------------------------------------------------------


@pytest.mark.parametrize("shift", [0.0, 0.3, -0.3, 1.2])
def test_ring_dimensions(shift):
    """Addendum inwards, dedendum and rim outwards, positive shift inwards."""
    ring = SpurRingGear(60, module=2, width=5, profile_shift=shift, rim_thickness=1.1)
    for w in (0, 1):
        limits = ring.section_at(w).domain.h_limits
        assert limits.h_a == pytest.approx(1 + shift)
        assert limits.h_d == pytest.approx(-1.2 + shift)
        assert limits.h_o == pytest.approx(-1.2 + shift - 1.1)


@pytest.mark.parametrize(
    "ring",
    [
        SpurRingGear(
            50, module=2, width=8, end_chamfer=0.2, tip_fillet=0.1, root_fillet=0.2
        ),
        SpurRingGear(50, module=2, width=8, crowning=0.02, profile_shift=0.2),
        HelicalRingGear(50, module=2, width=10, helix_angle=BETA, herringbone=True),
        CycloidRingGear(40, module=2, width=8, root_fillet=0.2, tip_chamfer=0.1),
        CycloidRingGear(40, module=2, width=8, helix_angle=BETA, crowning=0.01),
    ],
    ids=["chamfer", "crowning", "herringbone", "cycloid", "helical cycloid"],
)
def test_ring_solids(ring):
    part = ring.build_part()
    assert cad.is_valid(part)
    assert len(part.solids()) == 1
    r_o = -(ring.section.domain.r + ring.section_at(0.5).domain.h_limits.h_o)
    assert part.bounding_box().max.X == pytest.approx(r_o * ring.scale, rel=1e-5)


def test_ring_validation():
    with pytest.raises(NotImplementedError, match="generated root"):
        SpurRingGear(60, root_fillet=None)
    with pytest.raises(ValueError, match="rim_thickness"):
        SpurRingGear(60, rim_thickness=0)
    with pytest.raises(ValueError, match="center"):
        SpurRingGear(2)
    with pytest.raises(ValueError, match="rolling_radius_a"):
        CycloidRingGear(20, rolling_radius_a=10)
    # rolls on the outside, any size works
    CycloidRingGear(20, rolling_radius_d=10)


# --- speeds and positions ---------------------------------------------------------


@pytest.mark.parametrize(
    "driver, driven, fixed, expected",
    [
        ("sun", "carrier", "ring", 1 + 60 / 20),
        ("carrier", "sun", "ring", 1 / (1 + 60 / 20)),
        ("ring", "carrier", "sun", 1 + 20 / 60),
        ("carrier", "ring", "sun", 1 / (1 + 20 / 60)),
        ("sun", "ring", "carrier", -60 / 20),
        ("ring", "sun", "carrier", -20 / 60),
        ("sun", "planet", "carrier", -20 / 20),
        ("ring", "planet", "carrier", 20 / 60),
    ],
)
def test_ratios(driver, driven, fixed, expected):
    """Textbook ratios."""
    ratio = plm.planetary_ratio(20, 20, 60, driver, driven, fixed)
    assert ratio == pytest.approx(expected)


def test_speeds():
    speeds = plm.planetary_speeds(18, 20, 60, sun=3.0, ring=-1.0)
    # rolling at both pitch points, seen from the carrier
    sun, planet, ring = (
        speed - speeds.carrier for speed in (speeds.sun, speeds.planet, speeds.ring)
    )
    assert 18 * sun == pytest.approx(-20 * planet)
    assert 60 * ring == pytest.approx(20 * planet)
    same = plm.planetary_speeds(18, 20, 60, sun=3.0, carrier=speeds.carrier)
    assert same.ring == pytest.approx(-1)
    for given in ({"sun": 1}, {"sun": 1, "ring": 0, "carrier": 1}):
        with pytest.raises(ValueError, match="exactly two"):
            plm.planetary_speeds(18, 20, 60, **given)
    for names in (("sun", "sun", "ring"), ("sun", "carrier", "planet")):
        with pytest.raises(ValueError, match="different ones"):
            plm.planetary_ratio(18, 20, 60, *names)


# --- sets -------------------------------------------------------------------------


@every_set
def test_every_planet_meshes(make):
    """No overlap anywhere, and contact on both sides after turning a planet."""
    planetary = make(direction=(0.6, 0.8, 0), placement=Placement(3, -2, 0, yaw=0.3))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        mesh = planetary._mesh
    height = 1.0
    outlines = {
        id(gear): polygon(gear, height)
        for gear in (mesh.sun, mesh.planets[0], mesh.ring)
    }
    sun, ring = (placed(outlines[id(g)], g.placement) for g in (mesh.sun, mesh.ring))
    np.testing.assert_allclose(
        mesh.ring.placement.translation, mesh.sun.placement.translation, atol=1e-9
    )
    half_play = (
        mesh.sun_planet.backlash.angle2 / 2,
        mesh.planet_ring.backlash.angle1 / 2,
    )
    for planet in mesh.planets:
        p = planet.placement
        for mate, play in zip((sun, ring), half_play, strict=True):

            def turned(angle, p=p):
                moved = Placement(p.x, p.y, p.z, yaw=p.yaw + angle)
                return placed(outlines[id(mesh.planets[0])], moved)

            assert turned(0).distance(mate) > 0.04
            for side in (-1, 1):
                touching = turned(side * play)
                assert touching.distance(mate) < 5e-4
                assert touching.intersection(mate).area < 5e-5
                assert turned(1.1 * side * play).intersection(mate).area > 2e-4


@every_set
def test_bias(make):
    """The planets touch at 1 and -1, and nothing else moves."""
    place = {"direction": (0.6, 0.8, 0), "placement": Placement(3, -2, 0, yaw=0.3)}
    middle = make(**place).gears()
    height = 1.0
    planet = polygon(middle[1][0], height)
    mates = [placed(polygon(g, height), g.placement) for g in (middle[0], middle[2])]
    for bias in (-1, 0.5, 1):
        planetary = make(**place, bias=bias)
        sun, planets, ring = planetary.gears()
        assert (sun.placement, ring.placement) == (
            middle[0].placement,
            middle[2].placement,
        )
        angle = -bias * planetary.planet_play / 2
        for turned, before in zip(planets, middle[1], strict=True):
            np.testing.assert_allclose(turned.center, before.center, atol=1e-12)
            relative = before.placement.invert() * turned.placement
            assert relative.yaw == pytest.approx(angle)
            gaps = [placed(planet, turned.placement).distance(m) for m in mates]
            if abs(bias) < 1:
                assert min(gaps) > 0.02
            else:
                assert min(gaps) < 5e-4
                # the other mesh has nearly the same play
                assert max(gaps) < 0.02
                for mate in mates:
                    common = placed(planet, turned.placement).intersection(mate)
                    assert common.area < 5e-5


@every_set
@pytest.mark.parametrize("fixed", [None, "carrier", "sun", "ring"])
def test_turned(make, fixed):
    """All members turn as `speeds` says, and stay in mesh."""
    planetary = make(direction=(0.6, 0.8, 0), placement=Placement(3, -2, 1, yaw=0.3))
    z_sun = planetary.targets.number_of_teeth[0]
    turn = 2.3
    turned = planetary.turned(turn, fixed=fixed)
    # the sun relative to the carrier
    angle = turn * 2 * np.pi / z_sun
    if fixed == "sun":
        speeds = planetary.speeds(sun=0, carrier=-1)
    else:
        speeds = planetary.speeds(**{"sun": 1, fixed or "carrier": 0})
    speeds = {
        name: getattr(speeds, name) * angle / (speeds.sun - speeds.carrier)
        for name in ("sun", "planet", "ring", "carrier")
    }
    sun, planets, ring = planetary.gears()
    sun_after, planets_after, ring_after = turned.gears()

    def angle_of(vector):
        return np.arctan2(vector[1], vector[0])

    def same_angle(a, b):
        assert np.cos(a - b) == pytest.approx(1, abs=1e-12)

    for before, after, name in [
        (sun, sun_after, "sun"),
        (ring, ring_after, "ring"),
        *((b, a, "planet") for b, a in zip(planets, planets_after, strict=True)),
    ]:
        motion = (
            after.placement.rotation_matrix() @ before.placement.rotation_matrix().T
        )
        same_angle(np.arctan2(motion[1, 0], motion[0, 0]), speeds[name])
    np.testing.assert_allclose(ring_after.center, sun.center, atol=1e-9)
    np.testing.assert_allclose(sun_after.center, sun.center, atol=1e-9)
    for before, after in zip(planets, planets_after, strict=True):
        arms = [gear.center - sun.center for gear in (before, after)]
        same_angle(angle_of(arms[1]) - angle_of(arms[0]), speeds["carrier"])
    for name in ("sun_planet", "planet_ring"):
        gaps = [
            np.nanmean(side.gap)
            for stage in (planetary, turned)
            for side in getattr(stage, name).contact.crossings()
        ]
        assert gaps == pytest.approx([gaps[0]] * 4, rel=0.05)


def test_bias_shows_the_backlash():
    """The gap on the open side of the teeth is the normal backlash."""
    planetary = SpurPlanetarySet((20, 20, 60), 2, 5, bias=1)
    sun, planets, _ = planetary.gears()
    turn = Placement(yaw=planetary.planet_play)
    planet = polygon(planets[0], 1.0)
    # back to the other side: the flanks move by the backlash along their normal
    open_side = placed(planet, planets[0].placement * turn)
    assert open_side.distance(placed(polygon(sun, 1.0), sun.placement)) < 5e-4
    radius = 20 * np.cos(np.radians(20))
    normal = planetary.sun_planet.backlash.normal
    assert planetary.planet_play * radius == pytest.approx(normal)


def test_large_bias_warns():
    with pytest.warns(UserWarning, match="bias of 1.5"):
        SpurPlanetarySet((20, 20, 60), 2, 5, bias=1.5)


@every_set
def test_results(make):
    """Of the whole set and of each mesh. They don't depend on the bias."""
    planetary = make()
    mesh = planetary._mesh
    involute = not isinstance(planetary, CycloidPlanetarySet)
    kind = InvoluteResults if involute else CylindricalResults
    for own, expected in (
        (planetary.sun_planet, mesh.sun_planet),
        (planetary.planet_ring, mesh.planet_ring),
    ):
        assert type(own) is kind
        assert own.center_distance == planetary.center_distance
        assert own.backlash.coefficient == pytest.approx(0.1)
        assert own.ratio == expected.ratio
        assert own.contact.transverse_ratio() > 1
        assert own.build_contact_curves(0).circles[0].tip.radius > 0
    sun, planets, ring = planetary.gears()
    gears = (sun, planets[0], ring)
    assert list(planetary.thinning) == [gear.nominal.thinning for gear in gears]
    assert len(planetary.planet_angles) == planetary.targets.number_of_planets
    assert planetary.max_number_of_planets >= len(planets)

    path = planetary.planet_ring.contact.path()[0](0.5)
    ratio = planetary.planet_ring.contact.transverse_ratio()
    planetary.targets.bias = 1
    np.testing.assert_allclose(
        planetary.planet_ring.contact.path()[0](0.5), path, atol=1e-9
    )
    assert planetary.planet_ring.contact.transverse_ratio() == pytest.approx(ratio)
    # the results follow the targets, and can't be set
    planetary.targets.module = 3
    assert planetary.center_distance == pytest.approx(1.5 * mesh.center_distance)
    with pytest.raises(AttributeError, match=r"targets\.module"):
        planetary.module = 2
    with pytest.raises(AttributeError):
        planetary.sun_planet.center_distance = 50
    assert copy.copy(planetary).center_distance == planetary.center_distance


@pytest.mark.parametrize(
    "cls", [SpurPlanetarySet, HelicalPlanetarySet, CycloidPlanetarySet]
)
def test_constructor_shows_the_inputs(cls):
    parameters = inspect.signature(cls).parameters
    assert parameters == inspect.signature(cls.TARGETS).parameters
    assert "bias" in parameters


@every_set
def test_set_backlash(make):
    """The same in both meshes, at one center distance."""
    planetary = make()
    mesh = planetary._mesh
    for pair in (mesh.sun_planet, mesh.planet_ring):
        assert pair.backlash.coefficient == pytest.approx(0.1)
        assert pair.backlash.center_distance == pytest.approx(mesh.center_distance)
    planetary.targets.backlash, planetary.targets.backlash_type = 0.3, "circumferential"
    mesh = planetary._mesh
    assert mesh.sun_planet.backlash.circumferential == pytest.approx(0.3)
    assert mesh.planet_ring.backlash.circumferential == pytest.approx(0.3)
    planetary.targets.backlash_type = "angle1"
    with pytest.raises(ValueError, match="play angles"):
        planetary.gears()


def test_center_distance():
    planetary = SpurPlanetarySet((20, 20, 60), 2, 5, backlash=None)
    mesh = planetary._mesh
    assert mesh.center_distance == pytest.approx(40)
    assert mesh.sun_planet.backlash.coefficient == pytest.approx(0, abs=1e-9)
    # equal thinning on all gears
    planetary.targets.backlash = 0.1
    mesh = planetary._mesh
    thinning = [g.nominal.thinning for g in (mesh.sun, *mesh.planets, mesh.ring)]
    np.testing.assert_allclose(thinning, 0.05 / 2)
    # a given distance, the thinning makes up for it
    planetary.targets.center_distance = 40.1
    mesh = planetary._mesh
    assert mesh.center_distance == 40.1
    for pair in (mesh.sun_planet, mesh.planet_ring):
        assert pair.backlash.coefficient == pytest.approx(0.1)
    assert mesh.sun.nominal.thinning < mesh.ring.nominal.thinning
    planetary.targets.backlash = None
    mesh = planetary._mesh
    assert mesh.sun_planet.backlash.coefficient > 0
    assert mesh.planet_ring.backlash.coefficient < 0


def backlash_values(planetary):
    kind = planetary.targets.backlash_type
    meshes = (planetary.sun_planet, planetary.planet_ring)
    return [getattr(mesh.backlash, kind) for mesh in meshes]


@pytest.mark.parametrize("backlash", [0.0, 0.05])
@pytest.mark.parametrize("backlash_type", ["coefficient", "along_line_of_action"])
@pytest.mark.filterwarnings("ignore:The 3 planets run into each other")
def test_calculated_profile_shifts(backlash, backlash_type):
    """For tooth counts that don't add up, without changing the thinning."""
    planetary = HelicalPlanetarySet(
        (8, 33, 75),
        2,
        15,
        helix_angle=BETA,
        backlash=backlash,
        backlash_type=backlash_type,
        profile_shift=None,
        thinning=0,
    )
    targets = planetary.targets
    for free in itertools.product((True, False), repeat=3):
        targets.profile_shift = [None if f else 0.02 for f in free]
        if not any(free):
            with pytest.raises(ValueError, match="needs thicker teeth.*profile_shift"):
                planetary.gears()
            continue
        assert backlash_values(planetary) == pytest.approx([backlash] * 2, abs=1e-9)
        assert planetary.thinning == (0, 0, 0)
        shifts = np.array(planetary.profile_shift)
        assert np.all(shifts[~np.array(free)] == 0.02)
        assert np.ptp(shifts[np.array(free)]) == 0
    targets.profile_shift, targets.backlash = None, None
    with pytest.raises(ValueError, match="calculated from backlash"):
        planetary.gears()


def test_calculated_shifts_at_a_center_distance():
    planetary = SpurPlanetarySet(
        (8, 33, 75), 2, 5, center_distance=42.0, profile_shift=(None, None, 0)
    )
    for shift in ((None, None, 0), (None, 0, None), None):
        planetary.targets.profile_shift = shift
        assert planetary.center_distance == 42
        assert backlash_values(planetary) == pytest.approx([0.1, 0.1])
        assert planetary.thinning == (0, 0, 0)
    planetary.targets.profile_shift = (None, 0, 0)
    with pytest.raises(ValueError, match="One profile_shift"):
        planetary.gears()


@every_set
def test_given_thinning_is_kept(make):
    planetary = make(thinning=(None, 0, None))
    sun, planet, ring = planetary.thinning
    assert planet == 0
    assert sun > 0 and ring > 0
    assert backlash_values(planetary) == pytest.approx([0.1, 0.1])
    planetary.targets.thinning = 0
    with pytest.raises(ValueError, match="needs thinner teeth"):
        planetary.gears()


def test_planet_positions():
    planetary = SpurPlanetarySet((20, 20, 60), 2, 5, number_of_planets=4, direction=UP)
    _, planets, _ = planetary.gears()
    np.testing.assert_allclose(
        [planet.placement.translation for planet in planets],
        [[0, 40, 0], [-40, 0, 0], [0, -40, 0], [40, 0, 0]],
        atol=1e-9,
    )
    planetary.targets.number_of_planets = 3
    np.testing.assert_allclose(
        np.degrees(planetary.planet_angles), [0, 121.5, 238.5], atol=1e-9
    )


def test_follows_a_tilted_sun():
    flat = HelicalPlanetarySet((20, 21, 62), 2, 10, helix_angle=BETA)
    tilted = copy.copy(flat)
    tilted.targets.placement = TILT
    tilted.targets.direction = TILT.rotation_matrix() @ flat.targets.direction
    for a, b in zip(
        (flat.gears()[2], *flat.gears()[1]),
        (tilted.gears()[2], *tilted.gears()[1]),
        strict=True,
    ):
        expected = TILT * a.placement
        np.testing.assert_allclose(b.placement.Tm(), expected.Tm(), atol=1e-9)


def test_collisions_warn():
    planetary = SpurPlanetarySet((20, 20, 60), 2, 5, number_of_planets=6)
    with pytest.warns(UserWarning, match="The 6 planets run into each other"):
        planetary.gears()
    # one tooth too many, without profile shifts
    with pytest.warns(UserWarning, match="about -1"):
        SpurPlanetarySet((20, 21, 60), 2, 5).gears()


def test_sets_that_dont_fit():
    with pytest.raises(ValueError, match="need about 20 teeth, got 10"):
        SpurPlanetarySet((20, 10, 60))
    with pytest.raises(ValueError, match="= 48 teeth, got 50"):
        CycloidPlanetarySet((12, 18, 50))
    with pytest.raises(ValueError, match="three values, got 2"):
        SpurPlanetarySet((20, 60))
    with pytest.raises(ValueError, match="number_of_planets"):
        SpurPlanetarySet((20, 20, 60), number_of_planets=2.5)
    gears = [SpurGear(z) for z in (20, 20, 60)]
    with pytest.raises(ValueError, match="and a ring"):
        PlanetaryMesh(gears[0], [gears[1]], gears[2])


def test_set_parameters():
    planetary = SETS["helical"](profile_shift=(0.1, -0.05, 0))
    sun, planets, ring = planetary.gears()
    assert len({id(planet) for planet in planets}) == 3
    helix = [gear.nominal.helix_angle for gear in (sun, planets[0], ring)]
    assert helix == [BETA, -BETA, -BETA]
    planetary.targets.profile_shift[2] = 0.05
    assert planetary.gears()[2].nominal.profile_shift == 0.05
    assert planetary.ratio() == pytest.approx(1 + 62 / 20)
    assert planetary.speeds(carrier=0, ring=1).sun == pytest.approx(-62 / 20)
    with pytest.raises(AttributeError, match="planets"):
        planetary.targets.planets = 4


@pytest.mark.parametrize("name", ["spur", "cycloid"])
def test_set_parts(name):
    planetary = SETS[name](placement=TILT)
    sun, planets, ring = planetary.build_parts()
    parts = [sun, *planets, ring]
    assert all(cad.is_valid(part) for part in parts)
    for planet, gear in zip(planets, planetary.gears()[1], strict=True):
        center = planet.center(center_of=cad.bd.CenterOf.MASS)
        axis = gear.placement.rotation_matrix() @ [0, 0, 2.5]
        np.testing.assert_allclose(
            tuple(center), gear.placement.translation + axis, atol=1e-3
        )
        for mate in (sun, ring):
            common = planet & mate
            assert common is None or sum(s.volume for s in common.solids()) < 1e-3


def test_part_labels():
    planetary = SETS["spur"]()
    sun, planets, ring = planetary.build_parts()
    assert (sun.label, ring.label) == ("sun", "ring")
    numbers = range(1, len(planets) + 1)
    assert [planet.label for planet in planets] == [f"planet{k}" for k in numbers]
    sun, planets, ring = planetary.build_parts(labels=("s", "p_", "r"))
    assert (sun.label, planets[0].label, ring.label) == ("s", "p_1", "r")
