"""Pairs as parameter sets that generate their gears (pairs/).

The contact of the generated teeth is checked in test_17 and test_18: a pair places its
gears with the classes tested there.
"""

import copy
import warnings
from dataclasses import replace

import numpy as np
import pytest

from py_gearworks.defs import PI, UP
from py_gearworks.engine import Placement
from py_gearworks.mesh import BevelMesh, CylindricalMesh, RackMesh
from py_gearworks.output import cad
from py_gearworks.pairs import (
    BevelGearPair,
    CycloidGearPair,
    CycloidRingPair,
    HelicalGearPair,
    HelicalRackPair,
    HelicalRingPair,
    SpurGearPair,
    SpurRackPair,
    SpurRingPair,
)
from py_gearworks.paramaps import crowning_paramap
from py_gearworks.presets import (
    BevelGear,
    CycloidGear,
    HelicalGear,
    HelicalRack,
    SpurGear,
    SpurRack,
)

BETA = np.radians(25)
TILT = Placement(1, 2, 3, roll=0.5, pitch=-0.8, yaw=0.2)

PAIRS = {
    "spur": lambda **kw: SpurGearPair((17, 31), 2, (5, 6), **kw),
    "helical": lambda **kw: HelicalGearPair((17, 31), 2, 10, helix_angle=BETA, **kw),
    "spur rack": lambda **kw: SpurRackPair((17, 12), 2, 5, end_length=0.5, **kw),
    "helical rack": lambda **kw: HelicalRackPair(
        (17, 12), 2, 10, helix_angle=BETA, herringbone=True, **kw
    ),
    "cycloid": lambda **kw: CycloidGearPair(
        (17, 31), 2, 5, rolling_radius=(4, 1.6), helix_angle=0.3, **kw
    ),
    "spur ring": lambda **kw: SpurRingPair((17, 50), 2, 5, rim_thickness=2, **kw),
    "helical ring": lambda **kw: HelicalRingPair(
        (17, 50), 2, 10, helix_angle=BETA, **kw
    ),
    "cycloid ring": lambda **kw: CycloidRingPair(
        (17, 50), 2, 5, rolling_radius=(4, 1.6), helix_angle=0.3, **kw
    ),
    "bevel": lambda **kw: BevelGearPair(
        (17, 31),
        2,
        8,
        shaft_angle=np.radians(65),
        spiral_angle=0.5,
        trace_curvature=0.07,
        **kw,
    ),
}
INVOLUTE = ("spur", "helical")
every_pair = pytest.mark.parametrize("make", PAIRS.values(), ids=PAIRS.keys())


def nominals(pair):
    return [gear.nominal for gear in pair.gears()]


# --- parameters -------------------------------------------------------------------


def test_per_gear_values():
    pair = SpurGearPair((20, 40), 2, 10, profile_shift=(0.3, 0))
    targets = pair.targets
    assert targets.width == [10, 10]
    targets.profile_shift[1] = -0.1
    targets.width = np.array([8, 9])
    targets.root_fillet = 0.2
    gear1, gear2 = nominals(pair)
    assert (gear1.profile_shift, gear2.profile_shift) == (0.3, -0.1)
    assert (gear1.width, gear2.width) == (8, 9)
    assert gear1.root_fillet == gear2.root_fillet == 0.2
    with pytest.raises(ValueError, match="two values, got 3"):
        targets.width = (1, 2, 3)
    # the defaults are not shared between pairs
    targets.crowning[0] = 0.01
    assert SpurGearPair((20, 40)).targets.crowning == [0, 0]


def test_gears_follow_the_parameters():
    pair = SpurGearPair((20, 40), module=2, width=10)
    pair.targets.module = 3
    pair.targets.number_of_teeth[1] = 50
    pair.targets.direction = UP
    _, gear2 = pair.gears()
    distance = pair.center_distance
    # the default thinning gives the default backlash at the nominal distance
    assert distance == pytest.approx(105)
    np.testing.assert_allclose(
        gear2.placement.translation, [0, distance, 0], atol=1e-12
    )
    assert pair.ratio == pytest.approx(2.5)
    # generated gears are not connected to the pair
    gear2.placement = TILT
    assert pair.gears()[1].placement != TILT


def test_typo_raises():
    pair = SpurGearPair((20, 40))
    with pytest.raises(AttributeError, match="modul"):
        pair.targets.modul = 2
    with pytest.raises(TypeError):
        SpurGearPair()


def test_parameters_are_checked():
    with pytest.raises(ValueError, match="tip_fillet"):
        SpurGearPair((20, 40), tip_fillet=-1)
    pair = SpurGearPair((20, 40))
    # not until the gears are needed: other parameters may change too
    pair.targets.pressure_angle = 20
    with pytest.raises(ValueError, match="pressure_angle"):
        pair.gears()


@every_pair
def test_copies_are_independent(make):
    pair = make().targets
    for other in (copy.copy(pair), replace(pair, module=3)):
        other.width[0] = 4.5
        assert pair.width[0] != 4.5
        assert pair.module == 2


@every_pair
def test_default_backlash(make):
    """The same for all pairs, in modules along the pitch circles."""
    pair = make()
    for module in (2, 4):
        pair.targets.module = module
        pair.targets.width = 4 * module
        backlash = pair._mesh.backlash
        assert backlash.coefficient == pytest.approx(0.1)
        transverse = pair.gears()[0].scale
        assert backlash.circumferential == pytest.approx(0.1 * transverse)


@pytest.mark.parametrize(
    ("name", "nominal"),
    [("spur", 48), ("helical", 48 / np.cos(BETA)), ("spur ring", 33)],
)
def test_default_center_distance(name, nominal):
    """The default thinning makes room for the default backlash."""
    pair = PAIRS[name]()
    assert pair.center_distance == pytest.approx(nominal)
    # so this doesn't change anything
    pair.targets.thinning, pair.targets.center_distance = None, nominal
    assert pair.thinning == pytest.approx((0.025, 0.025))


def test_error_names_the_default_thinning():
    """A given center distance needs less thinning than the default."""
    pair = SpurGearPair((20, 40), 2)
    pair.targets.center_distance = 60.1
    with pytest.raises(ValueError, match="needs thicker teeth.* thinning or backlash"):
        pair.gears()
    pair.targets.thinning = None
    assert 0 < pair.thinning[0] < 0.025
    # more than the full teeth can fill
    pair.targets.thinning, pair.targets.center_distance = 0.025, 61
    with pytest.raises(ValueError, match="center_distance or backlash"):
        pair.gears()


@every_pair
def test_play_of_one_degree(make):
    pair = make(backlash=np.radians(1), backlash_type="angle1")
    backlash = pair._mesh.backlash
    assert np.degrees(backlash.angle1) == pytest.approx(1)
    # the same backlash as a coefficient
    targets = pair.targets
    targets.backlash, targets.backlash_type = backlash.coefficient, "coefficient"
    assert np.degrees(pair._mesh.backlash.angle1) == pytest.approx(1)


# --- backlash ---------------------------------------------------------------------


@pytest.mark.parametrize("backlash_type", ["along_line_of_action", "normal", "angle1"])
@pytest.mark.parametrize("name", [n for n in PAIRS if n.split()[0] in INVOLUTE])
@pytest.mark.parametrize("extra", [None, 0.0, 0.4])
def test_involute_backlash(name, backlash_type, extra):
    """With the center distance free, or fixed (extra: above the reference one)."""
    value = {"angle1": 0.004}.get(backlash_type, 0.1)
    shift = 0.0 if "rack" in name else (0.3, 0)
    pair = PAIRS[name](profile_shift=shift, thinning=None)
    targets = pair.targets
    reference = pair._mesh.backlash.reference_center_distance
    targets.backlash, targets.backlash_type = value, backlash_type
    if extra is not None:
        # a ring gets its backlash from less center distance
        extra = -extra if "ring" in name else extra
        targets.center_distance = reference + extra
        if "rack" in name and extra > 0:
            # further than the teeth reach: they only get thinner
            with pytest.raises(ValueError, match="needs thicker teeth"):
                pair.gears()
            return
    backlash = pair._mesh.backlash
    assert getattr(backlash, backlash_type) == pytest.approx(value)
    thinning = [nominal.thinning for nominal in nominals(pair)]
    if extra is None:
        assert thinning == [0, 0]
    else:
        assert backlash.center_distance == pytest.approx(reference + extra)
        assert thinning[0] == pytest.approx(thinning[1])
        assert thinning[0] > 0
    # the parameters stay as they were set
    assert targets.thinning == [None, None]


@pytest.mark.parametrize("backlash_type", ["coefficient", "normal"])
@pytest.mark.parametrize("name", [n for n in PAIRS if n.split()[0] in INVOLUTE])
@pytest.mark.parametrize("extra", [-0.4, 0.4])
def test_calculated_profile_shift(name, backlash_type, extra):
    """For a center distance and a backlash, in both directions and without thinning."""
    rack = "rack" in name
    pair = PAIRS[name](profile_shift=0.0 if rack else (0.1, 0.0), thinning=0)
    targets = pair.targets
    distance = pair._mesh.backlash.reference_center_distance + extra
    targets.center_distance = distance
    targets.backlash, targets.backlash_type = 0.05, backlash_type
    for shift in (None,) if rack else ((None, 0.1), (0.1, None), None):
        targets.profile_shift = shift
        assert getattr(pair.backlash, backlash_type) == pytest.approx(0.05)
        assert pair.center_distance == pytest.approx(distance)
        assert pair.thinning == (0, 0)
        if isinstance(shift, tuple):
            assert pair.profile_shift[shift.index(0.1)] == 0.1
        elif not rack:
            assert pair.profile_shift[0] == pair.profile_shift[1]
    # the input stays open, the generated gears have numbers
    assert targets.profile_shift == (None if rack else [None, None])
    # they work as inputs too
    targets.profile_shift = pair.profile_shift[0] if rack else pair.profile_shift
    assert getattr(pair.backlash, backlash_type) == pytest.approx(0.05)


def test_given_thinning_is_kept():
    pair = SpurGearPair((20, 40), 2, center_distance=60, thinning=(0.01, None))
    assert pair.thinning == (0.01, pytest.approx(0.04))
    pair.targets.thinning = 0
    with pytest.raises(ValueError, match="needs thinner teeth, by 0.05 .* thinning"):
        pair.gears()
    # numbers that fit are fine
    pair.targets.thinning = 0.025
    assert pair.backlash.coefficient == pytest.approx(0.1)
    # with the center distance free, the thinning doesn't have to change
    pair.targets.thinning, pair.targets.center_distance = 0, None
    assert pair.backlash.coefficient == pytest.approx(0.1)


@pytest.mark.parametrize("missing", ["backlash", "center_distance"])
def test_profile_shift_needs_both(missing):
    inputs = {"backlash": 0.1, "center_distance": 61, missing: None}
    with pytest.raises(ValueError, match="give both"):
        SpurGearPair((20, 40), 2, profile_shift=(None, 0), **inputs)


def test_center_distance_sets_the_backlash():
    pair = SpurGearPair((20, 40), 2, center_distance=60.2, backlash=None, thinning=0)
    assert pair.center_distance == 60.2
    assert pair.backlash.radial == pytest.approx(0.2)


@pytest.mark.parametrize("name", ["cycloid", "cycloid ring", "bevel"])
def test_backlash_from_thinning(name):
    """On the gears that leave their thinning open."""
    pair = PAIRS[name](thinning=(None, 0.02), backlash=None)
    assert pair.thinning == (0, 0.02)
    assert pair.backlash.circumferential > 0
    targets = pair.targets
    placement = pair.gears()[1].placement
    targets.backlash, targets.backlash_type = 0.2, "circumferential"
    assert pair.backlash.circumferential == pytest.approx(0.2)
    np.testing.assert_allclose(pair.gears()[1].center, placement.translation)
    thinning = [nominal.thinning for nominal in nominals(pair)]
    assert thinning[0] > 0
    assert thinning[1] == 0.02
    targets.thinning = 0.02
    with pytest.raises(ValueError, match="needs thinner teeth"):
        pair.gears()
    targets.thinning = (None, 0.2)
    with pytest.raises(ValueError, match="needs thicker teeth"):
        pair.gears()
    targets.backlash_type = "normal"
    with pytest.raises(ValueError, match="normal"):
        pair.gears()


# --- from_gears -------------------------------------------------------------------


@every_pair
def test_from_gears_round_trip(make):
    pair = make(thinning=(0.01, 0.02), addendum_coefficient=(0.9, 1.0), backlash=None)
    pair.targets.placement = TILT
    gears = pair.gears()
    before = [gear.placement for gear in gears]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        again = type(pair).from_gears(*gears)
    for a, b in zip(gears, again.gears(), strict=True):
        assert vars(a.nominal) == pytest.approx(vars(b.nominal))
        np.testing.assert_allclose(a.placement.Tm(), b.placement.Tm(), atol=1e-9)
    assert [gear.placement for gear in gears] == before


def test_from_gears_with_parameters():
    gears = SpurGear(20, module=2), SpurGear(40, module=2)
    pair = SpurGearPair.from_gears(
        *gears, backlash=0.1, center_distance=60, thinning=None
    )
    assert pair.backlash.coefficient == pytest.approx(0.1)
    with pytest.raises(AttributeError, match="backlsh"):
        SpurGearPair.from_gears(*gears, backlsh=0.1)


def test_gears_that_dont_make_a_pair():
    spur = SpurGear(20, module=2)
    cycloid = CycloidGear(20, module=2, rolling_radius_d=4)
    for cls, gears, error, match in (
        (
            SpurGearPair,
            (spur, SpurGear(20, module=3)),
            ValueError,
            "module of gear 2 is 3",
        ),
        (SpurGearPair, (spur, SpurRack(20, module=2)), TypeError, "SpurRack"),
        (SpurGearPair, (spur, HelicalGear(20, module=2)), TypeError, "HelicalGear"),
        (HelicalGearPair, [HelicalGear(20, module=2)] * 2, ValueError, "helix_angle"),
        (CycloidGearPair, (cycloid, cycloid), ValueError, "rolling_radius_a"),
        (
            BevelGearPair,
            (BevelGear(20, module=2), BevelGear(30, module=2)),
            ValueError,
            "cone_angle",
        ),
    ):
        with pytest.raises(error, match=match):
            cls.from_gears(*gears)


def test_modified_gear_warns():
    gear1, gear2 = SpurGear(20, module=2), SpurGear(40, module=2)
    gear1.width_law += crowning_paramap(0.01, 0.35, gear1.pitch_surface)
    with pytest.warns(UserWarning, match="Gear 1 was modified"):
        SpurGearPair.from_gears(gear1, gear2)
    resized = SpurGear(40, module=2)
    resized.scale = 3
    with pytest.warns(UserWarning, match="Gear 2 was modified"):
        SpurGearPair.from_gears(SpurGear(20, module=2), resized)


# --- arrangements -----------------------------------------------------------------


def test_same_as_meshing_presets():
    """The gears are the presets, in the places the mesh classes give."""
    direction = TILT.rotation_matrix() @ np.array([0.6, 0.8, 0])
    place = {
        "placement": TILT,
        "direction": direction,
        "bias": 0.5,
        "thinning": 0,
        "backlash": None,
    }

    pair = PAIRS["helical"](axial_offset=2, **place)
    gear1 = HelicalGear(17, module=2, width=10, helix_angle=BETA, placement=TILT)
    gear2 = HelicalGear(31, module=2, width=10, helix_angle=-BETA)
    expected = CylindricalMesh(gear1, gear2).mating_placement(direction, 0.5, 2)
    assert pair.gears()[1].placement == expected
    assert nominals(pair) == [gear1.nominal, gear2.nominal]

    pair = HelicalRackPair((17, 12), 2, 10, helix_angle=BETA, axial_offset=2, **place)
    rack = HelicalRack(12, module=2, width=10, helix_angle=-BETA)
    pair.targets.rack_tooth_offset = 1
    mesh = RackMesh(gear1, rack)
    expected = mesh.mating_rack_placement(direction, 0.5, 2, 1)
    assert pair.gears()[1].placement == expected
    assert pair.travel_per_turn == pytest.approx(mesh.travel_per_turn)
    assert pair.ratio == mesh.ratio == np.inf

    pair = BevelGearPair((17, 31), 2, 8, **place)
    gear1, gear2 = pair.gears()
    expected = BevelMesh(gear1, gear2).mating_placement(direction, 0.5)
    assert gear2.placement == expected
    assert BevelMesh(gear1, gear2).shaft_angle == pytest.approx(PI / 2)


def test_placed_rack():
    pair = SpurRackPair((20, 10), 2, 5, placed="rack", placement=TILT, pinion_travel=4)
    pair.targets.backlash = None
    pinion, rack = pair.gears()
    assert rack.placement == TILT
    # the heights are the same way around as with a placed pinion
    pair.targets.axial_offset = 3
    local = TILT.invert() * pair.gears()[0].placement
    np.testing.assert_allclose(local.translation, [20, 4, -3], atol=1e-9)
    pair.targets.rack_tooth_offset = 1
    with pytest.raises(ValueError, match="rack_tooth_offset"):
        pair.gears()
    with pytest.raises(ValueError, match="pinion_travel"):
        SpurRackPair((20, 10), pinion_travel=1).gears()
    with pytest.raises(ValueError, match="placed"):
        SpurRackPair((20, 10), placed="gear").gears()


def assert_same_placement(a, b):
    np.testing.assert_allclose(
        a.transformation_matrix(), b.transformation_matrix(), atol=1e-9
    )


def crossing_phases(pair):
    """Phase of the nearest crossing, modulo 1, for both gears and both sides."""
    sides = pair.contact.crossings()
    return np.array(
        [[np.nanmin(gear.phase) for gear in (side.gear1, side.gear2)] for side in sides]
    )


@every_pair
def test_turned(make):
    """Both gears turn around their own axes, by the same number of teeth."""
    pair = make(placement=TILT, direction=UP)
    turned = pair.turned(1.3).turned(1)
    assert turned.targets.turn == pytest.approx(2.3)
    assert pair.targets.turn == 0
    for sign, before, after in zip((1, -1), pair.gears(), turned.gears(), strict=True):
        motion = before.placement.invert() * after.placement
        bend = before.section.domain.bend
        if bend.kappa == 0:
            expected = Placement(y=sign * 2.3 * PI * before.scale)
        else:
            expected = Placement(yaw=sign * 2.3 * bend.pitch_angle)
        assert_same_placement(motion, expected)
    # the crossings of both gears go along the path by as much
    for before, after, direction in zip(
        crossing_phases(pair), crossing_phases(turned), (-1, 1), strict=True
    ):
        moved = after - before - direction * 2.3
        assert moved == pytest.approx(np.rint(moved), abs=1e-7)
    assert [side.turn_per_phase for side in pair.contact.crossings()] == [-1, 1]


@every_pair
def test_turned_with_a_fixed_gear(make):
    """It stands still, and the other one moves relative to it as with fixed axes."""
    pair = make(placement=TILT, direction=UP, bias=0.5, turn=0.4)
    free = [gear.placement for gear in pair.turned(3.3).gears()]
    names = ("gear1", "gear2")
    if isinstance(pair, SpurRackPair | HelicalRackPair):
        names = ("pinion", "rack")
    for i, name in enumerate(names):
        turned = pair.turned(3.3, fixed=name)
        places = [gear.placement for gear in turned.gears()]
        assert_same_placement(places[i], pair.gears()[i].placement)
        assert_same_placement(
            places[0].invert() * places[1], free[0].invert() * free[1]
        )
        assert turned.backlash == pair.backlash
        back = turned.turned(-3.3, fixed=name)
        for gear, original in zip(back.gears(), pair.gears(), strict=True):
            assert_same_placement(gear.placement, original.placement)
    with pytest.raises(ValueError, match="fixed has to be None or one of"):
        pair.turned(1, fixed="carrier")


def test_full_turn():
    """Gear 2 is somewhere else after a full turn of gear 1, not at any fitting tooth."""
    pair = SpurGearPair((20, 40), 2, 5)
    motion = [
        before.placement.invert() * after.placement
        for before, after in zip(pair.gears(), pair.turned(20).gears(), strict=True)
    ]
    assert_same_placement(motion[0], Placement())
    assert_same_placement(motion[1], Placement(yaw=PI))


def test_rolling_along_a_rack():
    """The same as the travel of a pinion that is placed on the rack."""
    pair = HelicalRackPair(
        (17, 12), 2, 10, helix_angle=BETA, placed="rack", placement=TILT
    )
    turned = pair.turned(2.6, fixed="rack").gears()
    pitch = pair.travel_per_turn / 17
    pair.targets.pinion_travel = 2.6 * pitch
    for gear, expected in zip(turned, pair.gears(), strict=True):
        assert_same_placement(gear.placement, expected.placement)


def test_mating_rolling_circles():
    pair = CycloidGearPair((8, 30), 2, 5, rolling_radius=(2, 7.5))
    pinion, wheel = nominals(pair)
    assert pinion.rolling_radius_a == wheel.rolling_radius_d == 7.5
    assert pinion.rolling_radius_d == wheel.rolling_radius_a == 2
    pair.targets.rolling_radius[0] = 4
    with pytest.raises(ValueError, match="pitch radius"):
        pair.gears()


def test_bevel_warns_once():
    with pytest.warns(UserWarning, match="add up to 0") as record:
        BevelGearPair((17, 31), 2, 8, profile_shift=0.3, backlash=0.1)
    assert len(record) == 1


@pytest.mark.parametrize(
    "given, expected",
    [
        ((0.3, None), (0.3, -0.3)),
        ((None, 0.3), (-0.3, 0.3)),
        ((None, None), (0, 0)),
        (None, (0, 0)),
    ],
)
def test_bevel_complementary_shift(given, expected):
    """None is the opposite of the other shift, and doesn't change the backlash."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        pair = BevelGearPair((17, 31), 2, 8, profile_shift=given, backlash=0.1)
    assert pair.profile_shift == expected
    assert tuple(nominal.profile_shift for nominal in nominals(pair)) == expected
    assert pair.thinning == pytest.approx((0.025, 0.025))
    # it follows the other one
    pair.targets.profile_shift = (0.2, None)
    assert pair.profile_shift == (0.2, -0.2)
    assert pair.targets.profile_shift == [0.2, None]


# --- solids -----------------------------------------------------------------------


@pytest.mark.parametrize(
    "name", ["spur", "cycloid", "spur rack", "spur ring", "cycloid ring"]
)
def test_build_parts(name):
    parts = PAIRS[name](backlash=0.1).build_parts()
    assert all(cad.is_valid(part) for part in parts)
    common = parts[0] & parts[1]
    assert common is None or sum(s.volume for s in common.solids()) < 1e-3


def test_part_labels():
    pair = PAIRS["spur"]()
    assert [part.label for part in pair.build_parts()] == ["gear1", "gear2"]
    parts = pair.build_parts(labels=("pinion", "wheel"))
    assert [part.label for part in parts] == ["pinion", "wheel"]
    for labels in ("ab", ("pinion",)):
        with pytest.raises(ValueError, match="labels needs 2 strings"):
            pair.build_parts(labels=labels)


def test_crowned_cycloid():
    kwargs = {"module": 2, "width": 10, "root_fillet": 0.2}
    plain = CycloidGear(12, **kwargs)
    crowned = CycloidGear(12, crowning=0.02, anchor=0.5, **kwargs)
    part = crowned.build_part()
    assert cad.is_valid(part)
    assert part.volume < plain.build_part().volume
    assert part.bounding_box().min.Z == pytest.approx(-5, abs=1e-4)
    side, end = (crowned.section_at(w).primary_side for w in (0.5, 0))
    assert side.half_thickness - end.half_thickness == pytest.approx(0.02)
