"""Pairs as parameter sets that generate their gears (pairs/).

The contact of the generated teeth is checked in test_17 and test_18: a pair places its
gears with the classes tested there.
"""

import copy
import warnings
from dataclasses import replace

import numpy as np
import pytest

import py_gearworks.wrapper as old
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
    assert pair.width == [10, 10]
    pair.profile_shift[1] = -0.1
    pair.width = np.array([8, 9])
    pair.root_fillet = 0.2
    gear1, gear2 = nominals(pair)
    assert (gear1.profile_shift, gear2.profile_shift) == (0.3, -0.1)
    assert (gear1.width, gear2.width) == (8, 9)
    assert gear1.root_fillet == gear2.root_fillet == 0.2
    with pytest.raises(ValueError, match="two values, got 3"):
        pair.width = (1, 2, 3)
    # the defaults are not shared between pairs
    pair.crowning[0] = 0.01
    assert SpurGearPair((20, 40)).crowning == [0, 0]


def test_gears_follow_the_parameters():
    pair = SpurGearPair((20, 40), module=2, width=10)
    pair.module = 3
    pair.number_of_teeth[1] = 50
    pair.direction = UP
    _, gear2 = pair.gears()
    distance = pair.mesh().backlash.center_distance
    assert distance > 105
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
        pair.modul = 2
    with pytest.raises(TypeError):
        SpurGearPair()


def test_parameters_are_checked():
    with pytest.raises(ValueError, match="tip_fillet"):
        SpurGearPair((20, 40), tip_fillet=-1)
    pair = SpurGearPair((20, 40))
    # not until the gears are needed: other parameters may change too
    pair.pressure_angle = 20
    with pytest.raises(ValueError, match="pressure_angle"):
        pair.gears()


@every_pair
def test_copies_are_independent(make):
    pair = make()
    for other in (copy.copy(pair), replace(pair, module=3)):
        other.width[0] = 4.5
        assert pair.width[0] != 4.5
        assert pair.module == 2


@every_pair
def test_default_backlash(make):
    """The same for all pairs, in modules along the pitch circles."""
    pair = make()
    for module in (2, 4):
        pair.module = module
        pair.width = 4 * module
        backlash = pair.mesh().backlash
        assert backlash.coefficient == pytest.approx(0.1)
        transverse = pair.gears()[0].scale
        assert backlash.circumferential == pytest.approx(0.1 * transverse)


@every_pair
def test_play_of_one_degree(make):
    pair = make(backlash=np.radians(1), backlash_type="angle1")
    backlash = pair.mesh().backlash
    assert np.degrees(backlash.angle1) == pytest.approx(1)
    # the same backlash as a coefficient
    pair.backlash, pair.backlash_type = backlash.coefficient, "coefficient"
    assert np.degrees(pair.mesh().backlash.angle1) == pytest.approx(1)


# --- backlash ---------------------------------------------------------------------


@pytest.mark.parametrize("backlash_type", ["along_line_of_action", "normal", "angle1"])
@pytest.mark.parametrize("name", [n for n in PAIRS if n.split()[0] in INVOLUTE])
@pytest.mark.parametrize("extra", [None, 0.0, 0.4])
def test_involute_backlash(name, backlash_type, extra):
    """With the center distance free, or fixed (extra: above the reference one)."""
    value = {"angle1": 0.004}.get(backlash_type, 0.1)
    pair = PAIRS[name](profile_shift=0.0 if "rack" in name else (0.3, 0))
    reference = pair.mesh().backlash.reference_center_distance
    pair.backlash, pair.backlash_type = value, backlash_type
    if extra is not None:
        # a ring gets its backlash from less center distance
        extra = -extra if "ring" in name else extra
        pair.center_distance = reference + extra
    backlash = pair.mesh().backlash
    assert getattr(backlash, backlash_type) == pytest.approx(value)
    thinning = [nominal.thinning for nominal in nominals(pair)]
    if extra is None:
        assert thinning == [0, 0]
    else:
        assert backlash.center_distance == pytest.approx(reference + extra)
        assert thinning[0] == pytest.approx(thinning[1])
        assert thinning[0] != 0
    # the parameters stay as they were set
    assert pair.thinning == [0, 0]


def test_center_distance_sets_the_backlash():
    pair = SpurGearPair((20, 40), 2, center_distance=60.2, backlash=None)
    backlash = pair.mesh().backlash
    assert backlash.center_distance == 60.2
    assert backlash.radial == pytest.approx(0.2)


def test_matches_old_mesh_to():
    old1 = old.SpurGear(20, module=2, profile_shift=0.3)
    old2 = old.SpurGear(40, module=2)
    old2.mesh_to(old1, backlash=0.05)  # in modules
    pair = SpurGearPair((20, 40), 2, profile_shift=(0.3, 0))
    pair.backlash, pair.backlash_type = 0.1, "along_line_of_action"
    x = pair.gears()[1].placement.x
    assert x == pytest.approx(old2.center[0], abs=1e-6)


@pytest.mark.parametrize("name", ["cycloid", "cycloid ring", "bevel"])
def test_backlash_from_thinning(name):
    """On top of the thinning, which stays the difference of the two gears."""
    pair = PAIRS[name](thinning=(0.0, 0.02), backlash=None)
    assert pair.mesh().backlash.circumferential > 0
    center_distance = pair.mesh().backlash.center_distance
    pair.backlash, pair.backlash_type = 0.2, "circumferential"
    backlash = pair.mesh().backlash
    assert backlash.circumferential == pytest.approx(0.2)
    assert backlash.center_distance == center_distance
    thinning = [nominal.thinning for nominal in nominals(pair)]
    assert thinning[1] - thinning[0] == pytest.approx(0.02)
    pair.backlash_type = "normal"
    with pytest.raises(ValueError, match="normal"):
        pair.gears()


# --- from_gears -------------------------------------------------------------------


@every_pair
def test_from_gears_round_trip(make):
    pair = make(thinning=(0.01, 0.02), addendum_coefficient=(0.9, 1.0), backlash=None)
    pair.placement = TILT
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
    gears = SpurGear(20, 2), SpurGear(40, 2)
    pair = SpurGearPair.from_gears(*gears, backlash=0.1, center_distance=60)
    assert pair.mesh().backlash.coefficient == pytest.approx(0.1)
    with pytest.raises(AttributeError, match="backlsh"):
        SpurGearPair.from_gears(*gears, backlsh=0.1)


def test_gears_that_dont_make_a_pair():
    spur = SpurGear(20, 2)
    cycloid = CycloidGear(20, 2, rolling_radius_d=4)
    for cls, gears, error, match in (
        (SpurGearPair, (spur, SpurGear(20, 3)), ValueError, "module of gear 2 is 3"),
        (SpurGearPair, (spur, SpurRack(20, 2)), TypeError, "SpurRack"),
        (SpurGearPair, (spur, HelicalGear(20, 2)), TypeError, "HelicalGear"),
        (HelicalGearPair, [HelicalGear(20, 2)] * 2, ValueError, "helix_angle"),
        (CycloidGearPair, (cycloid, cycloid), ValueError, "rolling_radius_a"),
        (BevelGearPair, (BevelGear(20, 2), BevelGear(30, 2)), ValueError, "cone_angle"),
    ):
        with pytest.raises(error, match=match):
            cls.from_gears(*gears)


def test_modified_gear_warns():
    gear1, gear2 = SpurGear(20, 2), SpurGear(40, 2)
    gear1.width_law += crowning_paramap(0.01, 0.35, gear1.pitch_surface)
    with pytest.warns(UserWarning, match="Gear 1 was modified"):
        SpurGearPair.from_gears(gear1, gear2)
    resized = SpurGear(40, 2)
    resized.scale = 3
    with pytest.warns(UserWarning, match="Gear 2 was modified"):
        SpurGearPair.from_gears(SpurGear(20, 2), resized)


# --- arrangements -----------------------------------------------------------------


def test_same_as_meshing_presets():
    """The gears are the presets, in the places the mesh classes give."""
    direction = TILT.rotation_matrix() @ np.array([0.6, 0.8, 0])
    place = {"placement": TILT, "direction": direction, "bias": 0.5, "backlash": None}

    pair = PAIRS["helical"](axial_offset=2, **place)
    gear1 = HelicalGear(17, 2, 10, helix_angle=BETA, placement=TILT)
    gear2 = HelicalGear(31, 2, 10, helix_angle=-BETA)
    expected = CylindricalMesh(gear1, gear2).mating_placement(direction, 0.5, 2)
    assert pair.gears()[1].placement == expected
    assert nominals(pair) == [gear1.nominal, gear2.nominal]

    pair = HelicalRackPair((17, 12), 2, 10, helix_angle=BETA, axial_offset=2, **place)
    rack = HelicalRack(12, 2, 10, helix_angle=-BETA)
    pair.teeth = 1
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


def test_fixed_rack():
    pair = SpurRackPair((20, 10), 2, 5, fixed="rack", placement=TILT, travel=4)
    pair.backlash = None
    pinion, rack = pair.gears()
    assert rack.placement == TILT
    # the heights are the same way around as with a fixed pinion
    pair.axial_offset = 3
    local = TILT.invert() * pair.gears()[0].placement
    np.testing.assert_allclose(local.translation, [20, 4, -3], atol=1e-9)
    pair.teeth = 1
    with pytest.raises(ValueError, match="teeth"):
        pair.gears()
    with pytest.raises(ValueError, match="travel"):
        SpurRackPair((20, 10), travel=1).gears()
    with pytest.raises(ValueError, match="fixed"):
        SpurRackPair((20, 10), fixed="gear").gears()


def test_mating_rolling_circles():
    pair = CycloidGearPair((8, 30), 2, 5, rolling_radius=(2, 7.5))
    pinion, wheel = nominals(pair)
    assert pinion.rolling_radius_a == wheel.rolling_radius_d == 7.5
    assert pinion.rolling_radius_d == wheel.rolling_radius_a == 2
    pair.rolling_radius[0] = 4
    with pytest.raises(ValueError, match="pitch radius"):
        pair.gears()


def test_bevel_warns_once():
    with pytest.warns(UserWarning, match="add up to 0") as record:
        BevelGearPair((17, 31), 2, 8, profile_shift=0.3, backlash=0.1)
    assert len(record) == 1


# --- solids -----------------------------------------------------------------------


@pytest.mark.parametrize(
    "name", ["spur", "cycloid", "spur rack", "spur ring", "cycloid ring"]
)
def test_build_parts(name):
    parts = PAIRS[name](backlash=0.1).build_parts()
    assert all(cad.is_valid(part) for part in parts)
    common = parts[0] & parts[1]
    assert common is None or sum(s.volume for s in common.solids()) < 1e-3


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
