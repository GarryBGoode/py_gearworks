"""Backlash formulas (gearmath/backlash.py) and classes (mesh/backlash.py)."""

import numpy as np
import pytest

import py_gearworks.functions as fn
from py_gearworks.defs import PI
from py_gearworks.engine import Gear, GearDomain, GearSection
from py_gearworks.engine.flanks import CycloidToothSide
from py_gearworks.engine.gear import straight_extrusion
from py_gearworks.gearmath.backlash import internal_tip_clearance
from py_gearworks.gearmath.meshing import calc_involute_mesh_distance
from py_gearworks.mesh import Backlash, InvoluteBacklash
from py_gearworks.presets import (
    BevelGear,
    HelicalGear,
    HelicalRack,
    HelicalRingGear,
    SpurGear,
    SpurRack,
    SpurRingGear,
)

BETA = np.radians(25)


def spur_pair():
    return SpurGear(17, module=2, profile_shift=0.3, thinning=0.02), SpurGear(
        31, module=2
    )


def helical_pair():
    return (
        HelicalGear(17, module=2, helix_angle=BETA, profile_shift=0.3),
        HelicalGear(31, module=2, helix_angle=-BETA, thinning=0.01),
    )


def rack_pair():
    return SpurGear(17, module=2, profile_shift=0.3), SpurRack(
        12, module=2, thinning=0.01
    )


def helical_rack_pair():
    """Rack first: the order is free."""
    return (
        HelicalRack(12, module=2, helix_angle=-BETA),
        HelicalGear(17, module=2, helix_angle=BETA, profile_shift=0.3),
    )


def ring_pair():
    return SpurGear(17, module=2, profile_shift=0.3), SpurRingGear(
        50, module=2, thinning=0.01
    )


def helical_ring_pair():
    """Ring first: the order is free."""
    return (
        HelicalRingGear(50, module=2, helix_angle=BETA, profile_shift=0.2),
        HelicalGear(17, module=2, helix_angle=BETA),
    )


PAIRS = [
    spur_pair,
    helical_pair,
    rack_pair,
    helical_rack_pair,
    ring_pair,
    helical_ring_pair,
]


def cycloid_gear(z, thinning):
    side = CycloidToothSide(half_thickness=PI / 4 - thinning)
    section = GearSection(GearDomain.create_external(z), side)
    return Gear(section, straight_extrusion(1.0), scale=2.0)


# --- formulas ---------------------------------------------------------------------


def test_inverse_involute_function():
    alpha = np.array([0.0, 1e-6, 1e-3, 0.1, 0.35, 1.0, 1.5, 1.57])
    inverse = fn.inverse_involute_function(np.tan(alpha) - alpha)
    # tan(a) - a loses digits at small angles
    np.testing.assert_allclose(inverse[2:], alpha[2:], rtol=1e-8)
    np.testing.assert_allclose(inverse[:2], alpha[:2], atol=1e-5)
    assert np.ndim(fn.inverse_involute_function(0.01)) == 0
    assert np.isnan(fn.inverse_involute_function(-0.01))


@pytest.mark.parametrize("pair", [spur_pair, helical_pair])
@pytest.mark.parametrize("j", [0.0, 0.12, 1.0])
def test_distance_matches_old_code(pair, j):
    gears = pair()
    backlash = InvoluteBacklash.from_gears(*gears)
    backlash.along_line_of_action = j

    alpha = backlash.pressure_angle
    radii = np.array([backlash.radius1, backlash.radius2])
    half = np.array([backlash.half_thickness1, backlash.half_thickness2])
    angles = half * backlash.module / radii + fn.involute_function(alpha)
    old = calc_involute_mesh_distance(
        *(radii * np.cos(alpha)), *angles, 2 * PI / 31, backlash=j
    )
    assert backlash.center_distance == pytest.approx(old, abs=1e-8)


def test_rack_is_a_large_gear():
    gear, rack = rack_pair()
    to_rack = InvoluteBacklash.from_gears(gear, rack)
    to_gear = InvoluteBacklash.from_gears(
        gear, SpurGear(10**6, module=2, thinning=0.01)
    )
    for backlash in (to_rack, to_gear):
        backlash.along_line_of_action = 0.12
    offsets = [
        b.center_distance - b.reference_center_distance for b in (to_rack, to_gear)
    ]
    assert offsets[0] == pytest.approx(offsets[1], abs=1e-5)
    assert to_rack.angle1 == pytest.approx(to_gear.angle1)
    assert to_rack.circumferential == pytest.approx(to_gear.circumferential, rel=1e-5)


# --- InvoluteBacklash ---------------------------------------------------------------


@pytest.mark.parametrize("pair", PAIRS)
@pytest.mark.parametrize(
    "name",
    [
        "along_line_of_action",
        "normal",
        "circumferential",
        "coefficient",
        "angle1",
        "angle2",
    ],
)
@pytest.mark.parametrize("value", [0.0, 0.004, 0.1, -0.003])
def test_setters(pair, name, value):
    backlash = InvoluteBacklash.from_gears(*pair())
    index = {"angle1": 1, "angle2": 2}.get(name)
    if index and np.isinf(getattr(backlash, f"radius{index}")):
        with pytest.raises(ValueError, match="rack"):
            setattr(backlash, name, value)
        assert getattr(backlash, name) == 0
        return
    if backlash.has_ring and index and value == 0.1:
        value = 0.01  # more play is not possible in a ring
    setattr(backlash, name, value)
    assert getattr(backlash, name) == pytest.approx(value, abs=1e-10)
    assert backlash.radial == pytest.approx(0, abs=1e-8) or np.sign(
        backlash.radial
    ) == np.sign(value)


@pytest.mark.parametrize("pair", PAIRS)
def test_views_agree(pair):
    """One backlash, seen as arcs on the operating pitch circles."""
    backlash = InvoluteBacklash.from_gears(*pair())
    backlash.along_line_of_action = 0.12
    scale = backlash.operating_module / backlash.module
    arcs = [
        angle * abs(radius) * scale
        for angle, radius in (
            (backlash.angle1, backlash.radius1),
            (backlash.angle2, backlash.radius2),
        )
        if np.isfinite(radius)
    ]
    np.testing.assert_allclose(arcs, backlash.circumferential)
    if not backlash.has_rack:
        # the operating pitch circles touch
        assert backlash.reference_center_distance * scale == pytest.approx(
            backlash.center_distance
        )


def test_normal_backlash():
    backlash = InvoluteBacklash.from_gears(*helical_pair())
    backlash.along_line_of_action = 0.12
    # base helix angle from the normal pressure angle, another textbook formula
    beta_b = np.arcsin(np.sin(BETA) * np.cos(np.radians(20)))
    assert backlash.normal == pytest.approx(0.12 * np.cos(beta_b))


def test_moving_apart_adds_backlash():
    backlash = InvoluteBacklash.from_gears(*spur_pair())
    backlash.along_line_of_action = 0.0
    tight = backlash.center_distance
    backlash.center_distance = tight + 0.1
    assert backlash.along_line_of_action > 0
    assert backlash.radial == pytest.approx(0.1)


def test_impossible_distance():
    backlash = InvoluteBacklash.from_gears(*spur_pair())
    before = backlash.center_distance
    for name, value in (
        ("center_distance", 0.9 * before),
        ("along_line_of_action", -10.0),
        ("circumferential", -10.0),
    ):
        with pytest.raises(ValueError, match="base circles"):
            setattr(backlash, name, value)
    assert backlash.center_distance == before


@pytest.mark.parametrize("pair", PAIRS)
@pytest.mark.parametrize("backlash_type", InvoluteBacklash.TYPES)
def test_to_circumferential(pair, backlash_type):
    backlash = InvoluteBacklash.from_gears(*pair())
    backlash.center_distance += 0.3
    value = getattr(backlash, backlash_type)
    if value == 0:
        with pytest.raises(ValueError, match="rack"):
            backlash.to_circumferential(backlash_type, 0.1)
        return
    result = backlash.to_circumferential(backlash_type, value)
    assert result == pytest.approx(backlash.circumferential)


def test_unknown_type():
    backlash = Backlash.from_gears(*spur_pair())
    with pytest.raises(ValueError, match="only as one of circumferential"):
        backlash.to_circumferential("along_line_of_action", 0.1)


# --- thickness --------------------------------------------------------------------


@pytest.mark.parametrize("offset", [0.0, 0.7])
def test_thinning_for(offset):
    """New gears with the calculated thinning have the backlash at that distance."""
    gear1, gear2 = SpurGear(17, module=2), SpurGear(31, module=2)
    backlash = InvoluteBacklash.from_gears(gear1, gear2)
    distance = backlash.center_distance + offset
    backlash.center_distance = distance
    thinning = backlash.thinning_for(0.15)

    thinner = InvoluteBacklash.from_gears(
        SpurGear(17, module=2, thinning=0.3 * thinning),
        SpurGear(31, module=2, thinning=0.7 * thinning),
    )
    thinner.center_distance = distance
    assert thinner.circumferential == pytest.approx(0.15)


@pytest.mark.parametrize("cls", [SpurGear, HelicalGear, BevelGear])
def test_thickness_is_the_one_at_the_crown(cls):
    kwargs = {"profile_shift": 0.3, "thinning": 0.02}
    plain = cls(20, module=2, width=5, **kwargs)
    crowned = cls(20, module=2, width=5, **kwargs, crowning=0.02)
    mate = cls(30, module=2, width=5)
    expected = plain.section_at(0.5).primary_side.half_thickness
    for gear in (plain, crowned):
        assert Backlash.from_gears(gear, mate).half_thickness1 == pytest.approx(
            expected
        )


# --- general Backlash ---------------------------------------------------------------


def test_general_backlash_on_cycloids():
    gears = cycloid_gear(17, 0.02), cycloid_gear(31, 0.03)
    backlash = Backlash.from_gears(*gears)
    assert backlash.circumferential == pytest.approx(2 * 2 * 0.05)
    assert backlash.angle2 == pytest.approx(0.2 / 31)
    assert backlash.center_distance == pytest.approx(48)
    with pytest.raises(AttributeError):
        backlash.center_distance = 49
    with pytest.raises(TypeError, match="involute"):
        InvoluteBacklash.from_gears(*gears)


def test_general_matches_involute_at_reference_distance():
    for pair in PAIRS:
        gears = pair()
        general, involute = (c.from_gears(*gears) for c in (Backlash, InvoluteBacklash))
        for name in ("center_distance", "circumferential", "coefficient", "angle1"):
            assert getattr(general, name) == pytest.approx(getattr(involute, name))


def test_pairs_that_dont_mesh():
    with pytest.raises(ValueError, match="module"):
        Backlash.from_gears(SpurGear(20, module=2), SpurGear(20, module=3))
    with pytest.raises(ValueError, match="pressure angle"):
        InvoluteBacklash.from_gears(SpurGear(20), SpurGear(20, pressure_angle=0.4))
    with pytest.raises(ValueError, match="racks"):
        Backlash.from_gears(SpurRack(5), SpurRack(5))
    with pytest.raises(TypeError, match="cylindrical|involute"):
        InvoluteBacklash.from_gears(BevelGear(20), BevelGear(20))
    for radii in ((-10.0, -30.0), (np.inf, -30.0), (30.0, -30.0)):
        with pytest.raises(ValueError, match="ring"):
            Backlash(1.0, *radii, PI / 4, PI / 4)


# --- rings ------------------------------------------------------------------------


def test_ring_moves_the_other_way():
    """More center distance is less backlash, up to a limit."""
    gears = SpurGear(17, module=2, thinning=0.02), SpurRingGear(50, module=2)
    backlash = InvoluteBacklash.from_gears(*gears)
    assert backlash.center_distance == pytest.approx(33)
    before = backlash.circumferential
    assert before == pytest.approx(2 * 2 * 0.02)
    backlash.center_distance -= 0.1
    assert backlash.circumferential > before
    assert backlash.working_pressure_angle < backlash.pressure_angle
    for name, value in (("along_line_of_action", 100.0), ("circumferential", 100.0)):
        with pytest.raises(ValueError, match="thinner teeth"):
            setattr(backlash, name, value)


def test_ring_shifts_that_cancel():
    """x1 + x2 = 0 keeps the distance, as on external gears."""
    gears = (
        SpurGear(17, module=2, profile_shift=0.3),
        SpurRingGear(50, module=2, profile_shift=-0.3),
    )
    backlash = InvoluteBacklash.from_gears(*gears)
    assert backlash.circumferential == pytest.approx(0, abs=1e-12)


def test_internal_tip_clearance():
    """Checked on profiles: 30 / 36 teeth collide, 30 / 40 don't."""

    def clearance(z1, z2):
        cos_alpha = np.cos(np.radians(20))
        r1, r2 = z1 / 2, z2 / 2
        radii = r1 + 1, r2 - 1, r1 * cos_alpha, r2 * cos_alpha
        return internal_tip_clearance(*radii, r2 - r1)

    assert clearance(30, 36) < 0 < clearance(30, 40)
    # one tooth of difference: the tips of the pinion are outside of the ring's
    assert clearance(60, 61) == -np.inf
    # no overlap of the tooth heights
    assert internal_tip_clearance(10, 31, 9, 28, 20) == np.inf
