"""CylindricalMesh and RackMesh (mesh/), checked by contact of actual profiles."""

import doctest
import warnings
from importlib import import_module
from pathlib import Path

import numpy as np
import pytest
from shapely import affinity
from shapely.geometry import Polygon

import py_gearworks.curves as crv
import py_gearworks.wrapper as old
from py_gearworks.defs import OUT, PI, UP
from py_gearworks.engine import Gear, GearDomain, GearSection, Placement
from py_gearworks.engine.domain import Bend, Closure, HLimits, ToothRange
from py_gearworks.engine.flanks import CycloidToothSide, LinearToothSide
from py_gearworks.engine.gear import straight_extrusion
from py_gearworks.mesh import (
    Backlash,
    CylindricalMesh,
    InvoluteBacklash,
    RackMesh,
)
from py_gearworks.pairs import CycloidGearPair, CycloidRingPair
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
DIRECTION = np.array([np.cos(0.7), np.sin(0.7), 0])


def cycloid_gear(z, radius_a=2.0, radius_d=2.0, thinning=0.02):
    side = CycloidToothSide(radius_a, radius_d, PI / 4 - thinning)
    section = GearSection(GearDomain.create_external(z), side)
    return Gear(section, straight_extrusion(2.5), scale=2.0)


def cycloid_rack(z, radius_a=2.0, radius_d=2.0, thinning=0.02):
    domain = GearDomain(
        range=ToothRange(0.5 - z // 2, z),
        bend=Bend(0.0),
        gamma=0.0,
        h_limits=HLimits(1.0, -1.2, -2.2),
        closure=Closure(0, 0),
    )
    side = CycloidToothSide(radius_a, radius_d, PI / 4 - thinning)
    return Gear(GearSection(domain, side), straight_extrusion(2.5), scale=2.0)


def helical(z, beta, **kwargs):
    return HelicalGear(z, 2, helix_angle=beta, **kwargs)


# gears and axial offset
CASES = {
    "spur": lambda: (SpurGear(17, 2, 5, profile_shift=0.3), SpurGear(31, 2, 5), 0),
    "thinned": lambda: (SpurGear(17, 2, 5, thinning=0.03), SpurGear(18, 2, 5), 0),
    "helical": lambda: (
        helical(17, BETA, width=10, profile_shift=0.3),
        helical(31, -BETA, width=10),
        0,
    ),
    "helical anchors": lambda: (
        helical(17, BETA, width=10, anchor=0.5),
        helical(31, -BETA, width=6, anchor=0.2),
        2.5,
    ),
    # the reference section of gear 2 is below gear 1
    "helical offset": lambda: (
        helical(17, BETA, width=10),
        helical(30, -BETA, width=10),
        -4,
    ),
    "herringbone": lambda: (
        helical(17, BETA, width=10, herringbone=True),
        helical(31, -BETA, width=6, herringbone=True, anchor=0.5),
        5,
    ),
    "cycloid": lambda: (cycloid_gear(17, 2.0, 1.6), cycloid_gear(31, 1.6, 2.0), 0),
    "ring": lambda: (
        SpurGear(17, 2, 5, profile_shift=0.3),
        SpurRingGear(50, 2, 5, profile_shift=0.1, addendum_coefficient=0.9),
        0,
    ),
    "ring first": lambda: (SpurRingGear(51, 2, 5), SpurGear(22, 2, 5), 0),
    "helical ring": lambda: (
        helical(22, BETA, width=10, anchor=0.5),
        HelicalRingGear(51, 2, 6, helix_angle=BETA, anchor=0.2),
        2.5,
    ),
    "herringbone ring first": lambda: (
        HelicalRingGear(50, 2, 10, helix_angle=BETA, herringbone=True),
        helical(22, BETA, width=6, herringbone=True, anchor=0.5),
        5,
    ),
    "cycloid ring": lambda: (
        *CycloidRingPair(
            (17, 50),
            2,
            10,
            rolling_radius=(4.25, 1.6),
            helix_angle=BETA,
            thinning=(0.02, 0.01),
            root_fillet=0.2,
            backlash=None,
        ).gears(),
        3,
    ),
    "cycloid preset": lambda: (
        *CycloidGearPair(
            (17, 31),
            2,
            10,
            rolling_radius=(4.25, 1.6),
            helix_angle=BETA,
            thinning=(0.02, 0.01),
            root_fillet=0.2,
            backlash=None,
        ).gears(),
        3,
    ),
}


def polygon(gear, height):
    """Outline at a height above the gear frame, in the gear frame but in real size."""
    z0, z1 = (gear.scale * gear.section_at(w).placement.z for w in (0, 1))
    w = (height - z0) / (z1 - z0)
    to_real_size = crv.AffineTransform.scaling(gear.scale)
    loop = gear.section_at(w).boundary()[0].transformed(to_real_size)
    points = [
        segment(t)[:2]
        for segment in loop.get_segments()
        # empty profile slots have no length, stacked points break shapely
        if np.linalg.norm(segment(1) - segment(0)) > 1e-7
        for t in np.linspace(0, 1, 40, endpoint=False)
    ]
    outline = Polygon(points)
    if gear.section.domain.bend.kappa < 0:
        # the material of a ring is around its teeth
        return outline.buffer(2 * gear.scale).minimum_rotated_rectangle - outline
    return outline


def placed(outline, placement):
    """Outline moved by an upright placement."""
    assert placement.roll == pytest.approx(0) and placement.pitch == pytest.approx(0)
    outline = affinity.rotate(outline, placement.yaw, (0, 0), use_radians=True)
    return affinity.translate(outline, placement.x, placement.y)


def common_heights(gear1, gear2):
    ends = [
        [g.placement.z + g.scale * g.section_at(w).placement.z for w in (0, 1)]
        for g in (gear1, gear2)
    ]
    bottom, top = max(e[0] for e in ends), min(e[1] for e in ends)
    return bottom + (top - bottom) * np.array([0.02, 0.35, 0.95])


@pytest.mark.parametrize("name", CASES)
def test_contact_at_both_ends_of_the_backlash(name):
    gear1, gear2, offset = CASES[name]()
    gear1.placement = Placement(x=3, y=-2, z=1, yaw=0.4)
    mesh = CylindricalMesh(gear1, gear2)
    if isinstance(mesh.backlash, InvoluteBacklash):
        mesh.backlash.along_line_of_action = 0.12

    def place(bias):
        gear2.placement = mesh.mating_placement(DIRECTION, bias, offset)

    check_contact(mesh, place)


def check_contact(mesh, place):
    """The teeth touch at bias = +-1, are apart between, and overlap outside."""
    gear1, gear2 = mesh.gear1, mesh.gear2

    def clearance(bias):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="The teeth overlap")
            place(bias)
        a = placed(outline1, gear1.placement)
        b = placed(outline2, gear2.placement)
        return a.distance(b), a.intersection(b).area

    place(0)
    for height in common_heights(gear1, gear2):
        outline1, outline2 = (
            polygon(gear, height - gear.placement.z) for gear in (gear1, gear2)
        )
        assert clearance(0)[0] > 0.04
        for bias in (-1, 1):
            gap, overlap = clearance(bias)
            # the outlines are polygons, off by about 1e-4
            assert gap < 5e-4
            assert overlap < 5e-5
            assert clearance(1.1 * bias)[1] > 2e-4


@pytest.mark.parametrize("beta", [0.0, BETA])
@pytest.mark.parametrize("offset", [0.0, 3.0])
@pytest.mark.parametrize("bias", [0.0, 1.0])
def test_matches_old_mesh_to(beta, offset, bias):
    def old_gear(z, beta, **kwargs):
        if beta:
            kwargs["helix_angle"] = beta
        cls = old.HelicalGear if beta else old.SpurGear
        return cls(number_of_teeth=z, module=2, height=10, **kwargs)

    old1, old2 = old_gear(17, beta, profile_shift=0.3), old_gear(31, -beta)
    j_module = 0.05
    old2.mesh_to(old1, DIRECTION, j_module, bias, offset)

    mesh = CylindricalMesh(
        helical(17, beta, width=10, profile_shift=0.3), helical(31, -beta, width=10)
    )
    # the old module of this is the one in the inputparam
    mesh.backlash.along_line_of_action = j_module * old2.inputparam.module
    placement = mesh.mating_placement(DIRECTION, bias, offset)

    np.testing.assert_allclose(placement.translation, old2.center, atol=1e-6)
    tooth = 2 * PI / 31
    difference = (placement.yaw - old2.angle + tooth / 2) % tooth - tooth / 2
    assert difference == pytest.approx(0, abs=1e-6)


def test_follows_a_tilted_gear():
    """The relative position doesn't depend on where gear 1 is."""
    gears = helical(17, BETA, width=10), helical(31, -BETA, width=10)
    mesh = CylindricalMesh(*gears)
    flat = mesh.mating_placement(DIRECTION, axial_offset=1)
    tilt = Placement(1, 2, 3, roll=0.5, pitch=-0.8, yaw=0.2)
    gears[0].placement = tilt
    direction = tilt.rotation_matrix() @ DIRECTION
    expected = tilt * flat
    # a part along the axis doesn't matter
    axis = tilt.rotation_matrix() @ OUT
    for extra in (0, 0.6):
        tilted = mesh.mating_placement(5 * direction + extra * axis, axial_offset=1)
        np.testing.assert_allclose(tilted.Tm(), expected.Tm(), atol=1e-12)


def test_moves_nothing():
    gear1, gear2 = SpurGear(20, 2), SpurGear(40, 2)
    mesh = CylindricalMesh(gear1, gear2)
    before = gear2.placement
    mesh.backlash.center_distance = 60.2
    up = mesh.mating_placement(UP)
    np.testing.assert_allclose(up.translation, [0, 60.2, 0], atol=1e-12)
    # along the axis: the X axis of gear 1
    out = mesh.mating_placement(OUT)
    np.testing.assert_allclose(out.translation, [60.2, 0, 0], atol=1e-12)
    assert gear2.placement is before
    assert gear1.placement == Placement()
    assert mesh.ratio == pytest.approx(2)


def test_default_backlash():
    """Only the thinning counts, the center distance follows the profile shift."""
    shifted = CylindricalMesh(SpurGear(17, 2, profile_shift=0.5), SpurGear(31, 2))
    assert shifted.backlash.along_line_of_action == pytest.approx(0, abs=1e-12)
    assert shifted.backlash.center_distance > 48.9
    thinned = CylindricalMesh(SpurGear(17, 2, thinning=0.03), SpurGear(31, 2))
    assert thinned.backlash.center_distance == pytest.approx(48)
    assert thinned.backlash.circumferential == pytest.approx(2 * 2 * 0.03)
    cycloid = CylindricalMesh(cycloid_gear(17), cycloid_gear(31))
    assert type(cycloid.backlash) is Backlash
    assert cycloid.backlash.circumferential == pytest.approx(2 * 2 * 0.04)


def test_misaligned_teeth_warn():
    gears = [helical(20, b, width=10, herringbone=True) for b in (BETA, -BETA)]
    mesh = CylindricalMesh(*gears)
    with pytest.warns(UserWarning, match="apexes"):
        mesh.mating_placement(axial_offset=2)
    with pytest.warns(UserWarning, match="bias"):
        mesh.mating_placement(bias=1.5)


def test_pairs_that_dont_mesh():
    spur = SpurGear(20, 2, 10)
    linear = Gear(
        GearSection(GearDomain.create_external(20), LinearToothSide()),
        straight_extrusion(1.0),
        scale=2.0,
    )
    for mate, error, match in (
        (spur, ValueError, "twice"),
        (SpurRack(5, 2), ValueError, "rack"),
        (BevelGear(20, 2), ValueError, "Bevel"),
        (SpurGear(20, 3), ValueError, "module"),
        (cycloid_gear(20), NotImplementedError, "both cycloid"),
        (linear, NotImplementedError, "both cycloid"),
        (HelicalGear(20, 2), NotImplementedError, "helix"),
        (SpurRingGear(20, 2), ValueError, "smaller than its ring"),
    ):
        with pytest.raises(error, match=match):
            CylindricalMesh(spur, mate)
    with pytest.raises(ValueError, match="rolling radius"):
        CylindricalMesh(cycloid_gear(20, 2.0, 1.6), cycloid_gear(20, 2.0, 1.6))
    mesh = CylindricalMesh(spur, SpurGear(20, 2, 10))
    with pytest.raises(ValueError, match="zero vector"):
        mesh.mating_placement(np.zeros(3))


def test_gears_without_common_width():
    """The teeth line up as if both gears continued to the middle of the gap."""
    gears = [HelicalGear(z, 2, 10, helix_angle=b) for z, b in ((20, BETA), (30, -BETA))]
    mesh = CylindricalMesh(*gears)
    near, far = (mesh.mating_placement(axial_offset=h) for h in (0, 15))
    assert far.z == pytest.approx(15)
    # the teeth of gear 2 at the same height point the same way in both places
    twist = np.tan(-BETA) * 15 / mesh.backlash.radius2
    pitch_angle = 2 * PI / 30
    turn = (near.yaw + twist - far.yaw) / pitch_angle
    assert turn == pytest.approx(round(turn), abs=1e-9)
    gears[1].placement = far
    assert mesh.transverse_contact_ratio() > 1


def test_rings_that_dont_mesh():
    ring = HelicalRingGear(60, 2, helix_angle=BETA)
    with pytest.raises(NotImplementedError, match="same helix"):
        CylindricalMesh(helical(20, -BETA), ring)
    with pytest.raises(ValueError, match="external gear"):
        CylindricalMesh(ring, HelicalRingGear(80, 2, helix_angle=BETA))
    with pytest.raises(ValueError, match="rack"):
        RackMesh(SpurRingGear(60, 2), SpurRack(10, 2))


def test_few_teeth_of_difference_warn():
    with pytest.warns(UserWarning, match="collide"):
        CylindricalMesh(SpurGear(30, 2), SpurRingGear(36, 2)).mating_placement()
    with pytest.warns(UserWarning, match="rolling radii"):
        CycloidRingPair((30, 36), rolling_radius=2).gears()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        CylindricalMesh(SpurGear(30, 2), SpurRingGear(40, 2)).mating_placement()
        CycloidRingPair((30, 38), rolling_radius=2).gears()


# --- RackMesh -------------------------------------------------------------------

RACK_CASES = {
    "spur": lambda: (SpurGear(17, 2, 5, profile_shift=0.3), SpurRack(12, 2, 5), 0),
    "helical": lambda: (
        helical(17, BETA, width=10, anchor=0.5),
        HelicalRack(12, 2, 8, helix_angle=-BETA, anchor=0.2),
        2.5,
    ),
    "herringbone": lambda: (
        helical(17, BETA, width=10, herringbone=True),
        HelicalRack(12, 2, 6, helix_angle=-BETA, herringbone=True, anchor=0.5),
        5,
    ),
    "cycloid": lambda: (cycloid_gear(17, 2.0, 1.6), cycloid_rack(12, 1.6, 2.0), 0),
}


@pytest.mark.parametrize("moving", ["rack", "pinion"])
@pytest.mark.parametrize("name", RACK_CASES)
def test_rack_contact(name, moving):
    """`offset` is the height of the rack above the pinion."""
    pinion, rack, offset = RACK_CASES[name]()
    mesh = RackMesh(pinion, rack)
    if isinstance(mesh.backlash, InvoluteBacklash):
        mesh.backlash.along_line_of_action = 0.12
    fixed = Placement(x=3, y=-2, z=1, yaw=0.4)
    if moving == "rack":
        pinion.placement = fixed

        def place(bias):
            rack.placement = mesh.mating_rack_placement(DIRECTION, bias, offset)

    else:
        rack.placement = fixed

        def place(bias):
            pinion.placement = mesh.mating_pinion_placement(4.3, bias, -offset)

    check_contact(mesh, place)


@pytest.mark.parametrize("offset", [0.0, 3.0])
def test_both_ways_to_place_agree(offset):
    """Placing the pinion on the placed rack brings it back, up to whole teeth."""
    tilt = Placement(1, 2, 3, roll=0.5, pitch=-0.8, yaw=0.2)
    pinion = helical(17, BETA, width=10, placement=tilt)
    rack = HelicalRack(12, 2, 10, helix_angle=-BETA)
    mesh = RackMesh(pinion, rack)
    direction = tilt.rotation_matrix() @ DIRECTION
    for teeth in (0, 2):
        rack.placement = mesh.mating_rack_placement(
            direction, axial_offset=offset, teeth=teeth
        )
        local = rack.placement.invert() * tilt
        assert local.x == pytest.approx(mesh.backlash.center_distance)
        pitch = PI * pinion.scale
        assert abs(local.y + teeth * pitch) <= pitch / 2 + 1e-9
        back = mesh.mating_pinion_placement(local.y, axial_offset=-offset)
        turn = tilt.invert() * back
        np.testing.assert_allclose(turn.translation, 0, atol=1e-9)
        count = turn.yaw / (2 * PI / 17)
        assert count == pytest.approx(round(count), abs=1e-9)


def test_pinion_rolls():
    mesh = RackMesh(SpurGear(20, 2), SpurRack(10, 2))
    start, end = mesh.mating_pinion_placement(0), mesh.mating_pinion_placement(3)
    assert end.y - start.y == pytest.approx(3)
    turn = (end.yaw - start.yaw) % (2 * PI)
    assert turn == pytest.approx(2 * PI * 3 / mesh.travel_per_turn)


@pytest.mark.parametrize("beta", [0.0, BETA])
@pytest.mark.parametrize("bias", [0.0, 1.0])
def test_rack_matches_old_mesh_to(beta, bias):
    """Old racks take the same helix sign as the gear, and shift the other way."""
    kwargs = {"module": 2, "height": 10}
    helix = {"helix_angle": beta} if beta else {}
    gear_cls = old.HelicalGear if beta else old.SpurGear
    rack_cls = old.HelicalRack if beta else old.InvoluteRack
    old_gear = gear_cls(number_of_teeth=17, profile_shift=0.3, **kwargs, **helix)
    old_rack = rack_cls(number_of_teeth=12, **kwargs, **helix)
    old_rack.mesh_to(old_gear, DIRECTION, backlash=0.05, angle_bias=bias)

    mesh = RackMesh(
        helical(17, beta, width=10, profile_shift=0.3),
        HelicalRack(12, 2, 10, helix_angle=-beta),
    )
    mesh.backlash.along_line_of_action = 0.05 * old_gear.module
    placement = mesh.mating_rack_placement(DIRECTION, -bias)
    # The old build_part moves the teeth by `offset` on top of the position.
    # Along the rack only up to whole teeth.
    difference = placement.rotation_matrix().T @ (
        old_rack.position - placement.translation
    )
    pitch = PI * mesh.rack.scale
    difference[1] += old_rack.offset * PI * old_rack.module
    difference[1] = (difference[1] + pitch / 2) % pitch - pitch / 2
    np.testing.assert_allclose(difference, 0, atol=1e-6)


def test_rack_pairs_that_dont_mesh():
    pinion, rack = SpurGear(20, 2), SpurRack(10, 2)
    for gears in ((rack, pinion), (pinion, pinion), (rack, rack)):
        with pytest.raises(ValueError, match="gear first"):
            RackMesh(*gears)
    with pytest.raises(NotImplementedError, match="helix"):
        RackMesh(helical(20, BETA), HelicalRack(10, 2, helix_angle=BETA))
    with pytest.raises(ValueError, match="rolling radius"):
        RackMesh(cycloid_gear(20, 2.0, 1.6), cycloid_rack(10, 2.0, 1.6))
    with pytest.raises(ValueError, match="whole teeth"):
        RackMesh(pinion, rack).mating_rack_placement(teeth=0.5)


# --- shortcuts and docs -------------------------------------------------------------


def test_preset_mesh_to():
    """Moves the gear it is called on, like the old one."""
    fixed = Placement(1, 2, 3, roll=0.5, pitch=-0.8, yaw=0.2)
    gear = helical(17, BETA, width=10, thinning=0.02, placement=fixed)
    mate = helical(31, -BETA, width=10)
    rack = HelicalRack(12, 2, 10, helix_angle=-BETA)

    mate.mesh_to(gear)
    assert mate.placement == CylindricalMesh(gear, mate).mating_placement()
    mate.mesh_to(gear, DIRECTION, 0.1, 0.5, 2)
    mesh = CylindricalMesh(gear, mate)
    mesh.backlash.along_line_of_action = 0.1
    assert mate.placement == mesh.mating_placement(DIRECTION, 0.5, 2)

    rack.mesh_to(gear, DIRECTION, 0.1, 0.5, 2, teeth=1)
    mesh = RackMesh(gear, rack)
    mesh.backlash.along_line_of_action = 0.1
    assert rack.placement == mesh.mating_rack_placement(DIRECTION, 0.5, 2, 1)
    assert gear.placement == fixed
    with pytest.raises(ValueError, match="RackMesh"):
        gear.mesh_to(rack)


@pytest.mark.parametrize(
    "module",
    ["gearmath.backlash", "gearmath.basic_gearmath"]
    + [
        f"mesh.{name}"
        for name in ("backlash", "base", "bevel", "cylindrical", "planetary")
    ]
    + [
        f"pairs.{name}"
        for name in ("base", "bevel", "cycloid", "involute", "planetary")
    ]
    + ["presets.cycloid", "presets.ring", "gearmath.planetary"],
)
def test_doctests(module):
    assert doctest.testmod(import_module(f"py_gearworks.{module}")).failed == 0


def test_docs_page():
    page = Path(__file__).parents[1] / "docs/source/development/pairs.rst"
    result = doctest.testfile(str(page), module_relative=False, encoding="utf-8")
    assert result.attempted > 0 and result.failed == 0
