"""Contact in the transverse section (mesh/contact.py), checked with the real flanks."""

import doctest

import numpy as np
import pytest
from scipy.optimize import brentq, minimize_scalar

import py_gearworks.curves as crv
import py_gearworks.gearmath.contact as contact
from py_gearworks.defs import PI
from py_gearworks.engine import Gear, GearDomain, GearSection, Placement
from py_gearworks.engine.flanks import CycloidToothSide, InvoluteToothSide
from py_gearworks.engine.profile import SIDE_SLOTS
from py_gearworks.gearmath import cone_angle_from_teeth
from py_gearworks.mesh import BevelMesh, CylindricalMesh
from py_gearworks.mesh import lines as mesh_lines
from py_gearworks.mesh.base import width_position
from py_gearworks.mesh.contact import theoretical_path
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
from py_gearworks.paramaps import PitchSurface
from py_gearworks.presets import SpurGear

TILT = Placement(1, 2, 3, roll=0.5, pitch=-0.8, yaw=0.2)
DIRECTION = np.array([0.3, 0.8, 0.1])


def engine_bevels(side1, side2, z1=17, z2=31):
    """Mesh of straight bevels that have no preset."""
    gears = []
    for z, cone, side in zip(
        (z1, z2), cone_angle_from_teeth(z1, z2), (side1, side2), strict=True
    ):
        section = GearSection(GearDomain.create_external(z, cone / 2), side)
        law = PitchSurface.cone(2 / z, cone / 2, 4.0).gen_paramap()
        gears.append(Gear(section, law, scale=2.0, placement=TILT))
    mesh = BevelMesh(*gears)
    mesh.gear2.placement = mesh.mating_placement(DIRECTION)
    return mesh


def pair_mesh(cls, *args, **kwargs):
    return cls(*args, placement=TILT, direction=DIRECTION, **kwargs)._mesh


MESHES = {
    "spur": lambda: pair_mesh(SpurGearPair, (12, 31), 2, 5, profile_shift=(0.3, 0.1)),
    "helical": lambda: pair_mesh(
        HelicalGearPair, (17, 31), 2, (5, 9), helix_angle=0.4, axial_offset=1
    ),
    "ring": lambda: pair_mesh(SpurRingPair, (20, 60), 2, 5),
    "rack": lambda: pair_mesh(SpurRackPair, (20, 10), 2, 5),
    "octoid": lambda: pair_mesh(BevelGearPair, (17, 31), 2, 8),
    "octoid spiral": lambda: pair_mesh(BevelGearPair, (20, 40), 2, 8, spiral_angle=0.5),
    "cycloid": lambda: pair_mesh(
        CycloidGearPair, (12, 30), 2, 5, rolling_radius=(3, 5)
    ),
    "cycloid ring": lambda: pair_mesh(
        CycloidRingPair, (12, 40), 2, 5, rolling_radius=(3, 2)
    ),
    "spherical involute": lambda: engine_bevels(
        InvoluteToothSide(), InvoluteToothSide()
    ),
    "cycloid bevel": lambda: engine_bevels(
        CycloidToothSide(2.0, 1.6), CycloidToothSide(1.6, 2.0)
    ),
}


@pytest.mark.parametrize("name", MESHES)
def test_flanks_roll_along_the_path(name):
    """The flank points that meet on the path turn evenly with it, on both gears.

    Compares the path with the generated flanks: a wrong path, a wrong pitch or a wrong
    end all fail here.
    """
    mesh = MESHES[name]()
    sections = mesh._sections(None)
    for slot in SIDE_SLOTS:
        path = theoretical_path(*sections, mesh.backlash, slot)
        start, end = path.reached(*sections, slot)
        assert start < end
        s = np.linspace(start, end, 7)
        points = path.curve(s)
        if slot is SIDE_SLOTS[1]:
            points = points * [1, -1, 1]
        rolled = np.array([path.phase(si) for si in s])
        for number, gear in enumerate(sections, start=1):
            domain = gear.domain
            h, p, v = domain.xyz_to_hpv_center(gear.to_mesh.inverse()(points)).T
            if domain.gamma:
                assert v == pytest.approx(0, abs=1e-9)
            flank = gear.section.profile_unit()[slot]
            p_flank = domain.p_of_s(flank, domain.s_at_h(flank, h))
            turned = (p - p_flank) / PI
            period = abs(domain.bend.z_equiv)
            if np.isfinite(period):
                turned = np.unwrap(turned, period=period)
            # opposite directions: +p of gear 2 is -p of gear 1
            sign = np.sign(turned[-1] - turned[0])
            assert turned - turned[0] == pytest.approx(
                sign * (rolled - rolled[0]), abs=1e-6
            )
            direction = (-1 if slot is SIDE_SLOTS[0] else 1) * (-1) ** (number - 1)
            assert sign == direction

    # the public curves are the same thing, placed in the world
    ends = [curve(np.array([0.0, 1.0])) for curve in mesh.path_of_contact()]
    for points in ends:
        for gear, w in zip(
            (mesh.gear1, mesh.gear2), mesh.section_positions(), strict=True
        ):
            section = gear.section_at(w)
            to_center = (gear.transform() @ section.transform()).inverse()
            heights = section.domain.xyz_to_hpv_center(to_center(points))[:, 0]
            top = section.heights().h_tip
            assert heights.max() < top + 1e-6
    assert 1 < mesh.transverse_contact_ratio() < 3


def flank_distance(gear, w, slot, tooth, point):
    """Distance of a world point from the real flank of one tooth."""
    section = gear.section_at(w)
    bend = section.domain.bend
    to_center = (gear.transform() @ section.transform()).inverse()
    point = bend.c2u(to_center(point))
    flank = section.profile_unit()[slot].transformed(bend.motion(tooth))
    s = np.linspace(0, 1, 201)
    nearest = s[np.argmin(np.linalg.norm(flank(s) - point, axis=1))]
    result = minimize_scalar(
        lambda s: np.linalg.norm(flank(s) - point),
        bounds=(max(nearest - 0.005, 0), min(nearest + 0.005, 1)),
        method="bounded",
        options={"xatol": 1e-12},
    )
    return result.fun * gear.scale


@pytest.mark.parametrize("w", [None, 0.2])
@pytest.mark.parametrize("name", MESHES)
def test_crossings_are_on_the_real_flanks(name, w):
    """Every crossing is on the flank of its tooth, and on the path."""
    mesh = MESHES[name]()
    for slot, crossing_side in zip(SIDE_SLOTS, mesh.crossings(w), strict=True):
        assert len(crossing_side.gap) >= 1
        for gear, w_gear, crossings in zip(
            (mesh.gear1, mesh.gear2),
            mesh.section_positions(w),
            (crossing_side.gear1, crossing_side.gear2),
            strict=True,
        ):
            found = np.isfinite(crossings.phase)
            assert np.any(found)
            assert np.all(np.diff(crossings.phase[found]) == pytest.approx(1))
            for point, tooth in zip(
                crossings.points[found], crossings.tooth[found], strict=True
            ):
                assert flank_distance(gear, w_gear, slot, tooth, point) < 1e-6
        both = np.isfinite(crossing_side.gap)
        distances = np.linalg.norm(
            crossing_side.gear1.points - crossing_side.gear2.points, axis=1
        )
        # a curved path is a bit longer than the distance
        assert crossing_side.gap[both] == pytest.approx(distances[both], rel=1e-3)
        start, end = mesh.phase_range(w)[SIDE_SLOTS.index(slot)]
        assert start < 0 < end
        # where both gears have one, it is on the real path, up to the gap
        for crossings in (crossing_side.gear1, crossing_side.gear2):
            assert np.all(crossings.phase[both] > start - 0.1)
            assert np.all(crossings.phase[both] < end + 0.1)


BIASED = {
    "spur": (SpurGearPair, (12, 31), {"profile_shift": (0.3, 0.1)}),
    "helical": (HelicalGearPair, (17, 31), {"helix_angle": 0.4}),
    "ring": (SpurRingPair, (20, 60), {}),
    "rack": (SpurRackPair, (20, 10), {}),
    "bevel": (BevelGearPair, (17, 31), {"spiral_angle": 0.3}),
    "cycloid": (CycloidGearPair, (12, 30), {}),
    "cycloid ring": (CycloidRingPair, (12, 40), {}),
}


def biased_pair(name, bias=1, **kwargs):
    cls, teeth, options = BIASED[name]
    placement = Placement(1, 2, 3, roll=0.5, pitch=-0.8, yaw=kwargs.pop("yaw", 0.2))
    options = options | {"backlash": 0.1, "direction": DIRECTION} | kwargs
    return cls(teeth, module=2, width=8, bias=bias, placement=placement, **options)


@pytest.mark.parametrize("name", BIASED)
def test_bias_names_the_side_that_touches(name):
    gaps = []
    for bias in (1, 0, -1):
        contact = biased_pair(name, bias).contact
        gaps.append([np.nanmean(side.gap) for side in contact.crossings()])
        touching = [len(points) > 0 for points in contact.points()]
        assert touching == [bias == 1, bias == -1]
    full = gaps[0][1]
    assert full > 0.05
    expected = [[0, full], [full / 2, full / 2], [full, 0]]
    # the gap of curved paths isn't the same everywhere
    assert np.array(gaps) == pytest.approx(np.array(expected), rel=0.1, abs=1e-9)
    pair = biased_pair(name)
    if hasattr(pair.backlash, "along_line_of_action"):
        assert full == pytest.approx(pair.backlash.along_line_of_action)


@pytest.mark.parametrize("name", BIASED)
@pytest.mark.parametrize("side", [0, 1])
def test_turn_to_a_phase(name, side):
    """phase_offset and turn_per_phase bring a contact to any place on the path."""
    bias = 1 - 2 * side
    pair = biased_pair(name, bias)
    contact = pair.contact
    crossing_side = contact.crossings()[side]
    assert abs(crossing_side.phase_offset) <= 0.5
    start, end = contact.phase_range()[side]
    path = contact.path()[side]
    for phase, place in ((start, path(0.0)), (end, path(1.0)), (0.0, None)):
        turn = (phase + crossing_side.phase_offset) * crossing_side.turn_per_phase
        turned = pair.turned(turn).contact
        phases = turned.crossings()[side].gear1.phase
        assert np.nanmin(np.abs(phases - phase)) < 1e-7
        if place is not None:
            distances = np.linalg.norm(turned.points()[side] - place, axis=1)
            assert distances.min() < 1e-5


def test_number_of_contacts():
    """On average it is the contact ratio."""
    counts = []
    steps = 24
    for yaw in np.arange(steps) / steps * 2 * PI / 12:
        contact = biased_pair("spur", yaw=yaw).contact
        counts.append(len(contact.points().primary))
    assert set(counts) == {1, 2}
    ratio = contact.transverse_ratio()
    assert np.mean(counts) == pytest.approx(ratio, abs=1 / steps)
    start, end = contact.phase_range().primary
    assert end - start == pytest.approx(ratio)


def test_overlap_ratio_formula():
    """b sin(beta) / (pi m_n), with the common width b."""
    beta, width = 0.4, 20

    def overlap(cls, teeth=(17, 31), **kwargs):
        options = {"width": width, "helix_angle": beta} | kwargs
        return cls(teeth, module=2, **options).contact.overlap_ratio()

    expected = width * np.sin(beta) / (PI * 2)
    assert overlap(HelicalGearPair) == pytest.approx(expected)
    assert overlap(HelicalGearPair, helix_angle=-beta) == pytest.approx(expected)
    assert overlap(HelicalRingPair, (17, 50)) == pytest.approx(expected)
    assert overlap(HelicalRackPair) == pytest.approx(expected)
    # narrower gear 2, and gears that only overlap for 15 mm
    narrow = overlap(HelicalGearPair, width=(20, 8))
    assert narrow == pytest.approx(expected * 8 / 20)
    shifted = overlap(HelicalGearPair, axial_offset=5)
    assert shifted == pytest.approx(expected * 15 / 20)
    assert overlap(HelicalGearPair, axial_offset=25) == 0
    # one half of a herringbone
    halved = overlap(HelicalGearPair, herringbone=True)
    assert halved == pytest.approx(expected / 2)
    straight = SpurGearPair((17, 31), 2, 5).contact
    assert straight.overlap_ratio() == 0
    assert straight.total_ratio() == straight.transverse_ratio()


def test_overlap_ratio_of_spiral_bevels():
    """The phase of the crossings changes by as much from one end to the other."""
    pair = BevelGearPair((17, 31), 2, 8, spiral_angle=0.5)
    overlap = pair.contact.overlap_ratio()
    assert 0.3 < overlap < 2
    for crossing_ends in zip(*(pair.contact.crossings(w) for w in (0, 1)), strict=True):
        start, end = (-side.phase_offset for side in crossing_ends)
        # the nearest crossing can be the one of another tooth
        change = end - start
        rest = min(to_integer(overlap - change), to_integer(overlap + change))
        assert rest < 1e-6


def to_integer(x):
    """Distance from the nearest whole number."""
    return abs(x - np.rint(x))


@pytest.mark.parametrize("herringbone", [False, True])
def test_total_ratio_is_the_number_of_pairs(herringbone):
    """Counts the pairs of teeth that touch anywhere on the width, over one pitch."""
    pair = HelicalGearPair(
        (17, 31), 2, 12, helix_angle=0.4, bias=1, herringbone=herringbone
    )
    # the contact moves along the width by less than the length of the path, so a pair
    # that touches somewhere between these sections touches in one of them too
    widths = (0, 0.5, 1)
    assert pair.contact.overlap_ratio() < pair.contact.transverse_ratio()
    steps, count = 16, 0
    for turn in np.arange(steps) / steps:
        contact = pair.turned(turn).contact
        touching = set()
        for w in widths:
            side = contact.crossings(w).primary
            touching |= set(side.gear1.tooth[np.abs(side.gap) < 1e-6])
        count += len(touching)
    expected = pair.contact.total_ratio()
    assert count / steps == pytest.approx(expected, abs=1 / steps)


def distance_from(curve, point):
    """Distance of a point from a curve."""
    s = np.linspace(0, 1, 41)
    nearest = s[np.argmin(np.linalg.norm(curve(s) - point, axis=1))]
    return minimize_scalar(
        lambda s: np.linalg.norm(curve(float(s)) - point),
        bounds=(max(nearest - 0.03, 0), min(nearest + 0.03, 1)),
        method="bounded",
        options={"xatol": 1e-10},
    ).fun


LINES = {
    **{name: lambda name=name: biased_pair(name, 1) for name in BIASED},
    "helical cycloid": lambda: biased_pair("cycloid", 1, helix_angle=0.5),
    "crowned": lambda: biased_pair("helical", 1, crowning=0.01),
    "chamfered": lambda: biased_pair("helical", 1, end_chamfer=0.3),
    "chamfered rack": lambda: biased_pair("rack", 1, end_chamfer=0.3),
    "herringbone": lambda: biased_pair("helical", 1, herringbone=True),
}


@pytest.mark.parametrize("name", LINES)
def test_lines_go_through_the_points(name):
    """In every section there is one line for each crossing and each contact."""
    contact = LINES[name]().contact
    all_crossing_lines = contact.crossing_lines()
    contact_lines = contact.lines()
    assert not contact_lines.secondary
    for w in (0.0, 0.13, 0.5, 0.77):
        sides = zip(contact.crossings(w), all_crossing_lines, strict=True)
        for crossing_side, crossing_lines in sides:
            for crossings, lines in (
                (crossing_side.gear1, crossing_lines.gear1),
                (crossing_side.gear2, crossing_lines.gear2),
            ):
                found = np.isfinite(crossings.phase)
                for point, tooth in zip(
                    crossings.points[found], crossings.tooth[found], strict=True
                ):
                    near = [
                        line.tooth == tooth
                        for line in lines
                        if distance_from(line.curve, point) < 1e-6
                    ]
                    assert near == [True]
        for point in contact.points(w).primary:
            distances = [distance_from(line, point) for line in contact_lines.primary]
            assert np.sum(np.array(distances) < 1e-6) == 1


@pytest.mark.parametrize("name", LINES)
def test_points_of_the_lines_are_crossings(name):
    """And there is nothing in the lines that isn't in the sections."""
    mesh = LINES[name]()._mesh
    to_gear1 = mesh.gear1.placement.to_affine_transform().inverse()
    bevel = name == "bevel"

    def w_of(point):
        x, y, z = to_gear1(point)
        if not bevel:
            bottom, top = (width_position(mesh.gear1, w) for w in (0, 1))
            return (z - bottom) / (top - bottom)
        # same distance from the apex as the pitch circle

        def error(w):
            section = mesh.gear1.section_at(w)
            domain, scale = section.domain, section.scale * mesh.gear1.scale
            apex = section.placement.z * mesh.gear1.scale + domain.apex_height * scale
            distance = np.linalg.norm([x, y, z - apex])
            return distance - domain.radius_sphere * scale

        return brentq(error, -0.01, 1.01)

    contact_lines = mesh.contact_lines()
    for i, crossing_lines in enumerate(mesh.crossing_lines()):
        for number in ("gear1", "gear2"):
            for line in getattr(crossing_lines, number):
                point = line.curve(0.4)
                crossings = getattr(mesh.crossings(w_of(point))[i], number)
                same = crossings.tooth == line.tooth
                assert crossings.points[same] == pytest.approx(
                    np.array([point]), abs=1e-6
                )
        for curve in contact_lines[i]:
            point = curve(0.4)
            points = mesh.contact_points(w_of(point))[i]
            assert np.min(np.linalg.norm(points - point, axis=1)) < 1e-6


def test_contact_lines_of_helical_gears():
    """Straight, and tilted from the axis by the helix angle on the base cylinder."""
    beta, alpha, width = 0.4, np.radians(20), 20
    pair = HelicalGearPair(
        (17, 31), 2, width, helix_angle=beta, pressure_angle=alpha, bias=1
    )
    lines = pair.contact.lines().primary
    assert len(lines) >= 2
    sin_base = np.sin(beta) * np.cos(alpha)
    for line in lines:
        assert isinstance(line, crv.LineCurve)
        direction = (line(1) - line(0)) / line.length
        assert direction[2] == pytest.approx(np.sqrt(1 - sin_base**2))
    # on average the length is transverse ratio * width / cos(base helix)
    steps = 8
    total = np.mean(
        [
            sum(line.length for line in pair.turned(turn).contact.lines().primary)
            for turn in np.arange(steps) / steps
        ]
    )
    expected = pair.contact.transverse_ratio() * width / np.sqrt(1 - sin_base**2)
    assert total == pytest.approx(expected, rel=0.02)


def test_contact_lines_of_herringbone_gears():
    """The two halves join at the apex, in the middle of the width."""
    contact = biased_pair("helical", herringbone=True).contact
    corner = contact.points(0.5).primary
    lines = contact.lines().primary
    joined = [line for line in lines if isinstance(line, crv.CurveChain)]
    assert len(joined) == len(corner) > 0
    for line, point in zip(joined, corner, strict=True):
        assert [type(part) for part in line] == [crv.LineCurve] * 2
        assert line[0](1) == pytest.approx(point, abs=1e-7)
        assert line[1](0) == pytest.approx(point, abs=1e-7)


def test_contact_lines_with_a_tolerance():
    """The gap of these gears is 0.01 mm a quarter of the width from the middle."""
    pair = SpurGearPair((20, 30), 2, 10, bias=1, crowning=0.01, anchor=0.5)
    for line in pair.contact.lines().primary:
        assert line.length < 0.1
    lines = pair.contact.lines(tolerance=0.01).primary
    assert len(lines) == len(pair.contact.points().primary)
    for line in lines:
        assert line.length == pytest.approx(5, rel=1e-4)


def test_contact_lines_end_where_the_teeth_do():
    def lengths(**kwargs):
        options = {"width": 10, "bias": 1} | kwargs
        lines = SpurGearPair((20, 30), 2, **options).contact.lines().primary
        return [line.length for line in lines]

    assert lengths() == pytest.approx([10] * len(lengths()))
    assert set(np.round(lengths(width=(10, 5)), 6)) == {5}
    assert set(np.round(lengths(axial_offset=3), 6)) == {7}
    # 0.2 mm on both ends
    assert set(np.round(lengths(end_chamfer=0.1), 4)) == {9.6}
    assert lengths(axial_offset=12) == []
    assert lengths(bias=0, backlash=0.1) == []
    rack = SpurRackPair((20, 10), 2, 5, rack_tooth_offset=9, bias=1).contact
    assert rack.lines().primary == []
    assert rack.crossing_lines().primary.gear2 == ()


def test_build_contact_lines():
    for name in ("bevel", "cycloid", "helical"):
        pair = biased_pair(name)
        lines = pair.contact.lines().primary
        children = pair.build_contact_lines().children
        assert [child.label for child in children] == ["contact_line_primary"] * len(
            lines
        )
        for child, line in zip(children, lines, strict=True):
            (wire,) = child.wires()
            assert wire.length == pytest.approx(line.length, rel=1e-4)
            distances = [wire.distance_to(tuple(p)) for p in line(np.linspace(0, 1, 9))]
            assert max(distances) < 1e-4
    assert not biased_pair("spur", 0).build_contact_lines().children


def test_crossings_past_a_narrow_gear():
    """Only the wide gear has crossings there, and none past its own end faces."""
    contact = SpurGearPair((20, 30), 2, (10, 5), bias=1).contact
    assert len(contact.points(0.3).primary) > 0
    for crossing_side in contact.crossings(0.9):
        assert np.all(np.isfinite(crossing_side.gear1.phase))
        assert np.all(np.isnan(crossing_side.gear2.phase))
        assert np.all(np.isnan(crossing_side.gap))
    assert len(contact.points(0.9).primary) == 0
    assert len(contact.crossings(1.1).primary.gap) == 0


def test_crowning_and_end_chamfer_open_a_gap():
    crowned = SpurGearPair((20, 30), 2, 10, bias=1, crowning=0.01, anchor=0.5).contact
    gaps = [np.nanmean(crowned.crossings(w).primary.gap) for w in (0.5, 0.75, 1)]
    # both gears recede by 0.01 modules at the ends, a quarter of it halfway there
    assert gaps == pytest.approx([0, 0.01, 0.04], abs=1e-9)
    assert len(crowned.points(0.5).primary) > 0
    assert len(crowned.points(1).primary) == 0

    chamfered = SpurGearPair((20, 30), 2, 10, bias=1, end_chamfer=(0.1, 0)).contact
    assert np.nanmean(chamfered.crossings(0).primary.gap) == pytest.approx(0.2)
    assert len(chamfered.points(0.5).primary) > 0


def test_teeth_that_a_rack_does_not_have():
    """The pinion is over the end of the rack, next to its last tooth."""
    pair = SpurRackPair((20, 10), 2, 5, rack_tooth_offset=5, bias=1)
    for crossing_side in pair.contact.crossings():
        rack = crossing_side.gear2
        first, last = pair.gears()[1].section.domain.range.half_phases()
        real = (2 * rack.tooth >= first) & (2 * rack.tooth <= last)
        assert np.all(np.isnan(rack.phase[~real]))
    far = SpurRackPair((20, 10), 2, 5, rack_tooth_offset=9).contact.crossings()
    for crossing_side in far:
        assert len(crossing_side.gap) and np.all(np.isnan(crossing_side.gear2.phase))


def test_textbook_values():
    """Involute: ISO 21771 formula. Cycloid: arcs on the rolling circles."""
    alpha = np.radians(20)
    pair = SpurGearPair((20, 40), 1, 5, backlash=None, root_fillet=0)
    length = sum(
        np.sqrt((z / 2 + 1) ** 2 - (z / 2 * np.cos(alpha)) ** 2) - z / 2 * np.sin(alpha)
        for z in (20, 40)
    )
    expected = length / (PI * np.cos(alpha))
    assert pair.contact.transverse_ratio() == pytest.approx(expected, abs=1e-9)

    pair = CycloidGearPair((20, 20), 1, 5, rolling_radius=2.5)
    # tip circle, radius 11, with a circle of 2.5 rolling on a radius of 10
    angle = np.arccos(1 - (11**2 - 10**2) / (2 * 2.5 * 12.5))
    expected = 2 * 2.5 * angle / PI
    assert pair.contact.transverse_ratio() == pytest.approx(expected, abs=1e-9)


def test_bevel_is_close_to_virtual_spur_gears():
    pair = BevelGearPair((20, 40), 2, 8, root_fillet=0)
    # number of teeth z / cos(gamma), as in the usual approximation
    alpha, length = np.radians(20), 0
    for z, mate in ((20, 40), (40, 20)):
        radius = z / 2 / np.cos(np.arctan(z / mate))
        length += np.sqrt((radius + 1) ** 2 - (radius * np.cos(alpha)) ** 2)
        length -= radius * np.sin(alpha)
    virtual = length / (PI * np.cos(alpha))
    # similar in every section
    ratios = [pair.contact.transverse_ratio(w) for w in (0, 1)]
    assert ratios == pytest.approx([virtual] * 2, rel=0.005)
    assert ratios[0] == pytest.approx(ratios[1], abs=1e-6)


def test_line_of_action_touches_the_base_circles():
    mesh = SpurGearPair((20, 40), 2, 5, profile_shift=0.2)._mesh
    for line in mesh.line_of_action():
        for gear, end in ((mesh.gear1, 0), (mesh.gear2, 1)):
            radius = line(end) - gear.placement.translation
            assert np.linalg.norm(radius[:2]) == pytest.approx(
                gear.nominal.number_of_teeth * np.cos(np.radians(20))
            )
            assert np.dot(radius[:2], line.tangent(0.5)[:2]) == pytest.approx(0)


def test_errors():
    tilted = SpurGear(40, module=2, placement=Placement(x=60, roll=0.1))
    with pytest.raises(ValueError, match="not in mesh"):
        CylindricalMesh(SpurGear(20, module=2), tilted).transverse_contact_ratio()
    with pytest.raises(ValueError, match="path_of_contact"):
        CycloidGearPair((20, 30), 2, 5).contact.line_of_action()


@pytest.mark.parametrize("pair", [SpurGearPair, SpurRackPair, SpurRingPair])
def test_wrong_center_distance_warns(pair):
    """The contact is the one at the distance of the mesh."""
    mesh = pair((20, 50), 2, 5)._mesh
    expected = np.array([curve(0.5) for curve in mesh.path_of_contact()])
    placed = mesh.gear2.placement
    mesh.gear2.placement = Placement(x=0.1) * placed
    with pytest.warns(UserWarning, match="center distance"):
        curves = mesh.path_of_contact()
    assert np.array([curve(0.5) for curve in curves]) == pytest.approx(expected)


def test_unplaced_gears_warn():
    mesh = CylindricalMesh(SpurGear(20, module=2), SpurGear(40, module=2))
    with pytest.warns(UserWarning, match="center distance of 0, their mesh has 60"):
        assert mesh.transverse_contact_ratio() > 1


@pytest.mark.parametrize("name", ["spur", "rack", "octoid", "cycloid ring"])
@pytest.mark.parametrize("w", [-0.01, 1.01])
def test_sections_past_the_end_faces(name, w):
    mesh = MESHES[name]()
    sections = mesh._sections(w)
    heights = [
        section.to_mesh.offset[2] for section in sections if section.domain.gamma == 0
    ]
    assert np.ptp(heights or [0]) == pytest.approx(0, abs=1e-9)
    assert mesh.section_positions(w)[0] == w
    for curve in mesh.path_of_contact(w):
        assert np.all(np.isfinite(curve(np.linspace(0, 1, 5))))


def test_end_chamfer_past_the_end_faces():
    """The section next to a chamfered gear is the one on its end face."""
    gear = SpurGear(20, module=2, width=10, end_chamfer=0.1)
    for inside, outside in ((0, -0.5), (1, 1.5)):
        expected = gear.section_at(inside).heights()
        assert gear.section_at(outside).heights().h_tip == pytest.approx(expected.h_tip)


def test_section_past_a_narrow_gear():
    mesh = SpurGearPair((20, 30), 2, (10, 5))._mesh
    heights = [
        gear.section_at(w).placement.z * gear.scale + gear.placement.z
        for gear, w in zip(
            (mesh.gear1, mesh.gear2), mesh.section_positions(1), strict=True
        )
    ]
    assert heights[0] == pytest.approx(heights[1])
    assert mesh.transverse_contact_ratio(1) == pytest.approx(
        mesh.transverse_contact_ratio()
    )


@pytest.mark.parametrize("w", [None, 0, 1])
@pytest.mark.parametrize("name", MESHES)
def test_operating_pitch_circles_touch(name, w):
    """They touch in one point of the paths of contact, where these cross."""
    mesh = MESHES[name]()
    s = np.linspace(0, 1, 2001)
    path1, path2 = (curve(s) for curve in mesh.path_of_contact(w))
    crossing = path1[np.argmin(np.linalg.norm(path1 - path2, axis=1))]
    tangents = []
    for circle in mesh.operating_pitch_circles(w):
        s_near = minimize_scalar(
            lambda s, circle=circle: np.linalg.norm(circle(s) - crossing),
            bounds=nearest_range(circle, crossing),
            method="bounded",
            options={"xatol": 1e-12},
        ).x
        assert circle(s_near) == pytest.approx(crossing, abs=0.02)
        tangents.append(circle.derivative(s_near))
    tangent1, tangent2 = (t / np.linalg.norm(t) for t in tangents)
    assert abs(tangent1 @ tangent2) == pytest.approx(1, abs=1e-5)


def nearest_range(curve, point, n=1000):
    """Range of s around the point of a curve nearest to a point."""
    s = np.linspace(0, 1, n + 1)
    nearest = s[np.argmin(np.linalg.norm(curve(s) - point, axis=1))]
    return nearest - 1 / n, nearest + 1 / n


def test_operating_pitch_radii():
    """Their radii have the ratio of the teeth and add up to the center distance."""
    mesh = MESHES["spur"]()
    distance = mesh.backlash.center_distance
    radii = [circle.radius for circle in mesh.operating_pitch_circles()]
    assert radii == pytest.approx([distance * 12 / 43, distance * 31 / 43])
    assert radii[0] > mesh.gear1.pitch_radius() + 0.1

    ring = SpurRingPair((20, 60), 2, 5, backlash=0.1)._mesh
    radii = [circle.radius for circle in ring.operating_pitch_circles()]
    assert radii[1] - radii[0] == pytest.approx(ring.backlash.center_distance)
    assert radii[1] / radii[0] == pytest.approx(3)


def test_operating_pitch_line_of_a_rack():
    """The pinion keeps its reference circle, the line of the rack moves."""
    mesh = SpurRackPair((20, 10), 2, 5, profile_shift=0.3)._mesh
    circle, line = mesh.operating_pitch_circles()
    assert circle.radius == pytest.approx(20)
    assert line(0.5)[0] == pytest.approx(20)
    assert mesh.gear2.circles().pitch(0.5)[0] > 20.5


@pytest.mark.parametrize("name", ["spur", "rack", "octoid", "cycloid ring"])
def test_cad_curves(name):
    from py_gearworks.output.cad import contact_shapes

    mesh = MESHES[name]()
    curves = mesh.contact_curves()
    shapes = contact_shapes(curves)
    involute = name in ("spur", "rack")
    assert (shapes.common.line_of_action is not None) == involute
    assert (shapes.circles[0].base is not None) == involute
    assert (shapes.circles[1].base is not None) == (name == "spur")
    for wire, curve in zip(
        shapes.common.path_of_contact, curves.common.path_of_contact, strict=True
    ):
        assert wire.length == pytest.approx(curve.length, rel=1e-5)
    labels = {child.label for child in shapes.compound().children}
    assert {"path_of_contact_primary", "tip_1", "root_2"} <= labels
    assert {"operating_pitch_1", "operating_pitch_2"} <= labels
    assert ("line_of_action_secondary" in labels) == involute


@pytest.mark.parametrize("module", [contact, mesh_lines])
def test_doctests(module):
    result = doctest.testmod(module)
    assert result.attempted and not result.failed
