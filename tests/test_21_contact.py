"""Contact in the transverse section (mesh/contact.py), checked with the real flanks."""

import doctest

import numpy as np
import pytest
from scipy.optimize import minimize_scalar

import py_gearworks.gearmath.contact as contact
from py_gearworks.defs import PI
from py_gearworks.engine import Gear, GearDomain, GearSection, Placement
from py_gearworks.engine.flanks import CycloidToothSide, InvoluteToothSide
from py_gearworks.engine.profile import SIDE_SLOTS
from py_gearworks.gearmath import cone_angle_from_teeth
from py_gearworks.mesh import BevelMesh, CylindricalMesh
from py_gearworks.mesh.contact import theoretical_path
from py_gearworks.pairs import (
    BevelGearPair,
    CycloidGearPair,
    CycloidRingPair,
    HelicalGearPair,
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
        rolled = np.array([path.pitches(si) for si in s])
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


def test_doctests():
    result = doctest.testmod(contact)
    assert result.attempted and not result.failed
