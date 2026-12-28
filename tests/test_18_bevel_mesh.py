"""BevelMesh (mesh/bevel.py), checked by contact of the actual profiles on a sphere."""

import warnings

import numpy as np
import pytest
from shapely.geometry import Polygon

import py_gearworks.wrapper as old
from py_gearworks.defs import PI
from py_gearworks.engine import Gear, GearDomain, GearSection, Placement
from py_gearworks.engine.flanks import CycloidToothSide, InvoluteToothSide
from py_gearworks.gearmath import cone_angle_from_teeth
from py_gearworks.mesh import Backlash, BevelMesh
from py_gearworks.paramaps import PitchSurface
from py_gearworks.presets import BevelGear, SpurGear

DIRECTION = np.array([np.cos(0.7), np.sin(0.7), 0])
TILT = Placement(1, 2, 3, roll=0.5, pitch=-0.8, yaw=0.2)


def bevels(z1=17, z2=31, shaft_angle=PI / 2, spiral=0.0, curvature=0.0, **kwargs):
    """Mating presets; kwargs hold pairs of values."""
    cones = cone_angle_from_teeth(z1, z2, shaft_angle)
    return [
        BevelGear(
            z,
            2,
            8,
            cone_angle=cones[i],
            spiral_angle=sign * spiral,
            trace_curvature=sign * curvature,
            **{name: values[i] for name, values in kwargs.items()},
        )
        for i, (z, sign) in enumerate(((z1, 1), (z2, -1)))
    ]


def engine_bevels(side1, side2, z1=17, z2=31):
    """Straight bevels from engine parts, module 2, width 8."""
    gears = []
    for z, cone, side in zip(
        (z1, z2), cone_angle_from_teeth(z1, z2), (side1, side2), strict=True
    ):
        pitch = PitchSurface.cone(2 / z, cone / 2, 4.0)
        section = GearSection(GearDomain.create_external(z, cone / 2), side)
        gears.append(Gear(section, pitch.gen_paramap(), scale=2.0))
    return gears


def crown_pair():
    """A crown gear (90 deg half-cone angle) and its pinion."""
    z1, z2 = 17, 40
    cone1 = 2 * np.arcsin(z1 / z2)
    return [
        BevelGear(z1, 2, 8, cone_angle=cone1, thinning=0.02),
        BevelGear(z2, 2, 8, cone_angle=PI, thinning=0.02),
    ]


THIN = {"thinning": (0.02, 0.03)}
CASES = {
    "straight": lambda: bevels(**THIN),
    "shifted": lambda: bevels(profile_shift=(0.3, -0.3), **THIN),
    "acute shaft angle": lambda: bevels(shaft_angle=np.radians(65), **THIN),
    "spiral": lambda: bevels(spiral=0.6, curvature=0.07, **THIN),
    "skew": lambda: bevels(spiral=0.4, **THIN),
    "crown": crown_pair,
    "cycloid": lambda: engine_bevels(
        CycloidToothSide(2.0, 1.6, PI / 4 - 0.02),
        CycloidToothSide(1.6, 2.0, PI / 4 - 0.03),
    ),
    "spherical involute": lambda: engine_bevels(
        InvoluteToothSide(np.radians(20), PI / 4 - 0.02),
        InvoluteToothSide(np.radians(20), PI / 4 - 0.03),
    ),
}


def outline(gear, w):
    """Points of the outline at w in the gear frame, real size."""
    points = [
        segment(t)
        for segment in gear.section_at(w).boundary()[0].get_segments()
        if np.linalg.norm(segment(1) - segment(0)) > 1e-7
        for t in np.linspace(0, 1, 40, endpoint=False)
    ]
    return np.array(points) * gear.scale


class SphereMap:
    """Stereographic map of the sphere around the apex, true to scale at pitch point.

    Both gears are caps on the sphere that touch at the pitch point. The map is centered
    so that the point it can't show is between them on the far side.
    """

    def __init__(self, mesh, direction):
        gammas = [g.section.domain.gamma for g in (mesh.gear1, mesh.gear2)]
        rotation = mesh.gear1.placement.rotation_matrix()
        self.apex = mesh.apex
        axis = rotation[:, 2]
        radial = direction - direction @ axis * axis
        radial /= np.linalg.norm(radial)
        # in the plane of the axes, from the axis of gear 1 at the large end
        turn = gammas[1]
        self.x = -np.cos(turn) * axis + np.sin(turn) * radial
        self.y = np.cross(axis, radial)
        self.z = np.cross(self.x, self.y)
        self.to_pitch_point = (gammas[1] - gammas[0]) / 2

    def __call__(self, points):
        v = points - self.apex
        radius = np.linalg.norm(v, axis=1)
        assert np.ptp(radius) < 1e-6 * radius[0]
        flat = np.stack([v @ self.z, v @ self.y], axis=1)
        flat *= 2 * (radius / (radius + v @ self.x))[:, None]
        return Polygon(flat * np.cos(self.to_pitch_point) ** 2)


@pytest.mark.parametrize("shaft_angle", np.radians([40, 65, 90, 110, 140]))
@pytest.mark.parametrize("z1, z2", [(17, 31), (31, 17), (20, 20)])
def test_cone_angles_roll_on_each_other(z1, z2, shaft_angle):
    gamma1, gamma2 = cone_angle_from_teeth(z1, z2, shaft_angle) / 2
    assert gamma1 + gamma2 == pytest.approx(shaft_angle)
    assert z1 / np.sin(gamma1) == pytest.approx(z2 / np.sin(gamma2))


@pytest.mark.parametrize("name", CASES)
def test_contact_at_both_ends_of_the_backlash(name):
    gear1, gear2 = CASES[name]()
    gear1.placement = TILT
    direction = TILT.rotation_matrix() @ DIRECTION
    mesh = BevelMesh(gear1, gear2)
    assert mesh.backlash.circumferential > 0.05
    to_plane = SphereMap(mesh, direction)

    for w in (0.0, 0.4, 1.0):
        points1, points2 = outline(gear1, w), outline(gear2, w)
        a = to_plane(gear1.placement(points1))
        assert a.is_valid

        def clearance(bias, a=a, points2=points2):
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message="The teeth overlap")
                gear2.placement = mesh.mating_placement(direction, bias)
            b = to_plane(gear2.placement(points2))
            assert b.is_valid
            return a.distance(b), a.intersection(b).area

        # smaller teeth towards the apex
        gap = mesh.backlash.circumferential * gear1.section_at(w).scale
        assert clearance(0)[0] > 0.35 * gap
        for bias in (-1, 1):
            distance, overlap = clearance(bias)
            assert distance < 6e-4
            assert overlap < 1e-4
            assert clearance(1.2 * bias)[1] > 2e-4


@pytest.mark.parametrize("shaft_angle", [PI / 2, np.radians(65), np.radians(110)])
def test_position(shaft_angle):
    """Common apex and shaft angle, also at the gimbal lock of a 90 deg mesh."""
    gear1, gear2 = bevels(shaft_angle=shaft_angle)
    mesh = BevelMesh(gear1, gear2)
    assert mesh.shaft_angle == pytest.approx(shaft_angle)
    for placement in (Placement(), TILT):
        gear1.placement = placement
        direction = placement.rotation_matrix() @ DIRECTION
        gear2.placement = mesh.mating_placement(direction)
        axis1, axis2 = (g.placement.rotation_matrix()[:, 2] for g in (gear1, gear2))
        assert axis1 @ axis2 == pytest.approx(np.cos(shaft_angle), abs=1e-9)
        apex2 = gear2.placement(
            np.array([0, 0, gear2.section.domain.apex_height * gear2.scale])
        )
        np.testing.assert_allclose(apex2, mesh.apex, atol=1e-7)
        # the pitch circles touch in the direction asked for
        point = placement(gear1.section.domain.r * gear1.scale * DIRECTION)
        radius = np.linalg.norm(gear2.placement.translation - point)
        assert radius == pytest.approx(31)
        assert (point - gear2.placement.translation) @ axis2 == pytest.approx(
            0, abs=1e-7
        )


@pytest.mark.parametrize("shaft_angle", [PI / 2, np.radians(65)])
def test_matches_old_mesh_to(shaft_angle):
    cones = cone_angle_from_teeth(17, 31, shaft_angle)
    old1, old2 = (
        old.BevelGear(number_of_teeth=z, module=2, height=8, cone_angle=cone)
        for z, cone in zip((17, 31), cones, strict=True)
    )
    old2.mesh_to(old1, DIRECTION)
    mesh = BevelMesh(*bevels(shaft_angle=shaft_angle))
    placement = mesh.mating_placement(DIRECTION)

    np.testing.assert_allclose(placement.translation, old2.center, atol=1e-6)
    turn = old2.gearcore.transform.orientation.T @ placement.rotation_matrix()
    np.testing.assert_allclose(turn[2], [0, 0, 1], atol=1e-7)
    tooth = 2 * PI / 31
    difference = np.arctan2(turn[1, 0], turn[0, 0]) - old2.angle
    difference = (difference + tooth / 2) % tooth - tooth / 2
    assert difference == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize("name", ["straight", "spiral"])
def test_solids_dont_interfere(name):
    gear1, gear2 = CASES[name]()
    mesh = BevelMesh(gear1, gear2)
    part1 = gear1.build_part()
    gear2.placement = mesh.mating_placement()
    common = part1 & gear2.build_part()
    assert common is None or sum(s.volume for s in common.solids()) < 1e-3


def test_backlash_is_reported_only():
    mesh = BevelMesh(*bevels(**THIN))
    assert type(mesh.backlash) is Backlash
    assert mesh.backlash.circumferential == pytest.approx(2 * 2 * 0.05)
    assert mesh.ratio == pytest.approx(31 / 17)


def test_warnings():
    with pytest.warns(UserWarning, match="add up to 0"):
        BevelMesh(*bevels(profile_shift=(0.3, 0.0)))
    mesh = BevelMesh(*bevels())
    with pytest.warns(UserWarning, match="bias"):
        mesh.mating_placement(bias=2)


@pytest.mark.parametrize("larger", [0, 1])
@pytest.mark.parametrize("bias", [0.0, 1.0])
def test_different_sizes(larger, bias):
    """One gear reaches further from the common apex, and has a larger module there."""
    cones = cone_angle_from_teeth(17, 31)
    modules, widths = [2.0, 2.0], [8.0, 6.0]
    modules[larger] = 2.2
    gear1, gear2 = (
        BevelGear(z, m, b, cone_angle=cone, thinning=0.02)
        for z, m, b, cone in zip((17, 31), modules, widths, cones, strict=True)
    )
    mesh = BevelMesh(gear1, gear2)
    gear2.placement = mesh.mating_placement(DIRECTION, bias)
    apex2 = gear2.section.domain.apex_height * gear2.scale
    assert gear2.placement(np.array([0, 0, apex2])) == pytest.approx(mesh.apex)
    # the sections that touch are on the same sphere, where the modules are equal
    w1, w2 = mesh.section_positions()
    scales = [g.section_at(w).scale * g.scale for g, w in ((gear1, w1), (gear2, w2))]
    assert scales[0] == pytest.approx(scales[1])

    same = bevels(thinning=(0.02, 0.02))
    reference = BevelMesh(*same)
    same[1].placement = reference.mating_placement(DIRECTION, bias)
    assert mesh.transverse_contact_ratio() == pytest.approx(
        reference.transverse_contact_ratio()
    )
    assert mesh.backlash.angle2 == pytest.approx(reference.backlash.angle2)
    yaws = [p.rotation_matrix() for p in (gear2.placement, same[1].placement)]
    assert yaws[0] == pytest.approx(yaws[1])


def test_pairs_that_dont_mesh():
    gear1, gear2 = bevels()
    spiral1, _ = bevels(spiral=0.6, curvature=0.07)
    curved, _ = bevels(curvature=0.07)
    steep, _ = bevels(pressure_angle=(0.4, 0.4))
    octoid = gear2
    cycloid, _ = engine_bevels(CycloidToothSide(), CycloidToothSide())
    crowns = [BevelGear(20, 2, 5, cone_angle=PI) for _ in range(2)]
    for gears, error, match in (
        ((gear1, gear1), ValueError, "twice"),
        ((gear1, SpurGear(31, 2)), ValueError, "cylindrical"),
        ((gear1, BevelGear(31, 2)), ValueError, "cone distance"),
        ((spiral1, gear2), ValueError, "spiral_angle"),
        ((curved, gear2), ValueError, "trace_curvature"),
        ((steep, gear2), ValueError, "pressure angle"),
        ((cycloid, octoid), NotImplementedError, "both cycloid"),
        (crowns, ValueError, "crown"),
    ):
        with pytest.raises(error, match=match):
            BevelMesh(*gears)
    radii = engine_bevels(CycloidToothSide(2.0, 1.6), CycloidToothSide(2.0, 1.6))
    with pytest.raises(ValueError, match="rolling radius"):
        BevelMesh(*radii)


def test_preset_mesh_to():
    """Moves the gear it is called on, like the old one."""
    gear1, gear2 = bevels(**THIN)
    gear1.placement = TILT
    gear2.mesh_to(gear1, DIRECTION, bias=0.5)
    assert gear1.placement == TILT
    expected = BevelMesh(gear1, gear2).mating_placement(DIRECTION, 0.5)
    assert gear2.placement == expected
