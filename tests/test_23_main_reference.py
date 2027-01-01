"""The presets and meshes against the last `main` before the rework.

The project-level reference: gears made with the new API have to be the gears users
had. Data and its description: scripts/make_main_reference.py. Exact tooth profiles are
compared tightly. The solids of `main` are off by its spline fit, up to 1.4e-3 modules,
so they only get a rough check. The accuracy of our own fit is covered by the snapshots
and fit metrics.

Every place where the parameters below differ from those in the script is a change of
the API, and belongs into the migration note.
"""

import json
from functools import cache
from pathlib import Path

import numpy as np
import pytest
from gear_cases import GEAR_CASES

from py_gearworks.defs import PI
from py_gearworks.engine import (
    Bend,
    CycloidToothSide,
    GearDomain,
    HLimits,
    InvoluteToothSide,
    InvoluteUndercutToothSide,
    OctoidToothSide,
    OctoidUndercutToothSide,
    Placement,
    ToothRange,
)
from py_gearworks.gearmath.basic_gearmath import cone_angle_from_teeth
from py_gearworks.mesh import BevelMesh, CylindricalMesh, RackMesh
from py_gearworks.output import cad
from py_gearworks.pairs import SpurGearPair
from py_gearworks.presets import (
    BevelGear,
    HelicalGear,
    HelicalRack,
    HelicalRingGear,
    SpurGear,
    SpurRack,
    SpurRingGear,
)

REFERENCE = json.loads(
    (Path(__file__).parent / "reference" / "main.json").read_text(encoding="utf8")
)
DIRECTION = np.array([np.cos(0.7), np.sin(0.7), 0.0])
BETA = 0.4

PROFILE_ATOL = 2e-6  # modules
FLANK_ATOL = 1e-7
VOLUME_RTOL = 2e-4
BBOX_ATOL = 2e-3  # modules


BLEND = "`main` has a sharp corner where the cutter's tip leaves a small blend"
CUSP = "the flank goes on differently below the cusp of the octoid (TODO 'New output')"
DEPTH = "the undercut of `main` ends a bit above the dedendum on a sphere"
DIFFERENT_ROOTS = {
    "helical_z3_worm_approx": (1.5e-2, BLEND),
    "bevel_z60_flat": (6.5e-3, BLEND),
    "bevel_z16_sharp_root": (3e-2, CUSP),
    "bevel_z16_fillets": (1.8e-2, CUSP),
    "bevel_z16_undercut": (3.5e-4, DEPTH),
    "bevel_z12_pinion": (5e-5, DEPTH),
}
"""Known differences: allowed distance in modules below the pitch circle, and why."""

DIFFERENT_VOLUME = {"bevel_z16_sharp_root": 1.5e-3, "bevel_z16_fillets": 1.5e-3}
"""Relative volume tolerance of the cases where the root difference counts."""


def half_turn(z):
    """Half a tooth: a ring has a tooth on the X axis, on `main` it had a gap."""
    return Placement(yaw=PI / z)


# On `main`, tip and root of a ring were swapped, and the outside radius was 2.5
# modules from the pitch circle on spur rings, and 2 transverse modules on helical ones.
# Rolling radii were coefficients of the pitch radius.
GEARS = {case.name: case.factory for case in GEAR_CASES} | {
    "spur_z8_undercut": lambda: SpurGear(8, width=5),
    "spur_shift": lambda: SpurGear(12, module=2, width=5, profile_shift=-0.2),
    "spur_fillets": lambda: SpurGear(20, width=5, root_fillet=0.3, tip_fillet=0.1),
    "spur_z12_fillets": lambda: SpurGear(12, width=5, root_fillet=0.3, tip_fillet=0.1),
    "helical_undercut": lambda: HelicalGear(9, width=8, helix_angle=-0.6),
    "helical_shift": lambda: HelicalGear(
        12, module=2, width=10, helix_angle=BETA, profile_shift=0.2
    ),
    # fillets were coefficients of the transverse module
    "helical_fillet": lambda: HelicalGear(
        20, module=2, width=10, helix_angle=BETA, root_fillet=0.3
    ),
    # the sign of the shift was the opposite, and the tip had a fillet by default
    "ring_shift": lambda: SpurRingGear(
        60,
        module=2,
        width=10,
        profile_shift=-0.2,
        tip_fillet=0.2,
        rim_thickness=1.1,
        placement=half_turn(60),
    ),
    "ring_helical": lambda: HelicalRingGear(
        60,
        module=2,
        width=10,
        profile_shift=0.2,
        helix_angle=BETA,
        rim_thickness=2 / np.cos(BETA) - 1.0,
        placement=half_turn(60),
    ),
    "ring_helical_fillets": lambda: HelicalRingGear(
        40,
        width=5,
        helix_angle=0.3,
        tip_fillet=0.2 / np.cos(0.3),
        root_fillet=0.1 / np.cos(0.3),
        tip_reduction=0,
        rim_thickness=2 / np.cos(0.3) - 1.2,
        placement=half_turn(40),
    ),
    "bevel_module": lambda: BevelGear(30, module=1.5, width=3, root_fillet=0),
    "bevel_wide_cone": lambda: BevelGear(
        16, width=2, cone_angle=0.8 * PI, root_fillet=0, tip_reduction=0
    ),
}
# the old helix angle had the opposite sign, the rim was one transverse module thick
OLD_HELIX = dict(module=2, width=6, helix_angle=-BETA, rim_thickness=1 / np.cos(BETA))
RACKS = {
    "rack_odd": lambda: SpurRack(7, width=3),
    "rack_even": lambda: SpurRack(8, module=2, width=6),
    "rack_fillets": lambda: SpurRack(6, width=2, root_fillet=0.3, tip_fillet=0.1),
    "rack_angle": lambda: SpurRack(
        3, width=2, pressure_angle=0.4, dedendum_coefficient=1.4
    ),
    "rack_helical": lambda: HelicalRack(7, **OLD_HELIX),
    "rack_herringbone": lambda: HelicalRack(7, herringbone=True, **OLD_HELIX),
}


@cache
def build(name):
    """Return the gear of a case. Shared, so tests may not change it."""
    return (GEARS | RACKS)[name]()


def distance_to_outline(points, gear, w):
    """Distance of each point from the exact outline of a gear at w."""
    curves = [
        curve
        for loop in gear.boundary_at(w)
        for curve in loop.get_segments()
        if curve.active
    ]
    # only the curves around the tooth, those with a finer sampling
    middle = points.mean(axis=0)
    reach = 1.2 * np.linalg.norm(points - middle, axis=1).max()
    t_coarse, t_fine = np.linspace(0, 1, 9), np.linspace(0, 1, 2001)
    segments = [
        curve(t_fine)
        for curve in curves
        if np.linalg.norm(curve(t_coarse) - middle, axis=1).min() < reach
    ]
    start = np.concatenate([p[:-1] for p in segments])
    step = np.concatenate([np.diff(p, axis=0) for p in segments])
    length_sq = np.maximum(np.sum(step**2, axis=1), 1e-300)
    distances = []
    for point in points:
        u = np.clip(np.sum((point - start) * step, axis=1) / length_sq, 0, 1)
        gaps = np.linalg.norm(start + u[:, None] * step - point, axis=1)
        distances.append(gaps.min())
    return np.array(distances)


def test_every_case_is_compared():
    assert GEARS.keys() == REFERENCE["gears"].keys()
    assert RACKS.keys() == REFERENCE["racks"].keys()


@pytest.mark.parametrize("name", GEARS)
def test_profile(name):
    gear = build(name)
    for level in REFERENCE["gears"][name]["profiles"]:
        points, w = np.array(level["points"]), level["w"]
        distance = distance_to_outline(points, gear, w) / gear.module
        root_atol, _ = DIFFERENT_ROOTS.get(name, (PROFILE_ATOL, ""))
        in_root = np.hypot(points[:, 0], points[:, 1]) < gear.pitch_radius(w)
        assert np.all(distance < np.where(in_root, root_atol, PROFILE_ATOL)), f"{w=}"


@pytest.mark.parametrize(
    "name, gear",
    [
        (
            "helical_z3_worm_approx",
            HelicalGear(
                3, width=20, helix_angle=PI / 2 * 0.85, anchor=0.5, root_fillet=0
            ),
        ),
        (
            "bevel_z60_flat",
            BevelGear(
                60,
                width=4,
                cone_angle=cone_angle_from_teeth(12, 60)[1],
                root_fillet=0,
            ),
        ),
    ],
    ids=["worm", "bevel"],
)
def test_only_the_blend_is_different(name, gear):
    """Where `main` had a sharp root: the same as ours with a sharp root."""
    for level in REFERENCE["gears"][name]["profiles"]:
        distance = distance_to_outline(np.array(level["points"]), gear, level["w"])
        assert distance.max() < PROFILE_ATOL


@pytest.mark.parametrize("name", GEARS | RACKS)
def test_solid(name):
    gear = build(name)
    expected = (REFERENCE["gears"] | REFERENCE["racks"])[name]["solid"]
    rtol = DIFFERENT_VOLUME.get(name, VOLUME_RTOL)
    part = gear.build_part()
    assert cad.is_valid(part)
    assert part.volume == pytest.approx(expected["volume"], rel=rtol)
    box = part.bounding_box()
    atol = BBOX_ATOL * gear.module
    np.testing.assert_allclose(list(box.min), expected["bbox_min"], atol=atol)
    np.testing.assert_allclose(list(box.max), expected["bbox_max"], atol=atol)


@pytest.mark.parametrize("name", RACKS)
def test_rack_is_exact(name):
    """Racks of `main` have no spline fit: same volume, and the same corners."""
    rack = build(name)
    part = rack.build_part()
    expected = REFERENCE["racks"][name]
    assert part.volume == pytest.approx(expected["solid"]["volume"], rel=1e-8)
    corners = np.array([list(v.center()) for v in part.vertices()])
    for corner in expected["corners"]:
        gap = np.linalg.norm(corners - corner, axis=1).min()
        assert gap < 1e-5 * rack.module


@pytest.mark.parametrize("name", GEARS)
def test_radii_and_locations(name):
    gear = build(name)
    expected = REFERENCE["gears"][name]
    assert gear.pitch_radius(0) == pytest.approx(expected["radii"]["pitch"])
    for key, w in (("bottom", 0), ("top", 1)):
        for kind, new in (
            ("center", gear.center_location(w)),
            ("face", gear.face_location(w)),
        ):
            old = expected["locations"][f"{kind}_{key}"]
            np.testing.assert_allclose(list(new.position), old["position"], atol=1e-6)
            turn = new.orientation.Z - old["orientation"][2]
            turn -= np.degrees(gear.placement.yaw)
            assert (turn + 180) % 360 - 180 == pytest.approx(0, abs=1e-5)


# --- pairs ------------------------------------------------------------------------


def assert_same_pose(placement, reference, z):
    """Same center and axis, and the same angle up to whole teeth."""
    np.testing.assert_allclose(placement.translation, reference["center"], atol=1e-6)
    turn = np.array(reference["rotation"]).T @ placement.rotation_matrix()
    np.testing.assert_allclose(turn[2], [0, 0, 1], atol=1e-7)
    tooth = 2 * PI / z
    angle = np.arctan2(turn[1, 0], turn[0, 0])
    assert (angle + tooth / 2) % tooth - tooth / 2 == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize("beta", [0.0, BETA], ids=["spur", "helical"])
@pytest.mark.parametrize("bias", [0, 1])
def test_mesh_to(beta, bias):
    common = dict(module=2, width=10)
    kind = "helical" if beta else "spur"
    gear1 = HelicalGear(17, helix_angle=beta, profile_shift=0.3, **common)

    gear2 = HelicalGear(31, helix_angle=-beta, **common)
    mesh = CylindricalMesh(gear1, gear2)
    # `main` used the transverse module for the backlash of helical gears
    mesh.backlash.along_line_of_action = 0.05 * gear2.scale
    # `main` turned gear 2 the other way with the bias
    placement = mesh.mating_placement(DIRECTION, -bias, 3.0)
    assert_same_pose(placement, REFERENCE["pairs"][f"{kind}_bias{bias}"], 31)

    # racks already went this way
    mesh = RackMesh(gear1, HelicalRack(12, helix_angle=-beta, **common))
    mesh.backlash.along_line_of_action = 0.05 * gear1.scale
    placement = mesh.mating_rack_placement(DIRECTION, bias)
    old = REFERENCE["pairs"][f"{kind}_rack_bias{bias}"]
    difference = placement.rotation_matrix().T @ (
        np.array(old["position"]) - placement.translation
    )
    pitch = PI * mesh.rack.scale
    difference[1] += old["offset"] * pitch
    difference[1] = (difference[1] + pitch / 2) % pitch - pitch / 2
    np.testing.assert_allclose(difference, 0, atol=1e-6)


@pytest.mark.parametrize("degrees", [65, 90])
def test_bevel_mesh_to(degrees):
    cones = cone_angle_from_teeth(17, 31, np.radians(degrees))
    gears = (
        BevelGear(z, module=2, width=8, cone_angle=cone)
        for z, cone in zip((17, 31), cones, strict=True)
    )
    placement = BevelMesh(*gears).mating_placement(DIRECTION)
    assert_same_pose(placement, REFERENCE["pairs"][f"bevel_{degrees}"], 31)


def test_spur_pair():
    pair = SpurGearPair((20, 40), 2, profile_shift=(0.3, 0), thinning=0)
    pair.targets.backlash = 0.1
    pair.targets.backlash_type = "along_line_of_action"
    assert_same_pose(pair.gears()[1].placement, REFERENCE["pairs"]["spur_pair"], 40)


def test_contact_ratio():
    pair = SpurGearPair(
        (20, 40),
        module=2,
        width=5,
        root_fillet=0.1,
        tip_fillet=0.1,
        thinning=0,
        backlash=0.2,
        backlash_type="along_line_of_action",
    )
    expected = REFERENCE["pairs"]["contact_ratio"]
    assert pair.contact.transverse_ratio() == pytest.approx(
        expected["transverse"], abs=1e-4
    )
    lengths = [line.length for line in pair.contact.line_of_action()]
    assert lengths == pytest.approx(expected["line_of_action"], abs=1e-6)


# --- flanks -----------------------------------------------------------------------


ALPHA = np.radians(20)
FLANKS = {
    "involute": lambda r: InvoluteToothSide(ALPHA),
    "involute_undercut": lambda r: InvoluteUndercutToothSide(ALPHA),
    "octoid": lambda r: OctoidToothSide(ALPHA),
    "octoid_undercut": lambda r: OctoidUndercutToothSide(ALPHA),
    "cycloid": lambda r: CycloidToothSide(0.3 * r, 0.4 * r),
}


@pytest.mark.parametrize("name", REFERENCE["flanks"])
def test_flank(name):
    """The bare tooth sides, also in combinations that no preset makes."""
    kind, z, gamma = name.rsplit("_", 2)
    z = int(z[1:])
    gamma = {"0.79": PI / 4}.get(gamma, float(gamma))
    limits = HLimits(h_a=1.0, h_d=-1.25, h_o=-2.25)
    domain = GearDomain(ToothRange(-0.5, 1), Bend(2 / z), gamma, limits)
    side = FLANKS[kind](z / 2).gen_tooth_curve(domain)
    if kind in ("octoid", "octoid_undercut", "involute"):
        # without the extension below the flank, and without the trochoid, which has
        # another cutter depth on a sphere
        side = side[-1]
    points = np.array(REFERENCE["flanks"][name])
    h = domain.xyz_to_hpv_center(points)[:, 0]
    # the trochoids of `main` run on past their lowest point, outside of the tooth
    points, h = points[h.argmin() :], h[h.argmin() :]
    low, high = domain.xyz_to_hpv_unit(side(np.array([0.0, 1.0])))[:, 0]
    points = points[(h > low + 0.02) & (h < min(high, 1.0))]
    assert len(points) > 10
    s = np.linspace(0, 1, 20001)
    curve = domain.bend.u2c(side(s))
    start, step = curve[:-1], np.diff(curve, axis=0)
    for point in points:
        u = np.sum((point - start) * step, axis=1) / np.sum(step**2, axis=1)
        gaps = start + np.clip(u, 0, 1)[:, None] * step - point
        assert np.linalg.norm(gaps, axis=1).min() < FLANK_ATOL
