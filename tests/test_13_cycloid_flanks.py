"""Cycloid tooth side of the engine (engine/flanks/cycloid.py) and the rack cycloid."""

import warnings

import numpy as np
import pytest

import py_gearworks.curves as crv
import py_gearworks.functions as fn
from py_gearworks.defs import LABEL_CYCLOID_FLANK, PI, UP
from py_gearworks.engine import (
    Bend,
    CycloidToothSide,
    GearDomain,
    GearSection,
    HLimits,
    ProfileSlot,
    ToothRange,
)
from py_gearworks.fit_defs import recommend_n_points
from py_gearworks.gearteeth import CycloidTooth

LIMITS = HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0)
RA, RD = 1.7, 2.3

# name: (curvature, gamma)
DOMAINS = {
    "z20": (2 / 20, 0.0),
    "z8": (2 / 8, 0.0),
    "z1000": (2 / 1000, 0.0),
    "rack": (0.0, 0.0),
    "ring_z40": (-2 / 40, 0.0),
    "bevel_pos": (2 / 20, 0.4),
    "bevel_neg": (2 / 20, -0.4),
    "bevel_steep": (2 / 20, 1.4),
    "ring_bevel": (-2 / 40, 0.3),
    "ring_bevel_neg": (-2 / 40, -0.3),
    "crown": (2 / 20, PI / 2),
    # 1 / (1 / r) != r in floats: base cone ratio just above 1
    "crown_z98": (2 / 98, PI / 2),
    "crown_neg": (2 / 20, -PI / 2),
}


def make_domain(curvature, gamma, limits=LIMITS):
    return GearDomain(ToothRange(-0.5, 1), Bend(curvature), gamma, limits)


@pytest.fixture(params=DOMAINS.values(), ids=DOMAINS.keys())
def domain(request):
    return make_domain(*request.param)


def test_shape(domain):
    """Pitch crossing at zero pressure angle, monotone, on the surface, long enough."""
    side = CycloidToothSide(RA, RD, half_thickness=0.7).gen_tooth_curve(domain)
    assert [member.label for member in side] == [LABEL_CYCLOID_FLANK] * 2
    np.testing.assert_allclose(side[0](1), side[1](0), atol=1e-9)
    hp0 = domain.xyz_to_hpv_unit(side[1](0))
    np.testing.assert_allclose(hp0, [0, -0.7, 0], atol=1e-9)
    hpv = domain.xyz_to_hpv_unit(side(np.linspace(0, 1, 400)))
    assert np.all(np.diff(hpv[:, 0]) > 0)
    assert np.all(np.diff(hpv[:, 1]) > -1e-12) or domain.r == 4  # z8: rd > r / 2
    assert np.abs(hpv[:, 2]).max() < 1e-9
    assert hpv[0, 0] < LIMITS.h_d
    assert hpv[-1, 0] > LIMITS.h_a
    # perpendicular to the pitch curve on both sides of the pitch point: p ~ h^(3/2)
    for member, s in ((side[0], 1 - 1e-5), (side[1], 1e-5)):
        h, p, _ = domain.xyz_to_hpv_unit(member(s))
        assert abs(p + 0.7) < 0.02 * abs(h)


def test_secondary_is_mirrored_primary(domain):
    s = np.linspace(0, 1, 100)
    pri = domain.xyz_to_hpv_unit(CycloidToothSide(RA, RD).gen_tooth_curve(domain)(s))
    sec_side = CycloidToothSide(RA, RD, primary=False).gen_tooth_curve(domain)
    sec = domain.xyz_to_hpv_unit(sec_side(s))
    np.testing.assert_allclose(sec[::-1, 0], pri[:, 0], atol=1e-9)
    np.testing.assert_allclose(sec[::-1, 1], -pri[:, 1], atol=1e-9)


def test_trim_and_heights(domain):
    section = GearSection(domain, CycloidToothSide(RA, RD))
    profile = section.trim()
    assert profile.addendum.active
    assert profile.dedendum.active
    low, high = section.heights().label_range(ProfileSlot.PRIMARY, LABEL_CYCLOID_FLANK)
    assert (low, high) == pytest.approx((LIMITS.h_d, LIMITS.h_a), abs=1e-9)


# sets of (curvature, gamma) on one sphere (or plane), to be meshed with each other
R_SPHERE = 12.0
MESH_SETS = {
    "plane": [(2 / 8, 0.0), (2 / 31, 0.0), (0.0, 0.0), (-2 / 40, 0.0)],
    "sphere": [(1 / (R_SPHERE * np.sin(gamma)), gamma) for gamma in (0.4, 1.1, PI / 2)]
    + [(-1 / (R_SPHERE * np.sin(0.9)), -0.9)],
}


def contact_points(curvature, gamma, side, rolls):
    """Flank points turned to where they are in contact, and their unit tangents.

    side: 1 for the addendum, -1 for the dedendum. A point drawn at rolling angle
    `roll` is in contact when the instant center of the circle, side * radius * roll
    along the pitch curve from the tooth side, is at the pitch point.
    """
    domain = make_domain(curvature, gamma)
    gen = CycloidToothSide(RA, RD, half_thickness=0.7)
    member = gen.gen_tooth_curve(domain)[1 if side > 0 else 0]
    radius = RA if side > 0 else RD
    t_per_roll = 1.0 if curvature == 0 else side * radius * curvature
    base = member.target_curve if isinstance(member, crv.TransformedCurve) else member
    # sphere centers brought together: turn about the pitch curve tangent (Y)
    turn = np.eye(3)
    if gamma != 0:
        c = domain.center_sphere
        turn = fn.rotation_matrix_axis_angle(np.arctan2(-c[0], c[2]), UP)
        np.testing.assert_allclose(turn @ c, [0, 0, R_SPHERE], atol=1e-9)
    to_unit = domain.bend.transform_to_unit()

    def at(roll, motion):
        return turn @ motion(to_unit(base.function(roll * t_per_roll)))

    points, tangents = [], []
    for roll in rolls:
        motion = domain.bend.motion(-(-0.7 + side * radius * roll) / PI)
        points.append(at(roll, motion))
        tangent = at(roll + 1e-6, motion) - at(roll - 1e-6, motion)
        tangents.append(tangent / np.linalg.norm(tangent))
    return np.array(points), np.array(tangents)


@pytest.mark.parametrize("side", [1, -1], ids=["addendum", "dedendum"])
@pytest.mark.parametrize("name", MESH_SETS)
def test_conjugate(name, side):
    """All members of a set touch at the same point, normal through the pitch point.

    In the unit frame a mating gear is the complement of the domain with opposite
    curvature, so its flank is the side built on that (ring) domain: conjugate flanks
    are the sides of any two domains with the same rolling radii.
    """
    rolls = np.linspace(0.1, 1.2, 8)
    results = [contact_points(k, g, side, rolls) for k, g in MESH_SETS[name]]
    for points, tangents in results:
        np.testing.assert_allclose(points, results[0][0], atol=1e-7)
        # contact normal through the pitch point (origin); on a sphere the great
        # circle normal to the flank, the tangent is perpendicular to the origin too
        np.testing.assert_allclose(np.sum(points * tangents, axis=1), 0, atol=1e-7)
        np.testing.assert_allclose(
            np.abs(np.sum(tangents * results[0][1], axis=1)), 1, atol=1e-8
        )


@pytest.mark.parametrize("z, gamma", [(20, 0.0), (12, 0.0), (20, 0.4)], ids=str)
def test_matches_gearteeth(z, gamma):
    """Same curves as the old CycloidTooth, in the center frame."""
    r = z / 2
    domain = make_domain(2 / z, gamma)
    side = CycloidToothSide(0.3 * r, 0.4 * r).gen_tooth_curve(domain)
    old = CycloidTooth(
        pitch_intersect_angle=PI / 4 / r,
        pitch_radius=r,
        cone_angle=2 * gamma,
        rc_in_coeff=0.4,
        rc_out_coeff=0.3,
    ).generate_tooth_curve()
    s_old = np.linspace(0, 1, 20001)
    for new_part, old_part in zip(side, old, strict=True):
        points = domain.bend.u2c(new_part(np.linspace(0, 1, 15)))
        old_points = old_part(s_old)
        dist = np.linalg.norm(old_points[:, None] - points, axis=2).min(axis=0)
        # the old curves may end before the new ones
        inside = np.linalg.norm(points[:, :2], axis=1)
        rho = np.linalg.norm(old_points[:, :2], axis=1)
        covered = (inside >= rho.min()) & (inside <= rho.max())
        assert covered.sum() > 5
        assert dist[covered].max() < 1e-3


def test_large_gear_approaches_rack():
    """The gear's deviation from the rack is proportional to the curvature."""
    s = np.linspace(0, 1, 50)
    gen = CycloidToothSide(RA, RD)
    rack = gen.gen_tooth_curve(make_domain(0.0, 0.0))(s)
    errors = [
        np.abs(gen.gen_tooth_curve(make_domain(kappa, 0.0))(s) - rack).max()
        for kappa in (1e-3, 1e-4, -1e-4)
    ]
    assert errors[0] < 5e-3
    assert errors[1] == pytest.approx(errors[0] / 10, rel=0.05)
    assert errors[2] == pytest.approx(errors[1], rel=0.05)


def test_radial_dedendum():
    """A dedendum circle of half the pitch radius draws a radial line."""
    domain = make_domain(2 / 10, 0.0)
    side = CycloidToothSide(2.0, 2.5).gen_tooth_curve(domain)
    hpv = domain.xyz_to_hpv_unit(side[0](np.linspace(0, 1, 20)))
    np.testing.assert_allclose(hpv[:, 1], -PI / 4, atol=1e-12)
    assert recommend_n_points(side[0]) == 2


@pytest.mark.parametrize("h_a, h_d", [(0.5, -0.5), (0.8, -0.8)], ids=["exact", "over"])
@pytest.mark.parametrize(
    "curvature, gamma",
    [(2 / 6, 0.0), (0.0, 0.0), (-2 / 8, 0.0), (2 / 6, 0.6)],
    ids=["z6", "rack", "ring", "bevel"],
)
def test_roots_lobes(curvature, gamma, h_a, h_d):
    """Rolling radius 1/4: half a cycloid spans tooth to tip, no arcs are left."""
    if gamma != 0 and h_a == 0.5:
        pytest.skip("on a sphere the lobe is a bit higher than 2 rolling radii")
    limits = HLimits(h_a=h_a, h_d=h_d, h_o=h_d - 0.7)
    domain = make_domain(curvature, gamma, limits)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        section = GearSection(domain, CycloidToothSide(0.25, 0.25))
        profile = section.trim()
    assert not profile.addendum.active or profile.addendum.length < 1e-4
    assert not profile.dedendum.active or profile.dedendum.length < 1e-4
    tip = domain.xyz_to_hpv_unit(profile.primary(1))
    root = domain.xyz_to_hpv_unit(profile.primary(0))
    assert tip[:2] == pytest.approx([0.5, 0], abs=0.05 if gamma else 1e-4)
    assert root[:2] == pytest.approx([-0.5, -PI / 2], abs=0.05 if gamma else 1e-4)


def test_short_cycloid_warns():
    """A cycloid that ends short of the limit and the tooth center: line, warning."""
    domain = make_domain(2 / 20, 0.0)
    with pytest.warns(UserWarning, match="addendum .* ends at h=0.4000") as record:
        side = CycloidToothSide(0.2, 2.0).gen_tooth_curve(domain)
    assert record[0].filename == __file__
    assert len(side) == 3
    hpv = domain.xyz_to_hpv_unit(side(np.linspace(0, 1, 400)))
    assert np.all(np.diff(hpv[:, 0]) > -1e-12)
    assert hpv[-1, 0] > LIMITS.h_a


def test_one_sided_limits():
    """Limits on one side of the pitch curve need one cycloid only."""
    for h_a, h_d in [(1.5, 0.2), (-0.2, -1.5)]:
        domain = make_domain(2 / 20, 0.0, HLimits(h_a=h_a, h_d=h_d, h_o=-3.0))
        side = CycloidToothSide(RA, RD).gen_tooth_curve(domain)
        h = domain.xyz_to_hpv_unit(side(np.linspace(0, 1, 50)))[:, 0]
        assert h[0] <= h_d and h[-1] >= h_a
        assert np.all(np.diff(h) > 0)


def test_invalid_parameters():
    gear, ring = make_domain(2 / 10, 0.0), make_domain(-2 / 10, 0.0)
    with pytest.raises(ValueError, match="smaller than the pitch circle"):
        CycloidToothSide(2.0, 5.0).gen_tooth_curve(gear)
    with pytest.raises(ValueError, match="smaller than the pitch circle"):
        CycloidToothSide(5.0, 2.0).gen_tooth_curve(ring)
    CycloidToothSide(6.0, 2.0).gen_tooth_curve(gear)  # rolls outside: fine
    with pytest.raises(ValueError, match="positive"):
        CycloidToothSide(0.0, 2.0).gen_tooth_curve(gear)
    with pytest.raises(ValueError, match="does not fit on the sphere"):
        CycloidToothSide(6.0, 2.0).gen_tooth_curve(make_domain(2 / 10, 1.4))
    with pytest.raises(NotImplementedError):
        CycloidToothSide().gen_tooth_curve(make_domain(0.1, PI / 2 + 0.1))
    with pytest.raises(ValueError):
        CycloidToothSide().gen_tooth_curve(None)


def test_line_cycloid_is_limit_of_circle_cycloid():
    rb, t = 1e6, np.linspace(-2, 3, 11)
    v_offs = np.array([0.1, -0.2, 0.0])
    for rc in (0.7, -0.7):
        line = fn.cycloid_line(t, rc, v_offs=v_offs)
        circle = fn.cycloid_circle(t * rc / rb, rb, rc, v_offs=v_offs)
        np.testing.assert_allclose(line, circle - [rb, 0, 0], atol=1e-5)
    # plain cycloid, textbook form
    np.testing.assert_allclose(
        fn.cycloid_line(t, 0.7),
        0.7 * np.stack([1 - np.cos(t), t - np.sin(t), 0 * t], axis=-1),
        atol=1e-15,
    )
