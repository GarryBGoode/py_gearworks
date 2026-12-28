"""Tooth side generators of the engine (engine/flanks/)."""

import warnings

import numpy as np
import pytest
from scipy.optimize import brentq, minimize_scalar
from scipy.spatial.transform import Rotation

import py_gearworks.curves as crv
import py_gearworks.functions as fn
from py_gearworks.base_classes import ToothLimitParam
from py_gearworks.defs import (
    LABEL_INVOLUTE_FLANK,
    LABEL_OCTOID_FLANK,
    LABEL_UNDERCUT,
    PI,
)
from py_gearworks.engine import (
    Bend,
    GearDomain,
    GearSection,
    HLimits,
    InvoluteToothSide,
    InvoluteUndercutToothSide,
    OctoidToothSide,
    OctoidUndercutToothSide,
    Placement,
    ProfileSlot,
    ToothRange,
)
from py_gearworks.gearteeth import (
    InvoluteTooth,
    InvoluteUndercutTooth,
    OctoidTooth,
    OctoidUndercutTooth,
)

ALPHA = np.deg2rad(20)
LIMITS = HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0)

# name: (curvature, gamma)
DOMAINS = {
    "z20": (2 / 20, 0.0),
    "z1000": (2 / 1000, 0.0),
    "rack": (0.0, 0.0),
    "ring_z40": (-2 / 40, 0.0),
    "bevel_pos": (2 / 20, 0.4),
    "bevel_neg": (2 / 20, -0.4),
    "bevel_steep": (2 / 20, 1.4),
    "bevel_z8": (2 / 8, 0.6),
    "ring_bevel": (-2 / 40, 0.3),
    "crown": (2 / 20, PI / 2),
    "crown_neg": (2 / 20, -PI / 2),
}


def make_domain(curvature, gamma, limits=LIMITS):
    return GearDomain(ToothRange(-0.5, 1), Bend(curvature), gamma, limits)


@pytest.fixture(params=DOMAINS.values(), ids=DOMAINS.keys())
def domain(request):
    return make_domain(*request.param)


def test_s_at_h_array(domain):
    """An array of heights gives the same as one by one, beyond the ends too."""
    side = InvoluteToothSide(ALPHA, half_thickness=0.7).gen_tooth_curve(domain)
    h_ends = domain.h_of_s(side, np.array([0.0, 1.0]))
    # a ring's involute ends at its base circle, above the tip: extend the other end
    beyond = h_ends[0] - 0.1 if domain.bend.kappa < 0 else h_ends[1] + 0.1
    h = np.concatenate([np.linspace(-1.2, 1.0, 9), h_ends, [beyond]])
    s = domain.s_at_h(side, h)
    assert s == pytest.approx([domain.s_at_h(side, x) for x in h], abs=1e-10)
    assert domain.h_of_s(side, s) == pytest.approx(h, abs=1e-10)


def test_s_at_h_array_out_of_reach():
    """One height out of reach raises, like the scalar call."""
    domain = make_domain(0.0, 0.0)
    side = crv.LineCurve([0.0, 0.0, 0.0], [0.0, 1.0, 0.0])
    with pytest.raises(ValueError, match="does not reach"):
        domain.s_at_h(side, np.array([0.0, 0.5]))


def test_bracketed_roots():
    """Batch root finder against known roots: smooth, steep, exact at an end."""
    c = np.linspace(0.0, 1.0, 21)
    a, b = np.zeros(c.shape), np.ones(c.shape)
    for func in (
        lambda x: x**3 - c**3,
        lambda x: np.tanh(20 * (x - c)),
        lambda x: np.sign(x - c) * np.sqrt(np.abs(x - c)),
    ):
        roots = fn.bracketed_roots(func, a, b, func(a), func(b))
        assert roots == pytest.approx(c, abs=1e-11)
    with pytest.raises(ValueError, match="opposite signs"):
        fn.bracketed_roots(lambda x: x + 1, a, b, a + 1, b + 1)


def test_pitch_crossing_and_pressure_angle(domain):
    """The side crosses h = 0 at p = -half_thickness, with dp/dh = tan(alpha)."""
    side = InvoluteToothSide(ALPHA, half_thickness=0.7).gen_tooth_curve(domain)
    s0 = domain.s_at_h(side, 0.0)
    assert domain.p_of_s(side, s0) == pytest.approx(-0.7, abs=1e-9)
    eps = 1e-6
    a = domain.xyz_to_hpv_unit(side(s0 - eps))
    b = domain.xyz_to_hpv_unit(side(s0 + eps))
    slope = (b[1] - a[1]) / (b[0] - a[0])
    assert slope == pytest.approx(np.tan(ALPHA), abs=1e-7)


def test_monotone_on_surface_and_covers_limits(domain):
    side = InvoluteToothSide(ALPHA).gen_tooth_curve(domain)
    hpv = domain.xyz_to_hpv_unit(side(np.linspace(0, 1, 400)))
    assert np.all(np.diff(hpv[:, 0]) > 0)
    assert np.abs(hpv[:, 2]).max() < 1e-10
    assert hpv[0, 0] < LIMITS.h_d
    assert hpv[-1, 0] > LIMITS.h_a


def test_secondary_is_mirrored_primary(domain):
    s = np.linspace(0, 1, 100)
    pri = domain.xyz_to_hpv_unit(InvoluteToothSide(ALPHA).gen_tooth_curve(domain)(s))
    sec_side = InvoluteToothSide(ALPHA, primary=False).gen_tooth_curve(domain)
    sec = domain.xyz_to_hpv_unit(sec_side(s))
    np.testing.assert_allclose(sec[::-1, 0], pri[:, 0], atol=1e-9)
    np.testing.assert_allclose(sec[::-1, 1], -pri[:, 1], atol=1e-9)


def test_trim_standard_tooth(domain):
    profile = GearSection(domain, InvoluteToothSide(ALPHA)).trim()
    assert profile.addendum.active
    assert profile.dedendum.active


def test_planar_normals_tangent_to_base_circle():
    domain = make_domain(2 / 20, 0.0)
    flank = InvoluteToothSide(ALPHA).gen_tooth_curve(domain)[-1]
    s = np.linspace(0.05, 1, 20)
    points = domain.bend.u2c(flank(s))
    tangents = np.array([flank.derivative(si) for si in s])
    normals = tangents[:, [1, 0]] * [1, -1]
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    # distance of the normal line from the gear axis
    dist = np.abs(points[:, 0] * normals[:, 1] - points[:, 1] * normals[:, 0])
    np.testing.assert_allclose(dist, 10 * np.cos(ALPHA), atol=1e-12)


def test_large_gear_approaches_rack():
    """At z = 1e5 the flank is the rack line within the curvature effect."""
    rack = InvoluteToothSide(ALPHA).gen_tooth_curve(make_domain(0.0, 0.0))
    gear = InvoluteToothSide(ALPHA).gen_tooth_curve(make_domain(2 / 1e5, 0.0))
    s = np.linspace(0, 1, 50)
    np.testing.assert_allclose(gear(s), rack(s), atol=1e-4)


@pytest.mark.parametrize(
    "z, gamma", [(20, 0.0), (20, 0.4), (8, 0.6), (31, -0.5)], ids=str
)
def test_matches_gearteeth(z, gamma):
    """Same curve as the old InvoluteTooth, in the center frame."""
    r = z / 2
    domain = make_domain(2 / z, gamma)
    new = InvoluteToothSide(ALPHA).gen_tooth_curve(domain)[-1]
    old = InvoluteTooth(
        pitch_intersect_angle=PI / 4 / r,
        pitch_radius=r,
        cone_angle=2 * gamma,
        pressure_angle=ALPHA,
    ).generate_involute_curve()[1]
    assert old.base_radius == pytest.approx(r * np.cos(ALPHA), rel=1e-9)
    # the new points lie on the old (extended) curve
    old.set_start_and_end_on(-0.5, 1.0)
    old_points = old(np.linspace(0, 1, 100001))
    for point in domain.bend.u2c(new(np.linspace(0, 1, 30))):
        assert np.min(np.linalg.norm(old_points - point, axis=1)) < 1e-4


def test_unsupported_domains():
    with pytest.raises(NotImplementedError):
        InvoluteToothSide().gen_tooth_curve(make_domain(0.1, PI / 2 + 0.1))
    with pytest.raises(ValueError):
        InvoluteToothSide().gen_tooth_curve(None)


@pytest.mark.parametrize("gamma", [PI / 2, -PI / 2], ids=["pos", "neg"])
def test_crown_matches_crown_rack_flank(gamma):
    """gamma = pi/2 is the crown gear: same as SphericalInvoluteCurve.crown_rack_flank.

    The two are built independently: here from the domain, there from the crown
    gear's own base cone (pi/2 - alpha).
    """
    r = 10.0
    domain = make_domain(1 / r, gamma)
    new = InvoluteToothSide(ALPHA).gen_tooth_curve(domain)[-1]
    # crown_rack_flank: sphere center at the origin, pitch point at azimuth `angle`
    crown = crv.SphericalInvoluteCurve.crown_rack_flank(
        r, ALPHA, angle=-PI / 4 / r, t0=-2, t1=2
    )
    crown_points = crown(np.linspace(0, 1, 100001))
    if gamma < 0:
        crown_points[:, 2] *= -1
    for point in domain.bend.u2c(new(np.linspace(0, 1, 30))):
        assert np.min(np.linalg.norm(crown_points - point, axis=1)) < 1e-4


def test_ring_addendum_beyond_base_circle():
    """Inside ring z=12: warns, continues with a constant-p line up to the tip."""
    domain = make_domain(-2 / 12, 0.0)
    with pytest.warns(UserWarning, match="base circle"):
        side = InvoluteToothSide(ALPHA).gen_tooth_curve(domain)
    assert len(side) == 2
    hpv = domain.xyz_to_hpv_unit(side(np.linspace(0, 1, 400)))
    assert np.all(np.diff(hpv[:, 0]) > 0)
    assert hpv[-1, 0] > LIMITS.h_a
    extension = domain.xyz_to_hpv_unit(side[1](np.linspace(0, 1, 10)))
    np.testing.assert_allclose(extension[:, 1], extension[0, 1], atol=1e-12)
    # tangent at the joint; the involute's speed is 0 at the cusp, so the direction
    # is taken just before it
    involute_dir = side[0](1) - side[0](1 - 1e-6)
    line_dir = side[1].derivative(0)
    cos = np.dot(involute_dir, line_dir)
    cos /= np.linalg.norm(involute_dir) * np.linalg.norm(line_dir)
    assert cos == pytest.approx(1, abs=1e-6)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        GearSection(make_domain(-2 / 40, 0.0), InvoluteToothSide(ALPHA)).trim()


# --- InvoluteUndercutToothSide ---------------------------------------------------


def undercut_domain(z, h_d=-1.25, h_o=-2.5):
    return make_domain(2 / z, 0.0, HLimits(h_a=1.0, h_d=h_d, h_o=h_o))


@pytest.mark.parametrize("z", [6, 8, 12, 17, 30, 100])
def test_undercut_side_shape(z):
    """Trochoid from its lowest point at the cutter tip, then the involute.

    Below the interference limit (z < 21.4 for a -1.25 cutter tip) the two cross,
    above it they join tangentially at the form point.
    """
    domain = undercut_domain(z)
    side = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    assert [member.label for member in side] == [LABEL_UNDERCUT, LABEL_INVOLUTE_FLANK]
    hpv = domain.xyz_to_hpv_unit(side(np.linspace(0, 1, 2000)))
    assert np.all(np.diff(hpv[:, 0]) > 0)
    assert hpv[0, 0] == pytest.approx(-1.25, abs=1e-12)
    assert hpv[-1, 0] > 1.0
    # tangent to the line of constant h at the lowest point
    start = side[0].derivative(0)
    radial = domain.bend.u2c(side[0](0))
    assert abs(np.dot(start, radial)) < 1e-9 * np.linalg.norm(start) * np.linalg.norm(
        radial
    )
    # joint: C0 always, tangent without undercut
    trochoid, involute = side[0], side[1]
    assert np.linalg.norm(trochoid(1) - involute(0)) < 1e-12
    t0, t1 = trochoid.derivative(1), involute.derivative(0)
    cos = np.dot(t0, t1) / np.linalg.norm(t0) / np.linalg.norm(t1)
    undercut = z < 2 * 1.25 / np.sin(ALPHA) ** 2
    if undercut:
        assert cos < 0.9999
        h_join = domain.xyz_to_hpv_unit(involute(0))[0]
        assert h_join > z / 2 * (np.cos(ALPHA) - 1)  # above the base circle
    else:
        assert cos == pytest.approx(1, abs=1e-9)


def test_undercut_trochoid_is_rolling_path():
    """The trochoid is the rack corner's path: its normal through the pitch point.

    At roll angle t (radius gives t in closed form) the instantaneous center of the
    rolling rack is the pitch circle point at angle t.
    """
    z, h_tip = 8, -1.25
    r = z / 2
    domain = undercut_domain(z)
    trochoid = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)[0]
    p_corner = -PI / 4 + h_tip * np.tan(ALPHA)
    for s in np.linspace(0.05, 1, 12):
        point = domain.bend.u2c(trochoid(s))
        u = np.sqrt(point @ point - (r + h_tip) ** 2)
        t = (p_corner - u) / r
        center = r * np.array([np.cos(t), np.sin(t), 0])
        tangent = trochoid.derivative(s)
        cos = np.dot(point - center, tangent)
        cos /= np.linalg.norm(point - center) * np.linalg.norm(tangent)
        assert abs(cos) < 1e-9


@pytest.mark.parametrize("z", [8, 30])
def test_undercut_involute_is_plain_involute(z):
    """Above the join, the side is the same involute as InvoluteToothSide's."""
    domain = undercut_domain(z)
    plain = InvoluteToothSide(ALPHA).gen_tooth_curve(domain)[-1]
    involute = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)[1]
    for s in np.linspace(0, 1, 20):
        h, p, _ = domain.xyz_to_hpv_unit(involute(s))
        p_plain = domain.p_of_s(plain, domain.s_at_h(plain, h))
        assert p == pytest.approx(p_plain, abs=1e-10)


def test_undercut_continuous_across_interference_limit():
    """The join height is continuous where the crossing turns into a tangency."""
    z_limit = 2 * 1.25 / np.sin(ALPHA) ** 2

    def h_join(z):
        domain = undercut_domain(z)
        side = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)
        return domain.xyz_to_hpv_unit(side[1](0))[0]

    h_base = z_limit / 2 * (np.cos(ALPHA) - 1)
    assert h_join(z_limit * (1 - 1e-4)) == pytest.approx(h_base, abs=1e-3)
    assert h_join(z_limit * (1 + 1e-4)) == pytest.approx(h_base, abs=1e-3)


@pytest.mark.parametrize("z", [6, 8, 16])
def test_undercut_matches_gearteeth(z):
    """Same curves as the old InvoluteUndercutTooth, in the center frame."""
    r = z / 2
    domain = undercut_domain(z)
    new = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    old = InvoluteUndercutTooth(
        pitch_intersect_angle=PI / 4 / r,
        pitch_radius=r,
        cone_angle=0,
        pressure_angle=ALPHA,
        ref_limits=ToothLimitParam(h_a=1.0, h_d=1.25, h_o=2.5),
        pitch_angle=2 * PI / z,
    ).generate_tooth_curve()
    s_old = np.linspace(0, 1, 20001)
    old_points = old(s_old)
    for member in new:
        # the old flank ends at h_a, the new one a bit beyond
        for point in domain.bend.u2c(member(np.linspace(0, 0.98, 20))):
            i = int(np.argmin(np.linalg.norm(old_points - point, axis=1)))
            res = minimize_scalar(
                lambda s, point=point: np.linalg.norm(old(s) - point),
                bounds=(s_old[max(i - 1, 0)], s_old[min(i + 1, len(s_old) - 1)]),
                method="bounded",
                options={"xatol": 1e-14},
            )
            assert res.fun < 1e-6


def test_undercut_secondary_is_mirrored_primary():
    domain = undercut_domain(8)
    s = np.linspace(0, 1, 100)
    pri = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    sec = InvoluteUndercutToothSide(ALPHA, primary=False).gen_tooth_curve(domain)
    pri_hpv = domain.xyz_to_hpv_unit(pri(s))
    sec_hpv = domain.xyz_to_hpv_unit(sec(s))
    np.testing.assert_allclose(sec_hpv[::-1, 0], pri_hpv[:, 0], atol=1e-12)
    np.testing.assert_allclose(sec_hpv[::-1, 1], -pri_hpv[:, 1], atol=1e-12)


def test_undercut_trim_and_heights():
    """Trim reaches the cutter-tip root; the involute range starts at the join."""
    domain = undercut_domain(8)
    gen = InvoluteUndercutToothSide(ALPHA)
    section = GearSection(domain, gen)
    profile = section.trim()
    assert profile.dedendum.active
    heights = section.heights()
    assert heights.h_root == pytest.approx(-1.25, abs=1e-9)
    side = gen.gen_tooth_curve(domain)
    h_join = domain.xyz_to_hpv_unit(side[1](0))[0]
    low, high = heights.label_range(ProfileSlot.PRIMARY, LABEL_INVOLUTE_FLANK)
    assert low == pytest.approx(h_join, abs=1e-9)
    assert heights.label_range(ProfileSlot.PRIMARY, LABEL_UNDERCUT)[1] == (
        pytest.approx(h_join, abs=1e-9)
    )


def test_undercut_cutter_independent_of_dedendum():
    """The cutter tip is a curve parameter: trim deals with whatever it gives."""
    # deep, narrow cutter tip: the trochoids of the two sides cross, sharp root
    domain = undercut_domain(8, h_d=-2.3, h_o=-3.0)
    section = GearSection(domain, InvoluteUndercutToothSide(ALPHA, cutter_tip_h=-2.3))
    assert not section.trim().dedendum.active
    assert section.heights().h_root > -2.3
    # cutter tip below h_d: cut off at h_d
    domain = undercut_domain(8, h_d=-1.0)
    section = GearSection(domain, InvoluteUndercutToothSide(ALPHA))
    assert section.heights().h_root == pytest.approx(-1.0, abs=1e-9)
    # cutter tip above h_d: warns, continued by a line of constant p down to h_d
    domain = undercut_domain(8)
    gen = InvoluteUndercutToothSide(ALPHA, cutter_tip_h=-1.0)
    with pytest.warns(UserWarning, match="cutter tip"):
        side = gen.gen_tooth_curve(domain)
    assert len(side) == 3
    extension = domain.xyz_to_hpv_unit(side[0](np.linspace(0, 1, 10)))
    np.testing.assert_allclose(extension[:, 1], extension[0, 1], atol=1e-12)
    with pytest.warns(UserWarning, match="cutter tip"):
        heights = GearSection(domain, gen).heights()
    assert heights.h_root == pytest.approx(-1.25, abs=1e-9)


def test_undercut_supported_domains():
    rack = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(make_domain(0.0, 0.0))
    plain = InvoluteToothSide(ALPHA).gen_tooth_curve(make_domain(0.0, 0.0))
    s = np.linspace(0, 1, 10)
    np.testing.assert_allclose(rack(s), plain(s), atol=1e-14)
    with pytest.raises(NotImplementedError):
        InvoluteUndercutToothSide().gen_tooth_curve(make_domain(2 / 20, PI / 2 + 0.1))
    # crown gear: generated by its own kind, plain flank
    crown = make_domain(2 / 20, PI / 2)
    np.testing.assert_allclose(
        InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(crown)(s),
        InvoluteToothSide(ALPHA).gen_tooth_curve(crown)(s),
        atol=1e-14,
    )
    with pytest.raises(ValueError):
        InvoluteUndercutToothSide(cutter_tip_h=-5.0).gen_tooth_curve(
            make_domain(2 / 8, 0.0)
        )


@pytest.mark.parametrize("z", [40, 12, 8])
def test_undercut_ring_is_complement_gear(z):
    """Inside ring: the side of the external gear with the ring's gap as its tooth.

    Same curve in the center frame, turned by half a turn and half a pitch, h and
    the direction flipped.
    """
    ring = make_domain(-2 / z, 0.0, HLimits(h_a=1.25, h_d=-1.0, h_o=-3.0))
    gear = make_domain(2 / z, 0.0, HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0))
    ring_side = InvoluteUndercutToothSide(
        ALPHA, half_thickness=0.7, cutter_tip_h=1.25
    ).gen_tooth_curve(ring)
    gear_side = InvoluteUndercutToothSide(
        ALPHA, half_thickness=PI / 2 - 0.7, cutter_tip_h=-1.25
    ).gen_tooth_curve(gear)
    assert [m.label for m in ring_side] == [LABEL_INVOLUTE_FLANK, LABEL_UNDERCUT]
    turn = Placement(yaw=PI + PI / z)
    s = np.linspace(0, 1, 50)
    np.testing.assert_allclose(
        ring.bend.u2c(ring_side(s)),
        turn(gear.bend.u2c(gear_side(1 - s))),
        atol=1e-12,
    )


def test_undercut_ring_side():
    """Pitch crossing, involute as InvoluteToothSide's, trochoid at the tooth tip."""
    domain = make_domain(-2 / 40, 0.0)
    side = InvoluteUndercutToothSide(ALPHA, cutter_tip_h=1.25).gen_tooth_curve(domain)
    hpv = domain.xyz_to_hpv_unit(side(np.linspace(0, 1, 2000)))
    assert np.all(np.diff(hpv[:, 0]) > 0)
    assert hpv[0, 0] < LIMITS.h_d
    assert hpv[-1, 0] == pytest.approx(1.25, abs=1e-12)
    s0 = domain.s_at_h(side, 0.0)
    assert domain.p_of_s(side, s0) == pytest.approx(-PI / 4, abs=1e-12)
    plain = InvoluteToothSide(ALPHA).gen_tooth_curve(domain)
    for s in np.linspace(0, 1, 15):
        h, p, _ = domain.xyz_to_hpv_unit(side[0](s))
        assert p == pytest.approx(
            domain.p_of_s(plain, domain.s_at_h(plain, h)), abs=1e-10
        )


def test_undercut_ring_trim_and_short_cutter():
    domain = make_domain(-2 / 12, 0.0, HLimits(h_a=1.25, h_d=-1.0, h_o=-3.0))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        section = GearSection(
            domain, InvoluteUndercutToothSide(ALPHA, cutter_tip_h=1.25)
        )
        heights = section.heights()
    assert heights.h_tip == pytest.approx(1.25, abs=1e-9)
    assert heights.h_root == pytest.approx(-1.0, abs=1e-9)
    # turning point below h_a: continued up to it with a line of constant p
    gen = InvoluteUndercutToothSide(ALPHA, cutter_tip_h=1.0)
    with pytest.warns(UserWarning, match="turning point"):
        side = gen.gen_tooth_curve(domain)
    assert len(side) == 3
    extension = domain.xyz_to_hpv_unit(side[2](np.linspace(0, 1, 10)))
    np.testing.assert_allclose(extension[:, 1], extension[0, 1], atol=1e-12)
    assert extension[-1, 0] > 1.25


# --- InvoluteUndercutToothSide on a sphere ------------------------------------------


@pytest.mark.parametrize(
    "z, gamma, undercut",
    [
        (6, 0.6, True),
        (8, 1.2, True),  # z / cos(gamma) = 22.1, above the planar limit 21.4
        (12, 1.0, True),
        (8, -1.0, True),
        (16, 0.02, True),
        (16, PI / 4, False),
        (24, 1.0, False),
        (8, 1.414, False),
        (12, 1.56, False),
    ],
    ids=str,
)
def test_undercut_sphere_side_shape(z, gamma, undercut):
    """As on the plane: trochoid from the cutter tip, crossing or touching."""
    domain = make_domain(2 / z, gamma)
    side = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    assert [member.label for member in side] == [LABEL_UNDERCUT, LABEL_INVOLUTE_FLANK]
    hpv = domain.xyz_to_hpv_unit(side(np.linspace(0, 1, 2000)))
    assert np.all(np.diff(hpv[:, 0]) > 0)
    assert np.abs(hpv[:, 2]).max() < 1e-10
    assert hpv[0, 0] == pytest.approx(-1.25, abs=1e-10)
    assert hpv[-1, 0] > 1.0
    # tangent to the line of constant h at the turning point
    e = 1e-6
    start = domain.xyz_to_hpv_unit(side[0](e)) - hpv[0]
    assert abs(start[0]) < 1e-4 * abs(start[1])
    trochoid, involute = side[0], side[1]
    assert np.linalg.norm(trochoid(1) - involute(0)) < 1e-10
    t0, t1 = trochoid.derivative(1), involute.derivative(0)
    cos = np.dot(t0, t1) / np.linalg.norm(t0) / np.linalg.norm(t1)
    if undercut:
        assert cos < 0.9999
    else:
        assert cos == pytest.approx(1, abs=1e-9)
    GearSection(domain, InvoluteUndercutToothSide(ALPHA)).trim()


def independent_crown_corner(kind, big_r, h_tip, gamma):
    """Tip corner of the generating crown gear, built without the generators.

    Crown frame: sphere center at the origin, pitch point near (R, 0, 0), h along +z;
    for gamma < 0 the crown is mirrored in z, h with it. The corner is where the
    crown flank is h_tip from the equator. Involute: the crown's flank from
    SphericalInvoluteCurve.crown_rack_flank. Octoid: the plane flank, a great
    circle through the pitch point, at the pressure angle to the meridian there;
    at arc s from the pitch point its latitude is asin(sin(s) cos(alpha)).
    """
    a = -PI / 4 / big_r  # pitch point azimuth
    if kind == "involute":
        crown = crv.SphericalInvoluteCurve.crown_rack_flank(
            big_r, ALPHA, angle=a, t0=-2, t1=2
        )
        s = brentq(lambda s: crown(s)[2] - big_r * np.sin(h_tip / big_r), 0, 0.5)
        corner = crown(s)
    else:
        n = np.array([np.cos(a), np.sin(a), 0.0])
        w = np.cos(ALPHA) * np.array([0, 0, 1.0]) + np.sin(ALPHA) * np.array(
            [-np.sin(a), np.cos(a), 0.0]
        )
        s = np.arcsin(np.sin(h_tip / big_r) / np.cos(ALPHA))
        corner = big_r * (np.cos(s) * n + np.sin(s) * w)
    return corner * np.array([1.0, 1.0, np.sign(gamma)])


@pytest.mark.parametrize(
    "gen, kind",
    [(InvoluteUndercutToothSide, "involute"), (OctoidUndercutToothSide, "octoid")],
    ids=["involute", "octoid"],
)
@pytest.mark.parametrize("z, gamma", [(8, 0.6), (16, PI / 4), (8, -1.0)], ids=str)
def test_undercut_sphere_trochoid_is_crown_corner_path(z, gamma, gen, kind):
    """The trochoid is the path of the crown cutter's tip corner as it rolls.

    Built independently of the generator: the corner from independent_crown_corner,
    the roll from rotations: the bevel by -phi about its axis, the crown by phi r/R
    about its own, both through the apex.
    """
    h_tip = -1.25
    domain = make_domain(2 / z, gamma)
    big_r = abs(domain.R)
    trochoid = gen(ALPHA).gen_tooth_curve(domain)[0]
    corner = independent_crown_corner(kind, big_r, h_tip, gamma)
    corner = corner - np.array([big_r, 0, 0])  # crown unit frame
    # turn about Y (through the pitch point) so that the spheres coincide
    apex = domain.center_sphere
    turn = np.arctan2(apex[0], apex[2]) - np.arctan2(-big_r, 0.0)
    to_gear = Rotation.from_rotvec([0, turn, 0])
    corner = to_gear.apply(corner)
    crown_axis = to_gear.apply([0, 0, 1.0])

    def rolled(points, phi, k):
        gear_roll = Rotation.from_rotvec([0, 0, -phi])
        crown_roll = Rotation.from_rotvec(crown_axis * k * phi)
        return apex + gear_roll.apply(crown_roll.apply(points - apex))

    # roll rate sign: the pitch point stays put (it is on the instantaneous axis)
    k = abs(domain.r / domain.R)
    if np.linalg.norm(rolled(np.zeros(3), 1e-6, -k)) < np.linalg.norm(
        rolled(np.zeros(3), 1e-6, k)
    ):
        k = -k

    phis = np.linspace(-2, 2, 4001)
    path = np.array([rolled(corner, phi, k) for phi in phis])
    for point in trochoid(np.linspace(0, 1, 15)):
        i = int(np.argmin(np.linalg.norm(path - point, axis=1)))
        res = minimize_scalar(
            lambda phi, point=point: np.linalg.norm(rolled(corner, phi, k) - point),
            bounds=(phis[max(i - 1, 0)], phis[min(i + 1, len(phis) - 1)]),
            method="bounded",
            options={"xatol": 1e-14},
        )
        # crown_rack_flank and InvoluteToothSide on a crown differ by ~5e-8 (TODO)
        assert res.fun < 1e-7


def test_undercut_sphere_approaches_plane():
    """Small cone angles: the planar side, with an O(gamma^2) difference."""
    plane = make_domain(2 / 8, 0.0)
    plane_side = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(plane)
    for gamma, tol in [(0.1, 2e-3), (0.01, 2e-5)]:
        domain = make_domain(2 / 8, gamma)
        side = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)
        for h in np.linspace(-1.2499, 1.1, 20):
            p = domain.p_of_s(side, domain.s_at_h(side, h))
            p_plane = plane.p_of_s(plane_side, plane.s_at_h(plane_side, h))
            assert p == pytest.approx(p_plane, abs=tol)


@pytest.mark.parametrize("z, gamma", [(6, 0.6), (8, 0.6), (12, 1.0)], ids=str)
def test_undercut_sphere_matches_gearteeth(z, gamma):
    """Undercut bevels: same curves as the old InvoluteUndercutTooth."""
    r = z / 2
    domain = make_domain(2 / z, gamma, HLimits(h_a=1.0, h_d=-1.25, h_o=-2.25))
    new = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    old = InvoluteUndercutTooth(
        pitch_intersect_angle=PI / 4 / r,
        pitch_radius=r,
        cone_angle=2 * gamma,
        pressure_angle=ALPHA,
        ref_limits=ToothLimitParam(h_a=1.0, h_d=1.25, h_o=2.25),
        pitch_angle=2 * PI / z,
    ).generate_tooth_curve()
    s_old = np.linspace(0, 1, 20001)
    old_points = old(s_old)
    for member in new:
        for point in domain.bend.u2c(member(np.linspace(0, 0.95, 15))):
            i = int(np.argmin(np.linalg.norm(old_points - point, axis=1)))
            res = minimize_scalar(
                lambda s, point=point: np.linalg.norm(old(s) - point),
                bounds=(s_old[max(i - 1, 0)], s_old[min(i + 1, len(s_old) - 1)]),
                method="bounded",
                options={"xatol": 1e-14},
            )
            assert res.fun < 1e-6


def test_undercut_sphere_crown_cusp():
    """The crown flank ends at its base circle, h = -|R| alpha: no cutter below."""
    domain = make_domain(2 / 6, 1.2)  # |R| alpha = 1.124
    with pytest.raises(ValueError, match="cusp"):
        InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    InvoluteUndercutToothSide(ALPHA, cutter_tip_h=-1.1).gen_tooth_curve(domain)


@pytest.mark.parametrize("z, gamma", [(40, 0.3), (24, 0.8), (30, -0.5)], ids=str)
def test_undercut_ring_bevel_is_complement_gear(z, gamma):
    """Inside ring bevel: the complement external bevel (-gamma, same apex), turned."""
    ring = make_domain(-2 / z, gamma, HLimits(h_a=1.25, h_d=-1.0, h_o=-3.0))
    gear = make_domain(2 / z, -gamma, HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0))
    np.testing.assert_allclose(ring.bend.u2c(ring.center_sphere)[2], gear.apex_height)
    ring_side = InvoluteUndercutToothSide(
        ALPHA, half_thickness=0.7, cutter_tip_h=1.25
    ).gen_tooth_curve(ring)
    gear_side = InvoluteUndercutToothSide(
        ALPHA, half_thickness=PI / 2 - 0.7, cutter_tip_h=-1.25
    ).gen_tooth_curve(gear)
    assert [m.label for m in ring_side] == [LABEL_INVOLUTE_FLANK, LABEL_UNDERCUT]
    turn = Placement(yaw=PI + PI / z)
    s = np.linspace(0, 1, 50)
    np.testing.assert_allclose(
        ring.bend.u2c(ring_side(s)),
        turn(gear.bend.u2c(gear_side(1 - s))),
        atol=1e-12,
    )
    # the involute part is InvoluteToothSide's on the ring
    plain = InvoluteToothSide(ALPHA, half_thickness=0.7).gen_tooth_curve(ring)
    for s_i in np.linspace(0, 1, 10):
        h, p, _ = ring.xyz_to_hpv_unit(ring_side[0](s_i))
        assert p == pytest.approx(ring.p_of_s(plain, ring.s_at_h(plain, h)), abs=1e-9)


# --- OctoidToothSide ------------------------------------------------------------------


def octoid_side(domain, **kwargs):
    """OctoidToothSide on a domain; small inside rings warn about the tip."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return OctoidToothSide(ALPHA, **kwargs).gen_tooth_curve(domain)


def test_octoid_pitch_crossing_and_pressure_angle(domain):
    """The side crosses h = 0 at p = -half_thickness, with dp/dh = tan(alpha)."""
    side = octoid_side(domain, half_thickness=0.7)
    s0 = domain.s_at_h(side, 0.0)
    assert domain.p_of_s(side, s0) == pytest.approx(-0.7, abs=1e-9)
    eps = 1e-6
    a = domain.xyz_to_hpv_unit(side(s0 - eps))
    b = domain.xyz_to_hpv_unit(side(s0 + eps))
    assert (b[1] - a[1]) / (b[0] - a[0]) == pytest.approx(np.tan(ALPHA), abs=1e-7)


def test_octoid_monotone_on_surface_and_covers_limits(domain):
    side = octoid_side(domain)
    hpv = domain.xyz_to_hpv_unit(side(np.linspace(0, 1, 400)))
    assert np.all(np.diff(hpv[:, 0]) > 0)
    assert np.abs(hpv[:, 2]).max() < 1e-10
    assert hpv[0, 0] < LIMITS.h_d
    assert hpv[-1, 0] > LIMITS.h_a
    assert LABEL_OCTOID_FLANK in [member.label for member in side]


def test_octoid_trim(domain):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        profile = GearSection(domain, OctoidToothSide(ALPHA)).trim()
    assert profile.addendum.active
    assert profile.dedendum.active


@pytest.mark.parametrize(
    "z, gamma", [(8, 0.3), (8, 0.6), (16, PI / 4), (8, 1.0), (12, 1.4)], ids=str
)
def test_octoid_matches_gearteeth(z, gamma):
    """Same curve as the old OctoidTooth, extended along its own parameter."""
    r = z / 2
    domain = make_domain(2 / z, gamma)
    flank = octoid_side(domain, half_thickness=0.7)[-1]
    old = OctoidTooth(
        pitch_intersect_angle=0.7 / r,
        pitch_radius=r,
        cone_angle=2 * gamma,
        pressure_angle=ALPHA,
    ).generate_octoid_curve()
    old.t_0 = -3.0
    old.update_lengths()
    s_old = np.linspace(0, 1, 40001)
    old_points = old(s_old)
    for point in domain.bend.u2c(flank(np.linspace(0, 1, 12))):
        i = int(np.argmin(np.linalg.norm(old_points - point, axis=1)))
        res = minimize_scalar(
            lambda s, point=point: np.linalg.norm(old(s) - point),
            bounds=(s_old[max(i - 1, 0)], s_old[min(i + 1, len(s_old) - 1)]),
            method="bounded",
            options={"xatol": 1e-14},
        )
        assert res.fun < 1e-6


@pytest.mark.parametrize("z, gamma", [(8, 0.6), (12, 1.4), (10, PI / 2)], ids=str)
def test_octoid_negative_gamma_is_mirror(z, gamma):
    s = np.linspace(0, 1, 40)
    pos = octoid_side(make_domain(2 / z, gamma))
    neg = octoid_side(make_domain(2 / z, -gamma))
    np.testing.assert_allclose(neg(s), pos(s) * [1, 1, -1], atol=1e-14)


def test_octoid_cusp_and_tangent_extension():
    """Below gamma ~ 0.85 the octoid ends in a cusp, continued along its tangent.

    The cusp tangent is not along a line of constant p (unlike the involute's base
    circle): ~4 deg off at z=16, gamma=pi/4.
    """
    domain = make_domain(2 / 16, PI / 4)
    side = octoid_side(domain)
    assert len(side) == 2
    extension, flank = side[0], side[1]
    assert isinstance(extension, crv.ArcCurve)  # a great circle on the sphere
    assert np.linalg.norm(extension(1) - flank(0)) < 1e-12
    b = extension.derivative(1)
    angles = []
    for e in [1e-5, 1e-6, 1e-7]:
        a = flank(e) - flank(0)
        angles.append(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b)))
    assert angles[-1] < np.deg2rad(0.05)
    # not constant p: the extension leaves the meridian
    hpv = domain.xyz_to_hpv_unit(extension(np.linspace(0, 1, 5)))
    assert np.ptp(hpv[:, 1]) > 1e-3


def test_octoid_smooth_turn_warns():
    """Beyond gamma ~ 0.85 the octoid has no cusp; a very deep root warns."""
    domain = make_domain(2 / 6, 1.0, HLimits(h_a=1.0, h_d=-2.6, h_o=-3.4))
    with pytest.warns(UserWarning, match="turns back"):
        side = OctoidToothSide(ALPHA).gen_tooth_curve(domain)
    assert len(side) == 2
    # normal limits: no cusp, no extension, no warning
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert len(OctoidToothSide(ALPHA).gen_tooth_curve(make_domain(2 / 6, 1.0))) == 1


def test_octoid_crown_is_plane_flank():
    """Crown gear: a great circle through the apex, the limit of gamma -> pi/2."""
    crown = make_domain(2 / 10, PI / 2)
    side = octoid_side(crown)
    assert len(side) == 1 and isinstance(side[0], crv.ArcCurve)
    np.testing.assert_allclose(side[0].center, crown.center_sphere, atol=1e-12)
    for eps, tol in [(1e-2, 5e-3), (1e-3, 5e-4)]:
        near = make_domain(2 / 10, PI / 2 - eps)
        near_side = octoid_side(near)
        for h in np.linspace(-1.2, 1.0, 8):
            p = crown.p_of_s(side, crown.s_at_h(side, h))
            p_near = near.p_of_s(near_side, near.s_at_h(near_side, h))
            assert p == pytest.approx(p_near, abs=tol)


@pytest.mark.parametrize("curvature", [2 / 8, 0.0, -2 / 40], ids=["z8", "rack", "ring"])
def test_octoid_plane_is_involute(curvature):
    domain = make_domain(curvature, 0.0)
    side = octoid_side(domain)
    plain = InvoluteToothSide(ALPHA).gen_tooth_curve(domain)
    s = np.linspace(0, 1, 30)
    np.testing.assert_allclose(side(s), plain(s), atol=1e-14)
    assert LABEL_OCTOID_FLANK in [member.label for member in side]
    assert LABEL_INVOLUTE_FLANK not in [member.label for member in side]


@pytest.mark.parametrize("z, gamma", [(40, 0.3), (12, 0.8), (30, -0.5)], ids=str)
def test_octoid_ring_is_complement_gear(z, gamma):
    """Inside ring bevel: the complement external bevel (-gamma), turned."""
    ring = make_domain(-2 / z, gamma, HLimits(h_a=1.25, h_d=-1.0, h_o=-3.0))
    gear = make_domain(2 / z, -gamma, HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0))
    ring_side = octoid_side(ring, half_thickness=0.7)
    gear_side = octoid_side(gear, half_thickness=PI / 2 - 0.7)
    s = np.linspace(0, 1, 50)
    np.testing.assert_allclose(
        ring.bend.u2c(ring_side(s)),
        Placement(yaw=PI + PI / z)(gear.bend.u2c(gear_side(1 - s))),
        atol=1e-12,
    )


def test_octoid_ring_tip_warning():
    """An inside ring warns only if its addendum reaches the end of the octoid."""
    with pytest.warns(UserWarning, match="end of its octoid"):
        OctoidToothSide(ALPHA).gen_tooth_curve(
            make_domain(-2 / 12, 0.8, HLimits(h_a=1.0, h_d=-1.0, h_o=-3.0))
        )
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        OctoidToothSide(ALPHA).gen_tooth_curve(
            make_domain(-2 / 40, 0.3, HLimits(h_a=1.0, h_d=-1.0, h_o=-3.0))
        )


# --- OctoidUndercutToothSide ----------------------------------------------------------


@pytest.mark.parametrize(
    "z, gamma, undercut",
    [
        (6, 0.6, True),
        (8, PI / 4, True),
        (16, 0.3, True),
        (8, -0.6, True),
        (12, PI / 4, False),
        (24, 0.6, False),
        (8, 1.0, False),  # beyond gamma ~ 0.85: no cusp, no undercut
        (12, 1.4, False),
    ],
    ids=str,
)
def test_octoid_undercut_side_shape(z, gamma, undercut):
    """Trochoid from the cutter tip, crossing the octoid above its cusp or touching."""
    domain = make_domain(2 / z, gamma)
    side = OctoidUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    assert [member.label for member in side] == [LABEL_UNDERCUT, LABEL_OCTOID_FLANK]
    hpv = domain.xyz_to_hpv_unit(side(np.linspace(0, 1, 2000)))
    assert np.all(np.diff(hpv[:, 0]) > 0)
    assert np.abs(hpv[:, 2]).max() < 1e-10
    assert hpv[0, 0] == pytest.approx(-1.25, abs=1e-10)
    trochoid, flank = side[0], side[1]
    assert np.linalg.norm(trochoid(1) - flank(0)) < 1e-10
    t0, t1 = trochoid.derivative(1), flank.derivative(0)
    cos = np.dot(t0, t1) / np.linalg.norm(t0) / np.linalg.norm(t1)
    if undercut:
        assert cos < 0.9999
    else:
        assert cos == pytest.approx(1, abs=1e-9)
    # the flank part is OctoidToothSide's
    plain = OctoidToothSide(ALPHA).gen_tooth_curve(domain)
    for s_i in np.linspace(0, 1, 8):
        h, p, _ = domain.xyz_to_hpv_unit(flank(s_i))
        assert p == pytest.approx(
            domain.p_of_s(plain, domain.s_at_h(plain, h)), abs=1e-9
        )
    GearSection(domain, OctoidUndercutToothSide(ALPHA)).trim()


@pytest.mark.parametrize("z, gamma", [(6, 0.6), (8, 0.6), (16, 0.3)], ids=str)
def test_octoid_undercut_flank_matches_gearteeth(z, gamma):
    """The flank part is the old OctoidUndercutTooth's.

    The trochoids differ (up to 1.6e-3 at z=6): the old cutter corner sits at arc
    h_d / cos(alpha) along the crown flank, which is height h_d only on a plane.
    """
    r = z / 2
    domain = make_domain(2 / z, gamma, HLimits(h_a=1.0, h_d=-1.25, h_o=-2.25))
    flank = OctoidUndercutToothSide(ALPHA).gen_tooth_curve(domain)[1]
    old = OctoidUndercutTooth(
        pitch_intersect_angle=PI / 4 / r,
        pitch_radius=r,
        cone_angle=2 * gamma,
        pressure_angle=ALPHA,
        ref_limits=ToothLimitParam(h_a=1.0, h_d=1.25, h_o=2.25),
        pitch_angle=2 * PI / z,
    ).generate_tooth_curve()
    s_old = np.linspace(0, 1, 40001)
    old_points = old(s_old)
    for point in domain.bend.u2c(flank(np.linspace(0, 0.9, 12))):
        i = int(np.argmin(np.linalg.norm(old_points - point, axis=1)))
        res = minimize_scalar(
            lambda s, point=point: np.linalg.norm(old(s) - point),
            bounds=(s_old[max(i - 1, 0)], s_old[min(i + 1, len(s_old) - 1)]),
            method="bounded",
            options={"xatol": 1e-14},
        )
        assert res.fun < 1e-6


def test_octoid_undercut_plane_is_involute_undercut():
    domain = make_domain(2 / 8, 0.0)
    side = OctoidUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    plain = InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    s = np.linspace(0, 1, 30)
    np.testing.assert_allclose(side(s), plain(s), atol=1e-14)
    assert [member.label for member in side] == [LABEL_UNDERCUT, LABEL_OCTOID_FLANK]


def test_octoid_undercut_no_crown_cusp():
    """The flat crown flank has no cusp: no cutter depth limit but the gear axis."""
    domain = make_domain(2 / 6, 1.2)
    with pytest.raises(ValueError, match="cusp"):
        InvoluteUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    side = OctoidUndercutToothSide(ALPHA).gen_tooth_curve(domain)
    assert domain.h_of_s(side, 0.0) == pytest.approx(-1.25, abs=1e-10)
    with pytest.raises(ValueError, match="axis"):
        OctoidUndercutToothSide(ALPHA, cutter_tip_h=-4.0).gen_tooth_curve(domain)


def test_octoid_undercut_rack_and_crown_are_plain():
    s = np.linspace(0, 1, 20)
    for domain in [make_domain(0.0, 0.0), make_domain(2 / 10, PI / 2)]:
        np.testing.assert_allclose(
            OctoidUndercutToothSide(ALPHA).gen_tooth_curve(domain)(s),
            OctoidToothSide(ALPHA).gen_tooth_curve(domain)(s),
            atol=1e-14,
        )


@pytest.mark.parametrize("z, gamma", [(40, 0.3), (24, 0.8), (30, -0.5)], ids=str)
def test_octoid_undercut_ring_bevel_is_complement_gear(z, gamma):
    ring = make_domain(-2 / z, gamma, HLimits(h_a=1.25, h_d=-1.0, h_o=-3.0))
    gear = make_domain(2 / z, -gamma, HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0))
    ring_side = OctoidUndercutToothSide(
        ALPHA, half_thickness=0.7, cutter_tip_h=1.25
    ).gen_tooth_curve(ring)
    gear_side = OctoidUndercutToothSide(
        ALPHA, half_thickness=PI / 2 - 0.7, cutter_tip_h=-1.25
    ).gen_tooth_curve(gear)
    assert [m.label for m in ring_side] == [LABEL_OCTOID_FLANK, LABEL_UNDERCUT]
    s = np.linspace(0, 1, 50)
    np.testing.assert_allclose(
        ring.bend.u2c(ring_side(s)),
        Placement(yaw=PI + PI / z)(gear.bend.u2c(gear_side(1 - s))),
        atol=1e-12,
    )
