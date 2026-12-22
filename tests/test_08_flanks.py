"""Tooth side generators of the engine (engine/flanks.py)."""

import warnings

import numpy as np
import pytest

import py_gearworks.curves as crv
from py_gearworks.defs import PI
from py_gearworks.engine import (
    Bend,
    GearDomain,
    GearSection,
    HLimits,
    InvoluteToothSide,
    ToothRange,
)
from py_gearworks.gearteeth import InvoluteTooth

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
