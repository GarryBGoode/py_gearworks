"""Profile mods of the engine (container, tip reduction, fillets, chamfers), heights."""

import numpy as np
import pytest

import py_gearworks.curves as crv
from py_gearworks.defs import LABEL_INVOLUTE_FLANK, PI
from py_gearworks.engine import (
    Bend,
    Chamfer,
    Fillet,
    GearDomain,
    GearSection,
    HLimits,
    InvoluteToothSide,
    LinearToothSide,
    OverlayLaw,
    Override_WF,
    ProfileMods,
    ProfileSlot,
    TipReduction,
    ToothRange,
)
from py_gearworks.engine.profile import curve_h_range, tip_crossing_h

ALPHA = np.deg2rad(20)
LIMITS = HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0)
ONE_TOOTH = ToothRange(-0.5, 1)

# name: (curvature, gamma); inside rings left out, their sides don't cross
DOMAINS = {
    "z20": (2 / 20, 0.0),
    "z8": (2 / 8, 0.0),
    "rack": (0.0, 0.0),
    "bevel_pos": (2 / 20, 0.4),
    "bevel_neg": (2 / 20, -0.4),
    "crown": (2 / 20, PI / 2),
}
# corner mods work on inside rings too
CORNER_DOMAINS = {
    **DOMAINS,
    "ring_z40": (-2 / 40, 0.0),
    "ring_bevel": (-2 / 40, 0.3),
}
TIP, ROOT = ProfileSlot.PRIMARY_TIP, ProfileSlot.PRIMARY_ROOT


def make_section(curvature, gamma, limits=LIMITS, mods=None, teeth=ONE_TOOTH):
    domain = GearDomain(teeth, Bend(curvature), gamma, limits)
    mods = ProfileMods() if mods is None else mods
    return GearSection(domain, InvoluteToothSide(ALPHA), mods=mods)


def tip_h(section):
    """Reached tip height of the modified profile."""
    profile = section.profile_unit()
    return section.domain.xyz_to_hpv_unit(profile.primary(1))[0]


def crossing_h(section):
    """h where the untrimmed sides cross."""
    ctx = section.mod_context()
    h = tip_crossing_h(ctx.domain, ctx.primary, ctx.secondary, LIMITS.h_d, 5.0)
    assert h is not None
    return h


@pytest.fixture(params=DOMAINS.values(), ids=DOMAINS.keys())
def domain_args(request):
    return request.param


def test_no_mods_profile_equals_trim(domain_args):
    section = make_section(*domain_args)
    s = np.linspace(0, 1, 7)
    trimmed, modded = section.trim(), section.profile_unit()
    for a, b in zip(trimmed.curves(), modded.curves(), strict=True):
        assert a.active == b.active
        np.testing.assert_allclose(a(s), b(s), atol=1e-12)
    for slot in (
        ProfileSlot.PRIMARY_TIP,
        ProfileSlot.SECONDARY_TIP,
        ProfileSlot.SECONDARY_ROOT,
        ProfileSlot.PRIMARY_ROOT,
    ):
        assert not modded[slot].active


def test_profile_chain_is_continuous(domain_args):
    profile = make_section(*domain_args).profile_unit()
    curves = profile.curves()
    for a, b in zip(curves[:-1], curves[1:], strict=True):
        np.testing.assert_allclose(a(1), b(0), atol=1e-9)


@pytest.mark.parametrize("teeth", [ToothRange(-0.5, 3), ToothRange(0, 3)])
def test_toothed_loop_closed_with_corners(teeth):
    section = make_section(2 / 20, 0.0, teeth=teeth)
    loop = section.boundary()[0]
    np.testing.assert_allclose(loop(0), loop(1), atol=1e-9)
    curves = loop.curves
    for a, b in zip(curves[:-1], curves[1:], strict=True):
        np.testing.assert_allclose(a(1), b(0), atol=1e-9)


def test_tip_reduction_on_pointed_tooth(domain_args):
    """A pointed tooth gets its tip at h_cross - tip_reduction, with a land."""
    plain = make_section(*domain_args)
    h_cross = crossing_h(plain)
    limits = HLimits(h_a=h_cross + 0.05, h_d=LIMITS.h_d, h_o=LIMITS.h_o)
    pointed = make_section(*domain_args, limits=limits)
    assert not pointed.profile_unit().addendum.active
    assert tip_h(pointed) == pytest.approx(h_cross, abs=1e-7)

    reduced = make_section(
        *domain_args, limits=limits, mods=ProfileMods(addendum=TipReduction(0.1))
    )
    assert reduced.profile_unit().addendum.active
    assert tip_h(reduced) == pytest.approx(h_cross - 0.1, abs=1e-7)


def test_tip_reduction_leaves_wide_tip_alone(domain_args):
    mods = ProfileMods(addendum=TipReduction(0.1))
    assert tip_h(make_section(*domain_args, mods=mods)) == pytest.approx(LIMITS.h_a)


def test_tip_reduction_nearly_pointed():
    """Sides crossing less than tip_reduction above h_a lower the tip below h_a."""
    plain = make_section(2 / 8, 0.0)
    h_cross = crossing_h(plain)
    assert h_cross > LIMITS.h_a  # not pointed
    tr = h_cross - LIMITS.h_a + 0.2
    section = make_section(2 / 8, 0.0, mods=ProfileMods(addendum=TipReduction(tr)))
    assert tip_h(section) == pytest.approx(LIMITS.h_a - 0.2, abs=1e-7)


def test_tip_reduction_below_dedendum_raises():
    with pytest.raises(ValueError, match="below the dedendum"):
        make_section(
            2 / 8, 0.0, mods=ProfileMods(addendum=TipReduction(5.0))
        ).profile_unit()


def test_tip_reduction_varies_along_width():
    base = make_section(2 / 8, 0.0)
    h_cross = crossing_h(base)
    base = make_section(2 / 8, 0.0, mods=ProfileMods(addendum=TipReduction(0.0)))
    law = OverlayLaw(
        {"mods.addendum.tip_reduction": Override_WF(lambda w: w * (h_cross + 0.5))}
    )
    assert tip_h(law.section_at(base, 0.0)) == pytest.approx(LIMITS.h_a)
    assert tip_h(law.section_at(base, 1.0)) == pytest.approx(-0.5, abs=1e-7)


def test_mods_validation():
    with pytest.raises(ValueError, match="acts on the addendum"):
        TipReduction(0.1, target=ProfileSlot.DEDENDUM)
    with pytest.raises(ValueError, match="negative"):
        TipReduction(-0.1)
    with pytest.raises(ValueError, match="sits in slot"):
        ProfileMods(dedendum=TipReduction(0.1))
    with pytest.raises(NotImplementedError):
        ProfileMods(primary=TipReduction(0.1))


def test_symmetric_sets_targets():
    mods = ProfileMods.symmetric(addendum=TipReduction(0.1))
    assert mods.addendum == TipReduction(0.1)
    assert mods.primary_tip is None and mods.primary_root is None


@pytest.fixture(params=CORNER_DOMAINS.values(), ids=CORNER_DOMAINS.keys())
def corner_domain_args(request):
    return request.param


def joints(profile):
    """Pairs of consecutive active curves of a profile, closing joint included."""
    curves = [c for c in profile.curves() if c.active]
    return list(zip(curves, [*curves[1:], None], strict=True))


def test_fillets_tangent_on_surface(corner_domain_args):
    mods = ProfileMods.symmetric(tip=Fillet(0.1, TIP), root=Fillet(0.3, ROOT))
    section = make_section(*corner_domain_args, mods=mods)
    domain = section.domain
    profile = section.profile_unit()
    for slot in (TIP, ROOT, ProfileSlot.SECONDARY_TIP, ProfileSlot.SECONDARY_ROOT):
        arc = profile[slot]
        assert arc.active
        assert arc.r == pytest.approx(
            0.3 if slot in (ROOT, ProfileSlot.SECONDARY_ROOT) else 0.1
        )
    for a, b in joints(profile)[:-1]:
        np.testing.assert_allclose(a(1), b(0), atol=1e-9)
        np.testing.assert_allclose(a.tangent(1.0, -1), b.tangent(0.0, 1), atol=1e-6)
    # the next tooth's primary side continues the primary_root fillet
    next_primary = profile.primary.transformed(domain.bend.motion(1))
    np.testing.assert_allclose(profile.primary_root(1), next_primary(0), atol=1e-9)
    np.testing.assert_allclose(
        profile.primary_root.tangent(1.0, -1), next_primary.tangent(0.0, 1), atol=1e-6
    )
    s = np.linspace(0, 1, 9)
    for curve in profile.curves():
        if curve.active:
            assert np.abs(domain.xyz_to_hpv_unit(curve(s))[:, 2]).max() < 1e-9


def test_chamfers_cut_length_on_surface(corner_domain_args):
    mods = ProfileMods.symmetric(tip=Chamfer(0.1, TIP), root=Chamfer(0.2, ROOT))
    section = make_section(*corner_domain_args, mods=mods)
    domain = section.domain
    plain, profile = section.trim(), section.profile_unit()
    lengths = {
        ProfileSlot.ADDENDUM: 0.2,
        ProfileSlot.DEDENDUM: 0.4,
        ProfileSlot.PRIMARY: 0.3,
        ProfileSlot.SECONDARY: 0.3,
    }
    for slot, eaten in lengths.items():
        assert plain[slot].length - profile[slot].length == pytest.approx(eaten)
    for a, b in joints(profile)[:-1]:
        np.testing.assert_allclose(a(1), b(0), atol=1e-9)
    s = np.linspace(0, 1, 9)
    for slot in (TIP, ROOT):
        assert np.abs(domain.xyz_to_hpv_unit(profile[slot](s))[:, 2]).max() < 1e-9


def test_loop_closed_with_corner_mods():
    mods = ProfileMods.symmetric(tip=Fillet(0.1, TIP), root=Chamfer(0.2, ROOT))
    for teeth in (ToothRange(-0.5, 3), ToothRange(0, 3), ToothRange(-0.5, 20)):
        loop = make_section(2 / 20, 0.0, mods=mods, teeth=teeth).boundary()[0]
        np.testing.assert_allclose(loop(0), loop(1), atol=1e-9)
        for a, b in zip(loop.curves[:-1], loop.curves[1:], strict=True):
            np.testing.assert_allclose(a(1), b(0), atol=1e-9)


def test_root_fillet_eats_base_circle_connector():
    """Below the base circle the side is a constant-p line; a fillet may eat it all."""
    plain = make_section(2 / 40, 0.0).trim().primary
    assert plain.num_curves == 2
    mods = ProfileMods(primary_root=Fillet(0.3, ROOT))
    profile = make_section(2 / 40, 0.0, mods=mods).profile_unit()
    assert profile.primary.num_curves == 1
    assert profile.primary.length < plain.length - plain.curves[0].length


@pytest.mark.parametrize("z", [20, 12])
def test_fillets_match_old_core(z):
    """Same fillets as the old SpurGear without undercut (dedendum 1.2)."""
    from py_gearworks.wrapper import SpurGear

    old = SpurGear(
        number_of_teeth=z, enable_undercut=False, root_fillet=0.3, tip_fillet=0.1
    )
    old_tooth = old.gearcore.curve_gen_at_z(0).tooth_curve.get_segments()
    old_root, old_tip = old_tooth[0], old_tooth[-1]

    limits = HLimits(h_a=1.0, h_d=-1.2, h_o=-3.0)
    mods = ProfileMods.symmetric(tip=Fillet(0.1, TIP), root=Fillet(0.3, ROOT))
    section = make_section(2 / z, 0.0, limits=limits, mods=mods)
    profile = section.profile()  # center frame, unit module
    new_root = profile.primary_root.transformed(section.domain.bend.motion_center(-1))
    for old_arc, new_arc in ((old_root, new_root), (old_tip, profile.primary_tip)):
        np.testing.assert_allclose(old_arc(0), new_arc(0), atol=1e-7)
        np.testing.assert_allclose(old_arc(1), new_arc(1), atol=1e-7)


def test_half_rule():
    with pytest.raises(NotImplementedError, match="Up to half"):
        make_section(
            2 / 20, 0.0, mods=ProfileMods(primary_tip=Fillet(0.6, TIP))
        ).profile_unit()
    with pytest.raises(NotImplementedError, match="Up to half"):
        make_section(
            2 / 20, 0.0, mods=ProfileMods(primary_tip=Chamfer(0.4, TIP))
        ).profile_unit()


def test_corner_mod_on_sharp_tip_raises():
    limits = HLimits(h_a=3.0, h_d=-1.25, h_o=-3.0)
    with pytest.raises(NotImplementedError, match="sharp tip"):
        make_section(
            2 / 20, 0.0, limits=limits, mods=ProfileMods(primary_tip=Fillet(0.1, TIP))
        ).profile_unit()


def test_tip_reduction_then_fillet():
    """Fillets go onto the land that tip reduction made."""
    limits = HLimits(h_a=3.0, h_d=-1.25, h_o=-3.0)
    mods = ProfileMods.symmetric(tip=Fillet(0.05, TIP), addendum=TipReduction(0.2))
    profile = make_section(2 / 20, 0.0, limits=limits, mods=mods).profile_unit()
    assert profile.addendum.active and profile.primary_tip.active


def test_fillet_radius_varies_along_width():
    base = make_section(2 / 20, 0.0, mods=ProfileMods(primary_root=Fillet(0.1, ROOT)))
    law = OverlayLaw({"mods.primary_root.radius": Override_WF(lambda w: 0.1 + 0.3 * w)})
    for w in (0.0, 1.0):
        arc = law.section_at(base, w).profile_unit().primary_root
        assert arc.r == pytest.approx(0.1 + 0.3 * w)


def test_corner_mod_validation():
    with pytest.raises(ValueError, match="corner"):
        Fillet(0.1, ProfileSlot.ADDENDUM)
    with pytest.raises(ValueError, match="negative"):
        Chamfer(-0.1, TIP)
    profile = make_section(
        2 / 20, 0.0, mods=ProfileMods(primary_tip=Fillet(0.0, TIP))
    ).profile_unit()
    assert not profile.primary_tip.active


# --- heights ---------------------------------------------------------------------


def test_heights_standard_tooth(corner_domain_args):
    heights = make_section(*corner_domain_args).heights()
    assert heights.h_tip == pytest.approx(LIMITS.h_a)
    assert heights.h_root == pytest.approx(LIMITS.h_d)
    for side in (ProfileSlot.PRIMARY, ProfileSlot.SECONDARY):
        assert heights.h_range(side) == pytest.approx((LIMITS.h_d, LIMITS.h_a))
    assert heights.h_range(TIP) is None  # unmodified corner


def test_heights_involute_range():
    """The involute starts at the base circle, and fillets eat into its top."""
    h_base = 10 * np.cos(ALPHA) - 10  # z = 20
    plain = make_section(2 / 20, 0.0).heights()
    involute = plain.label_range(ProfileSlot.PRIMARY, LABEL_INVOLUTE_FLANK)
    assert involute == pytest.approx((h_base, LIMITS.h_a))

    mods = ProfileMods.symmetric(tip=Fillet(0.1, TIP), root=Fillet(0.3, ROOT))
    filleted = make_section(2 / 20, 0.0, mods=mods).heights()
    for side in (ProfileSlot.PRIMARY, ProfileSlot.SECONDARY):
        low, high = filleted.label_range(side, LABEL_INVOLUTE_FLANK)
        assert low == pytest.approx(h_base)
        assert high < LIMITS.h_a - 0.01
    # the lands are still there: tip and root don't move
    assert filleted.h_tip == pytest.approx(LIMITS.h_a)
    assert filleted.h_root == pytest.approx(LIMITS.h_d)


def test_heights_asymmetric_mods():
    mods = ProfileMods(primary_tip=Fillet(0.15, TIP))
    heights = make_section(0.0, 0.0, mods=mods).heights()
    assert heights.h_range(ProfileSlot.PRIMARY)[1] < LIMITS.h_a - 0.01
    assert heights.h_range(ProfileSlot.SECONDARY)[1] == pytest.approx(LIMITS.h_a)


def test_heights_pointed_and_reduced_tip():
    limits = HLimits(h_a=1.6, h_d=-1.25, h_o=-3.0)
    h_cross = crossing_h(make_section(2 / 8, 0.0))
    pointed = make_section(2 / 8, 0.0, limits=limits).heights()
    assert pointed.h_tip == pytest.approx(h_cross, abs=1e-7)
    reduced = make_section(
        2 / 8, 0.0, limits=limits, mods=ProfileMods(addendum=TipReduction(0.1))
    ).heights()
    assert reduced.h_tip == pytest.approx(h_cross - 0.1, abs=1e-7)


def test_heights_sharp_root():
    limits = HLimits(h_a=1.0, h_d=-5.0, h_o=-6.0)
    domain = GearDomain(ONE_TOOTH, Bend(2 / 20), 0.0, limits)
    section = GearSection(domain, LinearToothSide())
    assert not section.profile_unit().dedendum.active
    assert section.heights().h_root > limits.h_d + 0.1


def test_curve_h_range_finds_interior_extreme():
    """A chord of the dedendum circle dips below the dedendum between its ends."""
    domain = GearDomain(ONE_TOOTH, Bend(2 / 20), 0.0, LIMITS)
    ends = [domain.hpv_to_xyz_unit(np.array([LIMITS.h_d, p, 0.0])) for p in (-1.0, 1.0)]
    low, high = curve_h_range(domain, crv.LineCurve(*ends))
    r_d = 10 + LIMITS.h_d
    assert low == pytest.approx(r_d * np.cos(0.1) - 10, abs=1e-10)
    assert high == pytest.approx(LIMITS.h_d)
