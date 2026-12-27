"""Engine domain and width law: construction checks, frozen value objects."""

import dataclasses

import numpy as np
import pytest

from py_gearworks.defs import PI
from py_gearworks.engine import (
    Bend,
    Closure,
    Fillet,
    Gain_WF,
    Gear,
    GearDomain,
    GearSection,
    HLimits,
    InvoluteToothSide,
    Offset_WF,
    OverlayLaw,
    Placement,
    ProfileMods,
    ToothRange,
    straight_extrusion,
)
from py_gearworks.engine.profile import ProfileSlot

LIMITS = HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0)
ONE_TOOTH = ToothRange(-0.5, 1)


def make_section(curvature=2 / 20, gamma=0.0, limits=LIMITS, mods=None):
    domain = GearDomain(ONE_TOOTH, Bend(curvature), gamma, limits)
    return GearSection(
        domain,
        InvoluteToothSide(20 * PI / 180, half_thickness=PI / 4),
        mods=mods or ProfileMods(),
    )


def test_hlimits_order():
    with pytest.raises(ValueError, match="h_o < h_d < h_a"):
        HLimits(h_a=1.0, h_d=-1.25, h_o=-1.25)
    with pytest.raises(ValueError, match="h_o < h_d < h_a"):
        HLimits(h_a=-1.5, h_d=-1.25, h_o=-3.0)


@pytest.mark.parametrize(
    "curvature, gamma, limits, name",
    [
        # plane, external: h_o at the center (z = 6, r = 3)
        (2 / 6, 0.0, HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0), "h_o"),
        # plane, inside ring: h_a at the center
        (-2 / 6, 0.0, HLimits(h_a=3.5, h_d=-1.0, h_o=-3.0), "h_a"),
        # sphere: h_o past the near pole, |R| gamma = 10.07 for z = 20, gamma = 0.2
        (2 / 20, 0.2, HLimits(h_a=1.0, h_d=-1.25, h_o=-10.2), "h_o"),
    ],
)
def test_limits_beyond_axis_raise(curvature, gamma, limits, name):
    with pytest.raises(ValueError, match=f"{name}=.*gear axis"):
        GearDomain(ONE_TOOTH, Bend(curvature), gamma, limits)


def test_axis_distance():
    plane = GearDomain(ONE_TOOTH, Bend(2 / 20), 0.0, LIMITS)
    assert plane.axis_distance(-3.0) == pytest.approx(10 * (1 + 0.1 * -3.0))
    ring = GearDomain(ONE_TOOTH, Bend(-2 / 20), 0.0, LIMITS)
    assert ring.axis_distance(1.0) == pytest.approx(9.0)
    sphere = GearDomain(ONE_TOOTH, Bend(2 / 20), 0.3, LIMITS)
    big_r = sphere.R
    # along the meridian: zero at the pole, h = -|R| gamma
    assert sphere.axis_distance(-big_r * 0.3) == pytest.approx(0.0, abs=1e-9)
    rack = GearDomain(ONE_TOOTH, Bend(0.0), 0.0, LIMITS)
    assert rack.axis_distance(-100.0) == np.inf


def test_overlapping_closure_raises_on_construction():
    with pytest.raises(ValueError, match="only 20.* fit"):
        GearDomain(ToothRange(-0.5, 18), Bend(2 / 20), 0.0, LIMITS, Closure(1, 1.5))
    domain = GearDomain(ToothRange(-0.5, 18), Bend(2 / 20), 0.0, LIMITS, Closure(1, 1))
    assert domain.is_complete()


def test_tooth_range_checks():
    with pytest.raises(NotImplementedError, match="whole or half"):
        ToothRange(-0.25, 1)
    with pytest.raises(ValueError, match="positive span"):
        ToothRange(0.5, 0)
    assert ToothRange(-0.5, 3).half_phases() == (-1, 5)


@pytest.mark.parametrize(
    "obj, name",
    [
        (Placement(), "yaw"),
        (LIMITS, "h_a"),
        (GearDomain(ONE_TOOTH, Bend(0.1), 0.0, LIMITS), "gamma"),
        (make_section(), "scale"),
    ],
)
def test_frozen(obj, name):
    with pytest.raises(dataclasses.FrozenInstanceError):
        setattr(obj, name, 1.0)


def test_law_paths_checked_against_base_section():
    section = make_section()
    with pytest.raises(ValueError, match="no field 'h_x'"):
        Gear(section, OverlayLaw({"domain.h_limits.h_x": Offset_WF(lambda w: w)}))
    with pytest.raises(ValueError, match="no field 'radius'"):
        # empty mod slot: None has no fields
        Gear(section, OverlayLaw({"mods.primary_root.radius": Offset_WF(lambda w: w)}))
    with pytest.raises(NotImplementedError, match="not a float parameter"):
        Gear(section, OverlayLaw({"domain.h_limits": Offset_WF(lambda w: w)}))
    with pytest.raises(ValueError, match="fixed for the whole gear"):
        OverlayLaw({"domain.bend.curvature": Offset_WF(lambda w: w)})

    mods = ProfileMods(primary_root=Fillet(0.2, target=ProfileSlot.PRIMARY_ROOT))
    Gear(
        make_section(mods=mods),
        OverlayLaw(
            {
                "mods.primary_root.radius": Offset_WF(lambda w: w),
                "domain.gamma": Offset_WF(lambda w: 0.1 * w),
                "primary_side.pressure_angle": Offset_WF(lambda w: 0.01 * w),
                "scale": Offset_WF(lambda w: w),
            }
        ),
    )


def test_straight_extrusion():
    gear = Gear(make_section(), straight_extrusion(2.5))
    assert gear.section_at(0.0).placement.z == 0.0
    assert gear.section_at(1.0).placement.z == pytest.approx(2.5)
    assert gear.section_at(0.4).placement.yaw == 0.0


def test_law_add_stacks_shared_paths():
    extrusion = straight_extrusion(2.0)
    anchor = OverlayLaw({"placement.z": Offset_WF(lambda w: -1.0)})
    twist = OverlayLaw({"placement.yaw": Offset_WF(lambda w: 0.3 * w)})
    law = extrusion + anchor + twist
    assert len(law.vary["placement.z"]) == 2
    section = law.section_at(make_section(), 0.5)
    assert section.placement.z == pytest.approx(0.0)
    assert section.placement.yaw == pytest.approx(0.15)
    # operands unchanged
    assert len(extrusion.vary) == 1
    assert len(extrusion.vary["placement.z"]) == 1
    Gear(make_section(), law)  # validates every path


def test_law_add_order_of_offset_and_gain():
    offset = OverlayLaw({"scale": Offset_WF(lambda w: 1.0)})
    gain = OverlayLaw({"scale": Gain_WF(lambda w: 3.0)})
    section = make_section()
    # scale 1: (1 + 1) * 3 vs 1 * 3 + 1
    assert (offset + gain).section_at(section, 0.5).scale == pytest.approx(6.0)
    assert (gain + offset).section_at(section, 0.5).scale == pytest.approx(4.0)


def test_law_stack_input_forms():
    func = Offset_WF(lambda w: w)
    single = OverlayLaw({"placement.z": func})
    stacked = OverlayLaw({"placement.z": (func, func)})
    assert single.vary["placement.z"] == (func,)
    assert stacked.section_at(make_section(), 0.5).placement.z == pytest.approx(1.0)
    with pytest.raises(TypeError, match="callable"):
        OverlayLaw({"placement.z": 1.0})


def test_law_stations():
    law = straight_extrusion(1.0)
    assert law.stations == (0.0, 1.0)
    # any sequence, sorted, exact repeats dropped
    assert OverlayLaw({}, stations=[1, 0.5, 0, 0.5]).stations == (0.0, 0.5, 1.0)
    # the ends are a convention, not enforced
    wide = OverlayLaw({}, stations=np.array([-0.1, 1.1]))
    assert wide.stations == (-0.1, 1.1)
    # `+` merges, close values are kept
    a, b = OverlayLaw({}, stations=(0.3,)), OverlayLaw({}, stations=(0.1 + 0.2,))
    assert (law + a + b).stations == (0.0, 0.3, 0.1 + 0.2, 1.0)
    assert law.stations == (0.0, 1.0)


def test_law_add_checks():
    law = straight_extrusion(1.0)
    with pytest.raises(TypeError):
        law + {"placement.yaw": Offset_WF(lambda w: w)}
    with pytest.raises(TypeError):
        law + 1.0
    with pytest.raises(ValueError, match=r"only placement\.yaw, \.z, and \.y"):
        law + OverlayLaw({"placement.x": Offset_WF(lambda w: w)})


def test_add_widthfunc_appends():
    law = straight_extrusion(2.0)
    law.add_widthfunc("placement.z", Offset_WF(lambda w: -1.0))
    assert len(law.vary["placement.z"]) == 2
    assert law.section_at(make_section(), 1.0).placement.z == pytest.approx(1.0)
    with pytest.raises(ValueError, match="fixed for the whole gear"):
        law.add_widthfunc("domain.bend.curvature", Offset_WF(lambda w: w))


@pytest.mark.parametrize(
    "curvature, gamma", [(-2 / 12, 0.0), (-2 / 20, 0.4), (2 / 20, 0.3)]
)
def test_inside_out(curvature, gamma):
    limits = HLimits(h_a=1.25, h_d=-1.0, h_o=-3.0)
    domain = GearDomain(ONE_TOOTH, Bend(curvature), gamma, limits, Closure(0, 0))
    complement = domain.inside_out()
    assert complement.bend.kappa == -curvature
    assert complement.gamma == -gamma
    assert complement.h_limits == HLimits(h_a=1.0, h_d=-1.25, h_o=-3.25)
    assert complement.range == domain.range
    assert complement.closure == domain.closure
    # flipping twice is the identity
    assert complement.inside_out() == domain
