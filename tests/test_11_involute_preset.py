"""InvoluteGear preset and the new spline / CAD output (presets/, output/).

Solids are compared with the old wrapper path where both can build the same gear,
and checked from principles where they can't (herringbone, Cavalieri).
"""

import warnings

import build123d as bd
import numpy as np
import pytest

import py_gearworks.wrapper as old
from py_gearworks.defs import PI
from py_gearworks.engine import Fillet, Gain_WF, Gear, OverlayLaw, Placement
from py_gearworks.engine.profile import ProfileSlot
from py_gearworks.fit_defs import FIT_TOLERANCE
from py_gearworks.output import cad
from py_gearworks.output.spline import WidthSampling, fit_gear
from py_gearworks.presets import CornerMode, InvoluteGear, InvoluteNominal
from py_gearworks.presets.involute import involute_width_sampling

CM = CornerMode


def symmetric_difference(a: bd.Part, b: bd.Part) -> float:
    """Volume of the symmetric difference, relative to b's volume."""
    return ((a - b).volume + (b - a).volume) / b.volume


# --- translation ------------------------------------------------------------------


def test_nominal_limits_and_thickness():
    nom = InvoluteNominal(20, profile_shift=0.3)
    limits = nom.h_limits
    assert limits.h_a == pytest.approx(1.3)
    assert limits.h_d == pytest.approx(-0.9)
    assert limits.h_o == pytest.approx(-2.0)
    assert nom.half_thickness == pytest.approx(PI / 4 + 0.3 * np.tan(20 * PI / 180))
    assert nom.kappa == pytest.approx(0.1)
    assert InvoluteNominal(20, inside_ring=True).kappa == pytest.approx(-0.1)


def test_nominal_twist():
    nom = InvoluteNominal(20, module=2, width=10, helix_angle=0.3)
    # twist over the width: b tan(beta) / r, in unit-module lengths
    assert nom.twist == pytest.approx(5 * np.tan(0.3) / 10)
    assert InvoluteNominal(20, helix_angle=-0.3).twist < 0


@pytest.mark.parametrize(
    "kwargs, error",
    [
        (dict(corner_mode=CM.UNDERCUT, root_size=0.2), ValueError),
        (dict(corner_mode=CM.SHARP, tip_size=0.1), ValueError),
        (dict(corner_mode=CM.UNDERCUT, inside_ring=True), NotImplementedError),
        (dict(helix_angle=PI / 2), ValueError),
        (dict(root_size=-0.1, corner_mode=CM.FILLET), ValueError),
    ],
)
def test_nominal_validation(kwargs, error):
    with pytest.raises(error):
        InvoluteNominal(20, **kwargs)


def test_non_integer_tooth_count_not_implemented():
    with pytest.raises(NotImplementedError):
        InvoluteNominal(13.5)


def test_corner_modes_set_mods_and_sides():
    sharp = InvoluteGear(20).section
    assert sharp.mods.primary_root is None
    fillet = InvoluteGear(20, corner_mode=CM.FILLET, root_size=0.3).section
    assert isinstance(fillet.mods.primary_root, Fillet)
    assert fillet.mods.primary_tip is None  # tip_size 0 leaves the corner sharp
    undercut = InvoluteGear(8, corner_mode=CM.UNDERCUT).section
    assert type(undercut.primary_side).__name__ == "InvoluteUndercutToothSide"
    assert undercut.primary_side.cutter_tip_h == pytest.approx(-1.2)


# --- width sampling ---------------------------------------------------------------


def test_sampling_spur_is_ruled():
    assert InvoluteGear(20).width_sampling() == WidthSampling((0.0, 1.0), (2,))
    herring = InvoluteGear(20, herringbone=True).width_sampling()
    assert herring == WidthSampling((0.0, 0.5, 1.0), (2, 2))


def test_sampling_grows_with_twist():
    n = [
        involute_width_sampling(
            InvoluteNominal(20, width=10, helix_angle=b)
        ).n_points_vert[0]
        for b in (0.05, 0.3, 0.6)
    ]
    assert n[0] > 2
    assert n == sorted(n)


def test_sampling_herringbone_apex_and_long_twist():
    herring = InvoluteGear(12, width=10, helix_angle=0.5, herringbone=True)
    assert 0.5 in herring.width_sampling().stations
    long = InvoluteGear(10, width=40, helix_angle=0.7)  # twist ~6.7 rad
    sampling = long.width_sampling()
    assert len(sampling.stations) > 2
    assert np.allclose(np.diff(sampling.stations), 1 / (len(sampling.stations) - 1))


def test_width_sampling_checks():
    with pytest.raises(ValueError):
        WidthSampling((0.0, 0.5), (2,))
    with pytest.raises(ValueError):
        WidthSampling((0.0, 1.0), (2, 2))


# --- spline data ------------------------------------------------------------------


def test_spline_data_structure():
    data = fit_gear(
        g := InvoluteGear(20, corner_mode=CM.FILLET, root_size=0.3), g.width_sampling()
    )
    tooth = data.loops[0]
    assert len(data.loops) == 1
    primaries = [label for label in tooth.labels if label.startswith("primary[0]@")]
    assert len(primaries) == 20
    assert "primary[0]@19" in primaries
    assert cad.is_prismatic(data)
    ring = InvoluteGear(40, inside_ring=True)
    assert len(fit_gear(ring, ring.width_sampling()).loops) == 2


def test_twisted_gears_are_not_prismatic():
    for gear in (
        InvoluteGear(20, width=5, helix_angle=0.3),
        InvoluteGear(20, width=5, helix_angle=0.3, herringbone=True),
    ):
        assert not cad.is_prismatic(fit_gear(gear, gear.width_sampling()))


def test_helical_fitted_once():
    """A helical gear's sections differ only by placement: one profile fit."""
    gear = InvoluteGear(20, width=10, helix_angle=0.4)
    data = fit_gear(gear, gear.width_sampling())
    profiles = data.loops[0].profiles[0]
    assert len(profiles) > 2
    # the slices are the bottom one rotated and shifted
    ref = profiles[0].points
    for chain, section in zip(profiles, data.sections[0], strict=True):
        moved = section.transform()(ref)
        np.testing.assert_allclose(chain.points, moved, atol=1e-12)


def test_topology_change_along_width_raises():
    base = InvoluteGear(20, corner_mode=CM.FILLET, root_size=0.3)
    law = OverlayLaw(
        {
            **base.width_law.vary,
            "mods.primary_root.radius": Gain_WF(lambda w: 1 - w),
        }
    )
    gear = Gear(section=base.section, width_law=law)
    with pytest.raises(NotImplementedError, match="topology"):
        fit_gear(gear, WidthSampling((0.0, 1.0), (3,)))


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(
            number_of_teeth=20,
            width=10,
            helix_angle=0.4,
            corner_mode=CM.FILLET,
            root_size=0.3,
        ),
        dict(number_of_teeth=9, width=8, helix_angle=-0.6, corner_mode=CM.UNDERCUT),
        dict(number_of_teeth=12, width=10, helix_angle=0.5, herringbone=True),
    ],
    ids=["helical_fillet", "helical_undercut", "herringbone"],
)
def test_side_surface_deviation(kwargs):
    """Exact profiles between the slices lie on the fitted side faces."""
    gear = InvoluteGear(**kwargs)
    data = fit_gear(gear, gear.width_sampling())
    faces = bd.Compound(cad.side_faces(data))
    worst = 0.0
    for row in data.levels:
        for w in (row[:-1] + row[1:]) / 2:
            section = gear.section_at(w)
            points = section.boundary()[0](np.linspace(0, 1, 97))
            dist = [faces.distance_to(bd.Vector(*p)) for p in points]
            worst = max(worst, max(dist))
    assert worst < FIT_TOLERANCE


# --- solids -----------------------------------------------------------------------

OLD_CASES = {
    "spur_sharp": (
        dict(number_of_teeth=20, width=5),
        dict(number_of_teeth=20, height=5, enable_undercut=False),
    ),
    "spur_fillet": (
        dict(
            number_of_teeth=20,
            width=5,
            corner_mode=CM.FILLET,
            tip_size=0.1,
            root_size=0.3,
        ),
        dict(
            number_of_teeth=20,
            height=5,
            enable_undercut=False,
            tip_fillet=0.1,
            root_fillet=0.3,
        ),
    ),
    "undercut_z8": (
        dict(number_of_teeth=8, width=5, corner_mode=CM.UNDERCUT),
        dict(number_of_teeth=8, height=5, enable_undercut=True),
    ),
    "undercut_z12_shift": (
        dict(number_of_teeth=12, width=5, corner_mode=CM.UNDERCUT, profile_shift=-0.2),
        dict(number_of_teeth=12, height=5, enable_undercut=True, profile_shift=-0.2),
    ),
    "helical_fillet_m2": (
        dict(
            number_of_teeth=20,
            module=2,
            width=10,
            helix_angle=0.4,
            corner_mode=CM.FILLET,
            root_size=0.3,
        ),
        dict(
            number_of_teeth=20,
            module=2,
            height=10,
            helix_angle=0.4,
            enable_undercut=False,
            root_fillet=0.3,
        ),
    ),
    "helical_undercut": (
        dict(number_of_teeth=9, width=8, helix_angle=-0.6, corner_mode=CM.UNDERCUT),
        dict(number_of_teeth=9, height=8, helix_angle=-0.6, enable_undercut=True),
    ),
    # the old ring is described by its complement gear: addendum and dedendum,
    # tip and root fillet swapped, profile shift negated, half a tooth turned
    "ring_helical_fillet": (
        dict(
            number_of_teeth=40,
            width=5,
            inside_ring=True,
            helix_angle=0.3,
            corner_mode=CM.FILLET,
            tip_size=0.2,
            root_size=0.1,
            placement=Placement(yaw=PI / 40),
        ),
        dict(
            number_of_teeth=40,
            height=5,
            inside_teeth=True,
            helix_angle=0.3,
            enable_undercut=False,
            tip_fillet=0.1,
            root_fillet=0.2,
            addendum_coefficient=1.2,
            dedendum_coefficient=1.0,
        ),
    ),
    "ring_shift": (
        dict(
            number_of_teeth=40,
            width=5,
            inside_ring=True,
            profile_shift=-0.2,
            addendum_coefficient=1.2,
            dedendum_coefficient=1.0,
            placement=Placement(yaw=PI / 40),
        ),
        dict(
            number_of_teeth=40,
            height=5,
            inside_teeth=True,
            enable_undercut=False,
            profile_shift=0.2,
        ),
    ),
}


@pytest.mark.parametrize("new, ref", OLD_CASES.values(), ids=OLD_CASES.keys())
def test_matches_old_wrapper(new, ref):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        part_old = old.InvoluteGear(**ref).build_part()
    part = InvoluteGear(**new).build_part()
    assert cad.is_valid(part)
    assert part.volume == pytest.approx(part_old.volume, rel=1e-8)
    assert symmetric_difference(part, part_old) < 1e-6


def test_twist_keeps_volume():
    """Cavalieri: twisting the sections doesn't change the volume."""
    common = dict(number_of_teeth=12, width=10, corner_mode=CM.UNDERCUT)
    spur = InvoluteGear(**common).build_part().volume
    helical = InvoluteGear(**common, helix_angle=0.5).build_part().volume
    herring = InvoluteGear(**common, helix_angle=0.5, herringbone=True).build_part()
    assert cad.is_valid(herring)
    assert helical == pytest.approx(spur, rel=1e-6)
    assert herring.volume == pytest.approx(spur, rel=1e-6)


def test_herringbone_is_symmetric():
    gear = InvoluteGear(12, width=10, helix_angle=0.5, herringbone=True)
    bottom = gear.section_at(0.0).placement
    top = gear.section_at(1.0).placement
    apex = gear.section_at(0.5).placement
    assert top.yaw == pytest.approx(bottom.yaw)
    assert apex.yaw == pytest.approx(gear.nominal.twist / 2)


def test_scale_and_placement():
    placement = Placement(x=5, y=-2, z=3, roll=0.3, pitch=-0.2, yaw=0.7)
    gear = InvoluteGear(15, module=1.5, width=4, helix_angle=0.2)
    part = gear.build_part()
    moved = InvoluteGear(15, module=1.5, width=4, helix_angle=0.2, placement=placement)
    part_moved = moved.build_part()
    assert part_moved.volume == pytest.approx(part.volume, rel=1e-9)
    center = np.array(tuple(part.center()))
    expected = placement.to_affine_transform()(center)
    np.testing.assert_allclose(tuple(part_moved.center()), expected, atol=1e-7)
    # the part is the gear frame scaled by the module
    bb = part.bounding_box()
    assert bb.max.Z == pytest.approx(4.0)
    assert bb.max.X == pytest.approx(1.5 * (7.5 + 1.0), rel=1e-6)


def test_profile_points_on_solid():
    """World profile of the engine Gear lies on the built part's boundary."""
    gear = InvoluteGear(
        14,
        module=2,
        width=6,
        helix_angle=0.3,
        corner_mode=CM.CHAMFER,
        tip_size=0.1,
        placement=Placement(x=1, yaw=0.2),
    )
    part = gear.build_part()
    shell = bd.Compound(part.faces())
    points = gear.profile_at(0.37).profile()(np.linspace(0, 1, 41))
    dist = max(shell.distance_to(bd.Vector(*p)) for p in points)
    assert dist < FIT_TOLERANCE * gear.scale


def test_root_fillet_slot_label():
    gear = InvoluteGear(20, corner_mode=CM.FILLET, root_size=0.3)
    data = fit_gear(gear, gear.width_sampling())
    root = f"{ProfileSlot.PRIMARY_ROOT.value}[0]@"
    assert any(label.startswith(root) for label in data.loops[0].labels)
