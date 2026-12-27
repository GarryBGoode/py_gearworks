"""Spline / CAD output of cylindrical gears (output/).

External gears come from the presets. Inside rings and sectors have no preset, they
are built on the engine directly (`plane_gear`). Solids are compared with the old
wrapper where both can build the same gear, and checked from principles where not.
"""

import warnings

import build123d as bd
import numpy as np
import pytest

import py_gearworks.wrapper as old
from py_gearworks.defs import PI
from py_gearworks.engine import (
    Bend,
    Chamfer,
    Closure,
    Fillet,
    Gain_WF,
    Gear,
    GearDomain,
    GearSection,
    HLimits,
    InvoluteToothSide,
    InvoluteUndercutToothSide,
    OverlayLaw,
    Placement,
    ProfileMods,
    ProfileSlot,
    ToothRange,
)
from py_gearworks.fit_defs import FIT_TOLERANCE
from py_gearworks.output import cad
from py_gearworks.output.spline import WidthSampling, fit_gear, placement_sampling
from py_gearworks.paramaps import PitchSurface, helical_paramap
from py_gearworks.presets import HelicalGear, SpurGear, SpurRack

ALPHA = 20 * PI / 180


def symmetric_difference(a: bd.Part, b: bd.Part) -> float:
    """Volume of the symmetric difference, relative to b's volume."""
    return ((a - b).volume + (b - a).volume) / b.volume


def plane_gear(
    kappa,
    n_teeth,
    width=2.0,
    beta=0.0,
    h_a=1.0,
    h_d=-1.2,
    h_o=-2.2,
    shift=0.0,
    tip=0.0,
    root=0.0,
    corner=Fillet,
    undercut=False,
    end_length=None,
    **kwargs,
) -> Gear:
    """Cylindrical gear, inside ring (kappa < 0) or sector, transverse parameters."""
    half_thickness = PI / 4 + shift * np.tan(ALPHA)
    if undercut:
        side = InvoluteUndercutToothSide(
            pressure_angle=ALPHA, half_thickness=half_thickness, cutter_tip_h=h_d
        )
    else:
        side = InvoluteToothSide(pressure_angle=ALPHA, half_thickness=half_thickness)
    section = GearSection(
        domain=GearDomain(
            range=ToothRange(-0.5, n_teeth),
            bend=Bend(kappa),
            gamma=0.0,
            h_limits=HLimits(h_a + shift, h_d + shift, h_o),
            closure=None if end_length is None else Closure(end_length, end_length),
        ),
        primary_side=side,
        mods=ProfileMods.symmetric(
            tip=corner(tip, ProfileSlot.PRIMARY_TIP) if tip else None,
            root=corner(root, ProfileSlot.PRIMARY_ROOT) if root else None,
        ),
    )
    pitch = PitchSurface.cylinder(kappa, width)
    law = pitch.gen_paramap() + helical_paramap(beta, pitch)
    return Gear(section=section, width_law=law, **kwargs)


def build(gear: Gear) -> bd.Part:
    return cad.build_part(gear, placement_sampling(gear))


# --- width sampling ---------------------------------------------------------------


def test_sampling_grows_with_twist():
    n = [
        HelicalGear(20, width=10, helix_angle=b).width_sampling().n_points_vert[0]
        for b in (0.05, 0.3, 0.6)
    ]
    assert n[0] > 2
    assert n == sorted(n)


def test_sampling_splits_long_twist():
    long = HelicalGear(10, width=40, helix_angle=0.7)  # twist ~5 rad
    stations = long.width_sampling().stations
    assert len(stations) > 2
    np.testing.assert_allclose(np.diff(stations), 1 / (len(stations) - 1))


# --- spline data ------------------------------------------------------------------


def test_spline_data_structure():
    gear = SpurGear(20, root_fillet=0.3)
    data = fit_gear(gear, gear.width_sampling())
    tooth = data.loops[0]
    assert len(data.loops) == 1
    primaries = [label for label in tooth.labels if label.startswith("primary[0]@")]
    assert len(primaries) == 20
    assert "primary[0]@19" in primaries
    root = f"{ProfileSlot.PRIMARY_ROOT.value}[0]@"
    assert any(label.startswith(root) for label in tooth.labels)
    assert cad.is_prismatic(data)
    assert len(fit_gear(plane_gear(-0.05, 40), WidthSampling()).loops) == 2


@pytest.mark.parametrize("herringbone", [False, True])
def test_twisted_gears_are_not_prismatic(herringbone):
    gear = HelicalGear(20, width=5, helix_angle=0.3, herringbone=herringbone)
    assert not cad.is_prismatic(fit_gear(gear, gear.width_sampling()))


def test_helical_fitted_once():
    """A helical gear's sections differ only by placement: one profile fit."""
    gear = HelicalGear(20, width=10, helix_angle=0.4)
    data = fit_gear(gear, gear.width_sampling())
    profiles = data.loops[0].profiles[0]
    assert len(profiles) > 2
    # the slices are the bottom one rotated and shifted
    ref = profiles[0].points
    for chain, section in zip(profiles, data.sections[0], strict=True):
        moved = section.transform()(ref)
        np.testing.assert_allclose(chain.points, moved, atol=1e-12)


def test_topology_change_along_width_raises():
    gear = SpurGear(20, root_fillet=0.3)
    gear.width_law += OverlayLaw({"mods.primary_root.radius": Gain_WF(lambda w: 1 - w)})
    with pytest.raises(NotImplementedError, match="topology"):
        fit_gear(gear, WidthSampling((0.0, 1.0), (3,)))


@pytest.mark.parametrize(
    "gear",
    [
        HelicalGear(20, width=10, helix_angle=0.4, root_fillet=0.3),
        HelicalGear(9, width=8, helix_angle=-0.6),
        HelicalGear(12, width=10, helix_angle=0.5, herringbone=True, root_fillet=0),
    ],
    ids=["helical_fillet", "helical_undercut", "herringbone"],
)
def test_side_surface_deviation(gear):
    """Exact profiles between the slices lie on the fitted side faces."""
    data = fit_gear(gear, gear.width_sampling())
    faces = bd.Compound(cad.side_faces(data))
    worst = 0.0
    for row in data.levels:
        for w in (row[:-1] + row[1:]) / 2:
            points = gear.section_at(w).boundary()[0](np.linspace(0, 1, 97))
            dist = [faces.distance_to(bd.Vector(*p)) for p in points]
            worst = max(worst, max(dist))
    assert worst < FIT_TOLERANCE


# --- solids -----------------------------------------------------------------------

OLD_CASES = {
    "undercut_z8": (
        SpurGear(8, width=5),
        lambda: old.SpurGear(8, height=5, enable_undercut=True),
    ),
    "helical_undercut": (
        HelicalGear(9, width=8, helix_angle=-0.6),
        lambda: old.HelicalGear(9, height=8, helix_angle=-0.6, enable_undercut=True),
    ),
    # the old ring is described by its complement gear: addendum and dedendum,
    # tip and root fillet swapped, profile shift negated, half a tooth turned. The sign
    # of helical_paramap is by the pitch line, so it is the opposite one on a ring.
    "ring_helical_fillet": (
        plane_gear(
            -2 / 40, 40, 5, beta=-0.3, tip=0.2, root=0.1, h_o=-2.0,
            placement=Placement(yaw=PI / 40),
        ),
        lambda: old.InvoluteGear(
            40, height=5, inside_teeth=True, helix_angle=0.3, enable_undercut=False,
            tip_fillet=0.1, root_fillet=0.2,
            addendum_coefficient=1.2, dedendum_coefficient=1.0,
        ),
    ),
    "ring_shift": (
        plane_gear(
            -2 / 40, 40, 5, shift=-0.2, h_a=1.2, h_d=-1.0, h_o=-2.0,
            placement=Placement(yaw=PI / 40),
        ),
        lambda: old.InvoluteGear(
            40, height=5, inside_teeth=True, enable_undercut=False, profile_shift=0.2
        ),
    ),
}  # fmt: skip


@pytest.mark.parametrize("gear, ref", OLD_CASES.values(), ids=OLD_CASES.keys())
def test_matches_old_wrapper(gear, ref):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        part_old = ref().build_part()
    part = build(gear)
    assert cad.is_valid(part)
    assert part.volume == pytest.approx(part_old.volume, rel=1e-7)
    assert symmetric_difference(part, part_old) < 1e-6


def test_twist_keeps_volume():
    """Cavalieri: twisting the sections doesn't change the volume."""
    gear = HelicalGear(12, width=10, helix_angle=0.5)
    herring = HelicalGear(12, width=10, helix_angle=0.5, herringbone=True).build_part()
    # the same transverse section, extruded
    straight = Gear(gear.section, gear.pitch_surface.gen_paramap(), gear.scale)
    volume = build(straight).volume
    assert cad.is_valid(herring)
    assert gear.build_part().volume == pytest.approx(volume, rel=1e-6)
    assert herring.volume == pytest.approx(volume, rel=1e-6)


def test_herringbone_is_symmetric():
    gear = HelicalGear(12, width=10, helix_angle=0.5, herringbone=True)
    bottom, apex, top = (gear.section_at(w).placement.yaw for w in (0, 0.5, 1))
    assert top == pytest.approx(bottom)
    # half the width times tan(beta), over the pitch radius
    assert apex == pytest.approx(5 * np.tan(0.5) / (6 * gear.scale))


def test_scale_and_placement():
    placement = Placement(x=5, y=-2, z=3, roll=0.3, pitch=-0.2, yaw=0.7)
    args = dict(module=1.5, width=4, helix_angle=0.2)
    gear = HelicalGear(15, **args)
    part = gear.build_part()
    part_moved = HelicalGear(15, **args, placement=placement).build_part()
    assert part_moved.volume == pytest.approx(part.volume, rel=1e-9)
    center = np.array(tuple(part.center()))
    expected = placement.to_affine_transform()(center)
    np.testing.assert_allclose(tuple(part_moved.center()), expected, atol=1e-7)
    # the part is the gear frame scaled by the module
    bb = part.bounding_box()
    assert bb.max.Z == pytest.approx(4.0)
    assert bb.max.X == pytest.approx(gear.scale * 7.5 + 1.5, rel=1e-6)


def test_profile_points_on_solid():
    """World profile of the engine Gear lies on the built part's boundary."""
    gear = HelicalGear(
        14, 2, 6, helix_angle=0.3, tip_chamfer=0.1, placement=Placement(x=1, yaw=0.2)
    )
    shell = bd.Compound(gear.build_part().faces())
    points = gear.profile_at(0.37).profile()(np.linspace(0, 1, 41))
    dist = max(shell.distance_to(bd.Vector(*p)) for p in points)
    assert dist < FIT_TOLERANCE * gear.scale


# --- sectors ----------------------------------------------------------------------


def test_too_many_teeth_for_curvature():
    """A z=10 circle holds 10 pitches: teeth and ends beyond that are rejected."""
    plane_gear(0.2, 10)
    with pytest.raises(ValueError):
        plane_gear(0.2, 11)
    with pytest.raises(ValueError):
        plane_gear(0.2, 8, end_length=1.5)


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(kappa=0.1, n_teeth=5, end_length=0),
        dict(kappa=-0.05, n_teeth=5, end_length=0.7),
        dict(kappa=0.2, n_teeth=4, end_length=0.5, undercut=True),
        dict(kappa=0, n_teeth=6, end_length=1, corner=Chamfer, tip=0.1, root=0.1),
        dict(kappa=0.3, n_teeth=1, end_length=0, root=0.2),
    ],
    ids=["sector", "ring_sector", "undercut_sector", "chamfer_ends", "single_tooth"],
)
def test_outline_on_solid(kwargs):
    """The engine outline lies on the solid, and the solid has its area."""
    gear = plane_gear(**kwargs, scale=1.5, placement=Placement(y=3, yaw=0.4))
    part = build(gear)
    assert part.is_valid
    shell = bd.Compound(part.faces())
    loop = gear.boundary_at(0.5)[0]
    points = loop(np.linspace(0, 1, 301))
    dist = max(shell.distance_to(bd.Vector(*p)) for p in points)
    assert dist < FIT_TOLERANCE * gear.scale
    # area of the outline (shoelace on dense samples) times width
    xy = loop(np.linspace(0, 1, 20001))[:, :2]
    area = 0.5 * abs(np.dot(xy[:-1, 0], xy[1:, 1]) - np.dot(xy[1:, 0], xy[:-1, 1]))
    assert part.volume == pytest.approx(area * 2 * 1.5, rel=1e-4)


# --- boundary wires ---------------------------------------------------------------


@pytest.mark.parametrize(
    ("gear", "native"),
    [
        (SpurRack(3, end_length=1, root_fillet=0.3), True),
        (
            HelicalGear(
                12, 2, 4, helix_angle=0.3, root_fillet=0.3,
                placement=Placement(x=3, pitch=0.4, yaw=0.2),
            ),
            False,
        ),
        (plane_gear(-0.05, 40), False),
    ],
    ids=["rack", "helical_placed", "ring"],
)  # fmt: skip
def test_boundary_wires(gear, native):
    """Lines and arcs come out as native edges, the wires follow the outline."""
    for w in (0.0, 0.6):
        wires = cad.boundary_wires(gear, w)
        loops = gear.boundary_at(w)
        assert len(wires) == len(loops)
        for wire, loop in zip(wires, loops, strict=True):
            assert wire.is_closed
            dist = max(
                wire.distance_to(bd.Vector(*p)) for p in loop(np.linspace(0, 1, 301))
            )
            assert dist < FIT_TOLERANCE * gear.scale
        types = {edge.geom_type for wire in wires for edge in wire.edges()}
        assert bd.GeomType.CIRCLE in types
        assert (bd.GeomType.BEZIER not in types) == native


def test_ring_rim_is_one_circle():
    rim = cad.boundary_wires(plane_gear(-0.05, 40, h_o=-2.0), 0.0)[1].edges()
    assert len(rim) == 1
    assert rim[0].geom_type == bd.GeomType.CIRCLE
    assert rim[0].radius == pytest.approx(22)
