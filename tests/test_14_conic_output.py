"""Solids of conic engine gears: spherical end faces, spiral width sampling.

The reference volume is independent of the CAD side. The solid is what the rays from
the apex sweep between two concentric spheres, so its volume follows from the solid
angle of the section outline.
"""

import warnings

import build123d as bd
import numpy as np
import pytest

import py_gearworks.functions as fn
import py_gearworks.wrapper as old
from py_gearworks.defs import PI
from py_gearworks.engine import Fillet, Gear, Offset_WF, OverlayLaw, Placement
from py_gearworks.engine.domain import Bend, GearDomain, HLimits, ToothRange
from py_gearworks.engine.flanks.involute import (
    OctoidToothSide,
    OctoidUndercutToothSide,
)
from py_gearworks.engine.profile import ProfileMods, ProfileSlot
from py_gearworks.engine.profile_mods import TipReduction
from py_gearworks.engine.section import GearSection
from py_gearworks.fit_defs import FIT_TOLERANCE
from py_gearworks.output import cad
from py_gearworks.output.spline import (
    WidthSampling,
    fit_gear,
    placement_sampling,
)
from py_gearworks.paramaps import (
    PitchSurface,
    constant_height_paramap,
    crowning_paramap,
    end_chamfer_paramap,
    helical_paramap,
    profile_shift_paramap,
    spiral_bevel_paramap,
)

ALPHA = np.radians(20)


def conic_gear(
    z,
    gamma_deg,
    width=4.0,
    beta=0.0,
    n_teeth=None,
    inside=False,
    side=None,
    shift=0.0,
    mods=None,
    h_o=-2.2,
    **kwargs,
) -> Gear:
    kappa = (-2 if inside else 2) / z
    pitch = PitchSurface.cone(kappa, np.radians(gamma_deg), width)
    law = pitch.gen_paramap()
    if beta:
        law = law + helical_paramap(beta, pitch)
    if shift:
        law = law + profile_shift_paramap(shift, ALPHA)
    if mods is None:
        mods = ProfileMods.symmetric(
            tip=Fillet(radius=0.1, target=ProfileSlot.PRIMARY_TIP)
        )
    domain = GearDomain(
        range=ToothRange(-0.5, z if n_teeth is None else n_teeth),
        bend=Bend(kappa),
        gamma=np.radians(gamma_deg),
        h_limits=HLimits(1, -1.2, h_o),
    )
    side = OctoidToothSide(pressure_angle=ALPHA) if side is None else side
    section = GearSection(domain=domain, primary_side=side, mods=mods)
    return Gear(section=section, width_law=law, **kwargs)


CASES = {
    "straight_45": dict(z=20, gamma_deg=45),
    "wide_75": dict(z=30, gamma_deg=75),
    "crown": dict(z=30, gamma_deg=90),
    "pointing_down": dict(z=20, gamma_deg=-45),
    "spiral": dict(z=20, gamma_deg=45, beta=0.5),
    "sector": dict(z=20, gamma_deg=45, n_teeth=5),
    "wide_sector": dict(z=20, gamma_deg=45, n_teeth=17),
    "inside_ring": dict(z=40, gamma_deg=-45, inside=True),
    "undercut_shift": dict(
        z=7,
        gamma_deg=15,
        width=12.5,
        side=OctoidUndercutToothSide(pressure_angle=ALPHA, cutter_tip_h=-1.2),
        shift=0.5,
        h_o=-3,
        mods=ProfileMods.symmetric(
            tip=Fillet(radius=0.1, target=ProfileSlot.PRIMARY_TIP),
            addendum=TipReduction(0.1),
        ),
    ),
}


def exact_volume(gear: Gear) -> float:
    """Volume in the gear frame, from the exact outline at w = 0."""

    def sphere(w):
        section = gear.section_at(w)
        domain = section.domain
        center = section.transform()(domain.bend.u2c(domain.center_sphere))
        return center, abs(section.scale * domain.radius_sphere)

    section = gear.section_at(0.0)
    domain = section.domain
    (center, r0), (center_1, r1) = sphere(0.0), sphere(1.0)
    np.testing.assert_allclose(center, center_1, atol=1e-9)

    # solid angle: integral of sin(latitude) d(longitude) around the outline
    angle = 0.0
    for loop in section.boundary():
        for curve in loop.get_segments():
            if curve.active:
                d = curve(np.linspace(0, 1, 401)) - center
                sin_lat = d[:, 2] / np.linalg.norm(d, axis=1)
                lon = np.unwrap(np.arctan2(d[:, 1], d[:, 0]))
                angle += np.sum((sin_lat[1:] + sin_lat[:-1]) / 2 * np.diff(lon))
    cones = 0.0
    if domain.is_complete() and domain.bend.kappa > 0:
        # flat disc at h_o: cones from the apex instead of sphere sectors
        hpv = np.array([domain.h_limits.h_o, 0.0, 0.0])
        d = domain.hpv_to_xyz_center(hpv) - center
        angle -= 2 * PI * d[2] / np.linalg.norm(d)
        cone = PI * (d[0] ** 2 + d[1] ** 2) * abs(d[2]) / 3
        cones = cone * abs(1 - (r1 / r0) ** 3)
    return abs(angle) * abs(r0**3 - r1**3) / 3 + cones


@pytest.mark.parametrize("kwargs", CASES.values(), ids=CASES.keys())
def test_solid(kwargs):
    gear = conic_gear(**kwargs)
    solid = cad.gear_solid(fit_gear(gear, placement_sampling(gear)))
    assert cad.is_valid(solid)
    assert solid.volume == pytest.approx(exact_volume(gear), rel=3e-6)


@pytest.mark.parametrize("name", ["straight_45", "sector", "inside_ring"])
def test_end_faces(name):
    gear = conic_gear(**CASES[name])
    data = fit_gear(gear, WidthSampling())
    complete = gear.section.domain.is_complete()
    for end in (0, -1):
        spheres = [
            f for f in cad.end_faces(data, end) if f.geom_type == bd.GeomType.SPHERE
        ]
        assert len(spheres) == (2 if complete else 1)


def test_ends_follow_overlay():
    """The end sphere is that of the actual section, not of the pitch cone."""
    gear = conic_gear(20, 45)
    law = gear.width_law + OverlayLaw({"placement.z": Offset_WF(lambda w: 0.3 * w)})
    moved = Gear(section=gear.section, width_law=law)
    solid = cad.gear_solid(fit_gear(moved, placement_sampling(moved)))
    assert cad.is_valid(solid)
    assert solid.volume > exact_volume(gear)


def test_scale_and_placement():
    placement = Placement(x=5, y=-2, z=3, roll=0.3, pitch=-0.2, yaw=0.7)
    gear = conic_gear(20, 45, scale=2.0, placement=placement)
    part = cad.build_part(gear, placement_sampling(gear))
    assert cad.is_valid(part)
    assert part.volume == pytest.approx(8 * exact_volume(gear), rel=3e-6)
    shell = bd.Compound(part.faces())
    points = gear.profile_at(0.37).profile()(np.linspace(0, 1, 21))
    dist = max(shell.distance_to(bd.Vector(*p)) for p in points)
    assert dist < FIT_TOLERANCE * gear.scale


def test_bore():
    gear = conic_gear(30, 90)
    part = cad.build_part(gear, placement_sampling(gear))
    bored = part - bd.Cylinder(2, 100)
    assert cad.is_valid(bored)
    assert len(bored.solids()) == 1
    assert bored.volume < part.volume


# --- end chamfer -----------------------------------------------------------------


def chamfered_gears(kappa, beta, **ends) -> tuple[Gear, Gear]:
    """Cylindrical gear without and with end chamfers of size 0.2."""
    plain = conic_gear(z=abs(2 / kappa), gamma_deg=0, beta=beta, inside=kappa < 0)
    pitch = PitchSurface.cylinder(kappa, 4.0)
    chamfer = end_chamfer_paramap(0.2, ALPHA, pitch, undercut=False, **ends)
    return plain, Gear(section=plain.section, width_law=plain.width_law + chamfer)


@pytest.mark.parametrize("bottom, top", [(True, False), (False, True), (True, True)])
def test_end_chamfer_depth(bottom, top):
    plain, gear = chamfered_gears(0.1, 0.3, bottom=bottom, top=top)
    levels = {0.0: bottom, 0.025: bottom / 2, 0.05: 0, 0.5: 0}
    levels |= {0.95: 0, 0.975: top / 2, 1.0: top}
    for w, part in levels.items():
        a, b = plain.section_at(w), gear.section_at(w)
        depth = pytest.approx(0.2 * part, abs=1e-12)
        assert a.domain.h_limits.h_a - b.domain.h_limits.h_a == depth
        assert a.domain.h_limits.h_d - b.domain.h_limits.h_d == depth
        dp = a.primary_side.half_thickness - b.primary_side.half_thickness
        assert dp * np.cos(ALPHA) == depth
        assert a.placement == b.placement


@pytest.mark.parametrize("beta", [0.0, 0.5], ids=["spur", "helical"])
@pytest.mark.parametrize("kappa", [0.1, -0.05], ids=["external", "inside_ring"])
def test_end_chamfer_solid(kappa, beta):
    def volume(**ends):
        gear = chamfered_gears(kappa, beta, **ends)[1]
        sampling = placement_sampling(gear, gear.width_law.stations)
        solid = cad.gear_solid(fit_gear(gear, sampling))
        assert cad.is_valid(solid)
        return solid.volume

    full = volume(bottom=False, top=False)
    cut_bottom, cut_top = full - volume(top=False), full - volume(bottom=False)
    assert cut_bottom > 0
    assert cut_top == pytest.approx(cut_bottom, rel=1e-2)
    assert full - volume() == pytest.approx(cut_bottom + cut_top, rel=1e-2)


def test_end_chamfer_conic():
    pitch = PitchSurface.cone(0.1, PI / 4, 4.0)
    with pytest.raises(NotImplementedError):
        end_chamfer_paramap(0.2, ALPHA, pitch)


def test_end_chamfer_size():
    pitch = PitchSurface.cylinder(0.1, 1.0)
    assert end_chamfer_paramap(0, ALPHA, pitch).vary == {}
    end_chamfer_paramap(0.6, ALPHA, pitch, top=False)
    with pytest.raises(ValueError, match="fit"):
        end_chamfer_paramap(0.6, ALPHA, pitch)
    with pytest.raises(ValueError, match="negative"):
        end_chamfer_paramap(-0.1, ALPHA, pitch)


def test_paramaps_asymmetric_undercut():
    """A secondary side of its own gets the same offsets as the primary."""
    pitch = PitchSurface.cylinder(0.1, 4.0)
    for law in (
        profile_shift_paramap(0.5, ALPHA, symmetric=False),
        end_chamfer_paramap(0.2, ALPHA, pitch, symmetric=False),
    ):
        for name in ("half_thickness", "cutter_tip_h"):
            assert f"primary_side.{name}" in law.vary
            assert f"secondary_side.{name}" in law.vary


def test_herringbone_folds_back():
    pitch = PitchSurface.cylinder(0.1, 4.0)
    helix, folded = (helical_paramap(0.3, pitch, herringbone=h) for h in (False, True))
    assert folded.stations == (0.0, 0.5, 1.0)
    yaw, yaw_folded = (law.vary["placement.yaw"][0] for law in (helix, folded))
    for w in (0.0, 0.2, 0.5):
        assert yaw_folded(w, 0.0) == pytest.approx(yaw(w, 0.0))
        assert yaw_folded(1 - w, 0.0) == pytest.approx(yaw(w, 0.0))


# --- width sampling ---------------------------------------------------------------


def test_sampling_straight_is_ruled():
    assert placement_sampling(conic_gear(20, 45)) == WidthSampling()


def test_sampling_splits_long_twist_evenly():
    gear = conic_gear(12, 20, width=14, beta=0.4)
    sampling = placement_sampling(gear)
    yaw = [gear.section_at(w).placement.yaw for w in sampling.stations]
    assert len(yaw) > 2
    twists = np.diff(yaw)
    assert np.all(twists <= PI / 2 + 1e-6)
    np.testing.assert_allclose(twists, twists.mean(), rtol=1e-2)
    # the twist speeds up towards the apex
    assert np.all(np.diff(np.diff(sampling.stations)) < 0)


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(z=20, gamma_deg=45, beta=0.5),
        dict(z=12, gamma_deg=20, width=14, beta=0.4),
    ],
    ids=["one_segment", "long_twist"],
)
def test_spiral_surface_deviation(kwargs):
    gear = conic_gear(**kwargs)
    assert surface_deviation(gear, placement_sampling(gear)) < FIT_TOLERANCE


def surface_deviation(gear: Gear, sampling: WidthSampling) -> float:
    """Exact outlines between the slices lie on the side faces of the first tooth."""
    data = fit_gear(gear, sampling)
    n_loop = len(data.loops[0].labels)
    n_tooth = 2 * n_loop // gear.section.domain.range.span
    worst = 0.0
    for surface, row in zip(data.loops[0].surfaces, data.levels, strict=True):
        faces = []
        for patch in list(surface.get_patches())[:n_tooth]:
            rows = [[bd.Vector(*p) for p in r] for r in patch["points"]]
            weights = patch["weights"].tolist()
            faces.append(bd.Face.make_bezier_surface(rows, weights))
        shell = bd.Compound(faces)
        for w in (row[:-1] + row[1:]) / 2:
            points = gear.section_at(w).profile().profile()(np.linspace(0, 1, 33))
            dist = [shell.distance_to(bd.Vector(*p)) for p in points]
            worst = max(worst, max(dist))
    return worst


# --- spiral trace, constant height, crowning --------------------------------------


@pytest.mark.parametrize("curvature", [0.0, 1e-9, 0.07, -0.05, 0.13])
@pytest.mark.parametrize("beta", [0.6, 0.0, -0.4])
@pytest.mark.parametrize("sign", [1, -1])
def test_circular_trace_angle(beta, curvature, sign):
    """The trace is a circle of the given curvature, through R_ref at beta."""
    R_ref = 12.0 * sign
    R = R_ref + np.linspace(-2, 2, 41)
    angle = fn.circular_trace_angle(R, R_ref, beta, curvature)
    assert angle[20] == pytest.approx(0, abs=1e-12)
    points = R * np.exp(1j * angle)
    tangent = -np.exp(-1j * beta)
    np.testing.assert_allclose(
        fn.circular_trace_angle(R_ref - 1e-6, R_ref, beta, curvature),
        np.tan(beta) * 1e-6 / R_ref,
        rtol=1e-4,
        atol=1e-12,
    )
    # along and across the tangent: y = k (x^2 + y^2) / 2 for a circle
    local = (points - R_ref) / tangent
    np.testing.assert_allclose(
        local.imag, curvature * np.abs(local) ** 2 / 2, atol=1e-12
    )


@pytest.mark.parametrize("gamma", [PI / 4, PI / 2, -PI / 4])
@pytest.mark.parametrize("curvature", [0.0, 0.07])
def test_spiral_bevel_yaw(gamma, curvature):
    pitch = PitchSurface.cone(0.1, gamma, 3.0)
    yaw = spiral_bevel_paramap(0.5, pitch, curvature).vary["placement.yaw"][0]
    assert yaw(0.0, 0.0) == pytest.approx(0, abs=1e-12)
    # the slope at the middle is the mean spiral angle
    dw = 1e-5
    slope = (yaw(0.5 + dw, 0.0) - yaw(0.5 - dw, 0.0)) / (2 * dw * 3.0)
    assert slope * pitch.radius_at_w(0.5) == pytest.approx(np.tan(0.5), rel=1e-6)
    # opposite hand
    mate = spiral_bevel_paramap(-0.5, pitch, -curvature).vary["placement.yaw"][0]
    assert mate(0.8, 0.0) == pytest.approx(-yaw(0.8, 0.0))


def test_spiral_bevel_checks():
    with pytest.raises(ValueError, match="cone"):
        spiral_bevel_paramap(0.5, PitchSurface.cylinder(0.1, 3.0))
    with pytest.raises(ValueError, match="reach"):
        spiral_bevel_paramap(1.5, PitchSurface.cone(0.1, PI / 4, 6.0))


@pytest.mark.parametrize("curvature", [0.0, 0.07], ids=["line", "arc"])
def test_spiral_bevel_solid(curvature):
    plain = conic_gear(20, 45)
    spiral = spiral_bevel_paramap(0.6, PitchSurface.cone(0.1, PI / 4, 4.0), curvature)
    gear = Gear(section=plain.section, width_law=plain.width_law + spiral)
    sampling = placement_sampling(gear)
    solid = cad.gear_solid(fit_gear(gear, sampling))
    assert cad.is_valid(solid)
    # the twist doesn't change the volume
    assert solid.volume == pytest.approx(exact_volume(plain), rel=3e-6)
    assert surface_deviation(gear, sampling) < FIT_TOLERANCE


def test_constant_height():
    """Sections only: the surface fit of this law isn't reliable yet, see TODO.md."""
    side = OctoidUndercutToothSide(pressure_angle=ALPHA, cutter_tip_h=-1.2)
    plain = conic_gear(20, 45, side=side)
    pitch = PitchSurface.cone(0.1, PI / 4, 4.0)
    law = plain.width_law + constant_height_paramap(pitch)
    gear = Gear(section=plain.section, width_law=law)
    for w in (0.0, 0.4, 1.0):
        section = gear.section_at(w)
        limits = section.domain.h_limits
        assert section.scale * limits.h_a == pytest.approx(1)
        assert section.scale * limits.h_d == pytest.approx(-1.2)
        assert section.scale * section.primary_side.cutter_tip_h == pytest.approx(-1.2)
    assert constant_height_paramap(PitchSurface.cylinder(0.1, 4.0)).vary == {}


@pytest.mark.parametrize("gamma_deg", [0, 45], ids=["spur", "bevel"])
def test_crowning(gamma_deg):
    plain = conic_gear(20, gamma_deg)
    pitch = PitchSurface.cone(0.1, np.radians(gamma_deg), 4.0)
    law = plain.width_law + crowning_paramap(0.01, ALPHA, pitch)
    gear = Gear(section=plain.section, width_law=law)
    for w, depth in {0.0: 0.01, 0.25: 0.0025, 0.5: 0.0, 1.0: 0.01}.items():
        a, b = plain.section_at(w), gear.section_at(w)
        dp = a.primary_side.half_thickness - b.primary_side.half_thickness
        assert a.scale * dp * np.cos(ALPHA) == pytest.approx(depth, abs=1e-12)
    sampling = WidthSampling((0.0, 1.0), (3,))
    assert cad.is_valid(cad.gear_solid(fit_gear(gear, sampling)))
    assert surface_deviation(gear, sampling) < FIT_TOLERANCE


# --- anchor -----------------------------------------------------------------------


@pytest.mark.parametrize("anchor", [0.0, 0.3, 0.5, 1.0])
@pytest.mark.parametrize("trace", ["helix", "herringbone", "spiral"])
@pytest.mark.parametrize("gamma_deg", [0, 45, 90])
def test_anchor_is_the_reference_section(gamma_deg, trace, anchor):
    """Unplaced and unscaled at the anchor, and the pitch cone stays one cone."""
    if trace == "spiral" and gamma_deg == 0:
        pytest.skip("spirals need a cone")
    gamma = np.radians(gamma_deg)
    pitch = PitchSurface.cone(0.1, gamma, 4.0, anchor)
    if trace == "spiral":
        twist = spiral_bevel_paramap(0.5, pitch, 0.07)
    else:
        twist = helical_paramap(0.5, pitch, herringbone=trace == "herringbone")
    gear = Gear(
        section=conic_gear(20, gamma_deg).section,
        width_law=pitch.gen_paramap() + twist,
    )
    reference = gear.section_at(anchor)
    assert reference.scale == pytest.approx(1)
    np.testing.assert_allclose(reference.placement.affine_matrix, np.eye(4), atol=1e-12)
    # signed distance from the anchor, and its inverse
    assert pitch.w_at_v(pitch.v_at_w(0.8)) == pytest.approx(0.8)
    bottom, top = gear.section_at(0), gear.section_at(1)
    height = top.placement.z - bottom.placement.z
    assert height == pytest.approx(4 * np.cos(gamma), abs=1e-12)
    if gamma_deg:
        for w in (0.0, 0.6, 1.0):
            section = gear.section_at(w)
            apex = section.placement.z + section.scale * pitch.apex_height
            assert apex == pytest.approx(pitch.apex_height, abs=1e-12)


def test_anchor_doesnt_move_the_end_chamfers():
    laws = [
        end_chamfer_paramap(0.3, ALPHA, PitchSurface.cylinder(0.1, 4.0, anchor))
        for anchor in (0.0, 0.5, 1.0)
    ]
    path = "primary_side.half_thickness"
    for law in laws[1:]:
        assert law.stations == pytest.approx(laws[0].stations)
        for w in (0.0, 0.05, 0.5, 0.97, 1.0):
            assert law.vary[path][0](w, 0.0) == pytest.approx(
                laws[0].vary[path][0](w, 0.0), abs=1e-12
            )


def test_anchor_checks():
    # the reference section can be outside of the gear
    assert PitchSurface.cylinder(0.1, 4.0, 1.5).z_at_w(1.0) == pytest.approx(-2.0)
    # the bottom end reaches past the apex of a cone that opens upwards
    with pytest.raises(ValueError, match="apex"):
        PitchSurface.cone(0.1, -PI / 4, 15.0, anchor=1.0)


# --- old wrapper ------------------------------------------------------------------


@pytest.mark.parametrize("z, cone_angle", [(30, PI / 2), (16, 0.8 * PI)])
def test_matches_old_wrapper(z, cone_angle):
    """Gears whose octoid reaches the root: below its cusp the engine continues the
    flank differently than the old wrapper."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        part_old = old.BevelGear(
            number_of_teeth=z,
            cone_angle=cone_angle,
            enable_undercut=False,
            root_fillet=0,
            tip_truncation=0,
            height=2,
        ).build_part()
    gear = conic_gear(
        z, np.degrees(cone_angle / 2), width=2, mods=ProfileMods(), h_o=-2
    )
    part = cad.build_part(gear, placement_sampling(gear))
    assert part.volume == pytest.approx(part_old.volume, rel=2e-5)
    difference = (part - part_old).volume + (part_old - part).volume
    assert difference < 1e-4 * part.volume
