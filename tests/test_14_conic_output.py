"""Solids of conic engine gears: spherical end faces, spiral width sampling.

The reference volume is independent of the CAD side. The solid is what the rays from
the apex sweep between two concentric spheres, so its volume follows from the solid
angle of the section outline.
"""

import warnings

import build123d as bd
import numpy as np
import pytest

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
    helical_paramap,
    profile_shift_paramap,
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
    """Exact outlines between the slices lie on the side faces of the first tooth."""
    gear = conic_gear(**kwargs)
    data = fit_gear(gear, placement_sampling(gear))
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
    assert worst < FIT_TOLERANCE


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
