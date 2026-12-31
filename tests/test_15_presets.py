"""SpurGear, HelicalGear and BevelGear presets on the new engine (presets/)."""

import warnings

import build123d as bd
import numpy as np
import pytest

import py_gearworks.gearmath.basic_gearmath as bgm
from py_gearworks.defs import PI
from py_gearworks.engine import Chamfer, Fillet, GearDomain, Placement
from py_gearworks.fit_defs import SurfaceFitOptions
from py_gearworks.output import cad
from py_gearworks.output.bezier_surface import fit_bezier_rows
from py_gearworks.output.spline import WidthSampling, fit_gear
from py_gearworks.paramaps import crowning_paramap
from py_gearworks.presets import (
    BevelGear,
    CycloidGear,
    HelicalGear,
    SpurGear,
    SpurRack,
    SpurRingGear,
)
from py_gearworks.presets.common import VARYING_PROFILE_FIT

BETA = np.radians(30)


# --- basic_gearmath ---------------------------------------------------------------


def test_transverse_conversions():
    alpha_n = np.radians(20)
    alpha_t = bgm.transverse_pressure_angle(alpha_n, BETA)
    # base helix angle, two textbook formulas
    beta_b = np.arcsin(np.sin(BETA) * np.cos(alpha_n))
    assert np.tan(beta_b) == pytest.approx(np.tan(BETA) * np.cos(alpha_t))
    # a length is the same in both systems
    length = bgm.transverse_coefficient(1.2, BETA) * bgm.transverse_module(2, BETA)
    assert length == pytest.approx(1.2 * 2)
    np.testing.assert_allclose(
        bgm.transverse_pressure_angle(alpha_n, np.array([0, BETA])), [alpha_n, alpha_t]
    )


@pytest.mark.parametrize("z", [3, 6, 20])
@pytest.mark.parametrize("h_d", [-1.2, -1.45])
def test_external_domain_fits_small_gears(z, h_d):
    limits = GearDomain.create_external(z, h_d=h_d).h_limits
    assert -z / 2 < limits.h_o < h_d


# --- translation ------------------------------------------------------------------


def test_thinning_is_arc_length():
    """Off each side, in modules: also in the normal section of helical teeth."""
    for cls in (SpurGear, HelicalGear, BevelGear):
        full, thin = cls(20, module=2), cls(20, module=2, thinning=0.05)
        a, b = (g.section.primary_side.half_thickness for g in (full, thin))
        assert a - b == pytest.approx(0.05)
    helical = HelicalGear(20, module=2, helix_angle=BETA, thinning=0.05)
    arc_t = 0.05 * helical.scale
    assert arc_t * np.cos(BETA) == pytest.approx(0.05 * 2)


def test_corners():
    generated = SpurGear(20).section
    assert generated.primary_side.cutter_tip_h == pytest.approx(-1.2)
    assert generated.mods.primary_root is None
    sharp = SpurGear(20, root_fillet=0).section
    assert not hasattr(sharp.primary_side, "cutter_tip_h")
    assert sharp.mods.primary_root is None
    fillet = SpurGear(20, root_fillet=0.2, tip_chamfer=0.1).section
    assert isinstance(fillet.mods.primary_root, Fillet)
    assert isinstance(fillet.mods.primary_tip, Chamfer)


@pytest.mark.parametrize("cls", [SpurGear, HelicalGear, BevelGear])
def test_cutter_follows_dedendum(cls):
    section = cls(12, profile_shift=0.4).section_at(0.3)
    h_d = section.domain.h_limits.h_d
    assert section.primary_side.cutter_tip_h == pytest.approx(h_d)


def test_crowning_is_normal_to_the_flank():
    """The flank recedes by the crowning along the normal of the tilted flank."""
    plain = HelicalGear(20, module=2, width=10, helix_angle=BETA)
    gear = HelicalGear(20, module=2, width=10, helix_angle=BETA, crowning=0.01)
    a, b = (g.section_at(0).primary_side.half_thickness for g in (plain, gear))
    arc_t = (a - b) * gear.scale
    alpha_t = gear.pressure_angle_t
    beta_b = np.arctan(np.tan(BETA) * np.cos(alpha_t))
    assert arc_t * np.cos(alpha_t) * np.cos(beta_b) == pytest.approx(0.01 * 2)
    assert gear.section_at(0.5).primary_side.half_thickness == pytest.approx(PI / 4)


@pytest.mark.parametrize(
    "cls, kwargs, error",
    [
        (SpurGear, dict(tip_fillet=0.1, tip_chamfer=0.1), ValueError),
        (SpurGear, dict(root_fillet=-0.1), ValueError),
        (SpurGear, dict(pressure_angle=20), ValueError),
        (SpurGear, dict(end_chamfer=0.6), ValueError),
        (HelicalGear, dict(helix_angle=PI / 2), ValueError),
        (BevelGear, dict(cone_angle=0), NotImplementedError),
        (BevelGear, dict(cone_angle=1.1 * PI), NotImplementedError),
        (BevelGear, dict(width=20), ValueError),
    ],
)
def test_validation(cls, kwargs, error):
    with pytest.raises(error):
        cls(20, **kwargs)


def test_non_integer_tooth_count_not_implemented():
    with pytest.raises(NotImplementedError):
        SpurGear(13.5)


# --- width sampling ---------------------------------------------------------------


def test_sampling():
    assert SpurGear(20).width_sampling() == WidthSampling()
    assert SpurGear(20, crowning=0.01).width_sampling().n_points_vert == (3,)
    chamfered = SpurGear(20, module=2, width=10, end_chamfer=0.25).width_sampling()
    np.testing.assert_allclose(chamfered.stations, (0, 0.05, 0.95, 1))
    assert chamfered.n_points_vert == (2, 2, 2)
    both = SpurGear(
        20, module=2, width=10, end_chamfer=0.25, crowning=0.01
    ).width_sampling()
    assert both.n_points_vert == (2, 3, 2)
    # on top of the rows the helix needs
    helix = HelicalGear(20, module=2, width=10).width_sampling().n_points_vert
    crowned = (
        HelicalGear(20, module=2, width=10, crowning=0.01)
        .width_sampling()
        .n_points_vert
    )
    assert crowned == tuple(n + 1 for n in helix)
    herringbone = HelicalGear(20, width=10, herringbone=True).width_sampling()
    assert herringbone.stations == (0, 0.5, 1)


def test_width_law_can_be_extended():
    """A paramap stacked on a finished gear is the same as the parameter."""
    stacked = SpurGear(20, module=2, width=10)
    stacked.width_law += crowning_paramap(
        0.01, stacked.pressure_angle_t, stacked.pitch_surface
    )
    gear = SpurGear(20, module=2, width=10, crowning=0.01)
    for w in (0, 0.3, 0.5):
        a, b = stacked.section_at(w), gear.section_at(w)
        assert a.primary_side.half_thickness == pytest.approx(
            b.primary_side.half_thickness
        )
    part = stacked.build_part(sampling=stacked.width_sampling().with_min_rows(3))
    assert part.volume == pytest.approx(gear.build_part().volume, rel=1e-6)


# --- solids -----------------------------------------------------------------------

SPIRAL = dict(spiral_angle=0.6, trace_curvature=0.07)
SOLIDS = {
    "spur_z6_shift": (SpurGear(6, module=2, width=10, profile_shift=0.4), 1e-4),
    "spur_tip_chamfer": (SpurGear(20, width=5, tip_chamfer=0.1, root_fillet=0), 1e-4),
    "spur_crowned": (SpurGear(20, width=5, crowning=0.02), 1e-4),
    # the chamfer segments miss the fit tolerance, see TODO.md. z=16 and z=30 didn't
    # sew with 3 rows in them.
    "spur_end_chamfer": (SpurGear(16, module=2, width=10, end_chamfer=0.25), 1e-3),
    "helical_end_chamfer": (HelicalGear(30, width=5, end_chamfer=0.25), 1e-3),
    "helical_all": (
        HelicalGear(
            8, width=8, profile_shift=0.3, crowning=0.02, end_chamfer=0.15,
            tip_fillet=0.1,
        ),
        1e-3,
    ),
    "herringbone": (
        HelicalGear(12, width=10, herringbone=True, crowning=0.02, root_fillet=0.2),
        1e-4,
    ),
    "bevel_crowned": (
        BevelGear(12, width=3, cone_angle=0.9, crowning=0.02, profile_shift=0.2),
        1e-4,
    ),
    "bevel_spiral": (BevelGear(20, width=4, tip_fillet=0.1, **SPIRAL), 1e-4),
    "crown": (BevelGear(30, width=4, cone_angle=PI, crowning=0.02), 1e-4),
}  # fmt: skip


@pytest.mark.parametrize("gear, tol", SOLIDS.values(), ids=SOLIDS.keys())
def test_solid(gear, tol):
    """Valid, and the exact profiles between the slices are on the surface."""
    part = gear.build_part()
    assert cad.is_valid(part)
    assert part.volume > 0
    options = VARYING_PROFILE_FIT if gear.nominal.varies_profile else None
    data = fit_gear(gear, gear.width_sampling(), options)
    n_tooth = 2 * len(data.loops[0].labels) // gear.nominal.number_of_teeth
    for surface, row in zip(data.loops[0].surfaces, data.levels, strict=True):
        faces = []
        for patch in list(surface.get_patches())[:n_tooth]:
            rows = [[bd.Vector(*p) for p in r] for r in patch["points"]]
            faces.append(bd.Face.make_bezier_surface(rows, patch["weights"].tolist()))
        shell = bd.Compound(faces)
        for w in (row[:-1] + row[1:]) / 2:
            points = gear.section_at(w).profile().profile()(np.linspace(0, 1, 33))
            assert max(shell.distance_to(bd.Vector(*p)) for p in points) < tol


def test_part_label():
    gear = SpurGear(20)
    assert gear.build_part().label == "spur_gear_z20"
    assert gear.build_part(label="pinion").label == "pinion"


def test_crowned_spiral_bevel():
    """Crowning only turns the flanks of a bevel: every slice gets the same fit.

    Without CurveFitOptions.pull the weights differed by 1e-2, and the solid blew up to
    142% of its volume while still being valid.
    """
    spiral = dict(spiral_angle=np.radians(35), trace_curvature=0.1)
    gear = BevelGear(16, module=2, width=6, crowning=0.1, **spiral)
    data = fit_gear(gear, gear.width_sampling(), VARYING_PROFILE_FIT)
    # the undercut, primary[0], is trimmed a bit differently in each slice
    flank = data.loops[0].labels.index("primary[1]@0")
    chains = data.loops[0].profiles[0]
    weights = np.stack([chain.get_segments()[flank].weights for chain in chains])
    assert np.ptp(weights, axis=0).max() < 1e-4
    solid = cad.gear_solid(data)
    plain = cad.gear_solid(
        fit_gear(BevelGear(16, module=2, width=6, **spiral), gear.width_sampling())
    )
    assert cad.is_valid(solid)
    assert 0.95 * plain.volume < solid.volume < plain.volume


def test_surface_fit_keeps_slices_apart(caplog):
    """Slices that don't fit together stay in order, and are reported."""
    options = SurfaceFitOptions()
    u = options.slice_nodes(6)
    noise = np.random.default_rng(0).normal(size=(6, 30))
    _, _, t = fit_bezier_rows(noise, u, 4, options)
    gaps = np.diff(u)
    assert np.all(t[1:-1] - u[1:-1] <= options.max_shift * gaps[1:] + 1e-12)
    assert np.all(u[1:-1] - t[1:-1] <= options.max_shift * gaps[:-1] + 1e-12)
    assert np.all(np.diff(t) > 0)
    assert "a slice moved as far as allowed" in caplog.text


def test_placement():
    gear = SpurGear(20, module=2, width=5, placement=Placement(x=100, z=3))
    box = gear.build_part().bounding_box()
    assert box.min.Z == pytest.approx(3)
    assert box.max.Z == pytest.approx(8)
    assert box.max.X == pytest.approx(100 + 22, rel=1e-6)


@pytest.mark.parametrize("anchor", [-0.5, 0.0, 0.5, 1.0, 1.5])
def test_anchor(anchor):
    """Solids lie on the anchor, which is also the origin of the placement."""
    kwargs = {"module": 2, "width": 10, "anchor": anchor}
    gears = [
        SpurGear(12, end_chamfer=0.1, **kwargs),
        HelicalGear(12, **kwargs),
        HelicalGear(12, herringbone=True, **kwargs),
    ]
    for gear in gears:
        box = gear.build_part().bounding_box()
        assert box.min.Z == pytest.approx(-10 * anchor, abs=1e-4)
        assert box.max.Z == pytest.approx(10 * (1 - anchor), abs=1e-4)
        assert gear.section_at(anchor).placement.yaw == pytest.approx(0, abs=1e-12)
    placed = SpurGear(12, **kwargs, placement=Placement(x=5, pitch=PI / 2))
    box = placed.build_part().bounding_box()
    assert box.min.X == pytest.approx(5 - 10 * anchor, abs=1e-4)
    assert box.max.X == pytest.approx(5 + 10 * (1 - anchor), abs=1e-4)


def test_thinning_past_the_pitch_point():
    """More than pi / 4: short teeth that end below the pitch circle."""
    gear = SpurGear(20, module=1, width=4, thinning=1.0)
    assert gear.section_at(0).heights().h_tip < 0
    part = gear.build_part()
    assert part.is_valid
    assert (
        part.volume < SpurGear(20, module=1, width=4, thinning=0.7).build_part().volume
    )


def test_negative_tip_reduction_does_nothing():
    pointed = dict(module=1, width=2, profile_shift=0.8)
    with pytest.warns(UserWarning, match="tip_reduction"):
        gear = SpurGear(10, **pointed, tip_reduction=-0.1)
    expected = SpurGear(10, **pointed, tip_reduction=0)
    t = np.linspace(0, 1, 501)
    for loop1, loop2 in zip(gear.boundary_at(0), expected.boundary_at(0), strict=True):
        assert loop1(t) == pytest.approx(loop2(t))


@pytest.mark.parametrize("spiral_angle", [0.0, 0.5])
def test_negative_cone_angle(spiral_angle):
    """Points down: the bottom is the small end, the hand of the spiral stays."""
    gear = BevelGear(
        20, module=1, width=3, cone_angle=-PI / 2, spiral_angle=spiral_angle
    )
    assert gear.section_at(1).scale > 1
    assert gear.build_part().is_valid
    low, high = (gear.section_at(w) for w in (0.49, 0.51))
    # width along the cone and turn of the teeth around the axis
    turn = (high.placement.yaw - low.placement.yaw) * 10 * gear.section_at(0.5).scale
    assert turn / (0.02 * 3) == pytest.approx(np.tan(spiral_angle), abs=1e-3)


@pytest.mark.parametrize("cls", [SpurGear, HelicalGear])
@pytest.mark.parametrize("params", [{}, {"profile_shift": 0.3, "thinning": 0.03}])
def test_dedendum_limited_to_pointed_cutter(cls, params):
    """A generated root is not deeper than the point of the cutter's teeth."""
    limit = (PI / 4 + params.get("thinning", 0)) / np.tan(np.radians(20))
    with pytest.warns(UserWarning, match="come to a point") as record:
        gear = cls(8, dedendum_coefficient=limit + 0.2, **params)
    assert record[0].filename.lower() == __file__.lower()
    assert gear.nominal.dedendum_coefficient == pytest.approx(limit)
    # the sides of the gap meet at the root
    dedendum = gear.section_at(0).profile().dedendum
    assert not dedendum.active or dedendum.length < 1e-6
    assert gear.build_part().is_valid

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert cls(8, dedendum_coefficient=2.1).nominal.dedendum_coefficient == 2.1
        # no cutter without a generated root
        plain = cls(30, dedendum_coefficient=limit + 0.2, root_fillet=0)
    assert plain.nominal.dedendum_coefficient == limit + 0.2


@pytest.mark.parametrize(
    "cls, z, params",
    [
        (SpurGear, 20, {}),
        (HelicalGear, 20, {"helix_angle": 0.4, "width": 4, "end_chamfer": 0.1}),
        (SpurRingGear, 12, {}),
        (SpurRack, 5, {}),
        (BevelGear, 20, {"crowning": 0.02}),
        (CycloidGear, 12, {}),
    ],
)
def test_root_fillet_limited_to_what_fits(cls, z, params):
    """A root fillet that is too large for the gap is reduced, with a warning."""
    with pytest.warns(UserWarning, match="doesn't fit between the teeth") as record:
        gear = cls(z, root_fillet=0.9, **params)
    ours = [r for r in record if "doesn't fit" in str(r.message)]
    assert len(ours) == 1
    assert ours[0].filename.lower() == __file__.lower()

    limit = gear.nominal.root_fillet
    assert 0.2 < limit < 0.9
    mods = gear.section.mods
    unit = np.cos(params.get("helix_angle", 0))
    assert mods.primary_root.radius == pytest.approx(limit * unit)
    assert mods.secondary_root.radius == pytest.approx(limit * unit)
    # next to nothing is left of the root land, but enough for a solid
    lands = [gear.section_at(w).profile_unit().dedendum.length for w in (0, 0.5, 1)]
    assert 0.01 <= min(lands) < 0.02
    assert gear.build_part().is_valid

    # the limited radius fits as it is
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*doesn't fit")
        assert cls(z, root_fillet=limit, **params).nominal.root_fillet == limit
        assert cls(z, root_fillet=0.2, **params).nominal.root_fillet == 0.2


@pytest.mark.parametrize("z", [30, 38, 45, 60, 65])
@pytest.mark.parametrize("addendum", [0.5, 0.75, 0.8])
def test_ring_with_short_teeth(z, addendum):
    """The height past the tip is close to the base circle, where the flank turns."""
    gear = SpurRingGear(z, width=3, addendum_coefficient=addendum)
    assert gear.section_at(0.0).profile().profile().length > 0


@pytest.mark.parametrize("z, gamma", [(34, 0.2686), (25, 0.2), (62, 0.3)])
def test_bevel_with_small_cone_angle(z, gamma):
    """The arc length of the root curve converges only down to roundoff."""
    gear = BevelGear(z, width=2, cone_angle=2 * gamma)
    assert gear.section_at(0.0).profile().profile().length > 0


def test_only_tooth_count_is_positional():
    """The old gears had other parameters in second place."""
    with pytest.raises(TypeError, match="positional"):
        SpurGear(20, 2)
