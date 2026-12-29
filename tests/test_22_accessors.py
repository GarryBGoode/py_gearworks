"""Radii, centers and locations of gears (engine Gear and PresetGear)."""

import numpy as np
import pytest
from build123d import GeomType

from py_gearworks.engine import Placement
from py_gearworks.presets import (
    BevelGear,
    CycloidGear,
    CycloidRingGear,
    HelicalGear,
    HelicalRack,
    HelicalRingGear,
    SpurGear,
    SpurRack,
    SpurRingGear,
)

BETA = 0.3
TILTED = Placement(5, 6, 7, 0.3, 0.4, 0.5)

ROUND = {
    "spur": lambda: SpurGear(16, module=2, width=10),
    "spur, pointed": lambda: SpurGear(8, module=2, width=10, profile_shift=0.7),
    "spur, chamfer": lambda: SpurGear(16, module=2, width=10, end_chamfer=0.25),
    "helical": lambda: HelicalGear(
        16, module=2, width=10, helix_angle=BETA, anchor=0.5
    ),
    "herringbone": lambda: HelicalGear(
        16, module=2, width=20, herringbone=True, anchor=0.25
    ),
    "bevel": lambda: BevelGear(16, module=2, width=6, cone_angle=np.pi / 2),
    "cycloid": lambda: CycloidGear(16, module=2, width=10),
    "ring": lambda: SpurRingGear(60, module=2, width=10),
    "helical ring": lambda: HelicalRingGear(60, module=2, width=10, helix_angle=BETA),
    "cycloid ring": lambda: CycloidRingGear(60, module=2, width=10),
}
RACKS = {
    "rack": lambda: SpurRack(10, module=2, width=10),
    "helical rack": lambda: HelicalRack(
        10, module=2, width=10, helix_angle=BETA, anchor=0.5
    ),
}
ALL = ROUND | RACKS


def assert_same(a: Placement, b: Placement):
    np.testing.assert_allclose(a.affine_matrix, b.affine_matrix, atol=1e-9)


@pytest.mark.parametrize("w", [0.0, 0.4, 1.0])
@pytest.mark.parametrize("name", ROUND)
def test_radii_against_circles(name, w):
    """The same radii and center as `circles`, on a tilted gear."""
    gear = ROUND[name]()
    gear.placement = TILTED
    circles = gear.circles(w)
    assert gear.pitch_radius(w) == pytest.approx(circles.pitch.radius)
    assert gear.tip_radius(w) == pytest.approx(circles.tip.radius)
    assert gear.root_radius(w) == pytest.approx(circles.root.radius)
    np.testing.assert_allclose(
        gear.center_placement(w).translation, circles.pitch.center, atol=1e-9
    )
    h_o = gear.section_at(w).domain.h_limits.h_o
    face = gear.height_curve_at(h_o, w).center
    np.testing.assert_allclose(gear.face_placement(w).translation, face, atol=1e-9)


@pytest.mark.parametrize("w", [0.0, 0.4, 1.0])
@pytest.mark.parametrize("name", ALL)
def test_center_turns_with_teeth(name, w):
    """The x axis goes through the pitch point of tooth 0 (on a rack: starts there)."""
    gear = ALL[name]()
    gear.placement = TILTED
    section = gear.section_at(w)
    pitch_point = section.domain.bend.u2c(np.zeros(3)) * section.scale * gear.scale
    unit = section.placement(section.domain.bend.u2c(np.zeros(3)) * section.scale)
    expected = gear.transform()(unit)
    np.testing.assert_allclose(
        gear.center_placement(w)(pitch_point), expected, atol=1e-9
    )


@pytest.mark.parametrize("name", ALL)
def test_default_is_the_anchor(name):
    """Without w: the anchor section, which is where the gear itself is placed."""
    gear = ALL[name]()
    gear.placement = TILTED
    anchor = getattr(gear.nominal, "anchor", 0.0)
    assert gear.reference_w == anchor
    assert_same(gear.center_placement(), gear.placement)
    assert_same(gear.face_placement(), gear.face_placement(anchor))
    np.testing.assert_allclose(gear.center, gear.placement.translation)
    for radius in (gear.pitch_radius, gear.tip_radius, gear.root_radius):
        assert radius() == radius(anchor)


def test_default_outline_is_at_the_anchor():
    gear = SpurGear(16, module=2, width=10, anchor=0.3)
    gear.placement = Placement(z=4)
    assert gear.boundary_wires()[0].center().Z == pytest.approx(4)
    assert gear.boundary_wires(0)[0].center().Z == pytest.approx(1)


@pytest.mark.parametrize("name", RACKS)
def test_rack(name):
    gear = RACKS[name]()
    assert gear.pitch_radius() == gear.tip_radius() == gear.root_radius() == np.inf
    assert gear.pitch_angle == 0
    assert_same(gear.face_placement(1), gear.center_placement(1))


def test_ring():
    ring = SpurRingGear(60, module=2, width=10)
    assert ring.pitch_radius() == pytest.approx(60)
    assert ring.tip_radius() < ring.pitch_radius() < ring.root_radius()
    assert ring.pitch_angle == pytest.approx(2 * np.pi / 60)


def test_end_chamfer_counts():
    gear = SpurGear(16, module=2, width=10, end_chamfer=0.25)
    assert gear.tip_radius(0) < gear.tip_radius(0.5) == pytest.approx(18)


def test_nominal():
    gear = HelicalGear(16, module=2, width=10, helix_angle=BETA)
    assert (gear.number_of_teeth, gear.module, gear.width) == (16, 2, 10)
    assert gear.scale == pytest.approx(2 / np.cos(BETA))


def test_against_part():
    gear = SpurGear(16, module=2, width=10, anchor=0.5)
    box = gear.build_part().bounding_box()
    assert box.max.X == pytest.approx(gear.tip_radius(), abs=1e-4)
    assert box.max.Z == pytest.approx(gear.center_location(1).position.Z, abs=1e-4)


@pytest.mark.parametrize("name", ALL)
def test_build_circles(name):
    """Edges with the same names, that a Compound doesn't take over."""
    gear = ALL[name]()
    gear.placement = TILTED
    circles, edges = gear.circles(1), gear.build_circles(1)
    assert (circles.base is None) == (
        name in RACKS or "cycloid" in name or "bevel" in name
    )
    names = [
        n for n in ("tip", "pitch", "root", "outside", "base") if getattr(circles, n)
    ]
    assert [child.label for child in edges.compound().children] == names
    for n in names:
        curve, edge = getattr(circles, n), getattr(edges, n)
        assert edge.length == pytest.approx(curve.length)
        assert edge.parent is None
        if name in ROUND:
            assert edge.radius == pytest.approx(curve.radius)
            np.testing.assert_allclose(tuple(edge.arc_center), curve.center, atol=1e-9)


@pytest.mark.parametrize("name", ["ring", "helical ring", "cycloid ring"])
def test_outside_circle_of_a_ring(name):
    gear = ROUND[name]()
    radius = gear.circles(0.5).outside.radius
    assert radius > gear.root_radius(0.5)
    box = gear.build_part().bounding_box()
    assert box.max.X == pytest.approx(radius, abs=1e-4)


@pytest.mark.parametrize("w", [0, 1])
def test_outside_circle_of_a_bevel(w):
    """The edge of the flat part of the end face."""
    gear = ROUND["bevel"]()
    circle = gear.circles(w).outside
    flat = gear.build_part().faces().filter_by(GeomType.PLANE)
    assert len(flat) == 2
    face = min(flat, key=lambda f: abs(f.center().Z - circle.center[2]))
    assert face.center().Z == pytest.approx(circle.center[2], abs=1e-6)
    assert face.area == pytest.approx(np.pi * circle.radius**2, rel=1e-6)


def test_outside_line_of_a_rack():
    gear = RACKS["rack"]()
    box = gear.build_part().bounding_box()
    line = gear.circles(0).outside
    assert line(0.5)[0] == pytest.approx(box.min.X, abs=1e-6)


def test_circles_default_to_the_anchor():
    gear = HelicalGear(16, module=2, width=10, anchor=0.5)
    assert gear.circles().tip.center[2] == pytest.approx(0)
    assert gear.circles(1).tip.center[2] == pytest.approx(5)
