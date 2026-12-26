"""InvoluteRack preset and the spline / CAD output of incomplete gears.

Straight racks are compared with the old wrapper's InvoluteRack. Curved racks
(sectors) are checked against the engine outline, and a rack bent until it closes
against the InvoluteGear it then equals.
"""

import build123d as bd
import numpy as np
import pytest

import py_gearworks.wrapper as old
from py_gearworks.engine import Placement
from py_gearworks.fit_defs import FIT_TOLERANCE
from py_gearworks.output import cad
from py_gearworks.output.spline import fit_gear
from py_gearworks.presets import CornerMode, InvoluteGear, InvoluteRack, RackNominal

CM = CornerMode


def symmetric_difference(a: bd.Part, b: bd.Part) -> float:
    return (a - b).volume + (b - a).volume


# --- nominal ----------------------------------------------------------------------


@pytest.mark.parametrize(("n", "start"), [(1, -0.5), (2, -0.5), (7, -3.5), (8, -3.5)])
def test_tooth_range_centers_a_tooth(n, start):
    """A tooth on the origin; an even count puts the extra tooth to +p (old rule)."""
    tooth_range = RackNominal(n).tooth_range
    assert tooth_range.start == start
    assert tooth_range.span == n


def test_nominal_limits():
    limits = RackNominal(5, profile_shift=0.2, rim_thickness=1.5).h_limits
    assert limits.h_a == pytest.approx(1.2)
    assert limits.h_d == pytest.approx(-1.0)
    assert limits.h_o == pytest.approx(-2.5)


@pytest.mark.parametrize(
    ("kwargs", "error"),
    [
        (dict(corner_mode=CM.UNDERCUT), NotImplementedError),
        (dict(corner_mode=CM.UNDERCUT, curvature=-0.05), NotImplementedError),
        (dict(corner_mode=CM.SHARP, root_size=0.2), ValueError),
        (dict(rim_thickness=0), ValueError),
        (dict(end_length=-1), ValueError),
        (dict(number_of_teeth=4.5), NotImplementedError),
    ],
)
def test_nominal_validation(kwargs, error):
    with pytest.raises(error):
        RackNominal(**{"number_of_teeth": 5, **kwargs})


def test_too_many_teeth_for_curvature():
    """A z=10 circle holds 10 pitches: teeth and ends beyond that are rejected."""
    InvoluteRack(10, curvature=0.2)
    with pytest.raises(ValueError):
        InvoluteRack(11, curvature=0.2)
    with pytest.raises(ValueError):
        InvoluteRack(8, curvature=0.2, end_length=1.5)


# --- spline data ------------------------------------------------------------------


def test_rack_spline_labels():
    rack = InvoluteRack(5, end_length=1.0, corner_mode=CM.FILLET, root_size=0.3)
    data = fit_gear(rack, rack.width_sampling())
    assert len(data.loops) == 1
    labels = data.loops[0].labels
    primaries = [label for label in labels if label.startswith("primary[0]@")]
    assert primaries == [f"primary[0]@{k}" for k in range(-2, 3)]
    # closure: side to the end, constant-p end, back, constant-p end, end to side
    assert sum(label.startswith("closure") for label in labels) == 5
    assert cad.is_prismatic(data)


# --- solids -----------------------------------------------------------------------


@pytest.mark.parametrize(
    ("new", "ref"),
    [
        (dict(number_of_teeth=7, width=3), dict(number_of_teeth=7, height=3)),
        (
            dict(number_of_teeth=8, width=6, module=2),
            dict(number_of_teeth=8, height=6, module=2),
        ),
        (
            dict(
                number_of_teeth=6,
                width=2,
                corner_mode=CM.FILLET,
                root_size=0.3,
                tip_size=0.1,
            ),
            dict(number_of_teeth=6, height=2, root_fillet=0.3, tip_fillet=0.1),
        ),
        (
            dict(
                number_of_teeth=3, width=2, pressure_angle=0.4, dedendum_coefficient=1.4
            ),
            dict(
                number_of_teeth=3,
                height=2,
                pressure_angle=0.4,
                dedendum_coefficient=1.4,
            ),
        ),
    ],
    ids=["odd", "even_module2", "fillets", "pressure_angle"],
)
def test_matches_old_wrapper(new, ref):
    part = InvoluteRack(**new).build_part()
    expected = old.InvoluteRack(**ref).build_part()
    assert part.is_valid
    assert part.volume == pytest.approx(expected.volume, rel=1e-8)
    assert symmetric_difference(part, expected) < 1e-6


@pytest.mark.parametrize("z", [12, 17])
def test_closed_rack_equals_gear(z):
    """Bent to curvature 2 / z with z teeth, a rack is the complete InvoluteGear."""
    kwargs = dict(width=2, corner_mode=CM.FILLET, root_size=0.3, tip_size=0.1)
    rack = InvoluteRack(z, curvature=2 / z, **kwargs).build_part()
    gear = InvoluteGear(z, **kwargs).build_part()
    assert rack.is_valid
    assert rack.volume == pytest.approx(gear.volume, rel=1e-8)
    assert symmetric_difference(rack, gear) < 1e-6


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(number_of_teeth=5, curvature=0.1),
        dict(number_of_teeth=5, curvature=-0.05, end_length=0.7),
        dict(number_of_teeth=4, curvature=0.2, end_length=0.5, corner_mode=CM.UNDERCUT),
        dict(
            number_of_teeth=6,
            end_length=1.0,
            corner_mode=CM.CHAMFER,
            tip_size=0.1,
            root_size=0.1,
        ),
        dict(number_of_teeth=1, curvature=0.3, corner_mode=CM.FILLET, root_size=0.2),
    ],
    ids=["sector", "ring_sector", "undercut_sector", "chamfer_ends", "single_tooth"],
)
def test_outline_on_solid(kwargs):
    """The engine outline lies on the solid, and the solid has its area."""
    rack = InvoluteRack(
        width=2, module=1.5, placement=Placement(y=3, yaw=0.4), **kwargs
    )
    part = rack.build_part()
    assert part.is_valid
    shell = bd.Compound(part.faces())
    loop = rack.boundary_at(0.5)[0]
    points = loop(np.linspace(0, 1, 301))
    dist = max(shell.distance_to(bd.Vector(*p)) for p in points)
    assert dist < FIT_TOLERANCE * rack.scale
    # area of the outline (shoelace on dense samples) times width
    xy = loop(np.linspace(0, 1, 20001))[:, :2]
    area = 0.5 * abs(np.dot(xy[:-1, 0], xy[1:, 1]) - np.dot(xy[1:, 0], xy[:-1, 1]))
    assert part.volume == pytest.approx(area * 2, rel=1e-4)


def test_end_length_adds_root_land():
    """Each end adds a toothless block at root level: end_length * pi * depth."""
    nominal = dict(number_of_teeth=4, width=1)
    plain = InvoluteRack(**nominal).build_part().volume
    longer = InvoluteRack(end_length=0.5, **nominal).build_part().volume
    depth = 1.0  # rim_thickness: from the root line to the back
    assert longer - plain == pytest.approx(2 * 0.5 * np.pi * depth, rel=1e-9)


# --- boundary wires ---------------------------------------------------------------


@pytest.mark.parametrize(
    ("gear", "native"),
    [
        (InvoluteRack(3, end_length=1, corner_mode=CM.FILLET, root_size=0.3), True),
        (
            InvoluteGear(
                12,
                module=2,
                width=4,
                helix_angle=0.3,
                corner_mode=CM.FILLET,
                root_size=0.3,
                placement=Placement(x=3, pitch=0.4, yaw=0.2),
            ),
            False,
        ),
        (InvoluteGear(40, inside_ring=True), False),
    ],
    ids=["rack", "helical_placed", "ring"],
)
def test_boundary_wires(gear, native):
    """Lines and arcs come out as native edges, the wires follow the outline."""
    for w in (0.0, 0.6):
        wires = gear.boundary_wires(w)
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
    ring = InvoluteGear(40, inside_ring=True)
    rim = ring.boundary_wires()[1].edges()
    assert len(rim) == 1
    assert rim[0].geom_type == bd.GeomType.CIRCLE
    assert rim[0].radius == pytest.approx(20 - ring.nominal.h_limits.h_o)
