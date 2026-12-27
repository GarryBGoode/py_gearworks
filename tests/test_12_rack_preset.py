"""SpurRack and HelicalRack presets (presets/rack.py)."""

import build123d as bd
import numpy as np
import pytest

import py_gearworks.wrapper as old
from py_gearworks.defs import PI
from py_gearworks.engine import Placement
from py_gearworks.fit_defs import FIT_TOLERANCE
from py_gearworks.output import cad
from py_gearworks.output.spline import fit_gear
from py_gearworks.presets import (
    HelicalGear,
    HelicalRack,
    RackNominal,
    SpurGear,
    SpurRack,
)

BETA = 0.4


# --- nominal ----------------------------------------------------------------------


@pytest.mark.parametrize(("n", "start"), [(1, -0.5), (2, -0.5), (7, -3.5), (8, -3.5)])
def test_tooth_range_centers_a_tooth(n, start):
    """A tooth on the origin; an even count puts the extra tooth to +p (old rule)."""
    tooth_range = RackNominal(n).domain.range
    assert tooth_range.start == start
    assert tooth_range.span == n


def test_limits_are_normal_lengths():
    rack = HelicalRack(5, 2, helix_angle=BETA, rim_thickness=1.5)
    limits = rack.section.domain.h_limits
    lengths = rack.scale * np.array([limits.h_a, limits.h_d, limits.h_o])
    np.testing.assert_allclose(lengths, 2 * np.array([1, -1.2, -2.7]))


@pytest.mark.parametrize(
    ("kwargs", "error"),
    [
        (dict(root_fillet=None), ValueError),
        (dict(profile_shift=0.1), ValueError),
        (dict(rim_thickness=0), ValueError),
        (dict(rim_thickness=0.2, end_chamfer=0.3, width=5), ValueError),
        (dict(end_length=-1), ValueError),
        (dict(number_of_teeth=4.5), NotImplementedError),
    ],
)
def test_nominal_validation(kwargs, error):
    with pytest.raises(error):
        RackNominal(**{"number_of_teeth": 5, **kwargs})


# --- spline data ------------------------------------------------------------------


def test_rack_spline_labels():
    rack = SpurRack(5, end_length=1.0, root_fillet=0.3)
    data = fit_gear(rack, rack.width_sampling())
    assert len(data.loops) == 1
    labels = data.loops[0].labels
    primaries = [label for label in labels if label.startswith("primary[0]@")]
    assert primaries == [f"primary[0]@{k}" for k in range(-2, 3)]
    # closure: side to the end, constant-p end, back, constant-p end, end to side
    assert sum(label.startswith("closure") for label in labels) == 5
    assert cad.is_prismatic(data)


# --- solids -----------------------------------------------------------------------

FILLETS = dict(root_fillet=0.3, tip_fillet=0.1)
ANGLES = dict(pressure_angle=0.4, dedendum_coefficient=1.4)
OLD_CASES = {
    "odd": (SpurRack(7, width=3), lambda: old.InvoluteRack(7, height=3)),
    "even_module2": (
        SpurRack(8, 2, 6),
        lambda: old.InvoluteRack(8, height=6, module=2),
    ),
    "fillets": (
        SpurRack(6, width=2, **FILLETS),
        lambda: old.InvoluteRack(6, height=2, **FILLETS),
    ),
    "pressure_angle": (
        SpurRack(3, width=2, **ANGLES),
        lambda: old.InvoluteRack(3, height=2, **ANGLES),
    ),
    # the old helix angle has the opposite sign, and the old rim is one transverse
    # module thick
    "helical": (
        HelicalRack(7, 2, 6, helix_angle=-BETA, rim_thickness=1 / np.cos(BETA)),
        lambda: old.HelicalRack(7, height=6, module=2, helix_angle=BETA),
    ),
    "herringbone": (
        HelicalRack(
            7, 2, 6, helix_angle=-BETA, rim_thickness=1 / np.cos(BETA), herringbone=True
        ),
        lambda: old.HelicalRack(
            7, height=6, module=2, helix_angle=BETA, herringbone=True
        ),
    ),
}


@pytest.mark.parametrize(("rack", "ref"), OLD_CASES.values(), ids=OLD_CASES.keys())
def test_matches_old_wrapper(rack, ref):
    part, expected = rack.build_part(), ref().build_part()
    assert cad.is_valid(part)
    assert part.volume == pytest.approx(expected.volume, rel=1e-8)
    assert (part - expected).volume + (expected - part).volume < 1e-6


@pytest.mark.parametrize(
    "rack",
    [
        SpurRack(1, width=5, tip_chamfer=0.1),
        SpurRack(4, 2, 10, crowning=0.02, end_chamfer=0.2, end_length=0.5),
        HelicalRack(4, 2, 10, crowning=0.02, end_chamfer=0.2, root_fillet=0.2),
        HelicalRack(4, 2, 10, crowning=0.02, herringbone=True, thinning=0.05),
    ],
    ids=["single_tooth", "spur_all", "helical_all", "herringbone"],
)
def test_solid(rack):
    """Valid, the outline lies on it, and it has the volume of the sections."""
    part = rack.build_part()
    assert cad.is_valid(part)
    shell = bd.Compound(part.faces())
    for w in (0.0, 0.3, 0.8):
        points = rack.boundary_at(w)[0](np.linspace(0, 1, 201))
        dist = max(shell.distance_to(bd.Vector(*p)) for p in points)
        assert dist < FIT_TOLERANCE * rack.scale

    def area(w):
        x, y = rack.boundary_at(w)[0](np.linspace(0, 1, 4001))[:, :2].T
        return 0.5 * abs(np.dot(x[:-1], y[1:]) - np.dot(x[1:], y[:-1]))

    # midpoint rule, even in the chamfers
    w = (np.arange(50) + 0.5) / 50
    volume = np.mean([area(x) for x in w]) * rack.nominal.width
    assert part.volume == pytest.approx(volume, rel=1e-3)


def test_end_length_adds_root_land():
    """Each end adds a toothless block at root level: end_length * pi * depth."""
    plain = SpurRack(4).build_part().volume
    longer = SpurRack(4, end_length=0.5, rim_thickness=1.0).build_part().volume
    assert longer - plain == pytest.approx(2 * 0.5 * np.pi, rel=1e-9)


@pytest.mark.parametrize("anchor", [0.0, 0.5, 1.0])
@pytest.mark.parametrize("herringbone", [False, True])
def test_anchor(anchor, herringbone):
    rack = HelicalRack(5, 2, 10, anchor=anchor, herringbone=herringbone)
    np.testing.assert_allclose(
        rack.section_at(anchor).placement.affine_matrix, np.eye(4), atol=1e-12
    )
    box = rack.build_part().bounding_box()
    assert box.min.Z == pytest.approx(-10 * anchor, abs=1e-6)
    assert box.max.Z == pytest.approx(10 * (1 - anchor), abs=1e-6)


# --- meshing ----------------------------------------------------------------------


@pytest.mark.parametrize("herringbone", [None, False, True], ids=["spur", "hel", "her"])
def test_meshes_with_gear(herringbone):
    """The mating gear fits the rack without cutting into it.

    Thinning leaves a small gap. The same pair moved closer by more than that
    interferes, and so does the wrong helix hand.
    """
    z, module = 20, 2
    size = dict(module=module, width=10, anchor=0.5, thinning=0.01)

    def overlap(hand=-1, closer=0.0):
        if herringbone is None:
            rack, gear = SpurRack(5, **size), SpurGear(z, **size)
        else:
            helix = dict(herringbone=herringbone, **size)
            rack = HelicalRack(5, helix_angle=hand * BETA, **helix)
            gear = HelicalGear(z, helix_angle=BETA, **helix)
        r = gear.scale * z / 2 - closer
        gear.placement = Placement(x=r, yaw=PI + PI / z)
        common = rack.build_part() & gear.build_part()
        return 0.0 if common is None else common.volume

    assert overlap() == pytest.approx(0, abs=1e-6)
    assert overlap(closer=0.3) > 0.1
    if herringbone is not None:
        assert overlap(hand=1) > 0.1
