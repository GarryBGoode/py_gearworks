"""GearStage: inputs in `targets`, results that follow them. Mostly on SpurGearPair."""

import copy
import inspect
from dataclasses import FrozenInstanceError, fields

import numpy as np
import pytest

from py_gearworks.mesh import CylindricalMesh
from py_gearworks.output import cad
from py_gearworks.pairs import (
    BacklashValues,
    BevelGearPair,
    CycloidGearPair,
    CycloidRingPair,
    HelicalGearPair,
    HelicalRackPair,
    HelicalRingPair,
    InvoluteBacklashValues,
    SpurGearPair,
    SpurGearTargets,
    SpurRackPair,
    SpurRingPair,
)

INVOLUTE_PAIRS = [
    SpurGearPair,
    HelicalGearPair,
    SpurRackPair,
    HelicalRackPair,
    SpurRingPair,
    HelicalRingPair,
]
PAIRS = [*INVOLUTE_PAIRS, CycloidGearPair, CycloidRingPair, BevelGearPair]
every_pair = pytest.mark.parametrize("cls", PAIRS, ids=lambda cls: cls.__name__)


@pytest.fixture
def pair():
    return SpurGearPair((20, 40), 2, 5)


@pytest.fixture
def count(monkeypatch):
    """List with an item for every time the gears were generated."""
    calls = []
    original = SpurGearTargets._placed_mesh

    def counted(self):
        calls.append(1)
        return original(self)

    monkeypatch.setattr(SpurGearTargets, "_placed_mesh", counted)
    return calls


def test_results_are_the_ones_of_the_mesh(pair):
    gear1, gear2 = pair.gears()
    mesh = CylindricalMesh(gear1, gear2)
    mesh.backlash.center_distance = pair.center_distance
    assert gear2.placement.x == pytest.approx(pair.center_distance)
    assert pair.ratio == 2
    assert pair.working_pressure_angle == mesh.backlash.working_pressure_angle
    for name in ("coefficient", "normal", "angle2", "radial"):
        assert getattr(pair.backlash, name) == pytest.approx(
            getattr(mesh.backlash, name)
        )
    assert pair.contact.transverse_ratio() == pytest.approx(
        mesh.transverse_contact_ratio()
    )
    for own, expected in (
        (pair.contact.path(), mesh.path_of_contact()),
        (pair.contact.line_of_action(), mesh.line_of_action()),
    ):
        np.testing.assert_allclose(own[0](0.3), expected[0](0.3))


def test_targets_and_results_are_separate(pair):
    assert pair.targets.center_distance is None
    pair.targets.thinning = None
    assert pair.center_distance > 60
    pair.targets.center_distance = 60
    assert pair.center_distance == 60
    assert pair.targets.thinning == [None, None]
    assert pair.thinning[0] == pair.thinning[1] > 0
    assert pair.backlash.coefficient == pytest.approx(0.1)


def change_module(targets):
    targets.module = 3


def change_one_shift(targets):
    targets.profile_shift[0] = 0.3


def change_direction_in_place(targets):
    targets.direction[:] = 0, 1, 0


@pytest.mark.parametrize(
    "change", [change_module, change_one_shift, change_direction_in_place]
)
def test_calculates_only_after_a_change(count, change):
    pair = SpurGearPair((20, 40), 2, 5)
    assert len(count) == 1
    _ = pair.center_distance, pair.backlash, pair.contact, pair.ratio
    assert len(count) == 1
    change(pair.targets)
    assert len(count) == 1
    _ = pair.center_distance, pair.backlash
    assert len(count) == 2


def test_errors_come_when_reading(pair):
    before = pair.center_distance
    pair.targets.tip_fillet = -1
    for _ in range(2):  # not the old value the second time either
        with pytest.raises(ValueError, match="tip_fillet"):
            _ = pair.center_distance
    pair.targets.tip_fillet = 0
    assert pair.center_distance == before


def test_results_that_were_read_dont_change(pair):
    backlash, contact = pair.backlash, pair.contact
    ratio = contact.transverse_ratio()
    pair.targets.backlash = 0.3
    assert backlash.coefficient == pytest.approx(0.1)
    assert contact.transverse_ratio() == ratio
    assert pair.contact.transverse_ratio() < ratio
    with pytest.raises(FrozenInstanceError):
        backlash.normal = 0.1


def test_gears_are_not_connected(pair):
    gear1, _ = pair.gears()
    gear1.scale = 5
    assert pair.gears()[0].scale == 2
    assert pair.center_distance < 61


def test_wrong_names_say_where_to_look(pair):
    with pytest.raises(AttributeError, match=r"set it as targets\.center_distance"):
        pair.center_distance = 60
    with pytest.raises(AttributeError, match=r"read it as targets\.module"):
        _ = pair.module
    with pytest.raises(AttributeError, match="result"):
        pair.ratio = 3
    with pytest.raises(AttributeError, match="no attribute 'modul'"):
        _ = pair.modul


@every_pair
def test_results_of_every_pair(cls):
    """The same names on all of them, and equal to the ones of its mesh."""
    pair = cls((20, 50), 2, 5)
    mesh = pair._mesh
    involute = cls in INVOLUTE_PAIRS
    kind = InvoluteBacklashValues if involute else BacklashValues
    assert type(pair.backlash) is kind
    for f in fields(pair.backlash):
        value = getattr(pair.backlash, f.name)
        assert value == pytest.approx(getattr(mesh.backlash, f.name))
    assert pair.backlash.coefficient == pytest.approx(0.1)
    assert pair.ratio == (np.inf if "Rack" in cls.__name__ else 2.5)
    assert pair.contact.transverse_ratio() == mesh.transverse_contact_ratio()
    assert pair.contact.transverse_ratio() > 1
    assert (pair.contact.curves().common.line_of_action is not None) == involute
    thinning = [gear.nominal.thinning for gear in pair.gears()]
    assert list(pair.thinning) == thinning
    if cls is not BevelGearPair:
        # along the x axis, the default direction
        x = pair.gears()[1].placement.x
        assert pair.center_distance == pytest.approx(x)

    # a change of a target reaches the results, and is refused on the pair
    ratio = pair.contact.transverse_ratio()
    pair.targets.number_of_teeth[0] = 15
    assert pair.contact.transverse_ratio() != ratio
    with pytest.raises(AttributeError, match=r"targets\.module"):
        pair.module = 3


def test_results_of_some_pairs():
    bevel = BevelGearPair((20, 40), 2, 8)
    assert np.degrees(bevel.cone_angles) == pytest.approx([53.1301, 126.8699])
    bevel.targets.shaft_angle = np.pi / 3
    assert sum(bevel.cone_angles) == pytest.approx(2 * np.pi / 3)
    assert not hasattr(bevel, "center_distance")

    rack = SpurRackPair((20, 10), 2, 5)
    assert rack.travel_per_turn == pytest.approx(40 * np.pi)
    rack.targets.number_of_teeth[0] = 30
    assert rack.travel_per_turn == pytest.approx(60 * np.pi)

    with pytest.raises(AttributeError, match="center_distance"):
        CycloidGearPair((20, 40), 2, 5).center_distance = 61


def test_replace_all_targets(pair):
    pair.targets = SpurGearTargets((20, 50), 2, 5)
    assert pair.ratio == 2.5
    with pytest.raises(TypeError, match="SpurGearTargets"):
        pair.targets = SpurRingPair((20, 50))


@pytest.mark.parametrize("make_copy", [copy.copy, copy.deepcopy])
def test_copy(pair, make_copy):
    other = make_copy(pair)
    other.targets.number_of_teeth[1] = 60
    other.targets.direction[:] = 0, 1, 0
    assert (other.ratio, pair.ratio) == (3, 2)
    assert pair.targets.direction[0] == 1


@every_pair
def test_constructor_shows_the_inputs(cls):
    parameters = inspect.signature(cls).parameters
    assert parameters == inspect.signature(cls.TARGETS).parameters
    assert list(parameters)[:3] == ["number_of_teeth", "module", "width"]


def test_build(pair):
    assert all(cad.is_valid(part) for part in pair.build_parts())
    labels = [child.label for child in pair.build_contact_curves().compound().children]
    assert "path_of_contact_primary" in labels


def test_contact_curves_by_name(pair):
    curves, shapes = pair.contact.curves(0), pair.build_contact_curves(0)
    for i, gear in enumerate(pair.gears()):
        assert curves.circles[i].tip.radius == pytest.approx(gear.circles(0).tip.radius)
        assert shapes.circles[i].tip.radius == pytest.approx(gear.tip_radius(0))
    path, line = curves.common.path_of_contact[0], curves.common.line_of_action[0]
    assert path.length < line.length
    assert shapes.common.path_of_contact[0].length == pytest.approx(path.length)
