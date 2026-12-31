"""Animation helper: the tracks move the built parts like the viewer does, in mesh."""

import build123d as bd
import numpy as np
import pytest

from py_gearworks.defs import UP
from py_gearworks.engine import Placement
from py_gearworks.output.animation import animate_gears, find_path
from py_gearworks.pairs import (
    BevelGearPair,
    SpurGearPair,
    SpurPlanetarySet,
    SpurRackPair,
    SpurRingPair,
)

TILT = Placement(x=3, y=-2, z=5, roll=0.4, pitch=0.3, yaw=0.2)
STAGES = {
    "spur": lambda: SpurGearPair((12, 18), width=3, placement=TILT),
    "ring": lambda: SpurRingPair((20, 50), width=3, placement=TILT),
    "rack": lambda: SpurRackPair((20, 10), width=3, direction=UP, placement=TILT),
    "bevel": lambda: BevelGearPair((15, 20), width=3, placement=TILT),
    "planetary": lambda: SpurPlanetarySet((20, 20, 60), width=3, placement=TILT),
}


class FakeAnimation:
    """Records what the one of ocp_vscode gets."""

    def __init__(self, paths):
        self.paths, self.tracks, self.speed = paths, {}, None

    def add_track(self, path, action, times, values):
        assert path in self.paths and len(times) == len(values)
        self.tracks[path] = (action, times, values)

    def animate(self, speed):
        self.speed = speed


def flat(parts):
    return [p for part in parts for p in (part if isinstance(part, tuple) else [part])]


def moved(part, action, value):
    """What three-cad-viewer does with a track value."""
    if action == "t":
        return bd.Pos(*value) * part
    # the viewer uses the location of the solid
    location = part.solid().location
    return location * bd.Rot(0, 0, value) * location.inverse() * part


@pytest.mark.parametrize("name", STAGES)
def test_gears_stay_in_mesh(name):
    stage = STAGES[name]()
    parts = flat(stage.build_parts())
    animation = animate_gears(
        stage, animation=FakeAnimation([f"/List/{part.label}" for part in parts])
    )
    assert animation.speed == 1
    assert len(animation.tracks) == len(parts)
    # a quarter pitch: with a wrong direction the teeth are half a pitch off
    placed = []
    for part in parts:
        action, times, values = animation.tracks[f"/List/{part.label}"]
        assert times[-1] == 1
        k = np.searchsorted(times, 0.25)
        placed.append(moved(part, action, values[k]))
    first, *others = placed
    meshes = [(first, others[0])]
    if name == "planetary":
        meshes = [
            (planet, mate) for planet in others[:-1] for mate in (first, placed[-1])
        ]
    for a, b in meshes:
        common = a & b
        assert common is None or sum(s.volume for s in common.solids()) < 1e-3


def test_time_and_distance():
    pair = SpurGearPair((12, 18))
    animation = animate_gears(
        pair,
        labels=("a", "b"),
        teeth=-3,
        seconds_per_tooth=0.5,
        animation=FakeAnimation(["/G", "/G/a", "/G/b"]),
    )
    action, times, values = animation.tracks["/G/a"]
    assert (action, times[-1]) == ("rz", 1.5)
    assert values[-1] == pytest.approx(-90)
    assert animation.tracks["/G/b"][2][-1] == pytest.approx(60)


def test_find_path():
    paths = ["/L", "/L/A", "/L/A/gear1", "/L/A/gear1/gear1", "/L/B", "/L/B/gear1"]
    assert find_path(paths[:4], "gear1") == "/L/A/gear1"
    assert find_path(paths, "B/gear1") == "/L/B/gear1"
    assert find_path(paths, "ear1") is None
    with pytest.raises(ValueError, match="More than one"):
        find_path(paths, "gear1")


def test_missing_parts():
    pair = SpurGearPair((12, 18))
    with pytest.warns(UserWarning, match="gear2"):
        animate_gears(pair, animation=FakeAnimation(["/gear1"]))
    with pytest.raises(ValueError, match="No shown part"):
        animate_gears(pair, animation=FakeAnimation(["/Solid"]))
