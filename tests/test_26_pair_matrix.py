"""Matrix of gear pairs: do the teeth mesh, and are the solids right.

Every case is a pair or a planetary set as a user makes it, with a mix of options. Its
gears turn through one pitch by the ratio of their teeth, and the play between the
flanks is measured all along:

- without backlash the teeth touch on both sides: no overlap and no gap,
- with backlash there is as much play as asked for, on the sides that `bias` says,
- the pairs of teeth in contact are counted, and give the contact ratio.

First on the exact profiles, then on the finished solids. The solids also have to be
valid and have the volume of the exact sections. The expected play comes from the
inputs, not from the mesh classes.

Teeth that interfere by design are not in the matrix, the library doesn't prevent them:
plain roots on less than 20 teeth, and long ring teeth on a small pinion.

The matrix is slow: ``pytest -m slow -n auto``. A few tests of the measurement itself
run by default. The measuring is in pair_checks.py.

All combinations of the main options are in the matrix. The others (`side_options`) are
drawn for each case. The draw depends on the name of the case only, so it stays the same
when others are added.
"""

import itertools
import zlib
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import pytest
from pair_checks import measure_play, volume_deviation

from py_gearworks.engine import Placement
from py_gearworks.output import cad
from py_gearworks.pairs import (
    BevelGearPair,
    CycloidGearPair,
    CycloidPlanetarySet,
    CycloidRingPair,
    HelicalGearPair,
    HelicalPlanetarySet,
    HelicalRackPair,
    HelicalRingPair,
    SpurGearPair,
    SpurPlanetarySet,
    SpurRackPair,
    SpurRingPair,
)
from py_gearworks.pairs.involute import InvoluteTargets
from py_gearworks.pairs.planetary import PlanetarySet
from py_gearworks.presets import SpurGear

STEPS = 12
"""Positions of the gears within one pitch."""
EXACT_TOL = 1e-4
"""Overlap or gap of the exact profiles, in modules. The outlines are polygons."""
SOLID_TOL = 5e-4
"""Overlap or gap of the solids, in modules. Two gears with a fit tolerance of 1e-4."""
VOLUME_TOL = 1e-4
"""Mean deviation of the tooth surfaces of a solid, in modules. The fit tolerance."""
RATIO_TOL = 2 / STEPS + 0.02
"""Of the contact ratio, it is counted in steps. The flanks of a ring and a large pinion
are nearly parallel, they still seem to touch a step too long."""
MIDDLE = 0.49
"""Where crowned teeth touch. Next to the middle, a herringbone has an edge there."""


# --- cases ------------------------------------------------------------------------


@dataclass
class Case:
    """Class and inputs of a pair or a planetary set."""

    name: str
    cls: type
    teeth: tuple[int, ...]
    inputs: dict[str, Any]

    def make(self):
        return self.cls(self.teeth, **self.inputs)


TIPS = {"": {}, "tipfillet": {"tip_fillet": 0.2}, "tipchamfer": {"tip_chamfer": 0.15}}
SMALL_TIPS = {  # narrow tooth tips have no space for more
    "": {},
    "tipfillet": {"tip_fillet": 0.1},
    "tipchamfer": {"tip_chamfer": 0.1},
}
HELICES = {
    "spur": None,
    "helix17": {"helix_angle": 0.3},
    "helix-32": {"helix_angle": -0.55},
    "herringbone": {"helix_angle": 0.4, "herringbone": True},
}
CYCLOID_HELICES = {k: v or {} for k, v in HELICES.items() if k != "helix-32"}
SPIRALS = {
    "straight": {},
    "skew": {"spiral_angle": 0.3},
    "spiral": {"spiral_angle": -0.6, "trace_curvature": -0.05},
}


def side_options(name, cls):
    """Draw the options that don't get all combinations."""
    rng = np.random.default_rng(zlib.crc32(name.encode()))
    module = rng.choice([0.5, 2.0])
    options = {
        "module": float(module),
        "width": float(module * rng.choice([3, 6])),
        "placement": Placement(1, 2, 3, *rng.uniform(-3, 3, 3)),
        "direction": rng.normal(size=3),
        "bias": float(rng.choice([0, 0.5, 1, -1])),
        "backlash": [0.0, 0.0, 0.1][rng.integers(3)],
        "crowning": [0.0, 0.0, 0.0, 0.02][rng.integers(4)],
    }
    if cls not in (CycloidGearPair, CycloidRingPair, CycloidPlanetarySet):
        options["pressure_angle"] = np.radians([20, 20, 25][rng.integers(3)])
        if cls is not BevelGearPair:
            options["end_chamfer"] = [0.0, 0.0, 0.0, 0.15][rng.integers(4)]
        if options["backlash"] == 0 and issubclass(cls.TARGETS, InvoluteTargets):
            # full teeth, the default ones are thinner to fit the default backlash
            options["thinning"] = 0
    return options


def product(kind, cls, **axes):
    """Cases of all combinations of the axes. Each axis: name of a value -> inputs."""
    for names in itertools.product(*axes.values()):
        inputs = [axis[name] for axis, name in zip(axes.values(), names, strict=True)]
        merged = {}
        for part in inputs:
            merged |= part or {}
        teeth = merged.pop("teeth")
        name = "-".join([kind, *filter(None, names)])
        actual = cls[None not in inputs] if isinstance(cls, tuple) else cls
        yield Case(name, actual, teeth, side_options(name, actual) | merged)


def teeth(*pairs):
    return {"x".join(map(str, z)): {"teeth": z} for z in pairs}


def values(name, **named):
    return {key: {name: value} for key, value in named.items()}


def gear_cases():
    """Two external gears."""
    cls = (SpurGearPair, HelicalGearPair)
    shifts = values(
        "profile_shift", x0=0, x3_0=(0.3, 0), x3_n3=(0.3, -0.3), x2_4=(0.2, 0.4)
    )
    common = {"shift": shifts, "helix": HELICES}
    small = teeth((8, 52), (13, 21))
    large = teeth((20, 20), (25, 52), (34, 121), (62, 25))
    # plain roots only from 20 teeth on, smaller gears need the undercut
    roots = values("root_fillet", gen=None)
    yield from product("gears", cls, z=small, root=roots, tip=SMALL_TIPS, **common)
    roots |= values("root_fillet", sharp=0, fillet=0.2)
    yield from product("gears", cls, z=large, root=roots, tip=TIPS, **common)
    # few teeth, made possible by a large shift
    extreme = {"10x35": {"teeth": (10, 35), "profile_shift": (0.8, 0)}}
    yield from product("gears", cls, z=extreme, helix=HELICES)


def ring_cases():
    """A pinion in a ring."""
    cls = (SpurRingPair, HelicalRingPair)
    shifts = values("profile_shift", x0=0, x3_n3=(0.3, -0.3))
    small_shifts = shifts | values("profile_shift", x2_1=(0.2, 0.1))
    large_shifts = shifts | values("profile_shift", xn2_4=(-0.2, 0.4))
    # Shorter ring teeth, long ones reach past the end of the involute of the pinion.
    small, large = teeth((13, 60), (20, 50)), teeth((25, 121), (40, 60))
    small["13x60"]["addendum_coefficient"] = (1, 0.6)
    small["20x50"]["addendum_coefficient"] = (1, 0.8)
    large["40x60"]["addendum_coefficient"] = (1, 0.9)
    roots = values("root_fillet", gen_sharp=(None, 0), gen_fillet=(None, 0.2))
    common = {"root": roots, "tip": SMALL_TIPS, "shift": small_shifts, "helix": HELICES}
    yield from product("ring", cls, z=small, **common)
    roots = roots | values("root_fillet", sharp=0, fillet=0.2)
    common = {"root": roots, "tip": TIPS, "shift": large_shifts, "helix": HELICES}
    yield from product("ring", cls, z=large, **common)


def rack_cases():
    """A pinion and a rack."""
    cls = (SpurRackPair, HelicalRackPair)
    common = {"shift": values("profile_shift", x0=0, x3=0.3), "helix": HELICES}
    small, large = teeth((8, 12), (13, 13)), teeth((25, 12), (62, 15))
    roots = values("root_fillet", gen=(None, 0.2))
    yield from product("rack", cls, z=small, root=roots, tip=SMALL_TIPS, **common)
    roots |= values("root_fillet", sharp=0, fillet=0.2)
    yield from product("rack", cls, z=large, root=roots, tip=TIPS, **common)


def cycloid_cases():
    """Cycloid gears and rings. The rolling radii are fractions of the pitch radii."""
    for kind, cls, all_teeth in (
        ("cycloid", CycloidGearPair, ((8, 30), (13, 21), (25, 52), (62, 121))),
        ("cycloid_ring", CycloidRingPair, ((8, 40), (13, 60), (25, 52), (40, 121))),
    ):
        for z1, z2 in all_teeth:
            rolling = {}
            for name, part in (("radial", 0.5), ("roll.35", 0.35)):
                radius1 = part * z1 / 2
                radius2 = part * z2 / 2
                if cls is CycloidRingPair:
                    # on the outside of both, together at most the center distance
                    radius2 = min(2.0, (z2 - z1) / 2 - radius1)
                rolling[name] = {"rolling_radius": (radius1, radius2)}
            yield from product(
                kind,
                cls,
                z=teeth((z1, z2)),
                rolling=rolling,
                root=values("root_fillet", sharp=0, fillet=0.2),
                tip=SMALL_TIPS if z1 < 20 else TIPS,
                helix=CYCLOID_HELICES,
            )


def bevel_cases():
    """Two bevel gears. The pitch cone of the larger one is flat at most."""
    shafts = {f"shaft{a}": {"shaft_angle": np.radians(a)} for a in (60, 90)}
    common = {
        "shift": values("profile_shift", x0=0, x3_n3=(0.3, -0.3)),
        "shaft": shafts,
        "trace": SPIRALS,
    }
    small, large = teeth((8, 30), (13, 21)), teeth((20, 20), (25, 52), (62, 25))
    roots = values("root_fillet", gen=None)
    cls = BevelGearPair
    yield from product("bevel", cls, z=small, root=roots, tip=SMALL_TIPS, **common)
    roots |= values("root_fillet", sharp=0, fillet=0.2)
    yield from product("bevel", cls, z=large, root=roots, tip=TIPS, **common)
    common["shaft"] = {"shaft110": {"shaft_angle": np.radians(110)}}
    equal = teeth((20, 20))
    yield from product("bevel", cls, z=equal, root=roots, tip=TIPS, **common)


def planetary_cases():
    """Sun, planets and ring. All planets are checked, with both of their meshes."""
    cls = (SpurPlanetarySet, HelicalPlanetarySet)
    sets = teeth((20, 20, 60), (21, 20, 61), (18, 20, 60))
    for inputs in sets.values():
        inputs["addendum_coefficient"] = (1, 1, 0.9)
    # one tooth less than the space for it, made up with profile shifts
    sets["18x20x60"] |= {"profile_shift": (0.4, None, -0.2), "number_of_planets": 4}
    tips = {k: SMALL_TIPS[k] for k in ("", "tipfillet")}
    yield from product("planetary", cls, z=sets, tip=tips, helix=HELICES)

    sets = teeth((12, 18, 48), (20, 16, 52))
    for inputs in sets.values():
        inputs |= {"rolling_radius_planet": 4.0, "rolling_radius_sun": 2.5}
    cls = CycloidPlanetarySet
    yield from product("cycloid_set", cls, z=sets, tip=tips, helix=CYCLOID_HELICES)


CASES = [
    *gear_cases(),
    *ring_cases(),
    *rack_cases(),
    *cycloid_cases(),
    *bevel_cases(),
    *planetary_cases(),
]


# --- checks -----------------------------------------------------------------------


@dataclass
class Mesh:
    """Two gears of a case that mesh."""

    name: str
    gears: tuple
    parts: tuple
    ratio: float
    """The contact ratio from the library."""
    section_positions: Callable
    bias: float
    """Of gear 2, whichever is turned."""


def meshes_of(stage):
    """All meshes of a pair or a planetary set."""
    bias = stage.targets.bias
    if not isinstance(stage, PlanetarySet):
        positions = stage._mesh.section_positions
        ratio = stage.contact.transverse_ratio(MIDDLE)
        parts = stage.build_parts()
        return [Mesh("", stage.gears(), parts, ratio, positions, bias)]
    sun, planets, ring = stage.gears()
    sun_part, planet_parts, ring_part = stage.build_parts()
    z_sun, z_planet, z_ring = (g.number_of_teeth for g in (sun, planets[0], ring))
    # A turned planet stops at the mesh where its pitch circle is larger.
    radii = np.array([1 / (z_sun + z_planet), 1 / (z_ring - z_planet)])
    bias_sun, bias_ring = bias * radii / radii.max()
    meshes = []
    for i, (planet, part) in enumerate(zip(planets, planet_parts, strict=True), 1):
        for name, gears, parts, result, own_bias in (
            (
                "sun - planet",
                (sun, planet),
                (sun_part, part),
                stage.sun_planet,
                bias_sun,
            ),
            # the planet is gear 1 here, the ring would turn the other way
            (
                "planet - ring",
                (planet, ring),
                (part, ring_part),
                stage.planet_ring,
                -bias_ring,
            ),
        ):
            ratio = result.contact.transverse_ratio(MIDDLE)
            positions = result._mesh.section_positions
            meshes.append(
                Mesh(f"{name} {i}: ", gears, parts, ratio, positions, own_bias)
            )
    return meshes


def expected_play(gear1, gear2, backlash, bias=0.0, helix_angle=0.0):
    """Play ahead and behind in modules, and the radius where it is an arc.

    The backlash coefficient is measured on the operating pitch circle, in the normal
    section. `bias` turns gear 2 until it touches.
    """
    kappa2 = gear2.section.domain.bend.kappa
    relative = gear1.placement.invert() * gear2.placement
    z1, z2 = gear1.number_of_teeth, gear2.number_of_teeth
    if kappa2 == 0 or gear1.section.domain.gamma:
        radius = z1 / 2 * gear1.scale
    else:
        distance = np.hypot(relative.x, relative.y)
        radius = distance * z1 / (z2 - z1 if kappa2 < 0 else z1 + z2)
    half = backlash / np.cos(helix_angle) / 2
    # gear 2 pushes gear 1 the other way, a ring the same way
    push = bias if kappa2 < 0 else -bias
    return half * (1 + push), half * (1 - push), radius


def play_problems(play, ahead, behind, tol, contact_ratio, what):
    """Compare measured with expected play, in words."""
    problems = []
    for side, measured, expected in (
        ("ahead", play.ahead, ahead),
        ("behind", play.behind, behind),
    ):
        error = measured - expected
        where = f"{what}, {side} of the teeth of gear 1"
        if error.min() < -tol:
            steps = np.count_nonzero(error < -tol)
            kind = "teeth overlap" if measured.min() < -tol else "too little play"
            problems.append(
                f"{where}: {kind}, {-error.min():.2g} modules, at {steps} of "
                f"{len(error)} steps"
            )
        # less than one pair of teeth in contact: they lose it for a while
        loosest = error.max() if contact_ratio >= 1 else error.min()
        if loosest > tol:
            steps = np.count_nonzero(error > tol)
            problems.append(
                f"{where}: gap or too much play, {loosest:.2g} modules, at {steps} of "
                f"{len(error)} steps"
            )
    return problems


def solid_problems(gear, part):
    what = f"solid with {gear.number_of_teeth} teeth"
    if not cad.is_valid(part) or len(part.solids()) != 1:
        return [f"{what}: not a valid single solid"]
    deviation = volume_deviation(gear, part)
    if abs(deviation) > VOLUME_TOL:
        return [
            f"{what}: the volume is off, as if the teeth were {deviation:.2g} modules "
            "too high"
        ]
    return []


def mesh_problems(mesh, inputs):
    """Problems of the exact profiles and of the solids of one mesh."""
    helix_angle = inputs.get("helix_angle", 0.0)
    ahead, behind, radius = expected_play(
        *mesh.gears, inputs["backlash"], mesh.bias, helix_angle
    )

    def play(w, parts=None):
        positions = mesh.section_positions(w)
        return measure_play(*mesh.gears, *positions, radius, parts, STEPS)

    exact = play(MIDDLE)
    what = f"{mesh.name}exact profiles"
    problems = play_problems(exact, ahead, behind, EXACT_TOL, mesh.ratio, what)
    if abs(exact.contact_ratio - mesh.ratio) > RATIO_TOL:
        problems.append(
            f"{mesh.name}contact ratio is {mesh.ratio:.3f}, counted "
            f"{exact.contact_ratio:.3f}"
        )
    # crowned teeth only touch in the middle
    for w in (MIDDLE,) if inputs["crowning"] else (0.1, 0.9):
        measured = play(w, mesh.parts)
        what = f"{mesh.name}solids at w = {w}"
        problems += play_problems(measured, ahead, behind, SOLID_TOL, mesh.ratio, what)
    return problems


def check_case(case):
    """All checks of one case. Returns a list of problems."""
    meshes = meshes_of(case.make())
    problems = []
    # of a planetary set: sun, planet, planet, ring
    solids = [pair for m in meshes[:2] for pair in zip(m.gears, m.parts, strict=True)]
    for gear, part in solids:
        problems += solid_problems(gear, part)
    for mesh in meshes:
        problems += mesh_problems(mesh, case.inputs)
    return problems


LIMITS = (
    # tip fillet or chamfer too large for a pointed tooth
    "Up to half of it is supported",
    # some end chamfers on plain roots, see "topology" in TODO.md
    "The profile changes topology along the width",
)
"""Of the library, the message of a NotImplementedError. These cases are skipped."""


@pytest.mark.slow
@pytest.mark.parametrize("case", CASES, ids=lambda case: case.name)
def test_pair(case):
    try:
        problems = check_case(case)
    except NotImplementedError as error:
        if any(limit in str(error) for limit in LIMITS):
            pytest.skip(str(error)[:60])
        raise
    if problems:
        pytest.fail("\n".join([*problems, repr(case.make())]), pytrace=False)


# --- the measurement itself -------------------------------------------------------

SAMPLES = {
    "spur": SpurGearPair((25, 34), 2, 5, thinning=0, backlash=0),
    "ring": HelicalRingPair(
        (20, 60), 2, 5, helix_angle=0.3, thinning=0, backlash=0
    ),
    "rack": SpurRackPair((25, 12), 2, 5, thinning=0, backlash=0),
    "cycloid": CycloidGearPair((13, 21), 2, 5, backlash=0),
    "bevel": BevelGearPair((20, 30), 2, 5, spiral_angle=0.4, backlash=0),
}


@pytest.mark.parametrize("pair", SAMPLES.values(), ids=SAMPLES)
@pytest.mark.parametrize("arc", [0.001, -0.3])
def test_measures_a_known_error(pair, arc):
    """Gear 1 turned out of its place: overlap on one side, a gap on the other."""
    gear1, gear2 = pair.gears()
    positions = pair._mesh.section_positions(MIDDLE)
    radius = expected_play(gear1, gear2, 0.0)[2]
    gear1.placement = gear1.placement * Placement(yaw=arc * gear1.module / radius)
    play = measure_play(gear1, gear2, *positions, radius, steps=3)
    np.testing.assert_allclose(play.ahead, -arc, atol=EXACT_TOL)
    np.testing.assert_allclose(play.behind, arc, atol=EXACT_TOL)


@pytest.mark.parametrize(("root_fillet", "overlaps"), [(None, False), (0, True)])
def test_measures_interference(root_fillet, overlaps):
    """8 teeth need the undercut, a rack cuts into their plain root."""
    pair = SpurRackPair(
        (8, 10), 2, 5, thinning=0, backlash=0, root_fillet=(root_fillet, 0)
    )
    gears = pair.gears()
    radius = expected_play(*gears, 0.0)[2]
    play = measure_play(*gears, *pair._mesh.section_positions(0.5), radius)
    assert (play.ahead.min() < -0.01) == overlaps
    assert (play.behind.min() < -0.01) == overlaps


def test_measures_a_wrong_solid():
    """Teeth that are too thin for the exact sections."""
    gear, thinner = (SpurGear(20, module=2, width=5, thinning=t) for t in (0, 0.002))
    assert abs(volume_deviation(gear, gear.build_part())) < VOLUME_TOL
    assert volume_deviation(gear, thinner.build_part()) < -2 * VOLUME_TOL
