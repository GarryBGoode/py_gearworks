# Copyright 2026 Gergely Bencsik
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#     http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Parameter matrices of the presets: do pairs mesh, are solids valid.

The full matrices are marked slow, the curated subsets run by default. Cycloid bevels
and inside bevels have no preset, they are put together from engine parts
(`engine_bevel`).
"""

from dataclasses import replace

import build123d as bd
import numpy as np
import pytest
import shapely as shp
from test_18_bevel_mesh import SphereMap

from py_gearworks.defs import PI, RIGHT
from py_gearworks.engine import (
    Closure,
    CycloidToothSide,
    GearSection,
    OctoidToothSide,
    ToothRange,
)
from py_gearworks.gearmath import cone_angle_from_teeth
from py_gearworks.mesh import BevelMesh, CylindricalMesh
from py_gearworks.output import cad
from py_gearworks.paramaps import PitchSurface, spiral_bevel_paramap
from py_gearworks.presets import (
    BevelGear,
    CycloidGear,
    CycloidNominal,
    CycloidRingGear,
    CycloidRingNominal,
    HelicalGear,
    HelicalRingGear,
    InvoluteRingNominal,
    PresetGear,
)
from py_gearworks.presets.common import gear_domain, tooth_mods


def engine_bevel(nominal, cone_angle, spiral_angle=0.0):
    """Bevel gear with the tooth form of a cylindrical nominal: cycloid, or a ring."""
    gamma = cone_angle / 2
    if isinstance(nominal, (CycloidRingNominal, InvoluteRingNominal)):
        domain = replace(nominal.domain, gamma=gamma)
    else:
        domain = gear_domain(nominal, gamma)
    if isinstance(nominal, CycloidNominal):
        side = CycloidToothSide(nominal.rolling_radius_a, nominal.rolling_radius_d)
    else:
        side = OctoidToothSide(nominal.pressure_angle)
    section = GearSection(domain, side, mods=tooth_mods(nominal))
    pitch = PitchSurface.cone(domain.bend.kappa, gamma, nominal.width / nominal.module)
    law = pitch.gen_paramap() + spiral_bevel_paramap(spiral_angle, pitch, 0.0)
    return PresetGear(nominal, pitch, section, law, nominal.module)


# --- do pairs mesh ----------------------------------------------------------------


@pytest.mark.parametrize(
    "num_teeth", [8, 13, 25, 62, 121]
)  # range of teeth from low end to high-ish
@pytest.mark.parametrize("module", [0.5, 2])  # test if module is used correctly
@pytest.mark.parametrize("angle_ref", np.linspace(0, 1, 5))  # angle progression
@pytest.mark.parametrize(
    "root_fillet",
    [-1, 0, 0.1, 0.4],  # negative value for undercut, only for this test though
)
@pytest.mark.parametrize("tip_fillet", [0, 0.1, 0.4])
@pytest.mark.parametrize("conic", [False, True])
@pytest.mark.parametrize("cycloid", [False, True])
@pytest.mark.parametrize("profile_shift", [0, 0.3])
@pytest.mark.slow
def test_gear_intersect(
    num_teeth,
    module,
    angle_ref,
    root_fillet,
    tip_fillet,
    conic,
    cycloid,
    profile_shift,
):
    """Full cartesian matrix of check_gear_intersect()."""
    check_gear_intersect(
        num_teeth,
        module,
        angle_ref,
        root_fillet,
        tip_fillet,
        conic,
        cycloid,
        profile_shift,
    )


# Curated subset of the test_gear_intersect matrix: every parameter value appears at
# least once, plus the hard combinations (small z with undercut, bevel, cycloid).
# fmt: off
_INTERSECT_CURATED = [
    # num_teeth, module, angle_ref, root_fillet, tip_fillet, conic, cycloid, shift
    pytest.param(8, 2, 0.0, -1, 0.0, False, False, 0.3, id="inv-z8-undercut-shift"),
    pytest.param(13, 0.5, 0.25, 0.1, 0.1, False, False, 0, id="inv-z13-fillets"),
    pytest.param(25, 2, 0.5, 0.4, 0.4, False, False, 0.3, id="inv-z25-bigfillets-shift"),
    pytest.param(62, 0.5, 0.75, 0, 0.0, False, False, 0, id="inv-z62-sharp"),
    pytest.param(121, 2, 1.0, 0, 0.4, False, False, 0.3, id="inv-z121-tipfillet-shift"),
    pytest.param(8, 0.5, 0.5, -1, 0.1, True, False, 0, id="bevel-z8-undercut"),
    pytest.param(25, 2, 0.0, 0.1, 0.0, True, False, 0, id="bevel-z25-rootfillet"),
    pytest.param(62, 2, 0.25, 0.4, 0.4, True, False, 0, id="bevel-z62-fillets"),
    pytest.param(8, 2, 0.75, -1, 0.0, False, True, 0, id="cyc-z8-small-rc"),
    pytest.param(25, 0.5, 0.0, 0.1, 0.1, False, True, 0, id="cyc-z25-fillets"),
    pytest.param(13, 2, 1.0, 0, 0.4, True, True, 0, id="cycbevel-z13-tipfillet"),
    pytest.param(121, 0.5, 0.5, 0.4, 0.0, True, True, 0, id="cycbevel-z121-rootfillet"),
]
# fmt: on


@pytest.mark.parametrize(
    "num_teeth, module, angle_ref, root_fillet, tip_fillet, conic, cycloid, "
    "profile_shift",
    _INTERSECT_CURATED,
)
def test_gear_intersect_curated(
    num_teeth,
    module,
    angle_ref,
    root_fillet,
    tip_fillet,
    conic,
    cycloid,
    profile_shift,
):
    check_gear_intersect(
        num_teeth,
        module,
        angle_ref,
        root_fillet,
        tip_fillet,
        conic,
        cycloid,
        profile_shift,
    )


def meshing_pair(
    num_teeth, module, root_fillet, tip_fillet, conic, cycloid, profile_shift
):
    """Two gears without backlash, the second one with 52 teeth.

    Its dedendum leaves only 1e-3 modules of clearance below the root fillet.
    """
    z1, z2 = num_teeth, 52
    f0 = max(root_fillet, 0)
    helix = 0.3
    gear1 = dict(module=module, tip_fillet=tip_fillet)
    gear2 = gear1 | dict(root_fillet=f0, dedendum_coefficient=1 + f0 + 1e-3)
    cones = cone_angle_from_teeth(z1, z2)
    if cycloid:
        # the undercut value stands for small rolling circles
        rc = 0.25 if root_fillet < 0 else 0.5
        # radii of the circle in the dedendum of either gear, and in the mate's addendum
        r1, r2 = rc * z1 / 2, rc * z2 / 2
        gear1 |= dict(rolling_radius_a=r2, rolling_radius_d=r1)
        gear2 |= dict(rolling_radius_a=r1, rolling_radius_d=r2)
        if conic:
            return (
                engine_bevel(CycloidNominal(z1, **gear1), cones[0], helix),
                engine_bevel(CycloidNominal(z2, **gear2), cones[1], -helix),
            )
        return (
            CycloidGear(z1, helix_angle=helix, **gear1),
            CycloidGear(z2, helix_angle=-helix, **gear2),
        )
    if root_fillet < 0:
        gear2["root_fillet"] = None
    if conic:
        return (
            BevelGear(z1, cone_angle=cones[0], spiral_angle=helix, **gear1),
            BevelGear(z2, cone_angle=cones[1], spiral_angle=-helix, **gear2),
        )
    gear2["dedendum_coefficient"] += profile_shift / 10
    return (
        HelicalGear(z1, helix_angle=helix, profile_shift=profile_shift, **gear1),
        HelicalGear(z2, helix_angle=-helix, **gear2),
    )


def teeth_towards(gear, target, n_teeth=5):
    """Outline of a few teeth of the bottom section, the ones closest to a point.

    Points in world coordinates, shape (n, 3).
    """
    section = gear.section_at(0)
    local = gear.placement.invert()(target)
    middle = round(np.arctan2(local[1], local[0]) / gear.pitch_angle)
    teeth = ToothRange(middle - n_teeth / 2, n_teeth)
    domain = replace(section.domain, range=teeth, closure=Closure(0, 0))
    loop = replace(section, domain=domain).boundary()[0]
    t = np.linspace(0, 1, 40, endpoint=False)
    points = [
        segment(t)
        for segment in loop.transformed(gear.transform()).get_segments()
        # empty profile slots have no length, stacked points break shapely
        if np.linalg.norm(segment(1) - segment(0)) > 1e-7 * gear.scale
    ]
    return np.concatenate(points)


def check_gear_intersect(
    num_teeth,
    module,
    angle_ref,
    root_fillet,
    tip_fillet,
    conic,
    cycloid,
    profile_shift,
):
    """
    Test gears by probing intersection of two gears.
    This test creates 2 gears and moves them into meshing position.
    The test expects no intersecting area between them, while rotating one of the gears
    slightly should result in an intersecting area.
    """
    if conic or cycloid:
        profile_shift = 0  # not the same thing on bevels, and no such parameter
    gear1, gear2 = meshing_pair(
        num_teeth, module, root_fillet, tip_fillet, conic, cycloid, profile_shift
    )
    gear1.placement = replace(gear1.placement, yaw=angle_ref * 2 * PI / num_teeth)
    mesh = (BevelMesh if conic else CylindricalMesh)(gear1, gear2)
    gear2.placement = mesh.mating_placement(RIGHT)

    pitch_point = gear1.pitch_radius(0) * RIGHT
    points1, points2 = (teeth_towards(g, pitch_point) for g in (gear1, gear2))
    if conic:
        to_plane = SphereMap(mesh, RIGHT)
    else:

        def to_plane(points):
            return shp.Polygon(points[:, :2])

    def overlap(turn):
        """Area in square modules, gear 1 turned by an arc on the pitch circle."""
        angle = turn * module / gear1.pitch_radius(0)
        turned = type(gear1.placement)(yaw=angle)(points1)
        return to_plane(turned).intersection(outline2).area / module**2

    outline2 = to_plane(points2)
    assert outline2.is_valid and to_plane(points1).is_valid
    assert overlap(0) < 1e-4
    assert overlap(0.02) > 1e-3
    assert overlap(-0.02) > 1e-3


# --- solids -----------------------------------------------------------------------


@pytest.mark.parametrize("num_teeth", [8, 21, 55, 104])
@pytest.mark.parametrize("module", [0.5, 2])  # test if module is used correctly
@pytest.mark.parametrize("beta", [0, PI / 6])  # spiral angle
# negative value for undercut, only for this test though
@pytest.mark.parametrize("root_fillet", [-1, 0, 0.3])
@pytest.mark.parametrize("height", [0.5, 1.5])
@pytest.mark.parametrize("tip_fillet", [0, 0.25])
@pytest.mark.parametrize("conic", [False, True])
@pytest.mark.parametrize("cycloid", [False, True])
@pytest.mark.parametrize("inside_ring", [False, True])
@pytest.mark.slow
def test_CAD(
    num_teeth,
    module,
    beta,
    height,
    root_fillet,
    tip_fillet,
    conic,
    cycloid,
    inside_ring,
):
    """Full cartesian matrix of check_CAD()."""
    check_CAD(
        num_teeth,
        module,
        beta,
        height,
        root_fillet,
        tip_fillet,
        conic,
        cycloid,
        inside_ring,
    )


# Curated subset of the test_CAD matrix: every parameter value appears at least once,
# with emphasis on combinations the gear cases (gear_cases.py) don't cover: helical
# and cycloid rings, spiral bevels, cycloid bevels.
# fmt: off
_CAD_CURATED = [
    # num_teeth, module, beta, height, root_fillet, tip_fillet, conic, cycloid, ring
    pytest.param(8, 0.5, 0, 0.5, -1, 0, False, False, False, id="inv-z8-undercut"),
    pytest.param(21, 2, PI / 6, 1.5, 0.3, 0.25, False, False, False, id="helical-z21-fillets"),
    pytest.param(55, 0.5, PI / 6, 0.5, 0, 0.25, False, False, True, id="helical-ring-z55"),
    pytest.param(104, 2, 0, 1.5, -1, 0, False, False, True, id="ring-z104-undercut"),
    pytest.param(8, 2, PI / 6, 1.5, 0, 0.25, True, False, False, id="spiralbevel-z8"),
    pytest.param(55, 0.5, 0, 0.5, 0.3, 0, True, False, False, id="bevel-z55-rootfillet"),
    pytest.param(55, 2, PI / 6, 1.5, -1, 0.25, True, False, True, id="spiralbevel-ring-z55"),
    pytest.param(21, 0.5, PI / 6, 1.5, -1, 0, False, True, False, id="cyc-helical-z21-small-rc"),
    pytest.param(104, 2, 0, 0.5, 0.3, 0.25, False, True, True, id="cyc-ring-z104"),
    pytest.param(21, 2, 0, 0.5, 0, 0, True, True, False, id="cycbevel-z21"),
]
# fmt: on


@pytest.mark.parametrize(
    "num_teeth, module, beta, height, root_fillet, tip_fillet, conic, cycloid, "
    "inside_ring",
    _CAD_CURATED,
)
def test_CAD_curated(
    num_teeth,
    module,
    beta,
    height,
    root_fillet,
    tip_fillet,
    conic,
    cycloid,
    inside_ring,
):
    check_CAD(
        num_teeth,
        module,
        beta,
        height,
        root_fillet,
        tip_fillet,
        conic,
        cycloid,
        inside_ring,
    )


def make_gear(
    num_teeth,
    module,
    beta,
    height,
    root_fillet,
    tip_fillet,
    conic,
    cycloid,
    inside_ring,
):
    """One gear of the test_CAD matrix."""
    kwargs = dict(module=module, width=height, tip_fillet=tip_fillet)
    cone_angle = PI / 2
    if cycloid:
        # the undercut value stands for small rolling circles
        radius = (0.25 if root_fillet < 0 else 0.5) * num_teeth / 2
        kwargs |= dict(
            rolling_radius_a=radius,
            rolling_radius_d=radius,
            root_fillet=max(root_fillet, 0),
        )
        if conic:
            nominal = CycloidRingNominal if inside_ring else CycloidNominal
            return engine_bevel(nominal(num_teeth, **kwargs), cone_angle, beta)
        cls = CycloidRingGear if inside_ring else CycloidGear
        return cls(num_teeth, helix_angle=beta, **kwargs)
    if inside_ring:
        # no generated root on rings: a small fillet in its place
        kwargs["root_fillet"] = 0.1 if root_fillet < 0 else root_fillet
        if conic:
            nominal = InvoluteRingNominal(num_teeth, **kwargs)
            return engine_bevel(nominal, cone_angle, beta)
        return HelicalRingGear(num_teeth, helix_angle=beta, **kwargs)
    kwargs["root_fillet"] = None if root_fillet < 0 else root_fillet
    if conic:
        return BevelGear(num_teeth, cone_angle=cone_angle, spiral_angle=beta, **kwargs)
    return HelicalGear(num_teeth, helix_angle=beta, **kwargs)


def check_CAD(
    num_teeth,
    module,
    beta,
    height,
    root_fillet,
    tip_fillet,
    conic,
    cycloid,
    inside_ring,
):
    """Valid solid, closed outline, and the volume of the sections."""
    gear = make_gear(
        num_teeth,
        module,
        beta,
        height,
        root_fillet,
        tip_fillet,
        conic,
        cycloid,
        inside_ring,
    )
    part = gear.build_part()
    assert cad.is_valid(part)
    assert len(part.solids()) == 1

    wires = gear.boundary_wires()
    assert len(wires) == (2 if inside_ring else 1)
    assert all(wire.is_valid and wire.is_closed for wire in wires)
    assert wires[0].length > 2 * PI * gear.pitch_radius()

    if conic:
        # What the pitch cone has below its end face: flat up to h_o, outside of that a
        # sphere around the apex. The other end cuts off a similar, smaller one.
        domain = gear.section.domain
        sphere = abs(domain.R) * gear.scale
        r_o = domain.axis_distance(domain.h_limits.h_o) * gear.scale
        height_o = np.sqrt(sphere**2 - r_o**2)
        flat = PI * r_o**2 * height_o / 3
        rim = 2 * PI / 3 * sphere**3 * abs(height_o / sphere - np.cos(PI / 4))
        volume = rim if inside_ring else flat + rim
        volume *= abs(1 - gear.section_at(1).scale ** 3)
        # the teeth are not exactly half full
        rtol = 1 / num_teeth + 0.03
        assert part.volume == pytest.approx(volume, rel=rtol)
    else:
        faces = sorted((bd.Face(wire).area for wire in wires), reverse=True)
        area = faces[0] - sum(faces[1:])
        assert part.volume == pytest.approx(area * height, rel=1e-5)
