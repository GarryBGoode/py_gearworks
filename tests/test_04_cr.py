# Copyright 2026 Gergely Bencsik
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
# http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Contact ratios of a matrix of gear pairs: mainly that the calculation runs."""

import numpy as np
import pytest

from py_gearworks.defs import LEFT
from py_gearworks.gearmath import cone_angle_from_teeth
from py_gearworks.mesh import BevelMesh, CylindricalMesh
from py_gearworks.presets import BevelGear, HelicalGear, SpurGear


def contact_ratio(gear1, gear2, w):
    conic = gear1.section.domain.gamma != 0
    mesh = (BevelMesh if conic else CylindricalMesh)(gear1, gear2)
    if not conic:
        mesh.backlash.along_line_of_action = 0.05 * gear1.module
    gear2.placement = mesh.mating_placement(LEFT, bias=1)
    return mesh.transverse_contact_ratio(w)


def test_contact_ratio_cases():
    """The representative pairs of gear_cases.py."""
    cones = cone_angle_from_teeth(12, 60)
    pairs = [
        [
            BevelGear(z, width=4, cone_angle=cone)
            for z, cone in zip((12, 60), cones, strict=True)
        ],
        [SpurGear(10, width=2, profile_shift=0.8), SpurGear(35, width=4)],
    ]
    for pair in pairs:
        assert contact_ratio(*pair, w=1.0) > 1


@pytest.mark.slow
@pytest.mark.parametrize("num_teeth_1", [8, 55])
@pytest.mark.parametrize("num_teeth_2", [21, 33])
@pytest.mark.parametrize("module", [0.5, 2])  # test if module is used correctly
@pytest.mark.parametrize("beta", [0, np.pi / 6])  # spiral angle
# negative value for undercut, only for this test though
@pytest.mark.parametrize("root_fillet", [-1, 0, 0.3])
@pytest.mark.parametrize("tip_fillet", [0, 0.25])
@pytest.mark.parametrize("conic", [False, True])
def test_contact_ratio(
    num_teeth_1,
    num_teeth_2,
    module,
    beta,
    root_fillet,
    tip_fillet,
    conic,
):
    kwargs = dict(
        module=module,
        width=3,
        root_fillet=None if root_fillet < 0 else root_fillet,
        tip_fillet=tip_fillet,
    )
    if conic:
        cones = cone_angle_from_teeth(num_teeth_1, num_teeth_2)
        gears = (
            BevelGear(num_teeth_1, cone_angle=cones[0], spiral_angle=beta, **kwargs),
            BevelGear(num_teeth_2, cone_angle=cones[1], spiral_angle=-beta, **kwargs),
        )
    else:
        gears = (
            HelicalGear(num_teeth_1, helix_angle=beta, **kwargs),
            HelicalGear(num_teeth_2, helix_angle=-beta, **kwargs),
        )
    # mainly looking for failure of calculation here, not value
    assert contact_ratio(*gears, w=1.0) > 0.1
