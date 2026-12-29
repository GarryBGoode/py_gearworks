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

"""Representative gear set for the M0 safety net (REWORK_PLAN section 3).

Each case is a named factory that makes a fresh gear with the presets only, so the
set survives internal refactors. Factories are used instead of gear instances because
gears are mutable (``mesh_to()`` moves them) and tests must not leak state into each
other.

Geometry snapshots, fitting metrics and the comparison with ``main`` (test_23) all
draw from this list.
Add cases here, don't define representative gears inline in individual tests.

``cone_angle`` is the full cone angle, i.e. twice the pitch cone angle. Module is 1
unless the case says otherwise.
"""

import dataclasses
from typing import Any, Callable

import build123d as bd
import pytest

from py_gearworks.defs import PI, RIGHT
from py_gearworks.engine import Placement
from py_gearworks.gearmath.basic_gearmath import (
    cone_angle_from_teeth,
    pointed_rack_height,
)
from py_gearworks.presets import (
    BevelGear,
    CycloidGear,
    HelicalGear,
    SpurGear,
    SpurRingGear,
)


@dataclasses.dataclass(frozen=True)
class GearCase:
    """A named representative gear.

    Attributes
    ----------
    name : str
        Stable identifier, used as pytest id and as snapshot key. Don't rename
        without regenerating snapshots.
    factory : Callable
        Returns a new gear object on each call.
    purpose : str
        What the case is meant to stress.
    known_issue : str
        Non-empty if the case currently produces wrong output (see TODO.md). Tests
        should xfail on it rather than snapshot a broken baseline.
    """

    name: str
    factory: Callable[[], Any]
    purpose: str
    known_issue: str = ""

    def build(self):
        """Return a fresh gear object."""
        return self.factory()


# Rack tooth becomes sharp at h = (pi/4) / tan(alpha) = 2.158 module for alpha=20deg.
_SHARP_RACK_HEIGHT = pointed_rack_height(PI / 4, 20 * PI / 180)
_SHARP_GEAR_PROFILE_SHIFT = 0.25
_SHARP_GEAR_HELIX = PI / 4

# Bevel pinion / gear pair, 90deg shaft angle.
_BEVEL_PAIR_CONE_ANGLES = cone_angle_from_teeth(12, 60)

# Roots-blower style lobes: pitch circle divided into 2*z arcs, each rolled out by one
# full turn of the rolling circle -> r_roll = r_pitch / (2*z) = m/4. Addendum and
# dedendum are the rolling circle diameter: 2 * r_roll = m/2.
_ROOTS_ROLL_RADIUS = 0.25
_ROOTS_HEIGHT_COEFF = 0.55


GEAR_CASES = [
    GearCase(
        name="herringbone_z6_sharp",
        factory=lambda: HelicalGear(
            6,
            width=4,
            helix_angle=_SHARP_GEAR_HELIX,
            herringbone=True,
            addendum_coefficient=1.1 * _SHARP_RACK_HEIGHT,
            dedendum_coefficient=_SHARP_RACK_HEIGHT,
            profile_shift=_SHARP_GEAR_PROFILE_SHIFT,
            tip_reduction=0,
        ),
        purpose=(
            "Extremely small pinion, sharp-rack tooth height, sharp tips. Deep "
            "undercut, involute and trochoid fitting, disappearing addendum and "
            "dedendum arcs. Helical, herringbone geometry."
        ),
    ),
    GearCase(
        name="spur_z10_shift_truncated",
        factory=lambda: SpurGear(10, width=2, profile_shift=0.8, tip_reduction=0.1),
        purpose=(
            "Small pinion with large profile shift, the tip would be pointed "
            "(pointed around x=0.7), so the tip reduction is active."
        ),
    ),
    GearCase(
        name="spur_z35",
        factory=lambda: SpurGear(35, width=4),
        purpose=(
            "Vanilla spur gear. Root is just below the base circle, which tests "
            "finding the undercut-involute crossover when the undercut is tiny or "
            "absent."
        ),
    ),
    GearCase(
        name="helical_z3_worm_approx",
        factory=lambda: HelicalGear(3, width=20, helix_angle=PI / 2 * 0.85, anchor=0.5),
        purpose=(
            "Large-twist helical (worm-approximation screw gear from "
            "examples.worm_approx). Stresses vertical surface fitting."
        ),
    ),
    GearCase(
        name="ring_z120_fillets",
        # a gap on the X axis, where test_23 has it
        factory=lambda: SpurRingGear(
            120,
            width=4,
            tip_fillet=0.2,
            root_fillet=0.1,
            rim_thickness=1.3,
            placement=Placement(yaw=PI / 120),
        ),
        purpose="Large ring gear with root and tip fillets.",
    ),
    GearCase(
        name="bevel_z16_undercut",
        factory=lambda: BevelGear(16, width=2),
        purpose="45deg bevel with undercut.",
    ),
    GearCase(
        name="bevel_z16_sharp_root",
        factory=lambda: BevelGear(16, width=2, root_fillet=0),
        purpose="45deg bevel without undercut or root fillet: sharp root corner.",
    ),
    GearCase(
        name="bevel_z16_fillets",
        factory=lambda: BevelGear(16, width=2, root_fillet=0.2, tip_fillet=0.1),
        purpose="45deg bevel with root and tip fillets.",
    ),
    GearCase(
        name="bevel_z60_flat",
        factory=lambda: BevelGear(60, width=4, cone_angle=_BEVEL_PAIR_CONE_ANGLES[1]),
        purpose="Large, close-to-flat bevel gear. Pair of bevel_z12_pinion.",
    ),
    GearCase(
        name="bevel_z12_pinion",
        factory=lambda: BevelGear(12, width=4, cone_angle=_BEVEL_PAIR_CONE_ANGLES[0]),
        purpose="Small, steep bevel pinion. Pair of bevel_z60_flat.",
    ),
    GearCase(
        name="cycloid_z18",
        factory=lambda: CycloidGear(
            18, width=2, rolling_radius_a=4.5, rolling_radius_d=4.5
        ),
        purpose="Regular cycloid gear (rolling circles at half pitch radius).",
    ),
    GearCase(
        name="cycloid_z3_roots",
        factory=lambda: CycloidGear(
            3,
            width=4,
            rolling_radius_a=_ROOTS_ROLL_RADIUS,
            rolling_radius_d=_ROOTS_ROLL_RADIUS,
            addendum_coefficient=_ROOTS_HEIGHT_COEFF,
            dedendum_coefficient=_ROOTS_HEIGHT_COEFF,
            tip_reduction=0,
        ),
        purpose=(
            "Roots-blower style 3-lobe cycloid. Full epi- and hypocycloid arcs, "
            "addendum and dedendum arcs vanish."
        ),
    ),
]

GEAR_CASES_BY_NAME = {case.name: case for case in GEAR_CASES}

# Paired cases, for mesh-level checks (contact ratio, intersection).
GEAR_CASE_PAIRS = [
    ("bevel_z12_pinion", "bevel_z60_flat"),
    ("spur_z10_shift_truncated", "spur_z35"),
]


def case_params(cases=GEAR_CASES):
    """Return the cases as ``pytest.param`` objects with the case name as id.

    Usage: ``@pytest.mark.parametrize("case", case_params())``.
    """
    return [pytest.param(case, id=case.name) for case in cases]


def case_params_xfail_known(cases=GEAR_CASES):
    """Like ``case_params()``, but cases with a ``known_issue`` are marked xfail.

    Use for checks the known issue breaks (e.g. solid validity).
    """
    return [
        pytest.param(
            case,
            id=case.name,
            marks=(
                [pytest.mark.xfail(reason=case.known_issue, strict=True)]
                if case.known_issue
                else []
            ),
        )
        for case in cases
    ]


def build_pair(pair):
    """Build the two gears of a ``GEAR_CASE_PAIRS`` entry, the first meshed to the
    second.

    Parameters
    ----------
    pair : tuple[str, str]
        Case names.

    Returns
    -------
    tuple
        The two gear objects.
    """
    gear1 = GEAR_CASES_BY_NAME[pair[0]].build()
    gear2 = GEAR_CASES_BY_NAME[pair[1]].build()
    gear1.mesh_to(gear2, RIGHT)
    return gear1, gear2


def pair_id(pair):
    """Pytest id of a ``GEAR_CASE_PAIRS`` entry."""
    return f"{pair[0]}--{pair[1]}"


if __name__ == "__main__":
    from ocp_vscode import show

    GAP = 5

    def _view_row(items, y):
        """Place (label, parts) groups next to each other along x, each group's
        bounding box starting where the previous one ended, centered on y."""
        shown = []
        x_cursor = 0.0
        for label, parts in items:
            bbox = parts[0].bounding_box()
            for p in parts[1:]:
                bbox = bbox.add(p.bounding_box())
            offset = bd.Vector(x_cursor - bbox.min.X, y - bbox.center().Y, 0)
            for k, p in enumerate(parts):
                p = p.translate(offset)
                p.label = f"{label}_{k}" if len(parts) > 1 else label
                shown.append(p)
            x_cursor += bbox.size.X + GAP
        return shown

    singles = []
    for case in GEAR_CASES:
        gear = case.build()
        singles.append((case.name, [gear.build_part(), *gear.boundary_wires(1)]))
    row_singles = _view_row(singles, y=0)

    pairs = []
    for pair in GEAR_CASE_PAIRS:
        gear1, gear2 = build_pair(pair)
        pairs.append(
            (
                pair_id(pair),
                [gear1.build_part(), gear2.build_part()],
            )
        )
    singles_half_height = max(
        p.bounding_box().size.Y / 2 for _, parts in singles for p in parts
    )
    pairs_half_height = max(
        p.bounding_box().size.Y / 2 for _, parts in pairs for p in parts
    )
    row_pairs = _view_row(pairs, y=-(singles_half_height + pairs_half_height + 2 * GAP))

    show(*row_singles, *row_pairs)
