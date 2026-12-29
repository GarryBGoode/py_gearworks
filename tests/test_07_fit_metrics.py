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

"""Fitting accuracy regression over the representative gear set (REWORK_PLAN 5.2).

Per gear case, the summary of ``fit_metrics.build_and_measure`` is compared with a
stored baseline: deviations and tangent angles may not get worse than recorded
(with margin), and weights must stay positive. Bevel profiles: the fitted radial
error from the profile sphere is regression-checked, the exact curves must lie on
the sphere (absolute). Absolute limits from the fit targets (``fit_defs``): profile
deviation within ``PROFILE_BUDGET * FIT_TOLERANCE``, surface deviation within
``FIT_TOLERANCE``.

Baselines live in ``tests/snapshots/fit/``. Regenerate with
``pytest tests/test_07_fit_metrics.py --update-snapshots``, only when a fitting
change is intended, and say why in the commit. A failure is a finding to report.
"""

import importlib
import json
from pathlib import Path

import build123d as bd
import numpy as np
import pytest

import fit_metrics as fm
import py_gearworks.fit_defs as fit_defs
from fit_metrics import build_and_measure
from gear_cases import case_params
from py_gearworks._occt import BINDING
from test_06_snapshot import _meta

# from the binding build123d uses, OCP or nanocct
BRep_Tool = importlib.import_module(f"{BINDING}.BRep").BRep_Tool

BASELINE_DIR = Path(__file__).parent / "snapshots" / "fit"

# Metric may grow at most by this factor, plus the absolute margin.
FIT_FACTOR = 1.25
DIST_ATOL = 2e-7  # module units
ANGLE_ATOL = 2e-6  # rad
GAP_ATOL = 1e-8  # module units
EXACT_SPHERE_TOL = 1e-9  # absolute: exact bevel curves must lie on their sphere

# absolute limits, module units
ABSOLUTE_LIMITS = {
    "profile_dev_max": fit_defs.PROFILE_BUDGET * fit_defs.FIT_TOLERANCE,
    "surface_dev_max": fit_defs.FIT_TOLERANCE,
}

CHECKED = {
    "profile_dev_max": DIST_ATOL,
    "profile_sphere_max": DIST_ATOL,
    "surface_dev_max": DIST_ATOL,
    "profile_tan_max": ANGLE_ATOL,
    "join_tan_max": ANGLE_ATOL,
    "seam_tan_max": ANGLE_ATOL,
    "join_gap_max": GAP_ATOL,
}


def baseline_path(case):
    return BASELINE_DIR / f"{case.name}.json"


def write_baseline(case, report):
    BASELINE_DIR.mkdir(parents=True, exist_ok=True)
    content = {
        "meta": _meta(),
        "case": case.name,
        "summary": report["summary"],
        "optimizer": {
            k: v for k, v in report["optimizer"].items() if not k.endswith("_time")
        },
    }
    baseline_path(case).write_text(json.dumps(content, indent=1) + "\n")


def read_baseline(case):
    path = baseline_path(case)
    if not path.exists():
        pytest.fail(
            f"No fit baseline for {case.name}. Generate it with "
            "`pytest tests/test_07_fit_metrics.py --update-snapshots`."
        )
    return json.loads(path.read_text())


def compare_summary(summary, ref):
    errors = []
    for key, atol in CHECKED.items():
        limit = ref[key] * FIT_FACTOR + atol
        if summary[key] > limit:
            errors.append(
                f"{key} {summary[key]:.3e} > limit {limit:.3e} "
                f"(baseline {ref[key]:.3e} at {ref[key + '_at']}; "
                f"now at {summary[key + '_at']})"
            )
    for key, limit in ABSOLUTE_LIMITS.items():
        if summary[key] > limit:
            errors.append(
                f"{key} {summary[key]:.3e} over the fit target {limit:.3e} "
                f"(at {summary[key + '_at']})"
            )
    if summary["exact_sphere_max"] > EXACT_SPHERE_TOL:
        errors.append(
            f"exact curve off its sphere by {summary['exact_sphere_max']:.3e} "
            f"at {summary['exact_sphere_max_at']}"
        )
    if summary["weight_min"] <= 0:
        errors.append(f"non-positive weight {summary['weight_min']:.3e}")
    return errors


def _synthetic_patch():
    """Curved, twisted 4x3 rational patch with non-uniform weights."""
    rng = np.random.default_rng(1)
    u = np.linspace(0, 1, 4)[:, None]
    v = np.linspace(0, 1, 3)[None, :]
    ctrl = np.stack(
        [np.cos(v + 0.5 * u), np.sin(v + 0.5 * u), 2 * u + 0 * v], axis=2
    ) + 0.05 * rng.standard_normal((4, 3, 3))
    weights = 1 + 0.2 * rng.random((4, 3))
    return ctrl, weights


def _occt_face(ctrl, weights):
    return bd.Face.make_bezier_surface(
        [[bd.Vector(*p) for p in row] for row in ctrl], weights.tolist()
    )


def test_patch_eval_matches_occt():
    ctrl, weights = _synthetic_patch()
    surf = BRep_Tool.Surface_s(_occt_face(ctrl, weights).wrapped)
    uv = np.random.default_rng(2).random((20, 2))
    mine, _, _ = fm.ratbezier_patch(uv[:, 0], uv[:, 1], ctrl, weights)
    occt = np.array([[p.X(), p.Y(), p.Z()] for p in (surf.Value(u, v) for u, v in uv)])
    np.testing.assert_allclose(mine, occt, atol=1e-12)


def test_projection_matches_brep_distance():
    """Includes points off the extrapolated surface beyond the patch edges. Their
    closest point is on the boundary, where a plain clamped Gauss-Newton step
    stalls."""
    ctrl, weights = _synthetic_patch()
    face = _occt_face(ctrl, weights)
    rng = np.random.default_rng(3)
    uv = rng.uniform(-0.2, 1.2, (40, 2))
    base, su, sv = fm.ratbezier_patch(uv[:, 0], uv[:, 1], ctrl, weights)
    normal = np.cross(su, sv)
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    points = base + 1e-3 * rng.standard_normal((40, 1)) * normal
    u, v = fm.project_to_patch(points, ctrl, weights)
    mine = np.linalg.norm(fm.ratbezier_patch(u, v, ctrl, weights)[0] - points, axis=1)
    brep = np.array([face.distance_to(bd.Vector(*p)) for p in points])
    np.testing.assert_allclose(mine, brep, atol=1e-9)


@pytest.mark.parametrize("case", case_params())
def test_fit_metrics(case, update_snapshots):
    report = build_and_measure(case)
    if update_snapshots:
        write_baseline(case, report)
        pytest.skip(f"fit baseline written: {baseline_path(case).name}")

    ref = read_baseline(case)
    errors = compare_summary(report["summary"], ref["summary"])
    assert not errors, f"{case.name} fit check failed:\n  " + "\n  ".join(errors)
