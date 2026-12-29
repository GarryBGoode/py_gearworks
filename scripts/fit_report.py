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

"""Fitting accuracy report over the representative gear set (REWORK_PLAN 5.2).

Prints one summary row per gear case. Distances are in module units, angles in
radians.

    python scripts/fit_report.py                     # all cases, summary table
    python scripts/fit_report.py spur_z35 --detail   # per segment and joins
    python scripts/fit_report.py --json report.json  # full report to a file
    python scripts/fit_report.py --sweep spur_z35    # fit parameter sweep

``--detail`` aggregates over the measured places along the width: the worst value per
segment label (profile, at the slices; surface, between them) and per tangent join.

``--sweep`` refits with ``output.spline.fit_gear`` directly (no solid), varying the
control points of the fitted profile segments (auto = ``fit_defs.recommend_n_points``
per segment, then fixed counts) at the gear's default width sampling, then the control
rows along the width, one below / above the default, and ``oversampling_ratio``, with
auto control points. Shows where the defaults sit on the error curve. Slow for twisted
gears.
"""

import argparse
import json
import sys
import time
import warnings
from pathlib import Path
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "tests"))

import fit_metrics as fm  # noqa: E402
from gear_cases import GEAR_CASES, GEAR_CASES_BY_NAME  # noqa: E402
from py_gearworks.fit_defs import (  # noqa: E402
    DEFAULT_SURFACE_FIT,
    SurfaceFitOptions,
    recommend_n_points,
)
from py_gearworks.output import spline  # noqa: E402
from py_gearworks.presets.common import VARYING_PROFILE_FIT  # noqa: E402

SUMMARY_COLUMNS = [
    ("profile_dev_max", "prof dev", "{:.2e}"),
    ("surface_dev_max", "surf dev", "{:.2e}"),
    ("profile_sphere_max", "sphere", "{:.2e}"),
    ("profile_tan_max", "prof tan", "{:.2e}"),
    ("join_tan_max", "join tan", "{:.2e}"),
    ("seam_tan_max", "seam tan", "{:.2e}"),
    ("join_gap_max", "join gap", "{:.1e}"),
    ("weight_min", "w min", "{:.3f}"),
    ("weight_max", "w max", "{:.3f}"),
]


def print_table(header, rows):
    widths = [max(len(str(x)) for x in col) for col in zip(header, *rows)]
    line = "  ".join(f"{{:<{w}}}" if i == 0 else f"{{:>{w}}}" for i, w in enumerate(widths))
    print(line.format(*header))
    print("  ".join("-" * w for w in widths))
    for row in rows:
        print(line.format(*row))


def summary_row(name, report):
    s = report["summary"]
    opt = report["optimizer"]
    not_converged = opt["profile_fits"] - opt["profile_status_counts"].get("0", 0)
    return [
        name,
        *(fmt.format(s[key]) for key, _, fmt in SUMMARY_COLUMNS),
        f"{report['build_time']:.1f}",
        f"{opt['profile_time'] + opt['surface_time']:.2f}",
        f"{not_converged}/{opt['profile_fits']}",
    ]


SUMMARY_HEADER = ["case", *(h for _, h, _ in SUMMARY_COLUMNS), "build s", "fit s", "fit !ok"]


def print_detail(name, report):
    print(f"\n== {name}")
    # None: not measured (degenerate segments are skipped in the profile metrics)
    worst = {}

    def entry(key):
        return worst.setdefault(
            key, {"dev": None, "tan": None, "sphere": None, "surf": None, "exact": False}
        )

    def fmt(x):
        return "-" if x is None else f"{x:.2e}"

    for r in report["profile_segments"]:
        w = entry((r["w_seg"], r["label"]))
        w["dev"] = max(w["dev"] or 0.0, r["dev_max"])
        w["tan"] = max(w["tan"] or 0.0, r["tan_max"])
        if r["sphere_max"] is not None:
            w["sphere"] = max(w["sphere"] or 0.0, r["sphere_max"])
        w["exact"] = r["converted_exactly"]
    for r in report["surface_patches"]:
        w = entry((r["w_seg"], r["label"]))
        w["surf"] = max(w["surf"] or 0.0, r["dev_max"])
    rows = [
        [
            str(zi),
            label + (" (exact)" if w["exact"] else ""),
            *(fmt(w[k]) for k in ("dev", "tan", "sphere", "surf")),
        ]
        for (zi, label), w in sorted(worst.items())
    ]
    print_table(["w seg", "segment", "prof dev", "prof tan", "sphere", "surf dev"], rows)

    joins = {}
    for j in report["joins"]:
        if j["tangent"]:
            key = (j["w_seg"], j["labels"])
            joins[key] = max(joins.get(key, 0.0), j["fitted"])
    seams = {(s["w_seg"], s["labels"]): s["angle_max"] for s in report["seams"]}
    if joins:
        print()
        rows = [
            [str(zi), labels, f"{ang:.2e}", f"{seams.get((zi, labels), float('nan')):.2e}"]
            for (zi, labels), ang in sorted(joins.items())
        ]
        print_table(["w seg", "tangent join", "profile", "seam"], rows)


def refit(gear, n_hz, n_extra_rows, oversampling):
    """Fit a gear with other settings than its own, returns its spline data.

    n_hz : control points of every fitted profile segment, None for the default rule.
    n_extra_rows : control rows added in every width segment, at least 2 stay.
    """
    sampling = gear.width_sampling()
    sampling = spline.WidthSampling(
        sampling.stations, [max(n + n_extra_rows, 2) for n in sampling.n_points_vert]
    )

    def n_points(curve):
        return recommend_n_points(curve) if fm._is_exact_conversion(curve) else n_hz

    rule = recommend_n_points if n_hz is None else n_points
    with mock.patch.object(spline, "recommend_n_points", rule):
        return spline.fit_gear(
            gear,
            sampling,
            VARYING_PROFILE_FIT if gear.nominal.varies_profile else None,
            SurfaceFitOptions(oversampling_ratio=oversampling),
        )


def sweep(case):
    """Refit one case over fit parameters; returns table rows."""
    gear = case.build()
    rows_default = gear.width_sampling().n_points_vert
    osr_default = DEFAULT_SURFACE_FIT.oversampling_ratio
    variants = [(n_hz, 0, osr_default) for n_hz in (None, 3, 4, 5, 6)]
    variants += [(None, k, osr_default) for k in (-1, 1, 2)]
    if max(rows_default) > 2:
        variants += [(None, 0, osr) for osr in (3, 4)]
    else:
        variants.remove((None, -1, osr_default))
    rows = []
    for n_hz, n_extra, osr in variants:
        start = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                data = refit(gear, n_hz, n_extra, osr)
            except RuntimeError as error:  # weights that are not positive
                print(f"n_hz {n_hz}, rows {n_extra:+d}, oversamp {osr}: {error}")
                continue
            fit_time = time.perf_counter() - start
            s = fm.measure_fit(gear, data)["summary"]
        default = (n_hz, n_extra, osr) == (None, 0, osr_default)
        label = "auto" if n_hz is None else str(n_hz)
        rows.append(
            [
                f"{label}{' *' if default else ''}",
                str(max(data.sampling.n_points_vert)),
                str(osr),
                *(fmt.format(s[key]) for key, _, fmt in SUMMARY_COLUMNS[:6]),
                f"{s['weight_min']:.3f}",
                f"{fit_time:.2f}",
            ]
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("cases", nargs="*", help="gear case names (default: all)")
    parser.add_argument("--detail", action="store_true", help="per segment and join tables")
    parser.add_argument("--json", type=Path, help="write the full reports to this file")
    parser.add_argument("--sweep", action="store_true", help="fit parameter sweep")
    args = parser.parse_args()

    unknown = [n for n in args.cases if n not in GEAR_CASES_BY_NAME]
    if unknown:
        parser.error(f"unknown case(s): {', '.join(unknown)}")
    cases = [GEAR_CASES_BY_NAME[n] for n in args.cases] if args.cases else GEAR_CASES

    if args.sweep:
        for case in cases:
            print(f"\n== {case.name} (* = default)")
            print_table(
                ["n_hz", "max rows", "oversamp", *(h for _, h, _ in SUMMARY_COLUMNS[:6]), "w min", "fit s"],
                sweep(case),
            )
        return

    reports = {}
    rows = []
    for case in cases:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            report = fm.build_and_measure(case)
        reports[case.name] = report
        rows.append(summary_row(case.name, report))
    print_table(SUMMARY_HEADER, rows)
    print(
        "\nDistances in module units, angles in rad. 'fit !ok': profile fits that hit "
        "max_nfev (see fit_metrics.record_fits)."
    )

    if args.detail:
        for name, report in reports.items():
            print_detail(name, report)

    if args.json:
        args.json.write_text(json.dumps(reports, indent=1) + "\n")
        print(f"\nwritten: {args.json}")


if __name__ == "__main__":
    main()
