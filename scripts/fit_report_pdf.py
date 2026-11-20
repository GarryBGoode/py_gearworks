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

"""Fitting accuracy report as a PDF (REWORK_PLAN 5.2), with charts.

Same measurements as ``scripts/fit_report.py`` (``tests/fit_metrics.py``), plus
per-point deviation traces along each fitted segment, a comparison with the stored
baselines in ``tests/snapshots/fit/`` and, optionally, a fit parameter sweep.

    python scripts/fit_report_pdf.py                         # all cases -> fit_report.pdf
    python scripts/fit_report_pdf.py -o out.pdf spur_z35     # selected cases
    python scripts/fit_report_pdf.py --sweep                 # + sweep (all but twisted)
    python scripts/fit_report_pdf.py --sweep-cases spur_z35  # + sweep, given cases
    python scripts/fit_report_pdf.py --json d.json --sweep   # keep the data ...
    python scripts/fit_report_pdf.py --sweep-from d.json     # ... re-render without sweeping

Distances in module units, angles in radians. Only matplotlib is needed.
"""

import argparse
import datetime
import json
import platform
import re
import subprocess
import sys
import textwrap
import time
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm, TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "tests"))

import fit_metrics as fm  # noqa: E402
from gear_cases import GEAR_CASES, GEAR_CASES_BY_NAME  # noqa: E402
from py_gearworks.conv_spline import GearToSplines  # noqa: E402
from py_gearworks.function_generators import ratbezier, ratbezier_diff_t  # noqa: E402

BASELINE_DIR = REPO_ROOT / "tests" / "snapshots" / "fit"

# --- style ------------------------------------------------------------------------

INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
SURFACE = "#fcfcfb"
NEUTRAL = "#f0efec"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
BLUE_RAMP = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
RED_RAMP = ["#fbd5d4", "#f2a09f", "#e34948", "#a8302f"]
STATUS_BAD = "#d03b3b"
STATUS_GOOD = "#0ca30c"
SEQ = LinearSegmentedColormap.from_list("seq_blue", BLUE_RAMP[1:])
DIV = LinearSegmentedColormap.from_list(
    "div", ["#184f95", "#6da7ec", NEUTRAL, "#f2a09f", "#a8302f"]
)

A4 = (8.27, 11.69)
MARGIN_L, MARGIN_R = 0.08, 0.92

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.edgecolor": AXIS,
        "axes.labelcolor": INK2,
        "axes.titlecolor": INK,
        "axes.titlesize": 9,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.5,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.labelcolor": INK2,
        "ytick.labelcolor": INK2,
        "legend.frameon": False,
        "legend.fontsize": 7,
        "figure.facecolor": "white",
        "axes.facecolor": SURFACE,
        "lines.linewidth": 1.5,
        "pdf.fonttype": 42,
    }
)

# summary metrics: key, short label, kind ("dist" or "angle")
METRICS = [
    ("profile_dev_max", "profile dev", "dist"),
    ("surface_dev_max", "surface dev", "dist"),
    ("profile_sphere_max", "off-sphere", "dist"),
    ("profile_tan_max", "profile tan", "angle"),
    ("join_tan_max", "join tan", "angle"),
    ("seam_tan_max", "seam tan", "angle"),
    ("join_gap_max", "join gap", "dist"),
]
TINY = 1e-12  # below this a value counts as zero (exact conversion, float noise)
CASE_NORM = LogNorm(1e-6, 2e-3)  # segment deviation color scale, shared by all case pages


# --- data -------------------------------------------------------------------------


def curve_type(label):
    """Source curve class with its label, if any: 'tooth[1].InvoluteCurve[undercut]' ->
    'InvoluteCurve[undercut]'. The label keeps flank and undercut apart (both are
    InvoluteCurve or SphericalInvoluteCurve)."""
    return label.split(".", 1)[1]


def role(label):
    """'tooth[1].InvoluteCurve' -> 'tooth'."""
    return label.split(".", 1)[0].split("[")[0]


def _normals(points, tangents, sphere):
    """In-surface unit normals of a profile: in the xy plane for cylindrical gears,
    tangent to the profile sphere for bevel gears."""
    if sphere is None:
        axis = np.broadcast_to(np.array([0.0, 0.0, 1.0]), points.shape)
    else:
        axis = points - sphere[0]
        axis = axis / np.linalg.norm(axis, axis=1, keepdims=True)
    n = np.cross(axis, tangents)
    return n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)


def segment_trace(seg, sphere, n=201):
    """Per-point deviation of one fitted segment, exact -> fitted, along the exact
    curve's length parameter. Signed along the in-surface normal; for bevels also
    the radial (off-sphere) component of the fitted point."""
    s = np.linspace(0, 1, n)
    exact = seg.exact(s)
    ctrl, w = seg.fitted.points, seg.fitted.weights
    t_dense = np.linspace(0, 1, fm.N_DENSE)
    fitted_dense = ratbezier(t_dense, ctrl, w)
    t = fm.closest_param_ratbezier(exact, ctrl, w, t_dense[fm.nearest_index(exact, fitted_dense)])
    fitted = ratbezier(t, ctrl, w)
    tan_exact = fm.exact_tangent(seg.exact, s)
    tan_fit = ratbezier_diff_t(t, ctrl, w)
    normal = _normals(exact, tan_exact, sphere)
    diff = fitted - exact
    out = {
        "s": s,
        "t": t,
        "exact": exact,
        "signed": np.sum(diff * normal, axis=1),
        "dist": np.linalg.norm(diff, axis=1),
        "tan": fm.angle_between(tan_exact, tan_fit),
        "normal": normal,
        "radial": None,
    }
    if sphere is not None:
        out["radial"] = np.linalg.norm(fitted - sphere[0], axis=1) - sphere[1]
    return out


def collect_case(case):
    """Build, measure, and keep what the plots need from z segment 0, level 0."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fm.record_fits() as rec:
            gear = case.build()
            start = time.perf_counter()
            gear.build_part()
            build_time = time.perf_counter() - start
        report = fm.measure_builder(gear.builder)
    report["optimizer"] = rec.summary()
    report["build_time"] = build_time
    b = gear.builder
    report["n_points_vert"] = int(b.n_points_vert)
    report["n_z_segments"] = len(b.z_vals) - 1
    report["z_vals"] = [float(z) for z in b.z_vals]
    report["n_z_tweens"] = int(b.n_z_tweens)
    segments = fm.paired_segments(b.gear_stacks[0][0], b.spline_profile_stacks[0][0])
    sphere = fm.profile_sphere(b, 0, 0)
    report["is_bevel"] = sphere is not None
    shapes = []
    for seg in segments:
        item = {
            "label": seg.label,
            "exact_pts": seg.exact(np.linspace(0, 1, 121)),
            "converted_exactly": bool(seg.converted_exactly),
            "n_ctrl": int(seg.fitted.points.shape[0]),
            "ctrl": np.array(seg.fitted.points),
            "trace": None,
        }
        if not seg.converted_exactly and not fm._is_degenerate(seg):
            item["trace"] = segment_trace(seg, sphere)
        shapes.append(item)
    report["shapes"] = shapes
    return report


def read_baseline(name):
    path = BASELINE_DIR / f"{name}.json"
    if not path.exists():
        return None
    return json.loads(path.read_text())


def run_sweep(case):
    """Structured version of ``fit_report.sweep``: one record per parameter set."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        gear = case.build()
        gear.build_part()
    n_vert0 = gear.builder.n_points_vert
    variants = [(n_hz, n_vert0, osr) for n_hz in (3, 4, 5, 6) for osr in (2, 3, 4)]
    if n_vert0 > 2:
        variants += [(4, n_vert0 + k, 3) for k in (1, 2, 4)]
    rows = []
    for n_hz, n_vert, osr in variants:
        start = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            builder = GearToSplines(
                gear.gearcore, n_points_hz=n_hz, n_points_vert=n_vert, oversampling_ratio=osr
            )
        fit_time = time.perf_counter() - start
        s = fm.measure_builder(builder)["summary"]
        rows.append(
            {"n_hz": n_hz, "n_vert": n_vert, "osr": osr, "fit_time": fit_time, **s,
             "default": (n_hz, n_vert, osr) == (4, n_vert0, 3)}
        )
    return rows


def git_info():
    def run(*args):
        try:
            return subprocess.run(
                ["git", *args], cwd=REPO_ROOT, capture_output=True, text=True, check=True
            ).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return ""

    return {
        "commit": run("rev-parse", "--short", "HEAD"),
        "branch": run("rev-parse", "--abbrev-ref", "HEAD"),
        "dirty": bool(run("status", "--porcelain", "--untracked-files=no")),
    }


# --- formatting helpers -----------------------------------------------------------


def fmt_e(x, digits=2):
    if x is None:
        return "–"
    if abs(x) < TINY:
        return "0"
    return f"{x:.{digits}e}"


def short_label(label, width=34):
    return label if len(label) <= width else label[: width - 1] + "…"


def new_page(title, subtitle=None):
    fig = plt.figure(figsize=A4)
    fig.text(MARGIN_L, 0.955, title, fontsize=14, fontweight="bold", color=INK, va="top")
    if subtitle:
        paragraph(fig, MARGIN_L, 0.935, subtitle, width=125, size=7.5, color=INK2, line=1.3)
    fig.add_artist(Line2D([MARGIN_L, MARGIN_R], [0.905, 0.905], color=AXIS, lw=0.6))
    return fig


def footer(fig, page_no, info):
    fig.text(MARGIN_L, 0.025, f"py_gearworks fit metrics · {info['branch']} @ {info['commit']}"
             f"{' (dirty)' if info['dirty'] else ''} · {info['date']}", fontsize=6.5, color=MUTED)
    fig.text(MARGIN_R, 0.025, str(page_no), fontsize=6.5, color=MUTED, ha="right")


def paragraph(fig, x, y, text, width=110, size=8, color=INK, line=1.45, **kw):
    """Write wrapped text; return the y below it (figure coordinates)."""
    lines = []
    for para in text.split("\n"):
        lines += textwrap.wrap(para, width) or [""]
    dy = size * line / 72 / A4[1]
    for k, ln in enumerate(lines):
        fig.text(x, y - k * dy, ln, fontsize=size, color=color, va="top", **kw)
    return y - len(lines) * dy


def bullets(fig, x, y, items, width=104, size=8, gap=0.004):
    for item in items:
        fig.text(x, y, "•", fontsize=size, color=INK2, va="top")
        y = paragraph(fig, x + 0.018, y, item, width=width, size=size) - gap
    return y


def draw_table(ax, header, rows, col_widths, align=None, size=7, row_h=None,
               cell_colors=None, bold_first=False):
    """Plain table on an axis with hairlines. cell_colors[i][j]: background or None."""
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    n = len(rows) + 1
    row_h = row_h or 1 / n
    ax.set_ylim(0, n * row_h)
    xs = np.concatenate([[0], np.cumsum(col_widths)]) / sum(col_widths)
    align = align or (["left"] + ["right"] * (len(header) - 1))

    def put(i, j, text, **kw):
        y = (n - i - 0.5) * row_h
        if align[j] == "left":
            ax.text(xs[j] + 0.005, y, text, ha="left", va="center", fontsize=size, **kw)
        else:
            ax.text(xs[j + 1] - 0.005, y, text, ha="right", va="center", fontsize=size, **kw)

    for j, h in enumerate(header):
        put(0, j, h, color=INK2, fontweight="bold")
    ax.axhline((n - 1) * row_h, color=AXIS, lw=0.8)
    for i, row in enumerate(rows, start=1):
        for j, cell in enumerate(row):
            if cell_colors and cell_colors[i - 1][j]:
                ax.add_patch(plt.Rectangle((xs[j], (n - i - 1) * row_h), xs[j + 1] - xs[j],
                                           row_h, color=cell_colors[i - 1][j], lw=0, zorder=0))
            put(i, j, cell, color=INK, fontweight="bold" if (bold_first and j == 0) else None)
        ax.axhline((n - i - 1) * row_h, color=GRID, lw=0.4)


def log_axis(ax, axis="x"):
    getattr(ax, f"set_{axis}scale")("log")
    getattr(ax, f"{axis}axis").set_minor_formatter(NullFormatter())
    ax.grid(True, which="major", color=GRID, lw=0.5)
    ax.grid(False, which="minor")


# --- analysis ---------------------------------------------------------------------


def fitted_rows(report):
    """Profile segment rows that were actually fitted (not exact conversions)."""
    return [r for r in report["profile_segments"] if not r["converted_exactly"]]


def regressions(reports, baselines):
    """(case, metric, current, baseline, ratio) where current exceeds baseline by
    more than 5 % and an absolute floor."""
    out = []
    for name, rep in reports.items():
        base = baselines.get(name)
        if not base:
            continue
        for key, label, kind in METRICS:
            cur, ref = rep["summary"][key], base["summary"][key]
            floor = 1e-8 if kind == "dist" else 1e-6
            if cur > ref * 1.05 and cur - ref > floor:
                out.append((name, label, cur, ref, cur / ref if ref > TINY else np.inf))
    return out


def findings(reports, baselines):
    """Generated observations for the summary page."""
    out = []
    s = {n: r["summary"] for n, r in reports.items()}
    names = list(reports)
    devs = np.array([s[n]["profile_dev_max"] for n in names])
    worst = names[int(np.argmax(devs))]
    best = names[int(np.argmin(devs))]
    out.append(
        f"Profile deviation spans {devs.min():.1e} ({best}) to {devs.max():.1e} module "
        f"({worst}, at {s[worst]['profile_dev_max_at']}); median {np.median(devs):.1e}."
    )
    ratio = {n: s[n]["surface_dev_max"] / s[n]["profile_dev_max"] for n in names
             if s[n]["profile_dev_max"] > TINY}
    over = [n for n, r in ratio.items() if r > 1.05]
    if over:
        out.append(
            "The surface fit adds error on top of the profile fit in "
            + ", ".join(f"{n} (×{ratio[n]:.2f})" for n in over)
            + ". Everywhere else surface deviation ≤ profile deviation: the profile fitter "
            "is the error budget to work on."
        )
    else:
        out.append(
            "Surface deviation never exceeds profile deviation by more than 5 %: the "
            "profile fitter (fit_ratbezier_optim) owns the error budget."
        )
    joins = sorted(((s[n]["join_tan_max"], n) for n in names), reverse=True)
    big = [(a, n) for a, n in joins if a > 1e-2]
    if big:
        out.append(
            f"{len(big)} of {len(names)} cases have a fitted angle above 0.01 rad at a join "
            "that is exactly tangent: "
            + ", ".join(f"{n} {a:.3f}" for a, n in big[:6])
            + (" …" if len(big) > 6 else "")
            + ". Seam normal angles track these closely, so the joins carry through to the faces."
        )
    tans = sorted(((s[n]["profile_tan_max"], n) for n in names), reverse=True)
    out.append(
        f"Tangent error along fitted segments peaks at {tans[0][0]:.3f} rad ({tans[0][1]}, "
        f"{s[tans[0][1]]['profile_tan_max_at']}); second {tans[1][0]:.3f} rad ({tans[1][1]})."
    )
    bevels = [n for n in names if reports[n]["is_bevel"]]
    if bevels:
        share = {n: s[n]["profile_sphere_max"] / s[n]["profile_dev_max"] for n in bevels}
        out.append(
            "Bevel gears: the off-sphere part is "
            + ", ".join(f"{n.removeprefix('bevel_')} {100 * share[n]:.0f} %" for n in bevels)
            + " of the profile deviation. Exact curves lie on the sphere to "
            f"{max(s[n]['exact_sphere_max'] for n in bevels):.0e}."
        )
    gaps = [(s[n]["exact_join_gap_max"], n) for n in names if s[n]["exact_join_gap_max"] > 1e-9]
    if gaps:
        out.append(
            "Exact profile joins with a position gap above 1e-9: "
            + ", ".join(f"{n} {g:.1e} ({s[n]['exact_join_gap_max_at']})" for g, n in sorted(gaps,
                        reverse=True)) + "."
        )
    w_lo = min(s[n]["weight_min"] for n in names)
    w_hi = max(s[n]["weight_max"] for n in names)
    nc = [(n, r["optimizer"]) for n, r in reports.items()]
    not_conv = [(n, o["profile_fits"] - o["profile_status_counts"].get("0", 0), o["profile_fits"])
                for n, o in nc]
    not_conv = [x for x in not_conv if x[1]]
    out.append(
        f"Weights stay within [{w_lo:.3f}, {w_hi:.3f}] (all positive). "
        + ("Profile fits not reporting scipy status 0: "
           + ", ".join(f"{n} {k}/{m}" for n, k, m in not_conv) + "."
           if not_conv else "All profile fits report scipy status 0.")
    )
    regs = regressions(reports, baselines)
    if regs:
        out.append(
            "Worse than the stored baseline (>5 %): "
            + ", ".join(f"{n} {m} ×{r:.2f}" for n, m, _, _, r in regs) + "."
        )
    elif baselines:
        out.append("No metric is more than 5 % worse than its stored baseline.")
    return out


# --- pages ------------------------------------------------------------------------


def page_cover(pdf, reports, baselines, info, page_no):
    fig = plt.figure(figsize=A4)
    fig.text(MARGIN_L, 0.93, "Fitting accuracy report", fontsize=22, fontweight="bold", color=INK)
    fig.text(MARGIN_L, 0.905, "Rational Bézier fit of the representative gear set "
             "(REWORK_PLAN 5.2)", fontsize=10, color=INK2)
    fig.text(MARGIN_L, 0.882,
             f"{info['date']} · branch {info['branch']} @ {info['commit']}"
             f"{' + uncommitted changes' if info['dirty'] else ''} · Python {info['python']}"
             f" · {len(reports)} gear cases", fontsize=7.5, color=MUTED)

    # stat tiles
    s = {n: r["summary"] for n, r in reports.items()}

    def worst(key):
        n = max(s, key=lambda k: s[k][key])
        return s[n][key], n

    tiles = [
        ("worst profile deviation", *worst("profile_dev_max"), "module"),
        ("worst surface deviation", *worst("surface_dev_max"), "module"),
        ("worst tangent join", *worst("join_tan_max"), "rad"),
        ("total fit time",
         sum(r["optimizer"]["profile_time"] + r["optimizer"]["surface_time"]
             for r in reports.values()), f"{len(reports)} cases", "s"),
    ]
    w, gap, y0, h = 0.19, 0.0133, 0.76, 0.095
    for k, (title, val, sub, unit) in enumerate(tiles):
        x = MARGIN_L + k * (w + gap)
        ax = fig.add_axes([x, y0, w, h])
        ax.set_axis_off()
        ax.add_patch(plt.Rectangle((0, 0), 1, 1, color=NEUTRAL, lw=0, transform=ax.transAxes))
        ax.text(0.07, 0.82, title, fontsize=7, color=INK2, transform=ax.transAxes)
        ax.text(0.07, 0.42, f"{val:.2e}" if unit != "s" else f"{val:.1f}", fontsize=15,
                fontweight="bold", color=INK, transform=ax.transAxes)
        ax.text(0.07, 0.14, f"{unit} · {sub}", fontsize=6.5, color=MUTED,
                transform=ax.transAxes)

    fig.text(MARGIN_L, 0.725, "Findings", fontsize=11, fontweight="bold", color=INK, va="top")
    y = bullets(fig, MARGIN_L, 0.70, findings(reports, baselines))

    y -= 0.015
    fig.text(MARGIN_L, y, "What is measured", fontsize=11, fontweight="bold", color=INK, va="top")
    y -= 0.025
    y = bullets(fig, MARGIN_L, y, [
        "Profile deviation: each fitted 2D segment (fit_ratbezier_optim) against its exact "
        "curve, at the first, middle and last fitted z level of each z segment. Two-sided "
        "closest-point distance (exact → fitted and fitted → exact, Gauss-Newton refined), "
        "at 101 + 101 points that are not the fit samples.",
        "Surface deviation: each side patch (solve_surface) against the exact profile at z "
        "levels between the fitted ones. This is the total error of the side faces.",
        "Tangent error: angle between exact and fitted tangent along each whole fitted "
        "segment (a cheap stand-in for wiggle detection). Join angle: fitted end tangents "
        "at joins where the exact curves are tangent (< 1e-4 rad). Seam angle: normal "
        "angle across patch seams at those joins.",
        "Off-sphere (bevel only): radial distance of the fitted profile from the sphere "
        "around the cone apex that the exact profile lies on.",
        "Lines and arcs under 180° convert exactly, without fitting; they appear as "
        "'exact' and contribute only float noise.",
        "Units: distances in module, angles in radians.",
    ], size=7.5)
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)


def page_summary_table(pdf, reports, baselines, info, page_no):
    fig = new_page("Summary per gear case",
                   "Worst value per case over all measured z levels. Shaded: more than 5 % "
                   "worse than the stored baseline (tests/snapshots/fit/).")
    header = ["case", "prof dev", "surf dev", "sphere", "prof tan", "join tan", "seam tan",
              "join gap", "w min", "w max", "nit", "fit s", "build s"]
    rows, colors = [], []
    regs = {(n, m) for n, m, *_ in regressions(reports, baselines)}
    for name, rep in reports.items():
        s, o = rep["summary"], rep["optimizer"]
        rows.append([
            name,
            *(fmt_e(s[k]) if not (k == "profile_sphere_max" and not rep["is_bevel"]) else "–"
              for k, _, _ in METRICS),
            f"{s['weight_min']:.3f}", f"{s['weight_max']:.3f}",
            str(o["profile_nit_max"]),
            f"{o['profile_time'] + o['surface_time']:.2f}", f"{rep['build_time']:.1f}",
        ])
        colors.append([None] + [RED_RAMP[0] if (name, lab) in regs else None
                                for _, lab, _ in METRICS] + [None] * 5)
    ax = fig.add_axes([MARGIN_L - 0.03, 0.62, MARGIN_R - MARGIN_L + 0.06, 0.27])
    draw_table(ax, header, rows, [3.0] + [1.2] * 7 + [0.9, 0.9, 0.5, 0.75, 0.85],
               size=6.5, cell_colors=colors, bold_first=True)

    # where the worst values sit
    fig.text(MARGIN_L, 0.595, "Where the worst value sits", fontsize=10, fontweight="bold",
             color=INK, va="top")
    header2 = ["case", "profile dev at", "join tan at"]
    rows2 = [[n, short_label(r["summary"]["profile_dev_max_at"], 40),
              short_label(r["summary"]["join_tan_max_at"], 62)] for n, r in reports.items()]
    ax = fig.add_axes([MARGIN_L, 0.33, MARGIN_R - MARGIN_L, 0.25])
    draw_table(ax, header2, rows2, [2.6, 3.6, 5.6], align=["left"] * 3, size=6.5,
               bold_first=True)

    fig.text(MARGIN_L, 0.30, "Gear cases (tests/gear_cases.py)", fontsize=10,
             fontweight="bold", color=INK, va="top")
    y = 0.275
    for name in reports:
        fig.text(MARGIN_L, y, name, fontsize=6.8, fontweight="bold", color=INK, va="top")
        y = paragraph(fig, MARGIN_L + 0.2, y, GEAR_CASES_BY_NAME[name].purpose, width=105,
                      size=6.8, color=INK2) - 0.002
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)


def _dot_rows(ax, names, series, xlabel):
    """Horizontal dot plot: one row per case, one marker per series, log x."""
    y = np.arange(len(names))[::-1]
    for k, (label, values, marker) in enumerate(series):
        v = np.array([np.nan if (x is None or x < TINY) else x for x in values])
        ax.scatter(v, y + (k - (len(series) - 1) / 2) * 0.18, s=26, color=SERIES[k],
                   marker=marker, label=label, zorder=3, edgecolor="white", linewidth=0.6)
    ax.set_yticks(y, names)
    ax.tick_params(axis="y", length=0)
    log_axis(ax, "x")
    ax.grid(False, axis="y")
    for yy in y:
        ax.axhline(yy, color=GRID, lw=0.4, zorder=0)
    ax.set_xlabel(xlabel)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=len(series),
              handletextpad=0.3, columnspacing=1.5)


def page_overview(pdf, reports, info, page_no):
    fig = new_page("Overview across cases",
                   "Log scale. Zero values (exact conversions, no tangent join) are left out.")
    names = list(reports)
    s = [reports[n]["summary"] for n in names]
    ax = fig.add_axes([0.27, 0.56, 0.65, 0.31])
    _dot_rows(ax, names, [
        ("profile deviation", [x["profile_dev_max"] for x in s], "o"),
        ("surface deviation", [x["surface_dev_max"] for x in s], "D"),
        ("off-sphere (bevel)", [x["profile_sphere_max"] if reports[n]["is_bevel"] else None
                                for x, n in zip(s, names)], "s"),
    ], "max deviation [module]")
    ax.set_title("Deviation", pad=22)

    ax = fig.add_axes([0.27, 0.13, 0.65, 0.31])
    _dot_rows(ax, names, [
        ("along fitted segment", [x["profile_tan_max"] for x in s], "o"),
        ("at tangent joins", [x["join_tan_max"] for x in s], "D"),
        ("across patch seams", [x["seam_tan_max"] for x in s], "s"),
    ], "max angle [rad]")
    ax.set_title("Tangent and normal angle error", pad=22)
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)


def page_by_curve_type(pdf, reports, info, page_no):
    fig = new_page("Error by source curve type",
                   "Each dot: worst value of one fitted segment (tooth side only; the mirror "
                   "side is identical) in one case. Exact conversions are left out.")
    by_type = {}
    for name, rep in reports.items():
        worst = {}
        for r in fitted_rows(rep):
            if role(r["label"]) == "mirror":
                continue
            w = worst.setdefault(r["label"], {"dev": 0, "tan": 0})
            w["dev"] = max(w["dev"], r["dev_max"])
            w["tan"] = max(w["tan"], r["tan_max"])
        for label, w in worst.items():
            by_type.setdefault(curve_type(label), []).append((name, label, w["dev"], w["tan"]))
    types = sorted(by_type, key=lambda t: max(x[2] for x in by_type[t]))
    case_color = {n: SERIES[k % len(SERIES)] for k, n in enumerate(reports)}

    for panel, (key, xlabel, rect) in enumerate([
        (2, "max deviation [module]", [0.27, 0.6, 0.65, 0.27]),
        (3, "max tangent error along segment [rad]", [0.27, 0.25, 0.65, 0.27]),
    ]):
        ax = fig.add_axes(rect)
        for i, t in enumerate(types):
            pts = by_type[t]
            jitter = np.linspace(-0.22, 0.22, len(pts)) if len(pts) > 1 else [0]
            for (name, label, *vals), dj in zip(pts, jitter):
                ax.scatter(vals[key - 2], i + dj, s=22, color=MUTED, alpha=0.9, zorder=3,
                           edgecolor="white", linewidth=0.5)
            worst = max(pts, key=lambda p: p[key])
            ax.annotate(worst[0], (worst[key], i), xytext=(5, 0), textcoords="offset points",
                        fontsize=6, color=INK2, va="center")
        ax.set_yticks(range(len(types)), types)
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(-0.6, len(types) - 0.4)
        log_axis(ax, "x")
        ax.grid(False, axis="y")
        ax.set_xlabel(xlabel)
        ax.set_title(["Deviation", "Tangent error"][panel] + " per segment, by curve type",
                     pad=6)
        xl = ax.get_xlim()
        ax.set_xlim(xl[0], xl[1] * 3)

    rows = []
    for t in reversed(types):
        pts = by_type[t]
        devs = [p[2] for p in pts]
        rows.append([t, str(len(pts)), f"{min(devs):.1e}", f"{np.median(devs):.1e}",
                     f"{max(devs):.1e}", f"{max(p[3] for p in pts):.1e}"])
    ax = fig.add_axes([MARGIN_L, 0.05, MARGIN_R - MARGIN_L, 0.13])
    draw_table(ax, ["curve type", "segments", "dev min", "dev median", "dev max", "tan max"],
               rows, [3, 1, 1.3, 1.3, 1.3, 1.3], size=6.8, bold_first=True)
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)
    _ = case_color


def page_budget(pdf, reports, info, page_no):
    fig = new_page("Error budget",
                   "Where the deviation comes from: profile fit vs. surface fit, and for "
                   "bevels the part that leaves the sphere.")
    names = [n for n in reports if reports[n]["summary"]["profile_dev_max"] > TINY]
    s = {n: reports[n]["summary"] for n in names}
    ratio = np.array([s[n]["surface_dev_max"] / s[n]["profile_dev_max"] for n in names])
    ax = fig.add_axes([0.27, 0.58, 0.65, 0.29])
    y = np.arange(len(names))[::-1]
    colors = [SERIES[1] if r > 1.05 else SERIES[0] for r in ratio]
    ax.barh(y, ratio, height=0.55, color=colors, zorder=3)
    ax.axvline(1, color=INK2, lw=0.8, ls="--", zorder=4)
    for yy, r in zip(y, ratio):
        ax.text(r + 0.02, yy, f"{r:.2f}", va="center", fontsize=6.5, color=INK2)
    ax.set_yticks(y, names)
    ax.tick_params(axis="y", length=0)
    ax.grid(False, axis="y")
    ax.set_xlabel("surface dev max / profile dev max")
    ax.set_title("Surface vs. profile deviation", pad=6)
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=SERIES[0]),
                       plt.Rectangle((0, 0), 1, 1, color=SERIES[1])],
              labels=["surface ≤ profile (+5 %)", "surface fit adds error"],
              loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    ax.set_title("Surface vs. profile deviation", pad=18)
    ax.set_xlim(0, max(1.15, ratio.max() * 1.1))
    paragraph(fig, 0.27, 0.535,
              "1.00 is expected for straight extrusions (two identical fitted levels: the "
              "patch between them is the profile fit). Below 1: the worst surface point sits "
              "between levels where the profile error is smaller.", size=6.8, color=INK2,
              width=95)

    bevels = [n for n in reports if reports[n]["is_bevel"]]
    if bevels:
        ax = fig.add_axes([0.27, 0.2, 0.65, 0.26])
        y = np.arange(len(bevels))[::-1]
        dev = np.array([reports[n]["summary"]["profile_dev_max"] for n in bevels])
        sph = np.array([reports[n]["summary"]["profile_sphere_max"] for n in bevels])
        ax.barh(y + 0.15, dev, height=0.28, color=SERIES[0], label="profile deviation", zorder=3)
        ax.barh(y - 0.15, sph, height=0.28, color=SERIES[2], label="off-sphere part", zorder=3)
        for yy, d, p in zip(y, dev, sph):
            ax.text(p, yy - 0.15, f"  {100 * p / d:.0f} %", va="center", fontsize=6.5,
                    color=INK2)
        ax.set_yticks(y, bevels)
        ax.tick_params(axis="y", length=0)
        ax.grid(False, axis="y")
        ax.set_xlabel("max over profile [module]")
        ax.set_title("Bevel gears: off-sphere share of the profile deviation", pad=18)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
        paragraph(fig, MARGIN_L, 0.13,
                  "The 3D profile fit has no notion of the sphere (TODO.md, 'Bevel fits leave "
                  "the sphere'). Percentages: off-sphere max / profile deviation max per "
                  "case; both maxima may sit on different segments.", size=7, color=INK2)
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)


def page_baseline(pdf, reports, baselines, info, page_no):
    fig = new_page("Comparison with stored baselines",
                   "current / baseline per summary metric. Blue: better, red: worse. "
                   "test_07 fails above ×1.25 (plus an absolute margin).")
    names = [n for n in reports if n in baselines]
    if not names:
        fig.text(MARGIN_L, 0.85, "No baselines found.", fontsize=9, color=INK2)
    else:
        mat = np.full((len(names), len(METRICS)), np.nan)
        text = [["" for _ in METRICS] for _ in names]
        for i, n in enumerate(names):
            for j, (key, _, _) in enumerate(METRICS):
                cur, ref = reports[n]["summary"][key], baselines[n]["summary"][key]
                if cur < TINY and ref < TINY:
                    text[i][j] = "0 / 0"
                    continue
                if ref < TINY:
                    text[i][j] = "new"
                    continue
                mat[i, j] = np.log2(max(cur, TINY) / ref)
                text[i][j] = f"{cur / ref:.3f}"
        ax = fig.add_axes([0.27, 0.45, 0.65, 0.42])
        ax.grid(False)
        lim = max(np.log2(1.25), np.nanmax(np.abs(mat)) if np.isfinite(mat).any() else 1)
        ax.imshow(mat, cmap=DIV, norm=TwoSlopeNorm(0, -lim, lim), aspect="auto")
        for i in range(len(names)):
            for j in range(len(METRICS)):
                ax.text(j, i, text[i][j], ha="center", va="center", fontsize=6.5,
                        color=INK if not np.isfinite(mat[i, j]) or abs(mat[i, j]) < lim * 0.6
                        else "white")
        ax.set_xticks(range(len(METRICS)), [m[1] for m in METRICS])
        ax.xaxis.tick_top()
        ax.set_yticks(range(len(names)), names)
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_xticks(np.arange(len(METRICS) + 1) - 0.5, minor=True)
        ax.set_yticks(np.arange(len(names) + 1) - 0.5, minor=True)
        ax.grid(True, which="minor", color="white", lw=2)
        ax.tick_params(which="minor", length=0)

        commits = sorted({(b["meta"].get("commit", "")[:7], b["meta"].get("dirty"))
                          for b in baselines.values()})
        y = paragraph(fig, MARGIN_L, 0.37,
                      "Baselines recorded at: " + ", ".join(
                          f"{c}{' (dirty)' if d else ''}" for c, d in commits)
                      + ". Optimizer iteration counts vs. baseline:", size=7.5, color=INK2)
        rows = []
        for n in names:
            o, b = reports[n]["optimizer"], baselines[n]["optimizer"]
            rows.append([n, str(b["profile_fits"]), str(o["profile_fits"]),
                         str(b["profile_nit_max"]), str(o["profile_nit_max"]),
                         str(b.get("surface_fits", 0)), str(o["surface_fits"])])
        ax = fig.add_axes([MARGIN_L, y - 0.24, MARGIN_R - MARGIN_L, 0.23])
        draw_table(ax, ["case", "prof fits (base)", "prof fits", "nit max (base)", "nit max",
                        "surf fits (base)", "surf fits"], rows, [3, 1.3, 1, 1.3, 1, 1.3, 1],
                   size=6.8, bold_first=True)
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)


def page_health(pdf, reports, info, page_no):
    fig = new_page("Fit health",
                   "Rational weights, optimizer status and timing. Weights must stay positive; "
                   "a wide range is a sign of a stretched parametrization.")
    names = list(reports)
    y = np.arange(len(names))[::-1]
    ax = fig.add_axes([0.27, 0.6, 0.65, 0.27])
    for yy, n in zip(y, names):
        lo, hi = reports[n]["summary"]["weight_min"], reports[n]["summary"]["weight_max"]
        fr = fitted_rows(reports[n])
        flo = min(r["w_min"] for r in fr)
        fhi = max(r["w_max"] for r in fr)
        ax.plot([lo, hi], [yy, yy], color=AXIS, lw=5, solid_capstyle="butt", zorder=2)
        ax.plot([flo, fhi], [yy, yy], color=SERIES[0], lw=2.5, solid_capstyle="round",
                zorder=3)
        ax.text(hi, yy, f"  fitted {flo:.3f} – {fhi:.3f}", va="center", fontsize=6.5,
                color=INK2)
    ax.legend(handles=[Line2D([], [], color=SERIES[0], lw=2.5),
                       Line2D([], [], color=AXIS, lw=5)],
              labels=["fitted profile segments", "all (incl. exact arcs, surface patches)"],
              loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    ax.axvline(1, color=MUTED, lw=0.8, ls="--")
    ax.set_yticks(y, names)
    ax.tick_params(axis="y", length=0)
    ax.grid(False, axis="y")
    xl = ax.get_xlim()
    ax.set_xlim(xl[0], xl[1] + (xl[1] - xl[0]) * 0.35)
    ax.set_xlabel("weight")
    ax.set_title("Weight range", pad=18)
    paragraph(fig, 0.27, 0.555,
              "Exactly converted arcs carry weight cos(θ/2) at the middle control point: "
              "0.5 is a 120° arc (z=3 cases), not an optimizer bound.", size=6.8,
              color=INK2, width=95)

    ax = fig.add_axes([0.27, 0.2, 0.65, 0.3])
    prof = np.array([reports[n]["optimizer"]["profile_time"] for n in names])
    surf = np.array([reports[n]["optimizer"]["surface_time"] for n in names])
    build = np.array([reports[n]["build_time"] for n in names])
    rest = np.maximum(build - prof - surf, 0)
    ax.barh(y, prof, height=0.55, color=SERIES[0], label="profile fits", zorder=3)
    ax.barh(y, surf, left=prof, height=0.55, color=SERIES[1], label="surface fits", zorder=3)
    ax.barh(y, rest, left=prof + surf, height=0.55, color=AXIS, label="rest of build_part()",
            zorder=3)
    for yy, b in zip(y, build):
        ax.text(b, yy, f"  {b:.1f} s", va="center", fontsize=6.5, color=INK2)
    ax.set_yticks(y, names)
    ax.tick_params(axis="y", length=0)
    ax.grid(False, axis="y")
    ax.set_xlabel("time [s]")
    ax.set_title("Build time split", pad=18)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
    xl = ax.get_xlim()
    ax.set_xlim(0, xl[1] * 1.12)
    paragraph(fig, MARGIN_L, 0.12,
              "Status counts per case: " + "; ".join(
                  f"{n}: prof {reports[n]['optimizer']['profile_status_counts']}"
                  + (f", surf {reports[n]['optimizer']['surface_status_counts']}"
                     if reports[n]["optimizer"]["surface_fits"] else "")
                  for n in names)
              + ". scipy status 0 = converged, 2 = precision loss (common here, not "
              "necessarily a bad fit). Timing is wall clock, single run.",
              size=6.5, color=INK2, width=135)
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)


def _upright(points):
    """Rotate 2D points so the tooth center points up (+y)."""
    c = points.mean(axis=0)
    ang = np.arctan2(c[1], c[0])
    rot = np.pi / 2 - ang
    m = np.array([[np.cos(rot), -np.sin(rot)], [np.sin(rot), np.cos(rot)]])
    return m, c


def page_case(pdf, name, rep, info, page_no):
    case = GEAR_CASES_BY_NAME[name]
    fig = new_page(name, short_label(case.purpose, 150))
    s = rep["summary"]
    shapes = rep["shapes"]
    all_pts = np.concatenate([sh["exact_pts"][:, :2] for sh in shapes])
    m, _ = _upright(all_pts)

    def tr(p):
        return p[:, :2] @ m.T

    devs = {}
    for r in rep["profile_segments"]:
        if r["z_seg"] == 0 and r["z_level"] == 0:
            devs[r["label"]] = r["dev_max"]
    fitted_devs = [devs[sh["label"]] for sh in shapes
                   if not sh["converted_exactly"] and sh["label"] in devs]
    norm = CASE_NORM
    _ = fitted_devs

    # left: profile colored by deviation
    ax = fig.add_axes([MARGIN_L, 0.64, 0.4, 0.24])
    ax.set_aspect("equal")
    ax.grid(False)
    ax.set_axis_off()
    for sh in shapes:
        p = tr(sh["exact_pts"])
        if sh["converted_exactly"]:
            ax.plot(*p.T, color=AXIS, lw=1.2, ls=(0, (3, 1.5)))
        else:
            ax.plot(*p.T, color=SEQ(norm(devs.get(sh["label"], norm.vmin))), lw=2.6,
                    solid_capstyle="butt")
        mid = p[len(p) // 2]
        ax.plot(*tr(sh["exact_pts"][[0]]).T, "o", ms=2.2, color=INK2, zorder=4)
        _ = mid
    sm = plt.cm.ScalarMappable(norm=norm, cmap=SEQ)
    cax = fig.add_axes([MARGIN_L, 0.625, 0.4, 0.007])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6, length=2, color=MUTED)
    cb.set_label("segment max deviation [module]; dashed: exact conversion; dots: joins",
                 fontsize=6, color=INK2)
    ax.set_title("Profile (z segment 0, first level)", fontsize=8, pad=4)

    # right: magnified deviation
    ax = fig.add_axes([0.52, 0.64, 0.4, 0.24])
    ax.set_aspect("equal")
    ax.grid(False)
    ax.set_axis_off()
    span = np.ptp(tr(all_pts), axis=0).max()
    max_dev = max([np.abs(sh["trace"]["signed"]).max() for sh in shapes if sh["trace"]]
                  + [TINY])
    amp = 1.0
    if max_dev > TINY:
        raw = 0.06 * span / max_dev
        dec = 10 ** np.floor(np.log10(raw))
        amp = max(m * dec for m in (1, 2, 5) if m * dec <= raw)
    for sh in shapes:
        ax.plot(*tr(sh["exact_pts"]).T, color=AXIS, lw=0.8)
        t = sh["trace"]
        if t is None:
            continue
        off = t["exact"] + amp * t["signed"][:, None] * t["normal"]
        ax.plot(*tr(off).T, color=SERIES[1], lw=1.0)
    ax.set_title(f"Normal deviation, magnified ×{amp:g}", fontsize=8, pad=4)
    ax.legend(handles=[Line2D([], [], color=AXIS, lw=0.8), Line2D([], [], color=SERIES[1])],
              labels=["exact", "fitted (offset magnified)"], loc="lower center",
              bbox_to_anchor=(0.5, -0.1), ncol=2)

    # traces along s (tooth side and non-mirror roles)
    traced = [sh for sh in shapes if sh["trace"] is not None and role(sh["label"]) != "mirror"]
    ax1 = fig.add_axes([MARGIN_L + 0.03, 0.455, 0.35, 0.12])
    ax2 = fig.add_axes([0.57, 0.455, 0.35, 0.12])
    for k, sh in enumerate(traced[:8]):
        t = sh["trace"]
        lab = short_label(sh["label"], 38)
        ax1.plot(t["s"], t["signed"], color=SERIES[k], lw=1.2, label=lab)
        ax2.plot(t["s"], t["tan"], color=SERIES[k], lw=1.2, label=lab)
    ax1.axhline(0, color=AXIS, lw=0.6)
    ax1.set_xlabel("length parameter s along exact segment")
    ax1.set_ylabel("signed dev. [module]")
    ax1.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
    ax1.yaxis.get_offset_text().set_fontsize(6)
    ax1.set_title("Deviation along segment", fontsize=8)
    ax2.set_xlabel("length parameter s along exact segment")
    ax2.set_ylabel("tangent error [rad]")
    ax2.set_title("Tangent error along segment", fontsize=8)
    ax2.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
    ax2.yaxis.get_offset_text().set_fontsize(6)
    if traced:
        fig.legend(handles=ax1.get_lines()[:len(traced[:8])], loc="upper left",
                   bbox_to_anchor=(MARGIN_L, 0.405), ncol=3, fontsize=6.3)

    # segment table (worst over levels)
    worst = {}
    for r in rep["profile_segments"]:
        w = worst.setdefault(r["label"], {"dev": 0, "rms": 0, "tan": 0, "sph": None, "surf": None,
                                          "exact": r["converted_exactly"], "wmin": r["w_min"],
                                          "wmax": r["w_max"]})
        w["dev"] = max(w["dev"], r["dev_max"])
        w["rms"] = max(w["rms"], r["dev_rms"])
        w["tan"] = max(w["tan"], r["tan_max"])
        if r["sphere_max"] is not None:
            w["sph"] = max(w["sph"] or 0, r["sphere_max"])
        w["wmin"] = min(w["wmin"], r["w_min"])
        w["wmax"] = max(w["wmax"], r["w_max"])
    for r in rep["surface_patches"]:
        if r["label"] in worst:
            worst[r["label"]]["surf"] = max(worst[r["label"]]["surf"] or 0, r["dev_max"])
    order = [sh["label"] for sh in shapes if role(sh["label"]) != "mirror"]
    order += [lab for lab in worst if lab not in order and role(lab) != "mirror"]
    rows = []
    for lab in order:
        if lab not in worst:
            continue
        w = worst[lab]
        if w["exact"]:
            rows.append([short_label(lab, 44), "exact", "<1e-11" if w["dev"] < 1e-11 else
                         fmt_e(w["dev"]), "", "", "", "", ""])
            continue
        rows.append([short_label(lab, 44), "fitted", fmt_e(w["dev"]), fmt_e(w["rms"]),
                     fmt_e(w["tan"]), fmt_e(w["sph"]) if rep["is_bevel"] else "–",
                     fmt_e(w["surf"]), f"{w['wmin']:.3f}–{w['wmax']:.3f}"])
    joins = {}
    for j in rep["joins"]:
        if j["tangent"]:
            joins[j["labels"]] = max(joins.get(j["labels"], 0), j["fitted"])
    seams = {}
    for sm_ in rep["seams"]:
        seams[sm_["labels"]] = max(seams.get(sm_["labels"], 0), sm_["angle_max"])
    jrows = [[short_label(lab.replace(" | ", " → "), 80), fmt_e(a), fmt_e(seams.get(lab))]
             for lab, a in joins.items() if role(lab.split(" | ")[0]) != "mirror"]

    table_top = 0.36
    n_rows = len(rows) + 1
    rh = 0.0135
    ax = fig.add_axes([MARGIN_L, table_top - n_rows * rh, MARGIN_R - MARGIN_L, n_rows * rh])
    draw_table(ax, ["segment (tooth side)", "kind", "dev max", "dev rms", "tan max",
                    "off-sphere", "surf dev", "weights"], rows,
               [4.2, 0.9, 1.2, 1.2, 1.2, 1.2, 1.2, 1.5], size=6.5)
    y = table_top - n_rows * rh - 0.015
    if jrows:
        n_j = len(jrows) + 1
        ax = fig.add_axes([MARGIN_L, y - n_j * rh, MARGIN_R - MARGIN_L, n_j * rh])
        draw_table(ax, ["tangent join (tooth side)", "fitted angle", "seam angle"], jrows,
                   [8.4, 1.4, 1.4], size=6.5)
        y -= n_j * rh + 0.012
    extra = (f"z segments: {rep['n_z_segments']}, n_points_vert {rep['n_points_vert']}. "
             f"Totals: profile dev {fmt_e(s['profile_dev_max'])}, surface dev "
             f"{fmt_e(s['surface_dev_max'])}, join tan {fmt_e(s['join_tan_max'])} rad, "
             f"exact join gap {fmt_e(s['exact_join_gap_max'])}, fitted join gap "
             f"{fmt_e(s['join_gap_max'])}. Profile: one tooth period; normal deviation is "
             "positive to the left of the profile direction. Traces are one-sided (exact → fitted) at z segment 0, "
             "first level; table values are two-sided and the worst over all measured levels.")
    if case.known_issue:
        extra += f" Known issue: {case.known_issue}"
    paragraph(fig, MARGIN_L, y, extra, size=6.5, color=INK2, width=140)
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)


def page_z_levels(pdf, name, rep, info, page_no):
    """Deviation over z, for cases with more than two fitted levels (twisted gears)."""
    fig = new_page(f"{name}: deviation along the face width",
                   "Worst segment per z level: profile deviation at the measured fitted levels, "
                   "surface deviation at levels between fitted ones.")
    zv, n_tw = rep["z_vals"], rep["n_z_tweens"]
    prof = {}
    for r in rep["profile_segments"]:
        z = float(np.linspace(zv[r["z_seg"]], zv[r["z_seg"] + 1], n_tw)[r["z_level"]])
        prof[z] = max(prof.get(z, 0), r["dev_max"])
    surf = {}
    for r in rep["surface_patches"]:
        surf[r["z"]] = max(surf.get(r["z"], 0), r["dev_max"])
    ax = fig.add_axes([0.14, 0.52, 0.78, 0.32])
    for z in zv:
        ax.axvline(z, color=AXIS, lw=0.8, ls="--", zorder=1)
    zp = sorted(prof)
    zs = sorted(surf)
    ax.plot(zp, [prof[z] for z in zp], "o", color=SERIES[0], ms=6, label="profile fit",
            zorder=3)
    ax.plot(zs, [surf[z] for z in zs], "D-", color=SERIES[1], ms=5, lw=1.2,
            label="surface fit (total)", zorder=3)
    ax.set_xlabel("z (gear parameter); dashed: z segment boundaries")
    ax.set_ylabel("max deviation [module]")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
    ax.set_ylim(0, None)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    paragraph(fig, MARGIN_L, 0.43,
              f"{len(zv) - 1} z segments with {n_tw} fitted levels each "
              f"(n_points_vert {rep['n_points_vert']}). For a helical gear every level is "
              "the same profile, rotated, so the profile error is constant over z. The "
              "surface patches are fitted separately (solve_surface) through all levels; "
              "between levels their error stays below the profile fit's.",
              size=7.5, color=INK2, width=120)
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)


def page_sweep(pdf, sweeps, info, page_no, key, ylabel, title):
    """Small multiples, one case each: ``key`` over n_points_hz, one line per
    oversampling ratio. Zero values (no tangent join) are left out."""
    fig = new_page(title,
                   "Refit with GearToSplines (no solid), varying n_points_hz and "
                   "oversampling_ratio at the gear's default n_points_vert. Ringed: default "
                   "(n_hz 4, oversampling 3). Log scale, each panel scaled on its own.")
    names = [n for n in sweeps if any(r[key] > TINY for r in sweeps[n])]
    skipped = [n for n in sweeps if n not in names]
    ncol = 3
    nrow = int(np.ceil(len(names) / ncol))
    top, bottom = 0.85, 0.1
    h = min((top - bottom) / max(nrow, 1), 0.2)
    w = (MARGIN_R - MARGIN_L - 0.04) / ncol
    for k, name in enumerate(names):
        rows = [r for r in sweeps[name] if r["n_vert"] == sweeps[name][0]["n_vert"]]
        col, row_i = k % ncol, k // ncol
        ax = fig.add_axes([MARGIN_L + 0.05 + col * w, top - (row_i + 1) * h + 0.05,
                           w - 0.06, h - 0.085])
        for j, osr in enumerate((2, 3, 4)):
            rr = sorted((r for r in rows if r["osr"] == osr and r[key] > TINY),
                        key=lambda r: r["n_hz"])
            ax.plot([r["n_hz"] for r in rr], [r[key] for r in rr], "o-", color=SERIES[j],
                    ms=3.5, lw=1.3, label=f"oversampling {osr}")
        for r in rows:
            if r["default"] and r[key] > TINY:
                ax.plot(r["n_hz"], r[key], "o", ms=9, mfc="none", mec=INK, mew=0.8)
        log_axis(ax, "y")
        ax.set_xticks([3, 4, 5, 6])
        ax.set_xlim(2.7, 6.3)
        ax.set_title(name, fontsize=7.5)
        ax.tick_params(labelsize=6.5)
        if row_i == nrow - 1 or k + ncol >= len(names):
            ax.set_xlabel("n_points_hz")
    fig.text(0.025, (top + bottom) / 2 + 0.05, ylabel, rotation=90, va="center",
             fontsize=8, color=INK2)
    handles = [Line2D([], [], color=SERIES[j], marker="o", ms=4, label=f"oversampling {o}")
               for j, o in enumerate((2, 3, 4))]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.885), ncol=3,
               fontsize=7)
    if skipped:
        paragraph(fig, MARGIN_L, top - nrow * h, "Left out (no tangent join, value is 0 for "
                  "every setting): " + ", ".join(skipped) + ".", size=7, color=INK2)
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)


def page_sweep_table(pdf, sweeps, info, page_no):
    fig = new_page("Fit parameter sweep: best settings",
                   "Per case: default vs. the parameter set with the lowest profile deviation "
                   "and with the lowest join angle.")
    rows = []
    for name, rr in sweeps.items():
        d = next(r for r in rr if r["default"])
        best = min(rr, key=lambda r: r["profile_dev_max"])
        bj = min(rr, key=lambda r: r["join_tan_max"])
        rows.append([name, fmt_e(d["profile_dev_max"]), fmt_e(d["join_tan_max"]),
                     f"{d['fit_time']:.2f}",
                     f"{best['n_hz']}/{best['n_vert']}/{best['osr']}",
                     fmt_e(best["profile_dev_max"]), f"×{d['profile_dev_max'] /
                                                         best['profile_dev_max']:.1f}",
                     f"{bj['n_hz']}/{bj['n_vert']}/{bj['osr']}", fmt_e(bj["join_tan_max"]),
                     f"{best['fit_time']:.2f}"])
    ax = fig.add_axes([MARGIN_L, 0.86 - (len(rows) + 1) * 0.02, MARGIN_R - MARGIN_L,
                       (len(rows) + 1) * 0.02])
    draw_table(ax, ["case", "dev (def)", "join (def)", "fit s", "best dev at", "dev",
                    "gain", "best join at", "join", "fit s"], rows,
               [2.8, 1.1, 1.1, 0.7, 1.1, 1.1, 0.7, 1.1, 1.1, 0.7], size=6.5, bold_first=True)
    paragraph(fig, MARGIN_L, 0.86 - (len(rows) + 1) * 0.02 - 0.02,
              "Parameter sets as n_points_hz / n_points_vert / oversampling_ratio. 'gain': "
              "default deviation over best deviation.", size=7, color=INK2)
    footer(fig, page_no, info)
    pdf.savefig(fig)
    plt.close(fig)


# --- main -------------------------------------------------------------------------


def _json_default(o):
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o).__name__)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("cases", nargs="*", help="gear case names (default: all)")
    parser.add_argument("-o", "--out", type=Path, default=Path("fit_report.pdf"))
    parser.add_argument("--sweep", action="store_true",
                        help="add a fit parameter sweep (all selected cases except twisted)")
    parser.add_argument("--sweep-cases", nargs="+", default=None,
                        help="sweep these cases (implies --sweep)")
    parser.add_argument("--json", type=Path, help="also write the measured data as JSON")
    parser.add_argument("--sweep-from", type=Path,
                        help="reuse the sweep from an earlier --json output instead of sweeping")
    args = parser.parse_args()

    unknown = [n for n in args.cases + (args.sweep_cases or []) if n not in GEAR_CASES_BY_NAME]
    if unknown:
        parser.error(f"unknown case(s): {', '.join(unknown)}")
    cases = [GEAR_CASES_BY_NAME[n] for n in args.cases] if args.cases else GEAR_CASES

    info = {**git_info(), "date": datetime.date.today().isoformat(),
            "python": platform.python_version()}
    reports, baselines = {}, {}
    for case in cases:
        print(f"measuring {case.name} ...", flush=True)
        reports[case.name] = collect_case(case)
        base = read_baseline(case.name)
        if base:
            baselines[case.name] = base

    sweeps = {}
    if args.sweep_from:
        sweeps = json.loads(args.sweep_from.read_text())["sweeps"]
    elif args.sweep or args.sweep_cases:
        sweep_names = args.sweep_cases or [n for n in reports if reports[n]["n_points_vert"] <= 2]
        for name in sweep_names:
            print(f"sweeping {name} ...", flush=True)
            sweeps[name] = run_sweep(GEAR_CASES_BY_NAME[name])

    page = 1
    with PdfPages(args.out) as pdf:
        page_cover(pdf, reports, baselines, info, page)
        page += 1
        for fn in (page_summary_table,):
            fn(pdf, reports, baselines, info, page)
            page += 1
        page_overview(pdf, reports, info, page)
        page += 1
        page_budget(pdf, reports, info, page)
        page += 1
        page_by_curve_type(pdf, reports, info, page)
        page += 1
        page_baseline(pdf, reports, baselines, info, page)
        page += 1
        page_health(pdf, reports, info, page)
        page += 1
        if sweeps:
            page_sweep(pdf, sweeps, info, page, "profile_dev_max", "max profile deviation "
                       "[module]", "Fit parameter sweep: profile deviation")
            page += 1
            page_sweep(pdf, sweeps, info, page, "join_tan_max", "max fitted angle at tangent "
                       "joins [rad]", "Fit parameter sweep: tangent joins")
            page += 1
            page_sweep_table(pdf, sweeps, info, page)
            page += 1
        for name, rep in reports.items():
            page_case(pdf, name, rep, info, page)
            page += 1
            if rep["n_points_vert"] > 2:
                page_z_levels(pdf, name, rep, info, page)
                page += 1
        meta = pdf.infodict()
        meta["Title"] = "py_gearworks fitting accuracy report"
        meta["Subject"] = "REWORK_PLAN 5.2 fit metrics"

    if args.json:
        slim = {n: {k: v for k, v in r.items() if k != "shapes"} for n, r in reports.items()}
        args.json.write_text(json.dumps({"reports": slim, "sweeps": sweeps},
                                        default=_json_default, indent=1) + "\n")
    print(f"written: {args.out} ({page - 1} pages)")


if __name__ == "__main__":
    main()
