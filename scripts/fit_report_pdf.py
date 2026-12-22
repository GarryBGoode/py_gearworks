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

"""Fitting accuracy report as a PDF (REWORK_PLAN 5.2): the current state.

Same measurements as ``scripts/fit_report.py`` (``tests/fit_metrics.py``), shown
against the fit targets of ``py_gearworks.fit_defs``, plus per-point deviation traces
along each fitted segment. Regression against stored baselines is test_07's job.

    python scripts/fit_report_pdf.py                       # all cases -> fit_report.pdf
    python scripts/fit_report_pdf.py -o out.pdf spur_z35   # selected cases
    python scripts/fit_report_pdf.py --json data.json      # also dump the measured data

Reuse: ``collect_gear(gear, name, purpose)`` measures any gear object, and
``write_report(path, reports)`` renders a dict of such reports.

Distances in module units, angles in radians. Only matplotlib is needed.
"""

import argparse
import datetime
import json
import platform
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
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "tests"))

import fit_metrics as fm  # noqa: E402
from gear_cases import GEAR_CASES, GEAR_CASES_BY_NAME  # noqa: E402
from py_gearworks.fit_defs import FIT_TOLERANCE, PROFILE_BUDGET  # noqa: E402
from py_gearworks.functions import ratbezier, ratbezier_diff_t  # noqa: E402

PROFILE_TARGET = PROFILE_BUDGET * FIT_TOLERANCE
SURFACE_TARGET = FIT_TOLERANCE

# --- style ------------------------------------------------------------------------

INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
SURFACE = "#fcfcfb"
NEUTRAL = "#f0efec"
SERIES = [
    "#2a78d6",
    "#eb6834",
    "#1baf7a",
    "#eda100",
    "#e87ba4",
    "#008300",
    "#6250d6",
    "#e34948",
]
BLUE_RAMP = [
    "#cde2fb",
    "#9ec5f4",
    "#6da7ec",
    "#3987e5",
    "#256abf",
    "#184f95",
    "#0d366b",
]
OVER_TARGET = "#fbd5d4"
SEQ = LinearSegmentedColormap.from_list("seq_blue", BLUE_RAMP[1:])
DEV_NORM = LogNorm(1e-8, FIT_TOLERANCE)  # segment deviation colors, all case pages

A4 = (8.27, 11.69)
MARGIN_L, MARGIN_R = 0.08, 0.92
TINY = 1e-12  # below this a value counts as zero (exact conversion, float noise)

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

# summary metrics: key, short label, target (None: no absolute target)
METRICS = [
    ("profile_dev_max", "prof dev", PROFILE_TARGET),
    ("surface_dev_max", "surf dev", SURFACE_TARGET),
    ("profile_sphere_max", "sphere", PROFILE_TARGET),
    ("profile_tan_max", "prof tan", None),
    ("join_tan_max", "join tan", None),
    ("seam_tan_max", "seam tan", None),
    ("join_gap_max", "join gap", None),
]
CURVE_ABBREV = {
    "InvoluteCurve": "inv",
    "SphericalInvoluteCurve": "sph",
    "OctoidCurve": "oct",
    "CycloidCurve": "cyc",
    "CycloidConicCurve": "ccyc",
    "ArcCurve": "arc",
}
TOOTH_ROLES = {"rd", "tooth", "ra", "mirror"}  # drawn in the profile views


# --- data -------------------------------------------------------------------------


def curve_type(label):
    """'tooth[1].InvoluteCurve[undercut]' -> 'InvoluteCurve[undercut]'."""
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
    curve's length parameter, signed along the in-surface normal."""
    s = np.linspace(0, 1, n)
    exact = seg.exact(s)
    ctrl, w = seg.fitted.points, seg.fitted.weights
    t_dense = np.linspace(0, 1, fm.N_DENSE)
    fitted_dense = ratbezier(t_dense, ctrl, w)
    t = fm.closest_param_ratbezier(
        exact, ctrl, w, t_dense[fm.nearest_index(exact, fitted_dense)]
    )
    fitted = ratbezier(t, ctrl, w)
    tan_exact = fm.exact_tangent(seg.exact, s)
    normal = _normals(exact, tan_exact, sphere)
    return {
        "s": s,
        "exact": exact,
        "signed": np.sum((fitted - exact) * normal, axis=1),
        "tan": fm.angle_between(tan_exact, ratbezier_diff_t(t, ctrl, w)),
        "normal": normal,
    }


def collect_gear(gear, name, purpose="", known_issue=""):
    """Build a gear object's part, measure the fit, keep what the pages need.

    Parameters
    ----------
    gear
        A wrapper gear (``SpurGear``, ``BevelGear``, ...), not yet built.
    name, purpose, known_issue : str
        Shown on the pages.

    Returns
    -------
    dict
        ``fit_metrics.measure_builder`` output plus build information and the
        shapes of z segment 0, first level.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fm.record_fits() as rec:
            start = time.perf_counter()
            gear.build_part()
            build_time = time.perf_counter() - start
        report = fm.measure_builder(gear.builder)
    b = gear.builder
    report.update(
        name=name,
        purpose=purpose,
        known_issue=known_issue,
        optimizer=rec.summary(),
        build_time=build_time,
        n_points_vert=int(b.n_points_vert),
        n_slices=int(b.n_z_tweens),
        z_vals=[float(z) for z in b.z_vals],
        z_levels=[[float(z) for z in zl] for zl in b.z_levels],
    )
    segments = fm.paired_segments(b.gear_stacks[0][0], b.spline_profile_stacks[0][0])
    sphere = fm.profile_sphere(b, 0, 0)
    report["sphere"] = (
        None if sphere is None else (sphere[0].tolist(), float(sphere[1]))
    )
    shapes = []
    for seg in segments:
        shapes.append(
            {
                "label": seg.label,
                "exact_pts": seg.exact(np.linspace(0, 1, 121)),
                "converted_exactly": bool(seg.converted_exactly),
                "n_ctrl": int(seg.fitted.points.shape[0]),
                "trace": (
                    None
                    if seg.converted_exactly or fm._is_degenerate(seg)
                    else segment_trace(seg, sphere)
                ),
            }
        )
    report["shapes"] = shapes
    return report


def collect_case(case):
    """``collect_gear`` for a ``gear_cases.GearCase``."""
    return collect_gear(case.build(), case.name, case.purpose, case.known_issue)


def git_info():
    def run(*args):
        try:
            return subprocess.run(
                ["git", *args],
                cwd=REPO_ROOT,
                capture_output=True,
                text=True,
                check=True,
            ).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return ""

    return {
        "commit": run("rev-parse", "--short", "HEAD"),
        "branch": run("rev-parse", "--abbrev-ref", "HEAD"),
        "dirty": bool(run("status", "--porcelain", "--untracked-files=no")),
        "date": datetime.date.today().isoformat(),
        "python": platform.python_version(),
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


def paragraph(fig, x, y, text, width=110, size=8, color=INK, line=1.45):
    """Write wrapped text; return the y below it (figure coordinates)."""
    lines = []
    for para in text.split("\n"):
        lines += textwrap.wrap(para, width) or [""]
    dy = size * line / 72 / A4[1]
    for k, ln in enumerate(lines):
        fig.text(x, y - k * dy, ln, fontsize=size, color=color, va="top")
    return y - len(lines) * dy


def bullets(fig, x, y, items, width=104, size=8, gap=0.004):
    for item in items:
        fig.text(x, y, "•", fontsize=size, color=INK2, va="top")
        y = paragraph(fig, x + 0.018, y, item, width=width, size=size) - gap
    return y


def draw_table(
    ax, header, rows, col_widths, align=None, size=7, cell_colors=None, bold_first=False
):
    """Plain table on an axis with hairlines. cell_colors[i][j]: background or None."""
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    n = len(rows) + 1
    ax.set_ylim(0, n)
    xs = np.concatenate([[0], np.cumsum(col_widths)]) / sum(col_widths)
    align = align or (["left"] + ["right"] * (len(header) - 1))

    def put(i, j, text, **kw):
        y = n - i - 0.5
        if align[j] == "left":
            ax.text(xs[j] + 0.005, y, text, ha="left", va="center", fontsize=size, **kw)
        else:
            ax.text(
                xs[j + 1] - 0.005, y, text, ha="right", va="center", fontsize=size, **kw
            )

    for j, h in enumerate(header):
        put(0, j, h, color=INK2, fontweight="bold")
    ax.axhline(n - 1, color=AXIS, lw=0.8)
    for i, row in enumerate(rows, start=1):
        for j, cell in enumerate(row):
            if cell_colors and cell_colors[i - 1][j]:
                ax.add_patch(
                    plt.Rectangle(
                        (xs[j], n - i - 1),
                        xs[j + 1] - xs[j],
                        1,
                        color=cell_colors[i - 1][j],
                        lw=0,
                        zorder=0,
                    )
                )
            put(
                i,
                j,
                cell,
                color=INK,
                fontweight="bold" if (bold_first and j == 0) else None,
            )
        ax.axhline(n - i - 1, color=GRID, lw=0.4)


def log_axis(ax, axis="x"):
    getattr(ax, f"set_{axis}scale")("log")
    getattr(ax, f"{axis}axis").set_minor_formatter(NullFormatter())
    ax.grid(True, which="major", color=GRID, lw=0.5)
    ax.grid(False, which="minor")


def row_labels(ax, y, names):
    ax.set_yticks(y, names)
    ax.tick_params(axis="y", length=0)
    ax.grid(False, axis="y")


class Page:
    """One A4 page: title, rule, footer; saved on exit."""

    def __init__(self, pdf, ctx, title, subtitle=None):
        self.pdf, self.ctx = pdf, ctx
        self.fig = plt.figure(figsize=A4)
        if title:
            self.fig.text(
                MARGIN_L,
                0.955,
                title,
                fontsize=14,
                fontweight="bold",
                color=INK,
                va="top",
            )
            if subtitle:
                paragraph(
                    self.fig,
                    MARGIN_L,
                    0.935,
                    subtitle,
                    width=125,
                    size=7.5,
                    color=INK2,
                    line=1.3,
                )
            self.fig.add_artist(
                Line2D([MARGIN_L, MARGIN_R], [0.905, 0.905], color=AXIS, lw=0.6)
            )

    def __enter__(self):
        return self.fig

    def __exit__(self, *exc):
        info = self.ctx["info"]
        self.ctx["page"] += 1
        self.fig.text(
            MARGIN_L,
            0.025,
            f"py_gearworks fit metrics · {info['branch']} @ "
            f"{info['commit']}{' (dirty)' if info['dirty'] else ''} · "
            f"{info['date']}",
            fontsize=6.5,
            color=MUTED,
        )
        self.fig.text(
            MARGIN_R,
            0.025,
            str(self.ctx["page"]),
            fontsize=6.5,
            color=MUTED,
            ha="right",
        )
        self.pdf.savefig(self.fig)
        plt.close(self.fig)
        return False


def fitted_rows(report):
    """Profile segment rows that were actually fitted (not exact conversions)."""
    return [r for r in report["profile_segments"] if not r["converted_exactly"]]


def tooth_points(report):
    """'type n' for the fitted tooth side segments, z segment 0, e.g. 'inv 4, inv 4'."""
    out = []
    for sh in report["shapes"]:
        if role(sh["label"]) == "tooth" and not sh["converted_exactly"]:
            name = curve_type(sh["label"]).split("[")[0]
            out.append(f"{CURVE_ABBREV.get(name, name)} {sh['n_ctrl']}")
    return ", ".join(out)


# --- pages ------------------------------------------------------------------------


def page_cover(pdf, reports, ctx):
    info = ctx["info"]
    with Page(pdf, ctx, None) as fig:
        fig.text(
            MARGIN_L,
            0.93,
            "Fitting accuracy report",
            fontsize=22,
            fontweight="bold",
            color=INK,
        )
        fig.text(
            MARGIN_L,
            0.905,
            "Rational Bézier fit of the gear set, against the fit "
            "targets (REWORK_PLAN 5.2)",
            fontsize=10,
            color=INK2,
        )
        fig.text(
            MARGIN_L,
            0.882,
            f"{info['date']} · branch {info['branch']} @ "
            f"{info['commit']}{' + uncommitted changes' if info['dirty'] else ''} · "
            f"Python {info['python']} · {len(reports)} gears",
            fontsize=7.5,
            color=MUTED,
        )
        s = {n: r["summary"] for n, r in reports.items()}

        def worst(key):
            n = max(s, key=lambda k: s[k][key])
            return s[n][key], n

        tiles = [
            (
                "worst profile deviation",
                *worst("profile_dev_max"),
                f"module · target {PROFILE_TARGET:.0e}",
            ),
            (
                "worst surface deviation",
                *worst("surface_dev_max"),
                f"module · target {SURFACE_TARGET:.0e}",
            ),
            ("worst tangent join", *worst("join_tan_max"), "rad"),
            (
                "total build time",
                sum(r["build_time"] for r in reports.values()),
                f"{len(reports)} gears",
                "s",
            ),
        ]
        w, gap, y0, h = 0.19, 0.0133, 0.76, 0.095
        for k, (title, val, sub, unit) in enumerate(tiles):
            ax = fig.add_axes([MARGIN_L + k * (w + gap), y0, w, h])
            ax.set_axis_off()
            ax.add_patch(
                plt.Rectangle((0, 0), 1, 1, color=NEUTRAL, lw=0, transform=ax.transAxes)
            )
            ax.text(0.07, 0.82, title, fontsize=7, color=INK2, transform=ax.transAxes)
            ax.text(
                0.07,
                0.42,
                f"{val:.1f}" if unit == "s" else f"{val:.2e}",
                fontsize=15,
                fontweight="bold",
                color=INK,
                transform=ax.transAxes,
            )
            ax.text(
                0.07,
                0.14,
                f"{unit} · {sub}" if unit == "s" else f"{sub}\n{unit}",
                fontsize=6.3,
                color=MUTED,
                transform=ax.transAxes,
                va="bottom",
            )

        over = [
            (n, label)
            for n in s
            for key, label, target in METRICS
            if target is not None and s[n][key] > target
        ]
        status = (
            "All gears meet the fit targets."
            if not over
            else "Over target: " + ", ".join(f"{n} ({lab})" for n, lab in over) + "."
        )
        fig.text(
            MARGIN_L,
            0.725,
            "Status",
            fontsize=11,
            fontweight="bold",
            color=INK,
            va="top",
        )
        y = bullets(
            fig,
            MARGIN_L,
            0.70,
            [
                status,
                f"Targets (py_gearworks.fit_defs): FIT_TOLERANCE {FIT_TOLERANCE:.0e} module for "
                f"the side surfaces, {PROFILE_BUDGET:.0%} of it ({PROFILE_TARGET:.0e}) for the "
                "profile fit.",
            ],
        )
        y -= 0.015
        fig.text(
            MARGIN_L,
            y,
            "What is measured",
            fontsize=11,
            fontweight="bold",
            color=INK,
            va="top",
        )
        bullets(
            fig,
            MARGIN_L,
            y - 0.025,
            [
                "Profile deviation: each fitted 2D segment (curves.fit_ratbezier_curve) against "
                "its exact curve, at the first, middle and last fitted z level of each z "
                "segment. Two-sided closest-point distance at points that are not the fit "
                "samples.",
                "Surface deviation: exact profile points at z levels between the fitted ones "
                "against the side patches (conv_spline.fit_bezier_rows): the total error of the "
                "side faces. Measured against the segment's patch and its neighbours.",
                "Tangent error: angle between exact and fitted tangent along each fitted "
                "segment. Join angle: fitted end tangents where the exact curves are tangent "
                "(< 1e-4 rad). Seam angle: normal angle across patch seams at those joins.",
                "Off-sphere (bevel only): radial distance of the fitted profile from the "
                "sphere the exact profile lies on.",
                "Lines and arcs under 180° convert exactly, without fitting ('exact').",
                "Units: distances in module, angles in radians.",
            ],
            size=7.5,
        )


def page_summary(pdf, reports, ctx):
    with Page(
        pdf,
        ctx,
        "Summary per gear",
        "Worst value per gear over all measured z levels. Shaded: over the fit "
        "target. Fit settings as chosen by the fit_defs rules.",
    ) as fig:
        header = [
            "gear",
            *(lab for _, lab, _ in METRICS),
            "n vert",
            "slices",
            "tooth pts",
            "build s",
        ]
        rows, colors = [], []
        for name, rep in reports.items():
            s = rep["summary"]
            bevel = rep["sphere"] is not None
            rows.append(
                [
                    name,
                    *(
                        "–"
                        if (k == "profile_sphere_max" and not bevel)
                        else fmt_e(s[k])
                        for k, _, _ in METRICS
                    ),
                    str(rep["n_points_vert"]),
                    str(rep["n_slices"]),
                    tooth_points(rep),
                    f"{rep['build_time']:.1f}",
                ]
            )
            colors.append(
                [None]
                + [
                    OVER_TARGET if t is not None and s[k] > t else None
                    for k, _, t in METRICS
                ]
                + [None] * 4
            )
        ax = fig.add_axes(
            [
                MARGIN_L - 0.05,
                0.89 - 0.022 * (len(rows) + 1),
                MARGIN_R - MARGIN_L + 0.1,
                0.022 * (len(rows) + 1),
            ]
        )
        draw_table(
            ax,
            header,
            rows,
            [3.1] + [1.12] * 7 + [0.7, 0.7, 1.5, 0.8],
            size=6.2,
            cell_colors=colors,
            bold_first=True,
        )

        y = 0.89 - 0.022 * (len(rows) + 1) - 0.03
        fig.text(
            MARGIN_L,
            y,
            "Where the worst value sits",
            fontsize=10,
            fontweight="bold",
            color=INK,
            va="top",
        )
        rows2 = [
            [
                n,
                short_label(r["summary"]["profile_dev_max_at"], 40),
                short_label(r["summary"]["surface_dev_max_at"], 40),
            ]
            for n, r in reports.items()
        ]
        h2 = 0.0165 * (len(rows2) + 1)
        ax = fig.add_axes([MARGIN_L, y - 0.02 - h2, MARGIN_R - MARGIN_L, h2])
        draw_table(
            ax,
            ["gear", "profile dev at", "surface dev at"],
            rows2,
            [2.6, 4.2, 4.2],
            align=["left"] * 3,
            size=6.5,
            bold_first=True,
        )

        y -= 0.05 + h2
        fig.text(
            MARGIN_L, y, "Gears", fontsize=10, fontweight="bold", color=INK, va="top"
        )
        y -= 0.025
        for name, rep in reports.items():
            fig.text(
                MARGIN_L, y, name, fontsize=6.8, fontweight="bold", color=INK, va="top"
            )
            y = (
                paragraph(
                    fig,
                    MARGIN_L + 0.2,
                    y,
                    rep["purpose"] or "–",
                    width=105,
                    size=6.8,
                    color=INK2,
                )
                - 0.002
            )


def _dot_rows(ax, names, series, xlabel, targets=()):
    """Horizontal dot plot: one row per gear, one marker per series, log x."""
    y = np.arange(len(names))[::-1]
    for k, (label, values, marker) in enumerate(series):
        v = np.array([np.nan if (x is None or x < TINY) else x for x in values])
        ax.scatter(
            v,
            y + (k - (len(series) - 1) / 2) * 0.18,
            s=26,
            color=SERIES[k],
            marker=marker,
            label=label,
            zorder=3,
            edgecolor="white",
            linewidth=0.6,
        )
    for value, label in targets:
        ax.axvline(value, color=INK2, lw=0.8, ls="--", zorder=2)
        ax.text(value, y.max() + 0.6, f" {label}", fontsize=6, color=INK2, va="bottom")
    row_labels(ax, y, names)
    log_axis(ax, "x")
    for yy in y:
        ax.axhline(yy, color=GRID, lw=0.4, zorder=0)
    ax.set_xlabel(xlabel)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.04),
        ncol=len(series),
        handletextpad=0.3,
        columnspacing=1.5,
    )


def page_overview(pdf, reports, ctx):
    with Page(
        pdf,
        ctx,
        "Overview",
        "Log scale; zero values (exact conversions, no tangent join) are left out. "
        "Dashed: fit targets.",
    ) as fig:
        names = list(reports)
        s = [reports[n]["summary"] for n in names]
        ax = fig.add_axes([0.27, 0.56, 0.65, 0.3])
        _dot_rows(
            ax,
            names,
            [
                ("profile deviation", [x["profile_dev_max"] for x in s], "o"),
                ("surface deviation", [x["surface_dev_max"] for x in s], "D"),
                (
                    "off-sphere (bevel)",
                    [
                        x["profile_sphere_max"] if reports[n]["sphere"] else None
                        for x, n in zip(s, names)
                    ],
                    "s",
                ),
            ],
            "max deviation [module]",
            targets=[(PROFILE_TARGET, "profile"), (SURFACE_TARGET, "surface")],
        )
        ax.set_title("Deviation", pad=26)
        ax = fig.add_axes([0.27, 0.13, 0.65, 0.3])
        _dot_rows(
            ax,
            names,
            [
                ("along fitted segment", [x["profile_tan_max"] for x in s], "o"),
                ("at tangent joins", [x["join_tan_max"] for x in s], "D"),
                ("across patch seams", [x["seam_tan_max"] for x in s], "s"),
            ],
            "max angle [rad]",
        )
        ax.set_title("Tangent and normal angle error", pad=26)


def page_by_curve_type(pdf, reports, ctx):
    with Page(
        pdf,
        ctx,
        "Profile error by source curve type",
        "Each dot: worst value of one fitted tooth-side segment of one gear (the "
        "mirror side is the same). The worst gear per type is named.",
    ) as fig:
        by_type = {}
        for name, rep in reports.items():
            n_ctrl = {sh["label"]: sh["n_ctrl"] for sh in rep["shapes"]}
            worst = {}
            for r in fitted_rows(rep):
                if role(r["label"]) == "mirror":
                    continue
                w = worst.setdefault(r["label"], {"dev": 0, "tan": 0})
                w["dev"] = max(w["dev"], r["dev_max"])
                w["tan"] = max(w["tan"], r["tan_max"])
            for label, w in worst.items():
                by_type.setdefault(curve_type(label), []).append(
                    (name, w["dev"], w["tan"], n_ctrl.get(label))
                )
        types = sorted(by_type, key=lambda t: max(p[1] for p in by_type[t]))
        for panel, (key, xlabel, rect, target) in enumerate(
            [
                (1, "max deviation [module]", [0.3, 0.6, 0.62, 0.27], PROFILE_TARGET),
                (
                    2,
                    "max tangent error along segment [rad]",
                    [0.3, 0.25, 0.62, 0.27],
                    None,
                ),
            ]
        ):
            ax = fig.add_axes(rect)
            for i, t in enumerate(types):
                pts = by_type[t]
                jitter = np.linspace(-0.22, 0.22, len(pts)) if len(pts) > 1 else [0]
                for p, dj in zip(pts, jitter):
                    ax.scatter(
                        p[key],
                        i + dj,
                        s=22,
                        color=MUTED,
                        zorder=3,
                        edgecolor="white",
                        linewidth=0.5,
                    )
                worst = max(pts, key=lambda p: p[key])
                ax.annotate(
                    worst[0],
                    (worst[key], i),
                    xytext=(5, 0),
                    textcoords="offset points",
                    fontsize=6,
                    color=INK2,
                    va="center",
                )
            if target:
                ax.axvline(target, color=INK2, lw=0.8, ls="--")
            row_labels(ax, range(len(types)), types)
            ax.set_ylim(-0.6, len(types) - 0.4)
            log_axis(ax, "x")
            ax.set_xlabel(xlabel)
            ax.set_title(["Deviation", "Tangent error"][panel] + " per segment", pad=6)
            xl = ax.get_xlim()
            ax.set_xlim(xl[0], xl[1] * 3)
        rows = []
        for t in reversed(types):
            pts = by_type[t]
            devs = [p[1] for p in pts]
            ns = sorted({p[3] for p in pts if p[3]})
            rows.append(
                [
                    t,
                    str(len(pts)),
                    ", ".join(map(str, ns)),
                    f"{min(devs):.1e}",
                    f"{np.median(devs):.1e}",
                    f"{max(devs):.1e}",
                    f"{max(p[2] for p in pts):.1e}",
                ]
            )
        ax = fig.add_axes(
            [MARGIN_L, 0.05, MARGIN_R - MARGIN_L, 0.022 * (len(rows) + 1)]
        )
        draw_table(
            ax,
            [
                "curve type",
                "segments",
                "points",
                "dev min",
                "dev median",
                "dev max",
                "tan max",
            ],
            rows,
            [3, 0.9, 0.9, 1.2, 1.2, 1.2, 1.2],
            size=6.8,
            bold_first=True,
        )


def page_health(pdf, reports, ctx):
    with Page(
        pdf,
        ctx,
        "Fit health",
        "Rational weights, optimizer status and timing. Weights must stay positive; "
        "a wide range is a sign of a stretched parametrization.",
    ) as fig:
        names = list(reports)
        y = np.arange(len(names))[::-1]
        ax = fig.add_axes([0.27, 0.6, 0.65, 0.27])
        for yy, n in zip(y, names):
            s = reports[n]["summary"]
            fr = fitted_rows(reports[n])
            ax.plot(
                [s["weight_min"], s["weight_max"]],
                [yy, yy],
                color=AXIS,
                lw=5,
                solid_capstyle="butt",
                zorder=2,
            )
            if fr:
                flo, fhi = min(r["w_min"] for r in fr), max(r["w_max"] for r in fr)
                ax.plot(
                    [flo, fhi],
                    [yy, yy],
                    color=SERIES[0],
                    lw=2.5,
                    solid_capstyle="round",
                    zorder=3,
                )
                ax.text(
                    s["weight_max"],
                    yy,
                    f"  fitted {flo:.3f} – {fhi:.3f}",
                    va="center",
                    fontsize=6.5,
                    color=INK2,
                )
        ax.legend(
            handles=[
                Line2D([], [], color=SERIES[0], lw=2.5),
                Line2D([], [], color=AXIS, lw=5),
            ],
            labels=["fitted profile segments", "all (incl. exact arcs, surfaces)"],
            loc="lower center",
            bbox_to_anchor=(0.5, 1.0),
            ncol=2,
        )
        ax.axvline(1, color=MUTED, lw=0.8, ls="--")
        row_labels(ax, y, names)
        xl = ax.get_xlim()
        ax.set_xlim(xl[0], xl[1] + (xl[1] - xl[0]) * 0.35)
        ax.set_xlabel("weight")
        ax.set_title("Weight range", pad=18)
        paragraph(
            fig,
            0.27,
            0.555,
            "Exactly converted arcs carry weight cos(θ/2) at the middle control point: "
            "0.5 is a 120° arc, not an optimizer bound.",
            size=6.8,
            color=INK2,
            width=95,
        )

        ax = fig.add_axes([0.27, 0.2, 0.65, 0.3])
        prof = np.array([reports[n]["optimizer"]["profile_time"] for n in names])
        surf = np.array([reports[n]["optimizer"]["surface_time"] for n in names])
        build = np.array([reports[n]["build_time"] for n in names])
        rest = np.maximum(build - prof - surf, 0)
        ax.barh(y, prof, height=0.55, color=SERIES[0], label="profile fits", zorder=3)
        ax.barh(
            y,
            surf,
            left=prof,
            height=0.55,
            color=SERIES[1],
            label="surface fits",
            zorder=3,
        )
        ax.barh(
            y,
            rest,
            left=prof + surf,
            height=0.55,
            color=AXIS,
            label="rest of build_part()",
            zorder=3,
        )
        for yy, b in zip(y, build):
            ax.text(b, yy, f"  {b:.1f} s", va="center", fontsize=6.5, color=INK2)
        row_labels(ax, y, names)
        ax.set_xlabel("time [s]")
        ax.set_title("Build time split", pad=18)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
        ax.set_xlim(0, ax.get_xlim()[1] * 1.12)

        def stopped(o, kind):
            return o[f"{kind}_fits"] - o[f"{kind}_status_counts"].get("0", 0)

        capped = [
            f"{n} {stopped(r['optimizer'], 'profile')}/{r['optimizer']['profile_fits']}"
            for n, r in reports.items()
            if stopped(r["optimizer"], "profile")
        ]
        paragraph(
            fig,
            MARGIN_L,
            0.12,
            "Profile fits stopped at max_nfev (accuracy is in the deviation columns, "
            "a stopped fit is not necessarily a bad one): "
            + (", ".join(capped) if capped else "none")
            + ". Timing is wall clock, "
            "single run.",
            size=6.8,
            color=INK2,
            width=130,
        )


def tooth_shapes(rep):
    """Shapes of one tooth period (root, flanks, tip), without the outer ring."""
    return [sh for sh in rep["shapes"] if role(sh["label"]) in TOOTH_ROLES]


def _view_2d(rep):
    """Projection of profile points to the page: top-down for cylindrical gears; for
    bevel gears a central projection from the sphere center onto the plane tangent
    to the sphere at the tooth's center (the view along the cone generatrix).
    The tooth points up: the gear's radial direction at the tooth is +y.

    Returns
    -------
    Callable[[np.ndarray], np.ndarray]
        (k, 3) -> (k, 2).
    """
    # center on the flanks: the profile is symmetric about the tooth's center plane
    flanks = [sh for sh in rep["shapes"] if role(sh["label"]) in ("tooth", "mirror")]
    mean = np.concatenate([sh["exact_pts"] for sh in flanks or tooth_shapes(rep)]).mean(
        axis=0
    )
    radial = np.array([mean[0], mean[1], 0.0]) / np.hypot(mean[0], mean[1])
    if rep["sphere"] is None:
        # top view: rotate the radial direction onto +y
        e2 = radial
        e1 = np.array([e2[1], -e2[0], 0.0])
        return lambda p: np.asarray(p) @ np.stack([e1, e2], axis=1)
    center, radius = np.array(rep["sphere"][0]), rep["sphere"][1]
    d = mean - center
    d /= np.linalg.norm(d)
    e2 = radial - (radial @ d) * d
    e2 /= np.linalg.norm(e2)
    e1 = np.cross(d, e2)

    def project(p):
        v = np.asarray(p) - center
        return radius * np.stack([v @ e1, v @ e2], axis=1) / (v @ d)[:, None]

    return project


def page_case(pdf, name, rep, ctx):
    view = "from the sphere center" if rep["sphere"] else "top view"
    with Page(pdf, ctx, name, short_label(rep["purpose"], 150)) as fig:
        s, shapes = rep["summary"], rep["shapes"]
        drawn = tooth_shapes(rep)
        tr = _view_2d(rep)
        devs = {
            r["label"]: r["dev_max"]
            for r in rep["profile_segments"]
            if r["z_seg"] == 0 and r["z_level"] == 0
        }

        # left: profile colored by deviation
        ax = fig.add_axes([MARGIN_L, 0.64, 0.4, 0.24])
        ax.set_aspect("equal")
        ax.set_axis_off()
        for sh in drawn:
            p = tr(sh["exact_pts"])
            if sh["converted_exactly"]:
                ax.plot(*p.T, color=AXIS, lw=1.2, ls=(0, (3, 1.5)))
            else:
                ax.plot(
                    *p.T,
                    color=SEQ(DEV_NORM(max(devs.get(sh["label"], 0), DEV_NORM.vmin))),
                    lw=2.6,
                    solid_capstyle="butt",
                )
            ax.plot(*p[[0]].T, "o", ms=2.2, color=INK2, zorder=4)
        cax = fig.add_axes([MARGIN_L, 0.625, 0.4, 0.007])
        cb = fig.colorbar(
            plt.cm.ScalarMappable(norm=DEV_NORM, cmap=SEQ),
            cax=cax,
            orientation="horizontal",
        )
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=6, length=2, color=MUTED)
        cb.set_label(
            "segment max deviation [module] (scale up to FIT_TOLERANCE); dashed: "
            "exact conversion; dots: joins",
            fontsize=6,
            color=INK2,
        )
        ax.set_title(f"Tooth profile, bottom level ({view})", fontsize=8, pad=4)

        # right: magnified normal deviation
        ax = fig.add_axes([0.52, 0.64, 0.4, 0.24])
        ax.set_aspect("equal")
        ax.set_axis_off()
        span = np.ptp(
            np.concatenate([tr(sh["exact_pts"]) for sh in drawn]), axis=0
        ).max()
        max_dev = max(
            [np.abs(sh["trace"]["signed"]).max() for sh in drawn if sh["trace"]]
            + [TINY]
        )
        amp = 1.0
        if max_dev > TINY:
            raw = 0.06 * span / max_dev
            dec = 10 ** np.floor(np.log10(raw))
            amp = max(k * dec for k in (1, 2, 5) if k * dec <= raw)
        for sh in drawn:
            ax.plot(*tr(sh["exact_pts"]).T, color=AXIS, lw=0.8)
            t = sh["trace"]
            if t is not None:
                off = t["exact"] + amp * t["signed"][:, None] * t["normal"]
                ax.plot(*tr(off).T, color=SERIES[1], lw=1.0)
        ax.set_title(f"Normal deviation, magnified ×{amp:.3g}", fontsize=8, pad=4)
        ax.legend(
            handles=[
                Line2D([], [], color=AXIS, lw=0.8),
                Line2D([], [], color=SERIES[1]),
            ],
            labels=["exact", "fitted (offset magnified)"],
            loc="lower center",
            bbox_to_anchor=(0.5, -0.1),
            ncol=2,
        )

        # traces along s, tooth side
        traced = [
            sh
            for sh in shapes
            if sh["trace"] is not None and role(sh["label"]) != "mirror"
        ][:8]
        ax1 = fig.add_axes([MARGIN_L + 0.03, 0.455, 0.35, 0.12])
        ax2 = fig.add_axes([0.57, 0.455, 0.35, 0.12])
        for k, sh in enumerate(traced):
            t = sh["trace"]
            lab = f"{short_label(sh['label'], 38)} ({sh['n_ctrl']} pts)"
            ax1.plot(t["s"], t["signed"], color=SERIES[k], lw=1.2, label=lab)
            ax2.plot(t["s"], t["tan"], color=SERIES[k], lw=1.2, label=lab)
        ax1.axhline(0, color=AXIS, lw=0.6)
        for a, ylabel, title in (
            (ax1, "signed dev. [module]", "Deviation along segment"),
            (ax2, "tangent error [rad]", "Tangent error along segment"),
        ):
            a.set_xlabel("length parameter s along exact segment")
            a.set_ylabel(ylabel)
            a.set_title(title, fontsize=8)
            a.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
            a.yaxis.get_offset_text().set_fontsize(6)
        if traced:
            fig.legend(
                handles=ax1.get_lines()[: len(traced)],
                loc="upper left",
                bbox_to_anchor=(MARGIN_L, 0.405),
                ncol=3,
                fontsize=6.3,
            )

        # segment table, worst over levels
        worst = {}
        for r in rep["profile_segments"]:
            w = worst.setdefault(
                r["label"],
                {
                    "dev": 0,
                    "rms": 0,
                    "tan": 0,
                    "sph": None,
                    "surf": None,
                    "exact": r["converted_exactly"],
                    "wmin": r["w_min"],
                    "wmax": r["w_max"],
                },
            )
            w["dev"] = max(w["dev"], r["dev_max"])
            w["rms"] = max(w["rms"], r["dev_rms"])
            w["tan"] = max(w["tan"], r["tan_max"])
            if r["sphere_max"] is not None:
                w["sph"] = max(w["sph"] or 0, r["sphere_max"])
            w["wmin"] = min(w["wmin"], r["w_min"])
            w["wmax"] = max(w["wmax"], r["w_max"])
        for r in rep["surface_patches"]:
            if r["label"] in worst:
                worst[r["label"]]["surf"] = max(
                    worst[r["label"]]["surf"] or 0, r["dev_max"]
                )
        n_ctrl = {sh["label"]: sh["n_ctrl"] for sh in shapes}
        rows = []
        for lab in [sh["label"] for sh in shapes if role(sh["label"]) != "mirror"]:
            if lab not in worst:
                continue
            w = worst[lab]
            if w["exact"]:
                rows.append(
                    [
                        short_label(lab, 44),
                        "exact",
                        str(n_ctrl.get(lab, "")),
                        "<1e-11" if w["dev"] < 1e-11 else fmt_e(w["dev"]),
                        "",
                        "",
                        "",
                        "",
                        "",
                    ]
                )
                continue
            rows.append(
                [
                    short_label(lab, 44),
                    "fitted",
                    str(n_ctrl.get(lab, "")),
                    fmt_e(w["dev"]),
                    fmt_e(w["rms"]),
                    fmt_e(w["tan"]),
                    fmt_e(w["sph"]) if rep["sphere"] else "–",
                    fmt_e(w["surf"]),
                    f"{w['wmin']:.3f}–{w['wmax']:.3f}",
                ]
            )
        joins = {}
        for j in rep["joins"]:
            if j["tangent"]:
                joins[j["labels"]] = max(joins.get(j["labels"], 0), j["fitted"])
        seams = {sm["labels"]: sm["angle_max"] for sm in rep["seams"]}
        jrows = [
            [
                short_label(lab.replace(" | ", " → "), 80),
                fmt_e(a),
                fmt_e(seams.get(lab)),
            ]
            for lab, a in joins.items()
            if role(lab.split(" | ")[0]) != "mirror"
        ]

        rh, y = 0.0135, 0.36
        ax = fig.add_axes(
            [
                MARGIN_L,
                y - (len(rows) + 1) * rh,
                MARGIN_R - MARGIN_L,
                (len(rows) + 1) * rh,
            ]
        )
        draw_table(
            ax,
            [
                "segment (tooth side)",
                "kind",
                "points",
                "dev max",
                "dev rms",
                "tan max",
                "off-sphere",
                "surf dev",
                "weights",
            ],
            rows,
            [4.2, 0.8, 0.6, 1.1, 1.1, 1.1, 1.1, 1.1, 1.5],
            size=6.5,
        )
        y -= (len(rows) + 1) * rh + 0.015
        if jrows:
            ax = fig.add_axes(
                [
                    MARGIN_L,
                    y - (len(jrows) + 1) * rh,
                    MARGIN_R - MARGIN_L,
                    (len(jrows) + 1) * rh,
                ]
            )
            draw_table(
                ax,
                ["tangent join (tooth side)", "fitted angle", "seam angle"],
                jrows,
                [8.4, 1.4, 1.4],
                size=6.5,
            )
            y -= (len(jrows) + 1) * rh + 0.012
        note = (
            f"z segments: {len(rep['z_vals']) - 1}, n_points_vert "
            f"{rep['n_points_vert']}, {rep['n_slices']} profile slices per segment. "
            f"Totals: profile dev {fmt_e(s['profile_dev_max'])}, surface dev "
            f"{fmt_e(s['surface_dev_max'])}, join tan {fmt_e(s['join_tan_max'])} rad, "
            f"exact join gap {fmt_e(s['exact_join_gap_max'])}, fitted join gap "
            f"{fmt_e(s['join_gap_max'])}. Normal deviation is positive to the left of "
            "the profile direction. Traces are one-sided (exact → fitted) at z "
            "segment 0, first level; table values are two-sided and the worst over all "
            "measured levels."
        )
        if rep["known_issue"]:
            note += f" Known issue: {rep['known_issue']}"
        paragraph(fig, MARGIN_L, y, note, size=6.5, color=INK2, width=140)


def page_z_levels(pdf, name, rep, ctx):
    """Deviation over z, for gears with more than two fitted levels."""
    with Page(
        pdf,
        ctx,
        f"{name}: deviation along the face width",
        "Worst segment per z level: profile deviation at the measured fitted "
        "levels, surface deviation at levels between fitted ones.",
    ) as fig:
        prof, surf = {}, {}
        for r in rep["profile_segments"]:
            z = rep["z_levels"][r["z_seg"]][r["z_level"]]
            prof[z] = max(prof.get(z, 0), r["dev_max"])
        for r in rep["surface_patches"]:
            surf[r["z"]] = max(surf.get(r["z"], 0), r["dev_max"])
        ax = fig.add_axes([0.14, 0.52, 0.78, 0.32])
        for zl in rep["z_levels"]:
            for z in zl:
                ax.axvline(z, color=GRID, lw=0.8, zorder=1)
        for z in rep["z_vals"]:
            ax.axvline(z, color=AXIS, lw=0.9, ls="--", zorder=1)
        zp, zs = sorted(prof), sorted(surf)
        ax.plot(
            zp,
            [prof[z] for z in zp],
            "o",
            color=SERIES[0],
            ms=6,
            label="profile fit",
            zorder=3,
        )
        ax.plot(
            zs,
            [surf[z] for z in zs],
            "D-",
            color=SERIES[1],
            ms=5,
            lw=1.2,
            label="surface fit (total)",
            zorder=3,
        )
        ax.set_xlabel("z; thin lines: profile slices, dashed: z segment boundaries")
        ax.set_ylabel("max deviation [module]")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
        ax.set_ylim(0, None)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
        paragraph(
            fig,
            MARGIN_L,
            0.43,
            f"{len(rep['z_vals']) - 1} z segments, {rep['n_slices']} profile slices "
            f"each (Chebyshev-placed), n_points_vert {rep['n_points_vert']}. The side "
            "patches are lofted through the slices (conv_spline.fit_bezier_rows).",
            size=7.5,
            color=INK2,
            width=120,
        )


GLOBAL_PAGES = [
    page_cover,
    page_summary,
    page_overview,
    page_by_curve_type,
    page_health,
]


def write_report(path, reports, info=None):
    """Render reports ({name: collect_gear(...)}) to a PDF. Returns the page count."""
    ctx = {"info": info or git_info(), "page": 0}
    with PdfPages(path) as pdf:
        for page in GLOBAL_PAGES:
            page(pdf, reports, ctx)
        for name, rep in reports.items():
            page_case(pdf, name, rep, ctx)
            if rep["n_slices"] > 2:
                page_z_levels(pdf, name, rep, ctx)
        meta = pdf.infodict()
        meta["Title"] = "py_gearworks fitting accuracy report"
        meta["Subject"] = "REWORK_PLAN 5.2 fit metrics"
    return ctx["page"]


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
    parser.add_argument(
        "--json", type=Path, help="also write the measured data as JSON"
    )
    args = parser.parse_args()

    unknown = [n for n in args.cases if n not in GEAR_CASES_BY_NAME]
    if unknown:
        parser.error(f"unknown case(s): {', '.join(unknown)}")
    cases = [GEAR_CASES_BY_NAME[n] for n in args.cases] if args.cases else GEAR_CASES

    reports = {}
    for case in cases:
        print(f"measuring {case.name} ...", flush=True)
        reports[case.name] = collect_case(case)
    pages = write_report(args.out, reports)
    if args.json:
        args.json.write_text(
            json.dumps(reports, default=_json_default, indent=1) + "\n"
        )
    print(f"written: {args.out} ({pages} pages)")


if __name__ == "__main__":
    main()
