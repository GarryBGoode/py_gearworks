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

"""Helical z6 pinion: our side surface fit vs. build123d / OCCT surface construction.

Gear: spur_z6_sharp parameters, helix angle 45 deg, height chosen for 60 deg twist.
Faces compared: involute flank and undercut of tooth 0, over the full height.
All results are measured the same way: off-grid exact surface points projected onto
the OCCT surface (GeomAPI_ProjectPointOnSurf), deviation and normal angle.
Findings: design/CAD_KERNEL_COMPARISON.md.

Methods (select with the first argument, default all):
    A  ours: rational Bezier patch from GearToSplines
    B  Face.make_surface_from_array_of_points (GeomAPI_PointsToBSplineSurface)
    C  twist sweep, as Solid.extrude_linear_with_rotation (BRepOffsetAPI_MakePipeShell,
       straight spine + helical auxiliary spine), of one section
    D  Edge.make_spline_approx sections + Shell.make_loft (ThruSections)
    E  Face.make_gordon_surface (slow, ~2 s per face)
    W  whole gear: GearBuilder vs. Solid.extrude_linear_with_rotation of our cover

    python scripts/cad_kernel_comparison.py          # all
    python scripts/cad_kernel_comparison.py ACW      # skip the slow ones
"""

import sys
import time
import warnings
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "tests"))
warnings.simplefilter("ignore")

import build123d as bd  # noqa
from OCP.BRep import BRep_Tool  # noqa
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakePipeShell  # noqa
from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf  # noqa
from OCP.GeomLProp import GeomLProp_SLProps  # noqa
from OCP.gp import gp_Pnt  # noqa

import fit_metrics as fm  # noqa
import py_gearworks as pgw  # noqa
from gear_cases import _SHARP_RACK_HEIGHT, _SHARP_GEAR_PROFILE_SHIFT  # noqa
from py_gearworks.defs import PI  # noqa

RUN = sys.argv[1] if len(sys.argv) > 1 else "ABCDEW"
BETA = PI / 4
TWIST = PI / 3


def make_gear(height):
    return pgw.HelicalGear(
        number_of_teeth=6,
        helix_angle=BETA,
        height=height,
        addendum_coefficient=_SHARP_RACK_HEIGHT,
        dedendum_coefficient=_SHARP_RACK_HEIGHT,
        profile_shift=_SHARP_GEAR_PROFILE_SHIFT,
        tip_truncation=0,
        enable_undercut=True,
    )


def twist_of(gear):
    c = gear.gearcore
    return (
        c.shape_recipe(c.z_vals[-1]).transform.angle
        - c.shape_recipe(c.z_vals[0]).transform.angle
    )


H = 1.0 * TWIST / twist_of(make_gear(1.0))
GEAR = make_gear(H)
CORE = GEAR.gearcore
Z0, Z1 = CORE.z_vals[0], CORE.z_vals[-1]
print(
    f"height {H:.4f} (module units), z {Z0:.4f}..{Z1:.4f}, twist {np.degrees(twist_of(GEAR)):.2f} deg"
)

SEGMENTS = {"flank": 1, "undercut": 0}


def member(z, k):
    prof = CORE.curve_gen_at_z(z)
    curves = [c for c in prof.tooth_curve.get_segments() if c.active]
    return curves[k], prof.transform


def exact_points(k, u, z, natural=True):
    """Exact surface points, u in [0,1] along the segment, shape (len(z), len(u), 3)."""
    out = []
    for zz in z:
        c, tr = member(zz, k)
        if natural:
            p = c._eval_natural(c.t_0 + np.asarray(u) * (c.t_1 - c.t_0))
        else:
            p = c(np.asarray(u, dtype=float))
        out.append(tr(p))
    return np.array(out)


def exact_normals(k, u, z, h=1e-6):
    pu = (exact_points(k, u + h, z) - exact_points(k, u - h, z)) / (2 * h)
    pz = (exact_points(k, u, z + h) - exact_points(k, u, z - h)) / (2 * h)
    n = np.cross(pu, pz)
    return n / np.linalg.norm(n, axis=-1, keepdims=True)


# measurement points: off any grid used below
U_M = (np.arange(40) + 0.5) / 40
Z_M = Z0 + (np.arange(23) + 0.5) / 23 * (Z1 - Z0)
MEAS = {
    name: (
        exact_points(k, U_M, Z_M).reshape(-1, 3),
        exact_normals(k, U_M, Z_M).reshape(-1, 3),
    )
    for name, k in SEGMENTS.items()
}


def surface_of(face):
    return BRep_Tool.Surface_s(face.wrapped)


def describe(surf):
    """Surface type, degrees and pole counts (B-spline and Bezier surfaces)."""
    name = surf.DynamicType().Name()
    try:
        return (
            f"{name} deg {surf.UDegree()}x{surf.VDegree()} "
            f"poles {surf.NbUPoles()}x{surf.NbVPoles()}"
        )
    except AttributeError:
        return name


def measure(face, name):
    pts, nrm = MEAS[name]
    surf = surface_of(face)
    d = np.empty(len(pts))
    ang = np.empty(len(pts))
    for i, (p, ne) in enumerate(zip(pts, nrm)):
        proj = GeomAPI_ProjectPointOnSurf(gp_Pnt(*p), surf)
        if proj.NbPoints() == 0:
            d[i] = np.nan
            ang[i] = np.nan
            continue
        d[i] = proj.LowerDistance()
        u, v = proj.LowerDistanceParameters()
        props = GeomLProp_SLProps(surf, u, v, 1, 1e-12)
        if props.IsNormalDefined():
            n = props.Normal()
            nf = np.array([n.X(), n.Y(), n.Z()])
            ang[i] = np.arccos(min(1.0, abs(float(nf @ ne))))
        else:
            ang[i] = np.nan
    return np.nanmax(d), np.nanmax(ang), int(np.sum(np.isnan(d)))


ROWS = []


def report(method, name, face, t, extra=""):
    try:
        dev, ang, miss = measure(face, name)
        desc = describe(surface_of(face))
    except Exception as e:
        dev, ang, miss, desc = np.nan, np.nan, -1, f"measure failed: {e}"
    ROWS.append(
        (name, method, dev, ang, t, desc + (" " + extra if extra else ""), miss)
    )
    print(
        f"  {name:8s} {method:44s} dev {dev:9.2e}  normal {ang:8.1e} rad  {t*1e3:8.1f} ms  {desc} {extra}"
        + (f"  [{miss} unprojected]" if miss else ""),
        flush=True,
    )


def single_face(shape):
    from OCP.TopoDS import TopoDS

    if not isinstance(shape, bd.Shape):
        shape = bd.Shell(TopoDS.Shell_s(shape))
    faces = shape.faces()
    if len(faces) != 1:
        raise RuntimeError(f"{len(faces)} faces")
    return faces[0]


# --- A: ours --------------------------------------------------------------------------
t0 = time.perf_counter()
GEAR.build_part()
t_build = time.perf_counter() - t0
B = GEAR.builder
print(
    f"ours: n_points_vert {B.n_points_vert}, slices {B.n_z_tweens}, tooth n_points {B.tooth_n_points}, "
    f"whole build {t_build:.2f} s"
)
labels = [lab for lab, _, _ in fm.exact_closed_segments(B.gear_stacks[0][0])]
patches = fm._patch_arrays(B.side_surf_data[0])
for name, k in (SEGMENTS.items() if "A" in RUN else []):
    idx = [i for i, l in enumerate(labels) if l.startswith(f"tooth[{k}]")][0]
    pts, w = patches[idx]
    face = bd.Face.make_bezier_surface(
        [[bd.Vector(*p) for p in row] for row in pts], w.tolist()
    )
    report(
        "A ours (rational Bezier patch)", name, face, 0.0, "(whole-gear fit, see above)"
    )


# --- B: grid approximation (GeomAPI_PointsToBSplineSurface) ---------------------------
for name, k in (SEGMENTS.items() if "B" in RUN else []):
    for natural, label in ((True, "natural"), (False, "arc length")):
        for nu, nz in ((25, 15), (50, 30)):
            grid = exact_points(
                k, np.linspace(0, 1, nu), np.linspace(Z0, Z1, nz), natural
            )
            pts = [[bd.Vector(*p) for p in row] for row in grid]
            for tol, deg in ((1e-2, 3), (1e-4, 3), (1e-5, 3), (1e-6, 3), (1e-5, 8)):
                try:
                    t0 = time.perf_counter()
                    face = bd.Face.make_surface_from_array_of_points(
                        pts, tol=tol, max_deg=deg
                    )
                    t = time.perf_counter() - t0
                    report(
                        f"B grid {label:10s} {nu}x{nz} tol {tol:.0e} deg<={deg}",
                        name,
                        face,
                        t,
                    )
                except Exception as e:
                    print(
                        f"  {name:8s} B grid {label} {nu}x{nz} tol {tol:.0e} deg {deg}: FAILED {e}"
                    )


# --- C: twist sweep of a section (BRepOffsetAPI_MakePipeShell, aux helix) --------------
def twist_sweep(section_edge, sign):
    spine = bd.Wire([bd.Edge.make_line((0, 0, Z0), (0, 0, Z1))])
    pitch = 360.0 / np.degrees(TWIST) * (Z1 - Z0)
    aux = bd.Wire(
        [bd.Edge.make_helix(pitch, Z1 - Z0, 1, center=(0, 0, Z0), lefthand=sign < 0)]
    )
    b = BRepOffsetAPI_MakePipeShell(spine.wrapped)
    b.SetMode(aux.wrapped, False)  # as Solid.extrude_linear_with_rotation
    b.Add(bd.Wire([section_edge]).wrapped)
    b.Build()
    return single_face(b.Shape())


def best_sweep(name, section_edge, label):
    best = None
    for sign in (1, -1):
        try:
            t0 = time.perf_counter()
            face = twist_sweep(section_edge, sign)
            t = time.perf_counter() - t0
            dev = measure(face, name)[0]
            if best is None or dev < best[0]:
                best = (dev, face, t)
        except Exception as e:
            print(f"  sweep {label} sign {sign} failed: {e}")
    if best:
        report(f"C twist sweep, section: {label}", name, best[1], best[2])


for name, k in (SEGMENTS.items() if "C" in RUN else []):
    # our fitted section at the bottom (exact rational Bezier of the profile fit)
    seg_fit = [
        c
        for c in B.spline_profile_stacks[0][0].profile_closed.get_segments()
        if c.active
    ]
    idx = [i for i, l in enumerate(labels) if l.startswith(f"tooth[{k}]")][0]
    rb = seg_fit[idx]
    edge = bd.Edge.make_bezier(
        *[bd.Vector(*p) for p in rb.points], weights=rb.weights.tolist()
    )
    best_sweep(name, edge, "our Bezier fit")
    for natural, label in ((True, "natural"), (False, "arc length")):
        for n, tol in ((25, 1e-6), (50, 1e-7)):
            pts = exact_points(k, np.linspace(0, 1, n), [Z0], natural)[0]
            t0 = time.perf_counter()
            edge = bd.Edge.make_spline_approx([bd.Vector(*p) for p in pts], tol=tol)
            best_sweep(name, edge, f"spline_approx {label} {n} pts tol {tol:.0e}")

# --- D: loft through approximated sections (ThruSections) -----------------------------
for name, k in (SEGMENTS.items() if "D" in RUN else []):
    for natural, label in ((True, "natural"), (False, "arc length")):
        for n_sec in (6, 12):
            zs = np.linspace(Z0, Z1, n_sec)
            grid = exact_points(k, np.linspace(0, 1, 30), zs, natural)
            t0 = time.perf_counter()
            try:
                wires = [
                    bd.Wire(
                        [
                            bd.Edge.make_spline_approx(
                                [bd.Vector(*p) for p in row], tol=1e-6
                            )
                        ]
                    )
                    for row in grid
                ]
                face = single_face(bd.Shell.make_loft(wires))
                report(
                    f"D loft {label:10s} {n_sec} sections",
                    name,
                    face,
                    time.perf_counter() - t0,
                )
            except Exception as e:
                print(f"  {name:8s} D loft {label} {n_sec}: FAILED {e}")

# --- E: Gordon surface through a curve network ----------------------------------------
for name, k in (SEGMENTS.items() if "E" in RUN else []):
    for natural, label in ((True, "natural"), (False, "arc length")):
        for n_prof, n_guide in ((6, 6), (10, 10)):
            try:
                t0 = time.perf_counter()
                zs = np.linspace(Z0, Z1, n_prof)
                us = np.linspace(0, 1, n_guide)
                prof_pts = exact_points(k, np.linspace(0, 1, 30), zs, natural)
                profiles = [
                    bd.Edge.make_spline_approx([bd.Vector(*p) for p in row], tol=1e-6)
                    for row in prof_pts
                ]
                guide_pts = exact_points(
                    k, us, np.linspace(Z0, Z1, 30), natural
                )  # (30, n_guide, 3)
                guides = [
                    bd.Edge.make_spline_approx(
                        [bd.Vector(*p) for p in guide_pts[:, j]], tol=1e-6
                    )
                    for j in range(n_guide)
                ]
                face = bd.Face.make_gordon_surface(profiles, guides, tolerance=1e-4)
                report(
                    f"E gordon {label:10s} {n_prof}x{n_guide}",
                    name,
                    face,
                    time.perf_counter() - t0,
                )
            except Exception as e:
                print(
                    f"  {name:8s} E gordon {label} {n_prof}x{n_guide}: FAILED {type(e).__name__}: {str(e)[:100]}"
                )


# --- W: whole gear: ours vs. twist extrude of the bottom cover ------------------------
def solid_dev(solid, name, step=3):
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape

    pts = MEAS[name][0][::step]
    d = []
    for p in pts:
        ext = BRepExtrema_DistShapeShape(bd.Vertex(*p).wrapped, solid.wrapped)
        ext.Perform()
        d.append(ext.Value())
    return max(d)


def solid_stats(label, solid, t):
    nf = len(solid.faces())
    devs = {name: solid_dev(solid, name) for name in SEGMENTS}
    print(
        f"  {label:44s} valid {solid.is_valid}  faces {nf:3d}  volume {solid.volume:.6f}  "
        f"flank {devs['flank']:.2e}  undercut {devs['undercut']:.2e}  {t:6.2f} s",
        flush=True,
    )
    ROWS.append(
        (
            "solid",
            label,
            devs["flank"],
            devs["undercut"],
            t,
            f"faces {nf} valid {solid.is_valid}",
            0,
        )
    )


if "W" in RUN:
    print("whole gear (tooth 0 flank / undercut deviation vs. the solid):")
    solid_stats("ours (GearBuilder)", B.solid, t_build)
    t0 = time.perf_counter()
    cover = B.generate_cover(B.spline_profile_stacks[0][0], B.gear_stacks[0][0])
    t_cover = time.perf_counter() - t0
    best = None
    for sign in (1, -1):
        try:
            t0 = time.perf_counter()
            sol = bd.Solid.extrude_linear_with_rotation(
                cover, (0, 0, Z0), (0, 0, Z1 - Z0), sign * np.degrees(TWIST)
            )
            t = time.perf_counter() - t0 + t_cover
            dev = solid_dev(sol, "flank", step=40)
            if best is None or dev < best[0]:
                best = (dev, sol, t)
        except Exception as e:
            print("  twist extrude failed:", e)
    if best:
        solid_stats("twist extrude of our bottom cover", best[1], best[2])
