# Our surface fit vs. build123d / OCCT construction (2026-11-22)

One experiment, so the numbers are indicative. The script was written for the old engine
and `OCP`, and was deleted on 2026-12-28. A new one will be made later. The old one is in
the git history: `git show 2c1bf96:scripts/cad_kernel_comparison.py`.

## Setup
- Gear: `spur_z6_sharp` parameters (z = 6, sharp rack, deep undercut), helical with
  45 deg helix angle, height 4.443 module for 60 deg total twist.
- Ours: default settings (n_points_vert 5 from the rule, 8 slices, 4 points per
  tooth segment).
- Faces: involute flank and undercut of one tooth, full height.
- Measurement, same for all: 920 exact points off every fitting grid, projected onto
  the OCCT surface. Deviation in module units, normal error in rad.
- Samples handed to OCCT: exact surface points, distributed by natural parameter or
  by arc length.

## Per face (flank / undercut)

| Method | Deviation | Normal error | Poles | Time |
|---|---|---|---|---|
| Ours, rational Bezier patch | 4.5e-6 / 1.8e-6 | 5.7e-5 / 1.5e-5 | 5x4 | (1.1 s whole gear) |
| `make_surface_from_array_of_points`, default tol 1e-2 | 5e-3 / 1e-2 | 0.07 / 0.17 | 4x3 | 5 ms |
| same, natural samples, tol 1e-6 | 1.4e-6 / 1.4e-6 | 1.1e-4 / 1.0e-4 | 13x17 | 9 ms |
| same, arc-length samples, tol 1e-6 | 4.8e-5 / 2.8e-6 | 2.9e-3 / 1.6e-4 | 13x18 | 10 ms |
| `make_spline_approx` + `Shell.make_loft`, 12 sections, natural | 1.3e-6 / 3.5e-7 | 9.3e-5 / 2.4e-5 | 19x7 | 12 ms |
| same, arc length | 1.4e-5 / 4.4e-7 | 9.1e-4 / 2.6e-5 | 27x7 | 15 ms |
| `make_gordon_surface`, natural | 5.5e-6 / 6e-7 | 3.9e-4 / 4.9e-5 | 31x19 | ~2 s |
| Twist sweep (`extrude_linear_with_rotation` method) of our fitted section | 1.0e-5 / 5.6e-6 | 6.4e-5 / 2.0e-5 | 4x6 | 1-2 ms |

## Whole gear

| | Valid | Faces | Flank / undercut deviation | Time |
|---|---|---|---|---|
| Ours (`GearBuilder`) | yes | 26 | 4.5e-6 / 1.8e-6 | 1.10 s |
| `Solid.extrude_linear_with_rotation` of our bottom cover | yes | 26 | 1.0e-5 / 5.6e-6 | 0.02 s |

Volumes agree to 1.3e-6 (relative).

## Findings
- Accuracy per control point: ours is best. OCCT reaches a lower deviation only with
  7-30x more poles, and its normals are still worse.
- OCCT fitters need natural-parameter samples too: arc-length sampling is 3-30x worse
  on the flank (square-root behaviour near the base circle). Their default tolerance
  (1e-2) is unusable at gear scale.
- The twist sweep has an error floor of ~9e-6, independent of the section's accuracy:
  its own approximation along the height (degree 5, 6 poles).
- Speed: the twist sweep is ~50x faster for the whole gear, at 2x our deviation and
  10x under the 1e-4 target. It only covers pure screw motion (no crowning or other
  modification along z).
- Our build fits every slice anew, although here each slice is a rotated copy of the
  bottom profile (also scaled for straight and spiral bevels). Fitting once and
  transforming the control points would keep our fit and remove most of that cost.
  Not built or timed yet.

## OCP options not exposed by build123d (not tested)
1. `BRepOffsetAPI_MakePipeShell.SetTolerance` / `SetMaxDegree` / `SetMaxSegments`:
   lower the sweep's error floor; `ErrorOnSurface()` reports the achieved error.
2. `GeomAPI_PointsToBSplineSurface.Init` with `Approx_IsoParametric` (the default is
   chord length), or `Interpolate`.
3. `GeomAPI_PointsToBSpline.Init` with explicit parameters: natural parameters
   straight into the OCCT curve fit.
4. `BRepOffsetAPI_ThruSections.SetParType` / `SetMaxDegree` / `SetCriteriumWeight`,
   if a loft fallback is needed.
5. `GeomFill_NSections` / `GeomFill_Sweep` for geometry-level control; nothing here
   needs them.
