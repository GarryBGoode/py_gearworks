# Bugs

## Deep undercut cuts the teeth off, without a warning (found 2026-12-29)
`SpurGear(6, dedendum_coefficient=2.1)`: the undercuts of both sides meet inside the tooth,
and only a stub is left (tip radius 1.31 instead of 4). The solid is valid and nothing
warns. At 2.05 with long teeth (addendum 2.05) the tooth is still there. Trim does what
ENGINE_DESIGN 2.7 says, the lowest crossing wins, but the preset should warn if the tip is
far below the addendum.

## End chamfer with a plain root: topology change (found 2026-12-29)
`end_chamfer` with a `root_fillet` of 0 or more raises `NotImplementedError: The profile
changes topology along the width` for some tooth counts: `SpurGear(34, width=6,
root_fillet=0.2, end_chamfer=0.1)`. 18 of 216 combinations of ordinary options in a scan,
none of them with the generated root. It happens when the base circle is close to the
root: the piece of the flank below it is there at the end face and vanishes within the
chamfer. test_26 skips these cases.

## Constant height bevel with a root fillet
`BevelGear(constant_height=True, root_fillet=...)` raises "primary_side has no field
'cutter_tip_h'": `constant_height_paramap` needs `undercut=nominal.generated_root`. Its
docstring also wants it before `profile_shift_paramap` in the sum, `BevelGear` adds it last.

## Generated root: cutter deeper than its pointed tooth (bevels open)
A 20 deg rack tooth comes to a point at 2.158 modules. `SpurGear` and `HelicalGear` limit
the dedendum to that, with a warning (`limit_cutter_depth`). `BevelGear` doesn't: the crown
cutter's flanks meet at another height.
A root land about 1e-6 wide (dedendum 1e-6 above the pointed height) gives an invalid solid
on spur gears z = 6, 8, 20. Exactly at the limit, and 1e-9 above, it is valid.

## Invalid solids that look valid
`cad.is_valid` accepts a solid with negative volume, and one with 42 % too much volume (both
seen on a spiral bevel, before the fit was improved). A volume check would catch them.

## Spiral bevel pairs with different widths (found 2026-12-28)
`spiral_angle` is the one at the middle of the width. With different widths (or sizes) the
middles are at different distances from the apex, so gears with opposite `spiral_angle`
don't quite match: 17/31 teeth, module 2, widths 8 and 6, 35 deg overlap by 0.06 mm^3. There
is a warning. The mate needs the angle of gear 1 at its own middle, from the formula in
`fn.circular_trace_angle`, and a matching normal pressure angle. `BevelGearPair` could
calculate them, but `BevelMesh` rejects such gears now. Straight bevels are fine.

# Fitting and output

## Rows along the width
- `placement_sampling` doesn't see changes of the profile shape: crowned teeth get 2 rows,
  which drops the crowning silently. The presets add a row for it, engine gears don't.
- End chamfers of the presets are ruled (2 rows), 3e-4 to 7e-4 modules off. They were made
  so because 3 rows sometimes didn't sew. That was fixed since (`CurveFitOptions.pull`,
  `SurfaceFitOptions.max_shift`), so 3 rows can be tried again.
- Spur z=8, x=0.3, end chamfer 0.25, tip fillet 0.1 is 1.6e-2 off with any fit. The tip
  reduction starts to act inside the chamfer, a kink in the exact shape. Needs a station
  there.
- `end_chamfer_paramap` raises NotImplementedError on cones, because the fit failed. Try
  again with the improved fit.
- Constant height bevels: 4e-4 off with 4 rows without `max_shift`, 2.7e-6 with it. Check if
  the warning in the docstring of `constant_height_paramap` is still true.
- A smaller `pull` (1e-5) fits other gears slightly better, but makes crowned and constant
  height bevels worse. Fixed slice parameters are worse on gears without noise.

## Topology changes along the width
A segment that appears or vanishes along `w` raises NotImplementedError. See also IDEAS.

## Arcs in the CAD output (later)
Arcs should go to the CAD side as arcs (circle edges, and cylinders etc. where a
face allows it), not as rational Beziers and not fitted. Today arcs under 180 deg are
exact rational Beziers, longer ones are fitted (`fit_defs.arc_n_points`). Touches cover and
side face construction and the sewing of side patches to cover edges.

## Helical gears: fit one slice, transform the rest (later)
For a pure screw motion (constant lead, no crowning) every profile slice is a rotated
copy of the bottom one; for straight and spiral bevels a scaled (and rotated) copy.
Fitting once and transforming the control points would keep our fit and remove most
of the build time (see CAD_KERNEL_COMPARISON.md).

## Degree rules without data
`fit_defs.recommend_n_points` uses the octoid rule for spherical involute flanks and
the planar cycloid rule for conic cycloids: no gears with those flanks were sampled.

## Speed
Accepted for the switch, `build_part()` including the gear takes 0.8 to 1.8 times the old
time for most gears (2026-12-28). Slowest: spur z=100 (0.53 s, 6 times the old one). What is
left to gain:
- Spur z=100: about 0.4 s in `cad.py`, mostly `is_valid` (0.23 s) and making the edges
  of the end faces one by one.
- `placement_sampling`: 245 `section_at` calls, about 0.1 s on every gear, also when the
  law is a plain extrusion.
- `GearSection.profile_unit()` regenerates both sides and runs every trim root-find on each
  call, and `boundary()`, `heights()`, `profile()` each call it.

## New CAD kernel comparison script
The old one was deleted on 2026-12-28 (old engine, `OCP`). Make a new one on the new engine
later, results of the old one are in CAD_KERNEL_COMPARISON.md.

# Engine

## Segment labels
Only `defs` labels are reused for now, labels in general are to be rethought.
- The generated root without undercut is still labelled `LABEL_UNDERCUT`.
- The constant-p extension beyond the base circle is unlabelled.

## Limits of the tooth sides
- |gamma| > pi/2 raises NotImplementedError in all of them.
- Tiny curvature: below |kappa| ~ 1e-9 float cancellation takes over (4e-6 at 1e-10). A
  cut-off to the rack branch would fix it, if ever needed.
- `InvoluteToothSide`: "The involute does not reach h=..." on nearly flat bevels (z=6,
  gamma=1.56) is an unhelpful message. The bevel's own involute has a top cusp there.
- `SphericalInvoluteCurve`: arc length inversion stops converging at tiny cone angles
  (gamma = 0.001, R = 4000: RuntimeWarning, residual 2e-9). `crown_rack_flank` is 2.4e-8 to
  5e-8 off the crown gear, growing with R.
- `flank_domain` in `_sphere_curves` invents a limit h_o = h_tip - 1.1: a cutter tip within
  1.1 of the axis fails with a message about h_o.
- `GearDomain.inside_out()` can fail for a small ring: h_o' = -h_a - (h_d - h_o) has to stay
  above -|r|.
- `CycloidToothSide`: a dedendum circle well above half the pitch radius can almost cut the
  tooth off at the root (z = 8, radius 3). No warning. Cycloid bevels aren't checked for fit.
- `OctoidToothSide` gets a corner and a warning beyond gamma ~ 0.85 with very deep roots,
  where the octoid turns back without a cusp.

Known facts, from surveys of the crown cutters: the virtual gear (z / cos(gamma)) only
approximates the undercut limit (z=8, gamma=1.2 is undercut), and octoids have no undercut
beyond gamma ~ 0.85. `bevel_z16_undercut` sits exactly at the undercut limit.

## Trim: side conventions not checked
ENGINE_DESIGN 2.7 says trim checks the side conventions (monotone in h, reaches the
limits) and warns. `trim_sides()` doesn't. The special handling of tangential meetings
isn't there either, no generator needs it yet.

## Profile mods
- Full round: one arc from flank to flank, like the old engine made, needs its own mod.
- Tip fillets and chamfers that don't fit raise `NotImplementedError`, only the root fillet
  is limited by the presets.

## Base section of tiny gears
The base section is unshifted and has to be valid itself: tiny gears whose dedendum only
clears the axis thanks to the profile shift (z=2) raise an error.

# Presets and pairs

- Missing presets: cycloid racks, cycloid and inside bevels, sectors, asymmetric teeth. The
  engine and the output support them. `CycloidGear` has no end chamfer.
- `DEFAULT_BACKLASH` (0.1, pairs/base.py) is a first guess, to be refined.
  `DEFAULT_THINNING` of the involute pairs follows it.
- Gears with `thinning` or `profile_shift` None get equal values. There is no setting for
  the ratio, and no choice of shifts for less undercut or sliding.
- None-or-value for `thinning`, `profile_shift`, `center_distance` and `backlash` gets hard
  to follow. Consider explicit calculation functions instead.
- `PlanetarySet` has no `from_gears`.

## Bevel pairs: profile shifts that don't add up to 0 (discussed 2027-01-01)
Needs a plan, more information on manufacturing practice, and perhaps experience with users.
- Now: a positive sum gives a warning, and the teeth are thinned to reach the backlash. That
  doesn't help the tips: their clearance is dedendum - addendum - (x1 + x2), so with the
  default heights they run into the roots of the mate above a sum of 0.2. The warning doesn't
  say so. A negative sum leaves extra backlash, and is an error if `backlash` is smaller.
- It can be solved like a center distance, with the cone distance as the unknown. The pitch
  cones are then no longer the cones the gears roll on. Exact for spherical involutes, but
  octoids get flank errors (calculated per gear: 0.001 modules at 20/40 teeth with
  x = 0.3 / 0.3, up to 0.013 near the root at 12/12 with 0.5 / 0.5). Or keep the cones and
  generate with the working pressure angle: exact for octoids too, but it needs a cutter with
  an unusual angle.
- Usual practice, as far as known (to be checked): x1 = -x2, a separate thickness balance
  between the gears, and a larger standard pressure angle if both gears are small.
- Concern: such solutions may be impossible to manufacture, unconventional for gear
  designers, or follow conventions but have side effects. Dedicated, well documented design
  functions may suit them better than None-or-value inputs (see above).

## max_number_of_planets ignores the tooth positions (found 2026-12-30)
It assumes exactly even spacing, but planets only fit at multiples of 360 / (z_sun + z_ring)
deg. So its value can collide: 45 / 14 / 75 teeth, module 2, helix angle 15 deg gives 11, but
two of the 11 planets are only 30 deg apart and run into each other (with a warning). 10 fit.
It should return the largest number that fits at the `planet_angles`.

## Rings
- Involute interference is not checked: the ring tip reaching past the end of the line of
  action on the pinion (with 20 deg and standard addendum, pinions below about 20 teeth, or
  larger ones if the ring has a positive profile shift: 40 / 60 teeth, x = -0.2 / 0.4
  overlap by 0.007 modules). Also 40 / 60 teeth, x = 0.3 / -0.3 with `backlash=0` and the
  default thinning, by 0.0016 modules: the ring is moved further than with full
  teeth. Small with a generated pinion root. With a plain one it overlaps at 8 / 60 teeth,
  `root_fillet=(0.2, 0)` and the default backlash, but not at 12 / 60 or 17 / 40.
- Misleading message: `SpurRingPair((20, 50), profile_shift=(0.3, 0.3))` has no center
  distance without backlash. The error talks about "a center distance of nan" and thinner
  teeth, nothing about the profile shifts.
- The check for tip collisions beside the mesh ignores tip fillets, chamfers and backlash,
  so it can warn a bit early.

## 3D contact features, after the migration (decided 2026-12-28)
Both existed in the old API:
- Overlap ratio: contact along the width of helical and spiral teeth.
- Crossed helical gears (non-parallel axes), including the worm approximation. `mesh/`
  raises NotImplementedError.

# Curves and math

## Open curve issues
- `convert_curve_ratbezier` on a nested CurveChain puts a RationalBezierChain inside the
  result, while `RationalBezierChain` declares its members as RationalBezier. Flatten, or
  reject nesting? Silenced with a pyright ignore for now.
- The non-affine branch of `convert_curve_ratbezier` (transforming control points) is an
  approximation.
- `ArcCurve`/`LineCurve` length maps assume linear t<->s; any new subclass with an
  overridden `_compute_lengths` must handle `t_0 > t_1` (reversed curves).
- Batch s2t of cycloids is slower than the others (7.5 ms per 1000 points vs ~1 ms):
  near cusps Newton converges only linearly. A better start or a cusp-aware variable would
  fix it.
- Review ArcCurve in general. Has some old tech debt for sure.

## functions.py leftovers
- `arc_from_2_point` and `arc_from_2_point_center` have no callers. In the former,
  `dp` is undefined when p0 == p1 and curvature != 0 (NameError).
- `bezier_diff_t`: `n == d` runs the loop down to an empty control point array.

## Review 'gamma'
Some involute related function internals use 'gamma' as a generic angle parameter unrelated
to conics. Probably better change that.

## Units in docs
Decided (REWORK_PLAN 2.7): mm, N, MPa, s, °C as plain floats inside. Left: make code and
docs consistent with it (GEOM_CONVENTIONS "Units" still says unitless). The inputs of
presets, pairs and planetary sets state their units (CODING_CONVENTIONS 5.4), most other
docstrings don't, e.g. `engine/`, `mesh/`, `gearmath/`.

# Tooling and tests

## Ruff, locally
Left: a test in the default pytest run that calls `ruff check` and `ruff format --check` on
the new modules and `curves/`. 39 findings there now (2026-12-29), 26 of them missing
docstrings, 6 type parameter syntax (e.g. `PerGear` in `pairs/base.py`).

## Slow matrix in CI
Decide when the slow matrix (test_26, about 2100 pairs) runs in CI. Manual only for now.

## Speed of the default run
Fit metrics (test_07) add ~35 s to the default run locally. If that's too much, move the
per-case fit baselines behind a marker and keep the two measurement self-checks.

## Missing gear cases
Herringbone bevels and herringbone racks have no case.

## Snapshot flank deviation is masked at the end faces
`test_06_snapshot.measure_flank_deviation` measures distance from exact flank points
to all faces of the solid. At the end faces the points lie in the cover plane, so points
inside the fitted profile measure 0. Only the middle level fully measures the side faces.
Values are in world units, unlike the fit metrics. Leave as is (it's a regression check); the
real fit numbers are in test_07 / `scripts/fit_report.py`.

## Numpy-like test helper
A shared test helper (`assert_numpy_like`, from `test_numpy_like` in
test_01_curve.py) and the numpy-like contract as an explicit rule in
CODING_CONVENTIONS 1.2 (scalar -> (3,), (N,) -> (N, 3), also for derivatives).

# Docs

## Docstring math breaks RST
Plain-text math like `|dp/dt|`, `|h|`, `|d|^2` is read by docutils as a substitution
reference: AnalyticCurve.speed (and every curve that inherits it) and most *_speed /
*_arc_length* functions in functions.py. Fix: wrap formulas in double backticks or
`:math:`, or write `abs(...)`.

## Curve library page (docs/source/curves.rst)
InvoluteCurve section is the pilot layout. Remaining named curves to do once the layout is
agreed: SphericalInvoluteCurve, Octoid(+LineOfContact), Cycloid(+Conic), Line, Arc,
RationalBezier(+Chain).

# cut_sim.py
Doesn't run since the switch: it imports from the deleted old engine, and test_02 skips it.
At its rework it also needs `fillet_chain(chain, 0.4, corners=2)` instead of the removed
`fillet_chain_at_index`.
