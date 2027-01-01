# Rework plan

Decisions that still guide the work, and the plan for what is left. Finished work is
removed from here: the engine is described in [ENGINE_DESIGN.md](ENGINE_DESIGN.md), pairs
in `docs/source/development/pairs.rst`, the rest is in the git history. Goals are in
[GOALS.md](GOALS.md), work items and bugs in TODO.md, the removal of the old engine in
[RETIREMENT_PLAN.md](RETIREMENT_PLAN.md).

Status legend: **[open]** under discussion, **[proposed]** recommendation awaiting decision,
**[decided]** agreed.

Focus of the rework: **architecture**. File, class and function organization, coding
patterns, and a structure that lets new gear types, options and calculations be added
without touching the core each time.

---

## 0. Decisions  [decided]

- **CAD strategy:** kernel-neutral core, an OCCT backend for B-rep construction, thin
  adapters on top (build123d first and default). CadQuery or FreeCAD adapters only if
  someone asks.
- **Breaking changes are acceptable.** No deprecation shims. The rework ships as a new
  major version with a short migration note (50–100 daily PyPI downloads, so there are
  real users). The basic API (`SpurGear(...)`, `build_part()`, `mesh_to()`) stays similar
  where that's cheap.
- **The branch stays local through the volatile part** (until about M7), without outside
  contributions. Nothing in the rework may depend on GitHub CI.
- **Feature set focused on sections** until the old engine is gone and cleaned up.
  Crossed helical gears wait for this (TODO "3D contact features").
- **No standard NURBS type**, see 5.1.
- **Units: mm, N, MPa, s, °C**, radians inside, plain floats. See 2.7.
- **Strength first among the new analyses.** It completes the first real design loop:
  profile-shift optimization trading contact ratio against root and flank strength (M4).
- **No new hard dependency.** shapely stays an optional extra for checking.

---

## 1. Status

M0 (safety net), M1 (Bézier rename), M2 (curves) and the content of M3 and M5 are done:
the engine, output, presets, pairs and planetary sets have replaced the old code, which is
deleted. Current work is **M3.5** (section 3).

---

## 2. Target architecture

### 2.1 Overview

Four questions, kept apart:

- **What the gear is**: base `GearSection` + `WidthLaw` + scale, built by the engine.
- **Where it is**: `Placement`.
- **What it meshes with**: pair or train.
- **What we know about it**: analyses.

```
 presets: SpurGear, HelicalGear, BevelGear, CycloidGear, SpurRack, ...   (user API)
     │  translate nominal parameters (module, cone_angle, normal system, ...)
     ▼
 GearSection (GearDomain, tooth side generators, ProfileMods) + WidthLaw
     │
 Gear = section + width_law + scale + Placement
     │  section_at(w) at stations ──► spline fit ──► BRep description ──► OCCT ──► build123d
     │
 pairs, planetary sets (parameters) ──► gears, placed with mesh/ (backlash, phase)
 GearTrain (gears, pairs, shafts, constraints) ──► ratios, assembly checks      (later)
     │
 analyses: contact ratio, backlash; later TCA, strength, efficiency
     │
 design helpers: choose parameters from requirements (GOALS principle 3)        (later)
```

### 2.2 Geometry engine

Implemented, see ENGINE_DESIGN. Not built yet: end surfaces other than planes and spheres
(ENGINE_DESIGN 3.3), and generated tooth sides from a cutter (M7).

**Surface-generated gears** (hypoid, worm wheel, exact face-milled spiral bevel) aren't
section sweeps. They need a second path: meshing equation → tooth-surface point grid →
surface fit → the same BRep description. The output layer's input type should allow
"section stack *or* surface patches". The path itself isn't built in this rework.
Background in 5.4.

### 2.3 Presets  [decided]

A preset is a thin subclass of `Gear`: it translates nominal parameters (a family-specific
dataclass, `gear.nominal`) into section, width law and scale, and adds named accessors.

- No library code checks `isinstance(gear, SpurGear)`. Pairs and analyses read the nominal
  type and the section (`Bend`, γ, generator type), so a hand-built gear with the same
  nominal behaves the same.
- A preset holds no geometry or calculation logic. Normal-to-transverse conversion, module,
  cone angle to half-cone angle and depths to signed `HLimits` happen here and only here.
- The engine never reads nominal parameters. Standard-based analyses do, so they are
  unavailable for gears without them. Geometry-based ones work for every gear.

### 2.4 Speed in iterative design

Values are frozen dataclasses, `Gear` and the pairs are mutable shells around them.
Nothing is computed at construction. What is left:

- **Caches** [later]. Placement and scale don't change the unit geometry, so a spur gear
  could compute one profile, and moving a gear never invalidates anything. Frozen sections
  can be cache keys, except where a generator holds curves or arrays (cut simulation). Per
  object or `functools.lru_cache` on pure functions, no global state. First step: don't
  recompute `profile_unit()` within one call (TODO "Engine").
- **Design loops run on the cheap levels.** An optimizer evaluates nominal formulas
  thousands of times (µs) and never touches curves (ms) or the B-rep (s). Geometry-based
  analysis checks the chosen result once at the end. Analyses declare which level they need.

### 2.5 Pairs, planetary sets, trains

Pairs and planetary sets are implemented and documented in `development/pairs.rst`: inputs
in `targets`, everything else is a result, `mesh/` below for finished gears of any origin.
Imports go one way: `mesh/` <- `presets/` <- `pairs/`.

Reasons that aren't in the docs:

- Setting a target only stores it, results are calculated when read. The pair compares
  values for that, because `targets.profile_shift[0] = 0.3` can't be noticed when it
  happens. Several targets can be changed together before anything is checked.
- `gears()` is a method and makes new gears on purpose: `pair.gear1.width_law += ...` would
  look like it changes the pair.
- Results are grouped by topic (`backlash`, `contact`), not by type of data. What makes
  build123d objects starts with `build_`. Slow calculations are methods.
- The thickness for the backlash comes from the base section plus the nominal profile
  shift. Crowning and end chamfers don't count.
- Planets go to the valid places closest to even spacing, and `bias` turns only them.

Open:

- Move `center_distance` and `working_pressure_angle` from `Backlash` to the mesh. They
  describe the mesh, and `PlanetaryMesh` already has `center_distance`.
- Where materials and loads go when strength comes: arguments, or targets.
- Cycloid racks and bevels work in `mesh/`, but have no preset or pair.
- Multi-stage drives: pairs stacked by coupling a gear of one to a gear of the next.
  `placement` and `direction` are what a stack would set.

**`GearTrain`** [proposed, later]: compound trains, differentials, split-ring planetaries.
The simple planetary set is done without it.

- A **graph**: gears are nodes, edges are *meshes* (a `GearPair`) or *shaft couplings*
  (gears fixed to the same shaft or carrier).
- **Ratios** come from walking the graph, planetary ones via the Willis equation.
- **Placement** is resolved by walking from a fixed gear. Closed loops are *assembly
  constraints* to check, not placements to apply twice.
- Per-mesh analyses run per pair. Overall ratio, efficiency with planetary power flow and
  load per planet are train analyses.

### 2.6 Analyses and capabilities  [proposed]

Two families:

- **Geometry-based**: from the exact sections of both gears in mesh. Contact ratio and
  backlash (done), tooth contact analysis (transmission error), sliding velocity, which
  with a friction model gives efficiency. They work for every tooth form.
- **Standard-based**: ISO 6336 / AGMA strength and ISO 21771 geometry formulas. They need
  the nominal parameters of a specific family. ISO 6336-3 derives the tooth-root geometry
  from the generating rack, which is what a generated tooth side already has.

Mechanism, to come with the first real analysis (M4): plain functions in `analysis/`, each
registered with a requirement predicate.

```python
@analysis("root_strength_iso6336", requires=[parallel_axes, involute_nominal, material, load])
def root_strength_iso6336(pair: GearPair, material: ..., load: LoadCase) -> RootStrengthResult: ...

available(pair)                       # ["contact_ratio", "backlash", ...]
why_not(pair, "root_strength_iso6336")   # "needs InvoluteNominal on both gears; gear 2 is a cycloid"
```

- Requirements are checked against *data* (pair kind, nominal type, material and load
  present), not class hierarchy. The docs can generate the support table from the registry.
- Calling an unsupported analysis raises the same reason `why_not` returns.
- Results are dataclasses with values plus method and assumption notes.
- `GearMaterial`, `LoadCase`, `Lubrication` are separate dataclasses, never stored on
  geometry.
- A plain in-package dict registry. No entry points or plugin framework.

### 2.7 Units and materials  [proposed, except the units]

- **Inside the package** [decided]: plain floats in mm, N, MPa, s, °C. Angles in radians.
  Docstrings state the unit of every physical quantity. mm matches build123d.
- **At the API boundary:** analysis inputs also accept `pint` quantities, converted once on
  entry. Results can be returned as quantities on request. `pint` is an optional extra.
- **Materials:** gear strength needs ISO 6336-5 values (σ_Hlim, σ_Flim, hardness,
  heat-treatment class), which general material libraries don't carry. So the package has
  its own small `GearMaterial` dataclass with a table of common gear materials. An adapter
  imports general properties (E, ν, density).
- **build123d:** the candidate for general properties is **py-materials** (`pymat`), a
  separate pint-based package. Plan: an optional `GearMaterial.from_pymat(...)`, and the
  build123d adapter applies the material to the `Part`. *To confirm: is this the library
  meant, or did build123d add its own?*

### 2.8 Output

Target layering: spline fitting → neutral BRep description (patches + topology) → OCCT
backend → build123d adapter, and 2D export (DXF / SVG) directly from
`GearSection.boundary()`. Today `output/` goes from the fit to build123d solids directly.
Steps in M6.

### 2.9 Package layout

Exists: `curves/`, `engine/` (with `flanks/`), `gearmath/`, `paramaps.py`, `output/`,
`presets/`, `mesh/`, `pairs/`. Mechanism and library are kept in separate modules
(CODING_CONVENTIONS 2.4); `engine/flanks/` and `engine/profile_mods.py` are libraries and
move out of `engine/` when they grow. `functions.py` is the pure math module.

Planned, names are placeholders:

```
analysis/       registry, ISO 21771, ISO 6336, TCA, efficiency
materials.py    GearMaterial, material table, pymat adapter
design/         parameter-selection helpers, optimizers
trains/         GearTrain graph, ratios, assembly constraints
engine/generation.py   envelope / cut-sim machinery (M7)
```

### 2.10 Coding patterns

- No object mutates another object. Pairs and trains own their parameters and generate new
  gears from them.
- Value objects are frozen dataclasses. Interfaces are `typing.Protocol`s, no ABC trees,
  inheritance depth ≤ 2.
- Presets hold no geometry logic, only translation.
- No star imports in new modules.

### 2.11 Acceptance test for the design

Where each planned feature lands. If a row needs a change to an `engine/` module
(mechanism), the abstraction is wrong, and that's the cheapest time to find out.

| Feature | Lands in |
|---|---|
| Spiral bevel, exact face-milled | surface path + generated tooth side (face mill) |
| Conic instead of spherical bevel end faces | end surfaces (meridian) / output |
| Asymmetric teeth | `secondary_side` generator + per-corner mods (engine done); preset, analyses read per-side nominal |
| Protuberance, tip relief, 2-angle cutter | generated tooth side with a custom cutter |
| Cycloid drive | tooth side (offset epitrochoid), pair design, analysis |
| Partial gear | `ToothRange` + `Closure` (engine and output done); preset |
| Worm, globoid worm (approx.) | γ varying along `w`, its pitch surface (globoid) open (ENGINE_DESIGN 4.3) |
| Worm, hypoid | surface path + crossed / offset mesh classes |
| Strength (ISO 6336) | analysis; requires `InvoluteNominal` + `GearMaterial` + `LoadCase` |
| Profile-shift optimization | design helper over pair analyses |
| Efficiency | analysis on top of TCA sliding velocities; train-level aggregation |
| Compound train, differential | `GearTrain` graph + presets |

### 2.12 Crossings and contact points  [decided, partly implemented]

Implemented: bias, `crossings`, `points`, `phase_range`, turning gears
to a phase (`mesh/crossings.py`, `GearStage.turned`), lines (`mesh/lines.py`). Not yet: what is under "Left".

Where the teeth of a pair touch, or could touch. Needed by the gear pump example, the
contact ratio guide and the 3D contact features (TODO).

**Terms**

- **Crossing**: the point where a flank of one gear crosses the path of contact. Says
  nothing about touching. Along the width it is a **crossing line** (not "trace",
  `tooth_trace` is something else).
- **Gap**: distance along the path between the crossings of two facing flanks.
- **Contact point**, **contact line**: a crossing where the gap is zero, within a tolerance.
- **Phase**: coordinate on the path of contact. How many tooth pitches the gears turn while
  a crossing moves there from the pitch point. 0 is the pitch point, positive is towards the
  tip of gear 1. It is `TheoreticalPath.phase(s)`.
  *Why not length:* turning, backlash, bias, helix and crowning are all additions to the
  phase, for every tooth form. Octoid paths aren't proportional to length. *Why not from the
  start of the path:* that moves with the tip height and the chamfers.

**Results**

```python
crossing_side = pair.contact.crossings(w=0.5).primary   # or .secondary, or [0], [1]
crossing_side.gear1.points    # (n, 3), world coordinates
crossing_side.gear1.phase     # (n,)
crossing_side.gear1.tooth     # (n,), counted from tooth 0 towards +p
crossing_side.gear2           # the same for gear 2
crossing_side.gap             # (n,), mm

pair.contact.points(w=0.5).primary        # (m, 3), only where the teeth touch
pair.contact.phase_range(w=0.5).primary   # (start, end) of the path of contact
```

- A row is a tooth pair, the same one in `gear1`, `gear2` and `gap`. Rows are in the order of
  the phase, lowest first: from the root to the tip of gear 1. So row 0 isn't a fixed tooth.
- `w` has to be on the gears. Past its end faces a gear has no crossings, while the path of
  contact and the phase range continue there, to draw them next to the gears.
- If only one gear has a crossing (unequal widths, chamfer, past the tip of the other gear),
  the other one is NaN, and so is the gap.
- `points` is empty on both sides with a bias between -1 and 1. `crossings` isn't.
- The length of the phase range is the transverse contact ratio of that side.

**Calculation**

The basic operation is *flank of one gear against one ideal curve*. It is measured on the
real edge, so crowning, end chamfers, unequal widths and bias need no special handling.

1. Intersect the edge of tooth 0 with the theoretical path, extended if needed. This gives
   its phase.
2. The other teeth are whole pitches away. Keep the ones that the edge of this gear reaches
   at this `w`.
3. Turn the phases back into points on the path. Match the rows of the gears by phase.

Within a section this is exact for today's gears, where crowning and end chamfers move all
teeth equally. With tip relief, and on crowned crossed helicals, the whole pitches are only a
first guess, and each tooth gets its own intersection. The form of the result stays.

For modified flanks the gap along the ideal path is an approximation of the real distance,
good for small modifications. Contact of tooth corners off the path (contact ratio below 1)
isn't found.

**Bias and tooth sides** (implemented)

In a mesh, primary flanks only touch primary flanks, and secondary ones secondary ones
(GEOM_CONVENTIONS). So the sign of `bias` names the side:

- `bias=1`: the primary flanks touch, on `path_of_contact[0]`.
- `bias=-1`: the secondary flanks touch, on `path_of_contact[1]`.
- In every mesh, `bias=1` moves gear 2 by half of the backlash towards its own -p: clockwise
  for external gears, anti-clockwise for a ring, -Y for a rack. A pinion that is placed on a
  rack also moves towards -p, and so do planets, whose primary flanks then face both the sun
  and the ring.

*Why:* before, `bias=1` turned gear 2 anti-clockwise, whatever it was. The secondary flanks
touched on external pairs, but the primary ones if gear 2 was a ring.

**Built on top**

- **Turning gears to a phase** (implemented): two numbers of gear 1 on `crossing_side`, and
  the rest is addition.
  - `phase_offset`: how far gear 1 has to go to bring its nearest crossing to the pitch point.
    That is minus the phase of the crossing, between -0.5 and 0.5.
  - `turn_per_phase`: the direction of gear 1 for going forward along the path, as a `turn`.
    -1 (towards -p) on the primary side, 1 on the secondary.

  ```python
  start, end = pair.contact.phase_range().primary
  pair = pair.turned((end + crossing_side.phase_offset) * crossing_side.turn_per_phase)
  ```

  Used by the gear pump example and `plots/guide/contact_ratio.py`. Two contacts symmetric
  around the pitch point are at phases -0.5 and 0.5, if the range includes both.
- **Motion of pairs and sets** (implemented): `turned(turn, fixed=None)`, see "Convention for
  motion" in GEOM_CONVENTIONS. `turn` is an input of its own, applied after the gears are
  placed. *Why not only `placement`:* the placement of gear 2 looks for any tooth that fits.
  After a full turn of gear 1 it would be back at its start, and a rack would never move by
  more than half a pitch. `fixed` is about motion. Which of pinion and rack is at `placement`
  is `placed`, that is layout.
- **Overlap ratio** (implemented): range of `tooth_trace` along the common width / pitch, so
  one half of a herringbone. Nominal: crowning, chamfers and load aren't in it. Total ratio =
  transverse + overlap.
- **Crossing and contact lines in 3D** (implemented): the crossings along `w`.
  `contact.crossing_lines()` has the lines of every tooth of each gear, with the tooth number.
  `contact.lines(tolerance)` has one curve for each pair of teeth that touch, and
  `build_contact_lines` is the same in build123d.
  - Phase along `w` = turn of the helix (exact) + the rest (crowning, chamfers, bias). The rest
    and the ends of the flanks are measured in 7 sections between two stations and
    interpolated. The path itself is the same at every `w`, only moved along the axis or scaled
    towards the apex.
  - Curves are `LineCurve` where straight, otherwise evaluated on the exact path. Chains at a
    herringbone apex, and at the pitch point of cycloids.
  - *Why a tolerance:* crowned teeth touch at a point. The line with a gap of a few microns is
    what a marking test shows. Only its length: the width of the contact patch isn't calculated.
- **Crossed helical gears**: a new mesh class on the same basic operation. They have one line
  of action in space, so there is no common section: `w` is a result, different for each gear
  and row, not an input. It is added to the result then.

**Left**: crossed helicals.

---

## 3. Milestones

- **M3.5. Finish the new API before strength.** [in progress]
  1. *M3 cleanup:* ruff test in the default pytest run (TODO "Tooling"), `profile_unit()`
     reuse (2.4), segment labels (TODO "Engine"), a developer docs page for the engine in
     place of `docs/source/development/architecture.rst`.
  2. *Architecture review.*
  3. *Docs, CI, release* (examples and switch are done): [RETIREMENT_PLAN.md](RETIREMENT_PLAN.md).
- **M4. Strength and the first design loop.** ISO 21771 geometry formulas, ISO 6336-2
  pitting and ISO 6336-3 root bending (method level to be decided), `GearMaterial` with ISO
  6336-5 values, `LoadCase`, units at the boundary. Design helper: optimize the profile
  shifts `x1, x2` of a pair. The objective is contact ratio and/or safety factors.
  Constraints: no undercut, tip thickness above a limit, minimum safety factors, a given
  center distance if one is required. The result is checked once with the geometry-based
  contact ratio. Validate against published worked examples.
- **M6. Output layer.**
  1. Define the neutral BRep description.
  2. All OCCT construction in a backend returning `TopoDS_Shape`.
  3. Reduce the build123d module to an adapter; implement `BasePartObject`; optional
     material.
  4. Merge segments into single B-spline faces to remove seam edges: degree-elevate a
     Bézier chain to a common degree, internal knots of multiplicity `p`. Exact, no refit.
     The result is C0 at the knots, so watch fillets and offsets. Also the extra seams of
     spherical bevel ends.
  5. Optional: 2D DXF / SVG export.
- **M7. Generated flanks.** Move `cut_sim.py` into the engine as a generated tooth side
  (rack cutter first). Compare it against analytic involute + undercut, then decide whether
  the analytic undercut stays. Strength gains the exact root geometry from the cutter.
- **M8. Analysis expansion.** TCA core → efficiency (pair and train). Curvature-based
  wiggle detection in the fit metrics (5.2).
- **M9. New gear types** from the table in 2.11.

M6–M9 can be reordered by interest.

---

## 4. Code quality tooling  [decided]

Ruff for lint and format, run locally, triggered by a test in the default pytest run (not
written yet, TODO "Tooling"). Scope: all new modules and `curves/`. CI fails only on syntax
errors and undefined names, and reports the rest, until the old modules are gone. Type
checking gradually, module by module.

---

## 5. Splines and fitting

### 5.1 Rational Bézier chains, no NURBS type  [decided]

Curves and surfaces are chains of rational Béziers with per-segment degree. Each analytic
curve (flank, undercut, fillet, ...) becomes one segment.

- A Bézier chain *is* a B-spline whose internal knots have multiplicity `p`. A standard
  knot vector adds nothing to the fit, and free-knot optimization is badly conditioned. The
  breaks are already in the best places: the transitions between analytic curves.
- Fixed breaks give every profile along the width the same pole structure, which the
  surface fit depends on.
- Seam edges are an output problem, solved in the backend (M6, step 4).
- End tangents are pinned in the profile fit. If a cut-sim flank (M7) is too hard for one
  segment, split it into several tangent pieces instead of raising the degree.

### 5.2 Fit quality  [decided]

The project's own fitter stays, and its accuracy is measured. Target:
`fit_defs.FIT_TOLERANCE = 1e-4` module (about 1 micron at module 10), of which the profile
fit may use 0.3 (`PROFILE_BUDGET`). How it works is in the docstrings of `fit_defs`,
`curves/curve_ops.py` and `output/`.

- **Metrics** (`tests/fit_metrics.py`, report: `scripts/fit_report.py`): deviation from the
  exact geometry at points that aren't fit samples, for profiles and side surfaces
  separately; tangent error along each segment, a cheap stand-in for wiggle detection;
  angles at joins and seams; distance from the sphere on bevels; weights and solver status.
- `test_07_fit_metrics.py` checks for regression against stored baselines, not against the
  target.
- Degrees come from rules (`recommend_n_points`), fitted on about 640 sampled tooth curves.
- The metrics stay in tests/ until the output layer (M6) gives them a home. M7 needs them
  as a tool.
- Comparison with build123d / OCCT surface construction:
  [CAD_KERNEL_COMPARISON.md](CAD_KERNEL_COMPARISON.md).

### 5.3 Dependencies considered

| Package | Use |
|---|---|
| shapely | 2D booleans and distances for cut-sim checks. Optional extra. |
| pint | Units at the API boundary. Optional extra. |
| py-materials (`pymat`) | Material properties. Optional, via adapter. To confirm (2.7). |
| geomdl / splipy | Not needed without an in-package NURBS type. At most test references. |
| manifold3d | Only for cross-checking a 3D material-removal cut sim. Never output. |

### 5.4 Surface-generated gears (background)

Hypoids and worm wheels follow the analytic route (Litvin, *Gear Geometry and Applied
Theory*): cutter surface + machine kinematics → solve the equation of meshing → point
grid → fit with the project's fitter into rational Bézier surface patches → bound by
face and root cones. That needs a surface sampler and a surface fitter, not a full
`Surface` kernel.

---

## 6. Documentation  [proposed]

### 6.1 The design/ files

They're **working documents**, written for the maintainers (and for Claude). The stable
ones, GOALS, CODING_CONVENTIONS and GEOM_CONVENTIONS, should also appear in the developer
docs. Single source, no copies: add `myst-parser` to the Sphinx setup and pull them in with
MyST's `{include}` directive.

When something lands, its *what and why* moves into the developer docs, and the plan entry
shrinks to a pointer. So the plan only holds open items, and the docs never describe
something that doesn't exist yet.

### 6.2 Definition of done

- **API**: public functions and classes have numpydoc docstrings, with units for
  physical quantities and shapes for arrays.
- **Developer docs**: each new mechanism has a section on what it is and how to extend it.
- **User docs**: each user-visible feature has a short section and an example in
  `examples/`, which `test_02` runs. Snippets in docs are tested.
- **Analyses**: a method page stating the standard and method level, the assumptions,
  and a validation case against published numbers.
- **Build**: Sphinx builds in CI with warnings as errors.

Figures are generated from code at docs build time where possible.

---

## 7. Open questions

- **Material library**: is py-materials the one meant (2.7)?
- **ISO 6336 sources**: no access to the standards, so M4 works from textbooks with worked
  examples, to be chosen. Which method level: B for root and flank with simplified factors,
  or C-style shortcuts first?
- **Design-loop objective**: maximize contact ratio subject to minimum safety factors,
  or balance root safety between pinion and wheel (a common shift-split criterion)?
  Probably both, as options.
- **Analytic undercut**: does it stay once generated flanks exist (M7)?
- **3D in analyses**: start with 2D section + standard factors (face load, helix
  overlap), or plan 3D load sharing early?
- **Project name**, if the branch forks into a new project.
