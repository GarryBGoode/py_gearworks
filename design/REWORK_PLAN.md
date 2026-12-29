# Rework plan

Working document for the strategic rework. IDEAS.md is the free-form idea list and
TODO.md tracks ongoing work items. This file records decisions, reasoning and the
agreed plan. The high-level goals it serves are in [GOALS.md](GOALS.md).

Status legend: **[open]** under discussion, **[proposed]** recommendation awaiting decision,
**[decided]** agreed.

Focus of the rework: **architecture**. File, class and function organization, coding
patterns, and a structure that lets new gear types, options and calculations be added
without touching the core each time.

**Status (2026-12-23):** M0, M1, M2 done. M3 about half done: the engine design
was worked out in [ENGINE_DESIGN.md](ENGINE_DESIGN.md) instead of M3a as planned,
and the 2D engine (domain, tooth sides, trim, profile mods, closure) and `Gear` with
`WidthLaw` exist in `engine/`. Next: output of an engine `Gear` as a solid (M3e).
Section 2 was synced to the engine terms on 2026-12-23; where it and ENGINE_DESIGN
disagree, ENGINE_DESIGN is newer.

---

## 0. Decisions so far  [decided]

- **CAD strategy: status quo (old option D).** Kernel-neutral core, an OCP backend for
  B-rep construction, thin adapters on top (build123d first and default). CadQuery or
  FreeCAD adapters only if someone asks.
- **Breaking changes are acceptable.** The rework is a long-lived branch. No
  deprecation shims are planned for now. Forking into a new project stays an option if
  the branch gets too painful. The basic user-level API (`SpurGear(...)`,
  `HelicalGear(...)`, `build_part()`, `mesh_to()`) should keep working where it's
  cheap. It's what most users touch, and keeping it costs little.
- **No standard NURBS type. Rename what exists.** The current "NURBS" is chained
  rational Béziers with per-segment degree, and its `knots` are pole-index breakpoints,
  not a knot vector. It stays that way, under names that say what it is (section 5.1).
  A Bézier chain is exactly a B-spline with internal knots of multiplicity `p`, so a
  standard knot vector adds nothing to the fit. Where one is needed (single OCCT faces
  without seams), it's built in the OCP backend at output time. The fitting *method*
  (scipy-optimized control points) stays; it was reworked against a global tolerance,
  with tangent joins, on 2026-11-22 (section 5.2). Fitting accuracy is measured
  (section 5.2). No ambition for novel fitting research.
- **Units: mm, N, MPa, s, °C** (angles in radians internally, GEOM_CONVENTIONS). Plain
  floats inside the package, no home-grown unit handling. Unit-aware input and output
  goes through an existing library at the API boundary (section 2.7).
- **Strength first among the new analyses.** It completes the first real design loop:
  profile-shift optimization trading contact ratio against root and flank strength
  (section 3, milestone M4).
- **`GearPair` and `GearTrain` are separate classes.** A pair is the parameters of
  exactly two gears in mesh, and generates them. A train is a many-gear system: planetary first, others later (section 2.5).
- **No new hard dependency.** shapely as an optional extra for cut-sim checking.
- **Three generalization targets drive the engine design** (decided 2026-12-02):
  circular *and* linear tooth pattern (gear and rack), incomplete gears (a 20-tooth
  pitch arc with 7 teeth made and 13 cut out), and asymmetric tooth profiles. The
  section abstraction is done right when all three fall out of it without special
  cases (M3). In the engine they are `Bend` (signed curvature: gear, rack, inside
  ring), `ToothRange` + `Closure` (incomplete gears) and separate primary and
  secondary tooth sides (asymmetric teeth); see ENGINE_DESIGN 2.
- **The engine design lives in [ENGINE_DESIGN.md](ENGINE_DESIGN.md)** (2026-12). It
  replaced the section model of M3a and the `GearSpec` / pattern / body layering of
  the first draft of section 2. This plan keeps the overview and the milestones.
- **The branch stays local through the volatile part** (until about M7). No
  outside contributions while the architecture moves, so nothing in the rework may
  depend on GitHub CI. Tooling (ruff, later Sphinx) runs locally.
- **Usage context:** 50–100 daily PyPI downloads, ~700 around the last release. More
  real users than assumed. This doesn't change the breaking-change decision, but the
  rework should probably ship as a new major version with a short migration note.

---

## 1. What the current structure gets wrong

The diagnosis the architecture has to answer. Grounded in the code as of the
`rework_and_gearcut` branch.

1. **`wrapper.py` does everything** (≈2900 lines). User API, parameter translation into
   engine recipes (`calc_params` per family), positioning (`mesh_to`), analysis
   (`get_contact_ratio`, line of action), and rack geometry built with build123d 2D
   operations. Each gear family re-implements the translation. `HelicalGear` converts
   normal to transverse values by scaling the arguments it passes to `super()`.
2. **The engine exists but can't be driven.** `Gear` + `GearProfileRecipe` +
   `ZFunctionMixin` allow a callable at any depth of any dataclass. Recipe builders
   mutate the tooth generator they're given (`default_gear_recipe` sets
   `tooth_generator.pitch_radius`, ...), `swap_tooth_generator` copies fields across.
   Nothing documents or exercises the engine directly, so it isn't really public.
3. **Geometry, placement and pairing are tangled.** `Gear.transform` carries both the
   placement and the module scale. `mesh_to` lives on the gear and branches on
   cone angle, inside teeth and helix angle. Pair validity checks are scattered (and
   one was wrong, fixed 2026-11-22). The rack has its own copy of meshing logic.
   `adapt_cycloid_radii` mutates *both* gears: a cycloid's geometry depends on its mate,
   and there's no place for that.
4. **Analysis is tacked on.** Contact ratio functions take `InvoluteGear` and reach into
   `gearcore.shape_recipe`. There's no place for strength or efficiency, and no way to
   say "this pair doesn't support that".
5. **Two construction routes, not unified.** Analytic flanks (`gearteeth.py`, with an
   analytic undercut) vs. envelope generation (`examples/cut_sim.py`). The rack is built
   outside both.
6. **`z` is an unbounded running variable.** References are taken at `z=0` (the
   crowning / `mesh_to` problem in IDEAS.md), and station insertion (herringbone,
   high twist) is done ad hoc in preset constructors.
7. **Mechanism and library are mixed** in `curve.py`, `core.py`, `gearteeth.py`
   (CODING_CONVENTIONS 2.4).
8. **Eager computation.** `Curve.__init__` and every `set_start_on`, `set_end_on`,
   `reverse` call `update_lengths()`, which samples the curve to build the
   length-parameter lookup. Curves get created and trimmed many times per section, so
   this has been a bottleneck. Mutable curves forced eager updates, because there was
   no safe point to invalidate a cache.
   *Partly addressed in M2:* most named curves now have closed-form lengths
   (`AnalyticCurve`), so the update is cheap for them.
   *Done 2026-12-28:* the lookup is lazy, see 2.4 item 3.

---

## 2. Target architecture  [proposed]

### 2.1 Overview

Four questions, kept apart:

- **What the gear is**: base `GearSection` + `WidthLaw` + scale, built by the engine.
- **Where it is**: `Placement`.
- **What it meshes with**: pair or train.
- **What we know about it**: analyses.

```
 presets: SpurGear, HelicalGear, BevelGear, CycloidGear, Rack, ...   (user API)
     │  translate nominal parameters (module, cone_angle, normal system, ...)
     ▼
 GearSection (GearDomain, tooth side generators, ProfileMods) + WidthLaw
     │
 Gear = section + width_law + scale + Placement
     │  section_at(w) at stations ──► spline fit ──► BRep description ──► OCP ──► build123d
     │
 GearPair (parameters) ──► two gears, placed with GearMesh (backlash, phase)
 GearTrain (gears, pairs, shafts, constraints) ──► ratios, assembly checks
     │
 analyses (registry with requirements): contact ratio, backlash, TCA, strength, efficiency
     │
 design helpers: choose parameters from requirements (principle 3)
```

### 2.2 Geometry engine (the mechanism)  [decided, mostly implemented in M3]

Full design: ENGINE_DESIGN.md. In one line: `Gear = GearSection swept along a
WidthLaw`, plus scale and placement. All construction is at unit module, in the
section's unit frame (reference pitch point on the origin, tooth along +X).

**1. Domain** (`engine/domain.py`, ENGINE_DESIGN 2.2–2.6, 2.8). `GearDomain` answers
the flank-independent questions and is passed to every step:

- `Bend`: signed pitch curvature `κ = 2 / z_equiv`. `κ > 0` gear, `κ = 0` rack,
  `κ < 0` inside ring. Owns the tooth-to-tooth motion (`motion(phase)`). This is the
  "pattern supplies the frame" idea of the first draft: sections don't know whether
  they belong to a gear or a rack.
- `ToothRange` (which teeth exist, in phase, whole or half phases) and `Closure`
  (toothless lengths before and after). A full gear, a disc with missing teeth, a
  sector and a rack with plain ends are all range + closure. Replaces the planned
  `CircularPattern(n_teeth, inside, n_cutout)` / `LinearPattern`.
- `HLimits` (`h_a`, `h_d`, `h_o`, signed) and γ (half-cone angle; carrier surface is
  a plane or a sphere). These may vary along the width, `Bend`, `ToothRange` and
  `Closure` may not.
- hpv coordinates on the carrier surface (height, pitch, normal): every gear looks
  like a rack in them. Used for bookkeeping (limits, phase, trim), never for metric
  operations.

**2. Tooth side generators** (`engine/profile.py` protocols, `engine/flanks/`
library; ENGINE_DESIGN 2.7). What the first draft called a flank source.
`ToothSideGen.gen_tooth_curve(domain)` returns one primary-oriented side in the unit
frame, role-labelled, monotone in `h` where possible. Generators have natural
parameters only and read κ, γ, limits from the domain, never copy them.
`DomainToothSideGen` for generators that need the domain; a generator raises
`NotImplementedError` for domain kinds it doesn't cover.

- Analytic: `LinearToothSide`, `InvoluteToothSide`, `OctoidToothSide`.
- Generated (rack / crown cutter kinematics, closed-form trochoid):
  `InvoluteUndercutToothSide`, `OctoidUndercutToothSide`.
- Envelope from a cutter (cut simulation) is a later generator of the same protocol
  (M7). Additive and subtractive definitions are two implementations, not two
  pipelines.

Asymmetric teeth: `GearSection.secondary_side` is a second generator; `None` means
the primary mirrored.

**3. GearSection** (`engine/section.py`). A valid 2D gear on its carrier surface:
`domain`, `primary_side`, `secondary_side`, `mods`, and its `placement` / `scale` in
the gear frame. Fixed pipeline:

1. generate both sides,
2. trim them into a `GearProfile` (`trim_sides`: lowest primary/secondary crossing
   above `h_d` or `h_a`, highest gap crossing below `h_a` or `h_d`),
3. profile mods (`ProfileMods`): tip reduction, then corner mods (`Fillet`,
   `Chamfer`), under the half rule,
4. pattern over the `ToothRange`,
5. closure: `boundary()` returns closed loops, material on the left.

*No mirror plane* [implemented]: nothing assumes a symmetry plane. Each side is
generated on its own, trim works on the two sides and the neighbour tooth
(`motion(1)`), and degenerate cases are named outcomes of trim: pointed tooth
(inactive addendum), sharp root (inactive dedendum), both. The `GearProfile` always
has the same 8 slots (`primary`, `primary_tip`, `addendum`, `secondary_tip`,
`secondary`, `secondary_root`, `dedendum`, `primary_root`); an unmodified corner or a
vanished land is an inactive curve. `GearSection.heights()` reports reached tip and
root heights and per-label `h` ranges (the realized involute range for contact
ratio).

`GearProfile` replaces today's `GearRefProfile`; the section pipeline replaces
`generate_reference_profile` + `trim_reference_profile` +
`generate_profile_extensions` and the `generate_boundary*` variants.

**4. WidthLaw** (`engine/gear.py`, ENGINE_DESIGN 4). `w ∈ [0, 1]` along the face
width replaces `z`. `WidthLaw.section_at(section, w) -> GearSection` is the only
place a callable is evaluated. Core implementation: `OverlayLaw`, a mapping from
field paths to `WidthFunc`s (`(w, base) -> value`; `Offset_WF`, `Gain_WF`,
`Override_WF`):

```python
law = OverlayLaw({
    "placement.z": Offset_WF(lambda w: w * b / m),     # straight extrusion
    "placement.yaw": Offset_WF(lambda w: w * twist),   # helix
    "mods.primary_root.radius": Gain_WF(lambda w: 1 - 0.2 * w),
})
```

Any float field of the section can vary (generator and mod parameters included);
`domain.bend`, `domain.range`, `domain.closure` and placement fields other than `yaw`
and `z` can't. Paths are validated against the base section when the `Gear` is
built. User-level parameters that map to several section values (profile shift,
helix from β, bevel cone, crowning) are translated by *paramaps* (ENGINE_DESIGN
4.5): library functions in `paramaps.py` that return small overlays, composed with
`+`, which stacks entries on a shared path instead of overwriting. Replaces
`ZFunctionMixin` and the "callable anywhere" typing (IDEAS.md "Typing of shape
recipe"). The planned modifier library (`Helix`, `Crowning`, ...) as named engine
objects was dropped.

A cone (bevel) is not a body type: it is a pair of coupled `scale` and
`placement.z` entries along `w` that keeps the sections on spheres around one apex,
written by the `PitchSurface` paramap, a pitch cone (ENGINE_DESIGN 4.3, 4.5).

**5. Body: stations and end surfaces** [proposed, not built]. Stations are the `w`
values where topology or geometry changes sharply (herringbone apex), for output
and fitting. End surfaces are surfaces of revolution given by a meridian (plane,
sphere, back cone); for M3 only planes, i.e. the first and last sections
(ENGINE_DESIGN 3.3). Where they live on `Gear` is still open.

**Surface-generated gears** (hypoid, worm wheel, exact face-milled spiral bevel) aren't
section sweeps. They need a second path: meshing equation → tooth-surface point grid →
surface fit → the same BRep description. The output layer's input type should allow
"section stack *or* surface patches" from the start. The path itself isn't built in this
rework. Background in section 5.4.

### 2.3 Gear object, nominal parameters, placement  [decided, ENGINE_DESIGN 3]

- **`Gear`** (`engine/gear.py`): base `GearSection` + `WidthLaw` + `scale` +
  `Placement`. The base section's center frame is the gear frame (identity placement,
  scale 1, checked). It returns geometry, in world coordinates by default:
  `section_at(w)` (gear frame), `profile_at(w)`, `boundary_at(w)`; later slices and
  reference geometry for positioning. It doesn't mesh or analyse. Mutable: a gear is
  moved or resized by assigning `placement`, `scale`, `section` or `width_law`.
- **No `GearSpec`.** The first draft had a `GearSpec` holding the module and a
  `Gear` holding the nominal. Replaced: the engine's own language is `Bend`,
  `ToothRange`, limits, γ, generators and mods; scale lives on `Gear`; the face width
  is literal, so the width law stores `b / m`.
- **Nominal parameters**: a family-specific dataclass held by the preset, e.g.
  `InvoluteNominal(z, m_n, alpha_n, beta, x, b, ...)`, `CycloidNominal`,
  `BevelNominal`. The engine never reads it. Standard-based analyses and design
  helpers do. A gear made directly from the engine has no nominal parameters, so
  standard-formula analyses are unavailable for it while geometry-based ones still
  work.
- **`Placement`**: `x, y, z, roll, pitch, yaw`, a frozen dataclass, `R = Rx(roll) @
  Ry(pitch) @ Rz(yaw)` (yaw is the spin about the gear's own axis). The same type is
  used on `Gear` (world) and on `GearSection` (gear frame, only `yaw` and `z` vary
  along `w`). No module scaling in it.
- **Presets**: translate nominal parameters into section, width law and scale.
  Normal-to-transverse conversion, module, cone angle vs. half-cone angle
  (GEOM_CONVENTIONS), positive depths to signed `HLimits` happen here and only here.

**Preset form  [decided 2026-12-02: A, thin subclasses with the two rules below].**
There are two ways to write a preset.

*A. Thin subclass:* a class whose only job is translation in `__init__`, plus named
accessors.

```python
class SpurGear(Gear):
    def __init__(self, number_of_teeth, module=1.0, height=1.0,
                 pressure_angle=20 * PI / 180, profile_shift=0.0, ...):
        self.nominal = InvoluteNominal(z=number_of_teeth, m_n=module,
                                       alpha_n=pressure_angle, x=profile_shift,
                                       b=height)
        super().__init__(section=involute_section(self.nominal),
                         width_law=straight_extrusion(height / module),
                         scale=module)

    @property
    def number_of_teeth(self) -> int:
        return self.nominal.z

gear = SpurGear(number_of_teeth=12, module=2)   # today's call style keeps working
isinstance(gear, SpurGear)                      # True
```

*B. Factory function:* there's one `Gear` class, and the family lives only in the
nominal type.

```python
def spur_gear(number_of_teeth, module=1.0, height=1.0, ...) -> Gear:
    nominal = InvoluteNominal(z=number_of_teeth, m_n=module, ...)
    return Gear(section=involute_section(nominal), ...)

gear = spur_gear(number_of_teeth=12, module=2)
```

| | A. subclass | B. factory |
|---|---|---|
| Today's `SpurGear(...)` calls | keep working | need an alias, and `isinstance` breaks |
| IDE completion of family attributes | yes (`gear.helix_angle`) | through `gear.nominal` |
| Docs | one class page per gear type | one function page per gear type |
| Risk | logic creeps back into subclasses (the old god-class problem) | none of that |
| Type honesty | a `SpurGear` whose section was replaced with a helix is a lie | none of that |

**Recommendation: A, with two rules.**

- No library code checks `isinstance(gear, SpurGear)`. Capabilities, analyses and pair
  classification read the nominal type and the section (`Bend`, γ, generator type).
  So a hand-built gear with an `InvoluteNominal` behaves exactly like a `SpurGear`.
- A preset holds no geometry or calculation logic, only translation and accessors.
  Paramaps (ENGINE_DESIGN 4.5) are a tool for this, not a pattern to force on
  everything [decided 2026-12-27]: constant values go directly into the base section
  where that is simpler (e.g. tooth thinning), conversions into `gearmath/basic_gearmath.py`.

`SpurGear` and `HelicalGear` then differ only in defaults, since both produce
`InvoluteNominal`.

### 2.4 Immutable values in iterative design  [proposed]

Concern: iterative design means many small changes. Immutable values must not mean
recomputing everything. The answer has four parts.

1. **Immutable core, mutable shell.** [implemented] All engine values are frozen
   dataclasses (`Placement`, `Bend`, `ToothRange`, `Closure`, `HLimits`,
   `GearDomain`, `GearSection`, generators, mods). Changes go through
   `dataclasses.replace`, which reruns the construction checks and is also how the
   `WidthLaw` works. `Gear` and presets stay mutable: `gear.module = 2` on a preset
   replaces the section or scale.
2. **Layered caches keyed by the part that matters.** [later, not in M3] Each stage
   depends only on part of the definition:

   | Stage | Depends on | Cost |
   |---|---|---|
   | nominal formulas (ISO 21771 geometry, ISO 6336) | nominal | µs |
   | tooth side at a station | generator + `GearDomain` | ms |
   | profile (trim + mods) | unit part of `GearSection` | ms |
   | sections at stations | `WidthLaw`, stations | 10s of ms |
   | spline fit, BRep | sections + fit settings | seconds |

   Placement and scale don't change the unit geometry, so a spur gear computes one
   profile, and moving or rescaling a gear never invalidates a cache. Frozen
   dataclasses hash by their fields, so sections can be cache keys, except where a
   generator holds curves or arrays (cut simulation, custom flank curves): those are
   left out. Caches are per object or `functools.lru_cache` on pure stage
   functions, not global state. Today `GearSection.profile_unit()` recomputes on every
   call (TODO.md "Review findings, engine split").
3. **Lazy evaluation.** Nothing is computed at construction. Curves compute their
   length lookup on first use, not in `__init__`.
   Trimming returns a new curve (`trimmed()`, CODING_CONVENTIONS 4.1) whose lookup is
   again computed only if needed. Closed-form lengths are used where they exist.
   Status: closed-form lengths done in M2 (line, arc, involute, spherical involute,
   octoid, cycloids). Lazy lookup and `trimmed()` done 2026-12-28. Curves stay
   mutable, so it is not a `cached_property`: `update_lengths()` marks the lookup as
   outdated, trims and reverses do that on their own. The curve ends (s = 0, 1) don't
   need the lookup. The engine trims with `trimmed()`.
4. **Design loops run on the cheap levels.** A profile-shift optimizer evaluates
   nominal formulas thousands of times and never touches curves. Geometry-based
   analysis checks the chosen result once at the end. The architecture should make this
   the natural path: analyses declare which level they need.

### 2.5 Pairs, trains and positioning

#### Targets and results  [decided 2026-12-29, implemented for all pairs and planetary sets]

**A pair is the one object the user works with. Inputs are set in `pair.targets`,
everything else on the pair is a result.** It connects the technical parts (geometry,
backlash, contact, later strength and efficiency), and doesn't calculate itself.

*Why:* pairs were first made from finished gears. When they became parameter sets, the
first version stayed below as `mesh/`, and showed through: the center distance was at
`pair.mesh().backlash.center_distance`, while `pair.center_distance` was an input, None by
default.

```python
pair = SpurGearPair((12, 23), module=3, backlash=0.1)   # the inputs, kept in targets
pair.targets.center_distance = 53
pair.center_distance, pair.ratio, pair.thinning          # basic results
pair.backlash.normal                                     # results by topic
pair.contact.transverse_ratio()
pair.gears(), pair.build_parts()
pair.strength(load, materials)                           # later
```

- **All inputs are in `targets`**, not only those that can also be a result. Which ones
  depend on each other will change (thinning, backlash and center distance now, profile
  shift later). Asked and actual values can then have the same name.
- **Results are grouped by topic**, not by type of data (numbers, curves, CAD): otherwise
  the contact ratio, the path of contact and its CAD curve are in three places. What makes
  build123d objects starts with `build_`, as on the gears.
- **No `update()`.** Setting a target only stores it. Reading a result calculates again if
  a target has changed since. The pair compares values for that, because
  `targets.profile_shift[0] = 0.3` can't be noticed when it happens. Errors come when
  reading, so several targets can be changed together. The constructor checks at once.
- Slow calculations (CAD, later strength) are methods, and only run when called.
- **Results that were read don't change**, so the ones before and after a change can be
  compared. `gears()` makes new gears on every call.
- **`mesh/` is the layer below**, for finished gears of any origin. The user only needs it
  for modified gears, or gears made from engine parts.
- Inputs are defined once, in the targets dataclass. The constructor of the pair takes its
  signature from there (`inputs_of`), checked with pyright, which VS Code uses.
- **Curves are found by name, in dataclasses**: `gear.circles(w).tip`,
  `pair.contact.curves(w).circles[0].tip`, `.common.path_of_contact[0]`. The `build_`
  versions (`gear.build_circles(w)`, `pair.build_contact_curves(w)`) have the same
  structure with build123d objects, and `compound()` for all of them together. What
  depends on both gears is in `common`, so also the operating pitch circles
  (`.common.operating_pitch[0]`): they come from the center distance.
- `GearStage` is the common base for pairs and planetary sets.

Steps:

1. [done 2026-12-29] `pairs/stage.py` (`GearStage`, `PairStage`), `pairs/results.py`,
   `SpurGearTargets`. Tests in test_25.
2. [done 2026-12-29] Try it out, then decide.
3. [done 2026-12-29] The other pairs, one targets class each (`HelicalGearTargets`, ...).
   `PairStage` is `GearPair` now. `InvolutePair` has the results that need a line of
   action or a free center distance. Backlash of cycloids and bevels: `BacklashValues`,
   the views that every tooth form has. `pair.mesh()` is gone.
4. [done 2026-12-29] Planetary sets. What belongs to one mesh is in `sun_planet` and
   `planet_ring`: `MeshResults` without targets, since the planet is in both. A pair is a
   `GearStage` that has the `MeshResults` itself. `bias` turns the planets only, sun, ring
   and carrier stay. At 1 a planet touches where it has less play.
5. [open] Move `center_distance` and `working_pressure_angle` from `Backlash` to the mesh.
   They describe the mesh, and `PlanetaryMesh` already has `center_distance`.
6. [open] Where materials and loads go when strength comes: arguments, or targets.

The rest of this section describes the pairs before this. It still holds for how gears are
generated. For where inputs and results are, the list above replaces it.

#### Pairs as parameter sets

**A pair holds parameters and generates its gears** [decided 2026-12-27, implemented].
Before, a pair was made from two finished gears, and iterating meant making new gears and
new pairs. Now: parameters -> pair -> gears, backlash, CAD parts.

- **`GearPair` is a mutable dataclass**, the "mutable shell" of 2.4. The gears are made
  again on every call of `gears()`, `mesh()` or `build_parts()` (about 30 ms, without
  geometry), so they can't be out of date. They are methods and not attributes on
  purpose: `pair.gear1.width_law += ...` would look like it changes the pair.
- **One class per kind of gears, with the signature of the presets**: `SpurGearPair`,
  `HelicalGearPair`, `SpurRackPair`, `HelicalRackPair`, `SpurRingPair`,
  `HelicalRingPair`, `CycloidGearPair`, `CycloidRingPair`, `BevelGearPair`. Parameters that can differ take one value or two:
  `profile_shift=(0.3, 0)`, and later `pair.profile_shift[0] = 0.4` (`PerGear`).
- **Mate-dependent geometry** is solved by this: the parameter is on the pair. The rolling
  circles of cycloids (`rolling_radius`: per gear, the circle inside its pitch circle),
  cone angles from the shaft angle, opposite helix and spiral angles. Later: pinion-cutter
  generated internal gears, profile shift split for a center distance.
- **`backlash` is a coefficient by default** [decided 2026-12-27]: circumferential, in
  modules, so one default value (0.1 for now) suits every pair and module.
  `backlash_type` selects another view, e.g. the play angle of a gear.
- **Backlash and center distance** can be left open with None. If both are given (or for
  cycloids and bevels, whose distance is fixed), the pair thins the teeth.
- **`from_gears(gear1, gear2)`** reads the nominal parameters of two presets. The gears
  are not changed. An error if they don't mesh, a warning if they were modified.
- **No object moves another one**: a pair only places the gears it has just made.
- `gear.mesh_to(other, ...)` stays on presets as a convenience, it moves the gear itself.
- Validation: when the pair is made, and whenever gears are generated. Not when a
  parameter is set, since several may have to change together. Unknown names raise.

**`mesh/` does the calculations on two finished gears** of any origin (it is the former
`pairs/`), for the pairs, `mesh_to`, and gears made from engine parts.

- **One small class per arrangement** [replaces `PairKind`]: `CylindricalMesh` (external,
  or a pinion and an inside ring), `RackMesh`, `BevelMesh`. Crossed (crossed
  helical, worm) and offset (hypoid) ones come later. Unsupported combinations raise
  `NotImplementedError` in gear terms (CODING_CONVENTIONS 6).
- **The tooth form is not a second set of mesh classes.** It is read from the tooth sides
  of the sections (not from the preset class, 2.3), and selects the mate check and the
  backlash class. Both gears need the same form.
- The reference width position is the `anchor` of each gear [replaces a pair setting
  `w_ref`; ENGINE_DESIGN 3.4].

**Ring presets** [implemented and conventions decided 2026-12-28]. `SpurRingGear`,
`HelicalRingGear`, `CycloidRingGear`. Parameters are seen from the ring's own teeth, as in
the engine: addendum inwards, positive profile shift inwards (thicker teeth, so
`x1 + x2 = 0` keeps the center distance as for external gears; opposite to the old rings).
The helix angle is the hand, a ring and its pinion have the same sign. No generated root.

**More than two gears.**

- *Planetary set* [implemented 2026-12-28]: works like a pair with three gears.
  `SpurPlanetarySet`, `HelicalPlanetarySet`, `CycloidPlanetarySet`. What it shares with
  `GearPair` is in the common base `GearParameters`; `PerGear` takes as many values as the
  class has `GEARS`.
  - Both meshes share one center distance. For involutes the default is where the two
    backlashes are equal, and all gears are thinned for `backlash`. If they differ (given
    distance), the planet gets half of the mean of both meshes, sun and ring the rest.
  - Planets go to the valid places closest to even spacing.
  - Speeds and ratios are formulas on tooth counts (`gearmath/planetary.py`). The old
    `PlanetaryGearset` uses them too.
- *Multi-stage drives*: pairs stacked on each other, by coupling a gear of one to a gear of
  the next. Left open. `placement` and `direction` are what a stack would set.

#### Implementation of `mesh/` and `pairs/`

```
gearmath/backlash.py     pure formulas: general ones, and involute_... ones
gearmath/planetary.py    speeds, ratios, places of the planets
mesh/                    finished gears
  base.py                GearMesh: gear1, gear2, ratio, shared checks, phase formula
  backlash.py            Backlash (any tooth form), InvoluteBacklash(Backlash)
  tooth_form.py          mate checks per tooth form, choice of the backlash class
  cylindrical.py         CylindricalMesh, RackMesh
  planetary.py           PlanetaryMesh: sun-planet and planet-ring at one distance
  bevel.py               BevelMesh
pairs/                   parameters that generate gears
  base.py                GearParameters, PairTargets, PerGear
  stage.py               GearStage, GearPair: targets and results
  results.py             MeshResults, and by topic: BacklashValues, Contact, ...
  involute.py            Spur and Helical: ...GearPair, ...RackPair, ...RingPair
  cycloid.py             CycloidGearPair, CycloidRingPair
  bevel.py               BevelGearPair, each pair with its ...Targets
  planetary.py           PlanetarySet: SpurPlanetarySet, HelicalPlanetarySet, ...
```

Imports go one way: `mesh/` <- `presets/` <- `pairs/`.

**Backlash, general and involute.** Real lengths; the module coefficient is a view.
`sigma` is the half thickness on the reference pitch circle over the module, profile
shift and thinning included. Everything is in the transverse section.

`Backlash`: any tooth form, at the reference center distance. Read-only. Its basic
quantity is the arc gap on the rolling (operating) pitch circles, because conjugate
flanks that are thinned are the same flanks turned about their axis:

    circumferential = 2 m (pi / 2 - sigma_1 - sigma_2)

| Member | Meaning |
|---|---|
| `circumferential` | arc gap on the operating pitch circles |
| `coefficient` | `circumferential / m` |
| `angle1`, `angle2` | play of one gear with the other held: `circumferential / r_w`. 0 for a rack, whose travel is `circumferential` itself |
| `center_distance` | the reference one, fixed |
| `thinning_for(circumferential)` | total thinning to share between the two gears |

`InvoluteBacklash(Backlash)`: adds what needs a constant pressure angle and base
circles. Its only variable is `center_distance`; the rest are properties, with setters
that solve for the center distance, so the values can't contradict each other.

| Member | Meaning | Setter |
|---|---|---|
| `along_line_of_action` (`j`) | gap between the inactive flanks along the line of action, the old definition | yes |
| `normal` | `j cos(beta_b)`, what a feeler gauge measures on helical teeth | yes |
| `circumferential`, `coefficient`, `angle1`, `angle2` | inherited; `circumferential = j / cos(alpha_w)` | yes |
| `working_pressure_angle` | `alpha_w` | no |
| `radial` | distance to the position without backlash | no |

    slack = 2 m cos(alpha_t) (pi / 2 - sigma_1 - sigma_2)
    gears:  j = slack + 2 (r_b1 + r_b2) (inv(alpha_w) - inv(alpha_t))
    rack:   j = slack + 2 e sin(alpha_t)      e: extra distance of the pitch line,
                                              alpha_w = alpha_t

| | Involute | Cycloid | Bevel (any form) |
|---|---|---|---|
| Class | `InvoluteBacklash` | `Backlash` | `Backlash`, at the large end |
| Set by | center distance or thinning | thinning | thinning |
| Mate check | normal module, pressure angle, opposite helix | module, opposite helix, `rolling_radius_a` = the mate's `rolling_radius_d` and vice versa | cone distance in modules, opposite spiral and trace curvature, plus the form's own |

- Cycloids have no `along_line_of_action` or `normal`: their pressure angle changes through the
  mesh. Their center distance has to be exact.
- Checked on engine profiles (2026-12-27): involute spur and helical gears and racks,
  cycloid gears and racks. The flanks touch at `bias = +-1` and overlap just beyond. For
  cycloids this held at every phase tried, and 0.05 of extra distance (module 2) made
  the play uneven. Bevels too, since step 4, and
  inside rings since step 7. Rings have negative radii in the formulas.
- Thickness comes from the base section plus the nominal profile shift, not from the
  section at the anchor: crowning and end chamfers don't count, so the backlash is the
  one at the crown.
- Thinning needs new gears. The mesh calculates it, the pair generates gears with it.

**Placement.** The mesh returns placements, it assigns none.

- `CylindricalMesh.mating_placement(direction, bias=0, axial_offset=0)`, for gear 2.
- A new mesh starts with the backlash its thinning gives, for involutes at the center
  distance that follows from the profile shifts.
- The tooth traces of both gears are compared along the common width, with a warning if
  they don't match (e.g. herringbone apexes at different heights). Gears without a common
  width are allowed, they are matched in the middle of the gap.
- `RackMesh(pinion, rack)`: `mating_rack_placement(direction, bias, axial_offset, teeth)`,
  or `mating_pinion_placement(travel, bias, axial_offset)`, which also rolls the pinion.
  `axial_offset` is the height of the moved part above the other. The length of the rack
  is not checked. The rack pairs select with `fixed="pinion"` or `"rack"`; their
  `axial_offset` is always the height of the rack above the pinion.
- `BevelMesh.mating_placement(direction, bias=0)`: common apex, shaft angle
  `gamma_1 + gamma_2`. Warns if `x_1 + x_2 != 0`. The gears can have different widths
  and sizes (modules), the sections at the same distance from the apex touch.
- Phase, with tooth pitch angles `tau` and the contact direction `phi` in the frame of
  gear 1: `yaw_2 = phi + pi - tau_2 (1/2 - phi / tau_1) + bias * angle2 / 2`.

**Steps.**

1. [done 2026-12-27] Formulas, `Backlash`, `InvoluteBacklash`; round trip of every
   setter. Tests in test_16.
2. [done 2026-12-27] `CylindricalMesh`: contact at `bias = +-1`, comparison with the old
   `mesh_to`. Asymmetric teeth raise `NotImplementedError`, except cycloids with different
   rolling radii on the two sides. Tests in test_17.
3. [done 2026-12-27] `RackMesh`, both tooth forms and both ways to place it, the same
   contact test, comparison with the old racks.
4. [done 2026-12-27] `BevelMesh`: contact at `bias = +-1` on the common sphere at three
   widths (octoid, spherical involute, cycloid, crown gear), interference check on
   solids, comparison with the old `mesh_to`. Tests in test_18.
5. [done 2026-12-27] `mesh_to` on the presets.
6. [done 2026-12-27] Pairs as parameter sets, `CycloidGear` preset, `from_gears`. Tests in
   test_19, `examples/gear_pairs_demo.py`, developer docs (`development/pairs.rst`). User
   docs follow when the presets are exported from the top level (M5).
7. [done 2026-12-28] Inside rings: presets, `mesh/`, pairs. Then the planetary set. Tests
   in test_16, test_17, test_20, `examples/planetary_set_demo.py`.
8. [open] Cycloid racks and bevels work in `mesh/`, but have no preset or pair.
9. [done 2026-12-28] Contact in the transverse section, all tooth forms: contact ratio,
   path of contact, line of action, CAD curves (`mesh/contact.py`, methods of `GearMesh`,
   `GearPair.build_contact_curves`). Tests in test_21, `examples/contact_curves_demo.py`.
   Decided: no `analysis/` registry yet, it comes with the first real analysis (2.6).
   Naming: *line of action* is base circle to base circle, *path of contact* is the
   part where the teeth touch (the old `generate_line_of_contact`).
10. [postponed 2026-12-28] Overlap ratio along the width. The old `get_contact_ratio` has
    it. It is a 3D feature: not before the migration is done (TODO "3D contact
    features").

**`GearTrain`**: a many-gear system. The simple planetary set is done without it (above),
later compound trains, differentials, split-ring planetaries.

- A **graph**: gears are nodes. Edges are either *meshes* (a `GearPair`) or *shaft
  couplings* (gears fixed to the same shaft or carrier, rotating together).
- **Ratios** come from walking the graph. Planetary ratios via the Willis equation on
  the carrier frame.
- **Placement** is resolved by walking from a fixed reference gear. Closed loops (a
  planet meshing both sun and ring) are *assembly constraints* to check (equal center
  distances, tooth-count conditions), not placements to apply twice.
- Per-mesh analyses run per pair. Train-level results (overall ratio, efficiency as
  the product of mesh efficiencies including planetary power flow, load per planet)
  are train analyses in the same registry.
- Presets: `PlanetaryTrain(...)` and friends build a `GearTrain` from a few parameters,
  just as gear presets build a `Gear`.

### 2.6 Analyses and capabilities

Two families:

- **Geometry-based**: computed from the exact sections of both gears in mesh. This
  covers contact ratio, backlash measurement, tooth contact analysis (contact path,
  transmission error), and sliding velocity, which with a friction model gives
  efficiency. These work for every flank family, including generated and custom flanks
  ("analyse what you make", GOALS principle 3).
- **Standard-based**: ISO 6336 / AGMA strength and ISO 21771 geometry formulas. They
  need the nominal parameters of a specific family. Note: ISO 6336-3 derives the
  tooth-root geometry from the generating rack, which is exactly what a generated
  tooth side (undercut generators, M7 cutters) already has.

Mechanism: analyses are plain functions in `analysis/` modules (CODING_CONVENTIONS 2.1).
Each is registered with a requirement predicate:

```python
@analysis("root_strength_iso6336", requires=[parallel_axes, involute_nominal, material, load])
def root_strength_iso6336(pair: GearPair, material: ..., load: LoadCase) -> RootStrengthResult: ...

available(pair)                       # ["contact_ratio", "backlash", ...]
why_not(pair, "root_strength_iso6336")   # "needs InvoluteNominal on both gears; gear 2 is a cycloid"
```

- Requirements are checked against *data* (pair kind, nominal type, material and load
  present), not class hierarchy. This answers "which gears support which calculation"
  with one query instead of a hand-maintained matrix. The docs can generate the
  support table from the registry.
- Calling an unsupported analysis raises the same reason `why_not` returns.
- Results are dataclasses with values plus method and assumption notes (GOALS
  principle 3, transparency).
- `GearMaterial`, `LoadCase`, `Lubrication` are separate dataclasses passed to
  analyses. They're never stored on geometry.
- Keep it a plain in-package dict registry. No entry points or plugin framework.

### 2.7 Units and materials  [proposed]

- **Inside the package:** plain floats in mm, N, MPa, s, °C. Angles in radians.
  Docstrings state the unit of every physical quantity (as they state array shapes,
  CODING_CONVENTIONS 5.1). mm matches build123d, which assumes mm on export.
- **At the API boundary:** analysis inputs also accept `pint` quantities, converted
  once on entry (`q.to("MPa").magnitude`). Results can be returned as quantities on
  request. `pint` is an optional extra. pint is the de-facto Python unit library, and
  the material package below uses it too.
- **Materials:** gear strength needs ISO 6336-5 values (allowable stress numbers
  σ_Hlim and σ_Flim, hardness, heat-treatment class), which general material libraries
  don't carry. So the package has its own small `GearMaterial` dataclass with a table of
  common gear materials. An adapter imports general properties (E, ν, density) from an
  external material object.
- **build123d compatibility:** the candidate found is **py-materials** (`pymat`), a
  separate pint-based package that applies a material to build123d shapes
  (`material.apply_to(part)` for mass and colour). It isn't part of build123d itself, at
  least not in 0.11.0, which is installed here. Plan: an optional
  `GearMaterial.from_pymat(...)`, and the build123d adapter applies the material to the
  built `Part` when one is given. *To confirm: is this the library meant, or did
  build123d add its own?*

### 2.8 Output

Layering as decided (section 0): spline fitting (today's `conv_spline.py`) → neutral
BRep description (patches + topology, built from rational Bézier patches) → OCP backend
(all OCCT calls, including the conversion of Bézier chains to OCCT B-splines) →
build123d adapter (`Part`, `BasePartObject`, wires and arcs,
optional material) and 2D export (DXF / SVG) directly from `GearSection.boundary()`.
The rack's build123d code disappears because the rack goes through the engine.
Migration steps in section 3, milestone M6.

Input of the output layer: the sections of a `Gear` at its stations (`section_at(w)`,
in the gear frame), later "sections *or* surface patches" (2.2). Until M6 an engine
`Gear` reaches today's `GearToSplines` through an adapter (M3e).

### 2.9 Package layout (draft)

Mechanism vs. library is visible in the layout. Names outside `curves/` and
`engine/` are placeholders. `engine/` still holds its two libraries
(`flanks/`, already a package, and `profile_mods.py`); they move out when they grow.

```
py_gearworks/
  __init__.py          public API re-exports (presets, Gear, GearPair, GearTrain, analyses)
  defs.py              constants, labels/roles
  funcs/               pure math: vectors, involute, cycloid, octoid, spherical, bezier
  curves/              (exists since M2)
    curve_base.py      Curve, AnalyticCurve, CurveChain, transforms   (mechanism)
    curve_lib.py       Line, Arc, Involute, Octoid, Cycloid, RationalBezier(Chain)  (library)
    curve_ops.py       intersect, fillet, nearest point, rational Bézier fit
  fit_defs.py          fit tolerance and degree rules (exists; moves to output/ in M6)
  engine/              (exists since M3)
    domain.py          Placement, Bend, ToothRange, Closure, HLimits, GearDomain
    profile.py         ToothSideGen protocols, ProfileSlot, GearProfile, trim, ModContext, ProfileMods
    profile_mods.py    TipReduction, Fillet, Chamfer                         (library)
    flanks/            tooth sides                                           (library)
      base.py          Linear, common items
      involute.py      Involute, Octoid (+ undercut)
      cycloid.py       Cycloid
    section.py         GearSection
    gear.py            WidthFunc, WidthLaw, OverlayLaw, Gear
    generation.py      envelope / cut-sim machinery (M7)
  gearmath/            (exists)
    basic_gearmath.py  simple conversions (normal / transverse), cone angles
    meshing.py         mesh distance, backlash, placement; contact ratio formulae later
  paramaps.py          (library) paramaps: PitchSurface, helix, profile shift, crowning, ...
                       (ENGINE_DESIGN 4.5); one module until it grows
  flanks/              (library) split out of engine/ once it grows: more tooth sides
  pairs/               GearPair: parameters of two gears, which generate them
  mesh/                two finished gears: mate checks, backlash, placement
  trains/              GearTrain graph, ratios, assembly constraints, planetary
  analysis/            registry, contact ratio, backlash, ISO 21771, ISO 6336, TCA, efficiency
  materials.py         GearMaterial, material table, pymat adapter
  design/              parameter-selection helpers, optimizers
  output/              spline fit, BRep description, OCP backend, build123d adapter, 2D
  presets/             spur, helical, bevel, cycloid, rack, planetary
```

`from x import *` goes away module by module as code moves (section 4).

### 2.10 Coding patterns  [proposed]

These go into CODING_CONVENTIONS.md once agreed. Named patterns, so the code and the
docs can refer to them.

**Already in use, to keep:**

| Pattern | Where today | Note |
|---|---|---|
| Composite | `CurveChain` is a `Curve` made of `Curve`s | core of the curve engine |
| Decorator (wrapper) | `TransformedCurve`, `MirroredCurve`, `RotatedCurve` wrap a curve and change its output | keep, but make wrappers non-mutating |
| Function object | `Curve.__call__(t)` | CODING_CONVENTIONS 3.1 |
| Strategy | tooth generators, `swap_tooth_generator` | became `ToothSideGen` |
| Facade | wrapper classes over core + builder | becomes presets |
| Builder | `GearToSplines` / `GearBuilder` assemble a solid step by step | becomes the output pipeline |

**Already in use, to retire:**

| Pattern | Where today | Why it goes |
|---|---|---|
| Mixin for callable parameters | `ZFunctionMixin` | callables at any depth, confusing types. Replaced by one `WidthLaw`. |
| Template method | `GearToothGenerator.generate_tooth_curve` / `check_lower_curve_limit` overridden through 3 levels | deep inheritance. Replaced by protocol + pipeline steps. |
| Mixin for shared accessors | `GearInfoMixin` | accessors move onto `Gear` itself |

**New:**

| Pattern | Used for |
|---|---|
| Value object (frozen dataclass) | `GearDomain` and its parts, `GearSection`, generators, mods, `Placement`, nominal parameters, results |
| Protocol-based strategy | `ToothSideGen`, `ProfileMod`, `WidthLaw`, `WidthFunc` (`typing.Protocol`, no ABC trees, inheritance depth ≤ 2) |
| Pipeline | section (sides → trim → mods → pattern → closure), output |
| Path overlay | `OverlayLaw`: `WidthFunc`s keyed by field path, applied by nested `dataclasses.replace` |
| Factory | presets (thin subclasses, section 2.3) |
| Registry | analyses with requirement predicates |
| Adapter | build123d, CadQuery, 2D export, pymat |
| Memoization + lazy evaluation | stage caches, curve length lookup (section 2.4) |
| Graph | `GearTrain` |

General rules:

- No object mutates another object. Pairs and trains own their parameters and generate
  new gears from them.
- Keep the existing naming split: `...Param` for user input, `...Data` for computed
  values (comment in `base_classes.py`).
- Presets hold no geometry logic, only translation.

### 2.11 Acceptance test for the design

Where each planned feature lands. If a row needs a change to an `engine/` module
(mechanism), the abstraction is wrong, and that's the cheapest time to find out.

| Feature | Lands in |
|---|---|
| Spiral bevel, circular-arc trace (approx.) | paramaps: pitch cone (`PitchSurface`) + trace `p(v)` as `placement.yaw` (ENGINE_DESIGN 4.5); preset option |
| Spiral bevel, exact face-milled | surface path + generated tooth side (face mill) |
| Conic instead of spherical bevel end faces | end surfaces (meridian) / output |
| Constant-height (non-tapered) bevel teeth | `WidthLaw` on `domain.h_limits.*` vs. `w` |
| Asymmetric teeth | `secondary_side` generator + per-corner mods; analyses read per-side nominal |
| Protuberance, tip relief, 2-angle cutter | generated tooth side with a custom cutter |
| Crowning + correct meshing | `WidthLaw` on generator parameters + gear `anchor`, thickness correction in the pair (open) |
| Cycloid drive | tooth side (offset epitrochoid), pair design, analysis |
| Rack, crown gear | `Bend(0)` / γ = π/2 (2D done), planar end surfaces |
| Partial gear | `ToothRange` + `Closure` (2D done) |
| Inside ring | `Bend` with κ < 0 (2D done, second loop at `h_o`) |
| Worm, globoid worm (approx.) | γ varying along `w`, its pitch surface (globoid) open (ENGINE_DESIGN 4.3) |
| Worm, hypoid | surface path + crossed / offset pair classes |
| Strength (ISO 6336) | analysis; requires `InvoluteNominal` + `GearMaterial` + `LoadCase` |
| Profile-shift optimization | design helper over pair analyses |
| Efficiency | analysis on top of TCA sliding velocities; train-level aggregation |
| Compound train, differential | `GearTrain` graph + presets |
| Backlash designer (IDEAS.md) | pair-level dataclass: one definition, all views |

---

## 3. Migration strategy  [proposed]

**The old code is the oracle.** `wrapper.py` keeps working on the branch until the new
path reproduces its geometry, and outputs are compared directly.

Every milestone has a definition of done that includes documentation (section 6.3).

- **M0. Safety net.**
  - Geometry snapshot tests: volume, area, sampled points vs. exact flank curves for a
    representative gear set. [done]
  - Fitting accuracy metrics (section 5.2), as a baseline for later fitting changes.
    [done]
  - Curated test matrix in place of the full cartesian products. The full matrix moves
    behind a `slow` marker (TODO.md, Testing). [done]
  - Tooling: ruff lint + format (section 4). [moved to M3 start, run locally]
- **M1. Rational Bézier rename** (section 5.1). [done]
- **M2. Curve engine cleanup.** [done 2026-11]
  - Done: `curve.py` split into the `curves/` package (`curve_base` mechanism,
    `curve_lib` library, `curve_ops` operations). Closed-form lengths and derivatives
    for the named curves (`AnalyticCurve`), type-preserving `transformed()` /
    `mirrored()` / `rotated()`, `get_segments()`, tangent and fillet rework, curve
    arithmetic removed. Fit rework (5.2) landed alongside.
  - Behaviour changed, accepted: fit quality improved, snapshots regenerated
    (107038c, 4637529).
  - Carried into M3: lazy length lookup and non-mutating `trimmed()`. [done
    2026-12-28, see 2.4 item 3]
  - Left open: the curve items in TODO.md "Curve engine", the curve library docs
    page (TODO.md "Docs"). Star imports inside `curves/` are gone (ecc4b54); only
    `curves/__init__.py` re-exports with `*`.
- **M3. Vertical slice: spur gear on the engine, built to the three generalization
  targets** (section 0: gear and rack, incomplete gear, asymmetric teeth). Design in
  ENGINE_DESIGN.md. The old path keeps working; new modules: no star imports,
  numpydoc, ruff-clean, type hints. Reformulated 2026-12-23: the work went by
  ENGINE_DESIGN, not by the first M3a–M3e split, and the 2D part went further than
  planned (spheres, inside rings and undercut sides are already in).
  - **M3a. Engine design on paper.** [done, ENGINE_DESIGN.md] `GearDomain` (`Bend`,
    `ToothRange`, `Closure`, `HLimits`, γ), hpv coordinates, unit / center / gear /
    world frames, `GearSection` pipeline, profile slots and mods, `WidthLaw`,
    `Gear` without `GearSpec`. Replaced the tooth unit / connector / pattern model;
    the bevel fits as a sphere carrier surface.
  - **M3b. Tooth sides, trim, profile mods (one tooth, 2D).** [done]
    - Generators: `LinearToothSide`, `InvoluteToothSide`,
      `InvoluteUndercutToothSide`, `OctoidToothSide`, `OctoidUndercutToothSide`, on
      plane and sphere, for gears, racks and inside rings (scope in TODO.md
      "Engine").
    - `trim_sides` by `h` crossings, `GearProfile` with 8 slots,
      `GearSection.heights()`.
    - `ProfileMods`: `TipReduction`, `Fillet`, `Chamfer`, half rule, sharp corners
      raise.
    - Checked against `gearteeth.py` flanks and old-core fillets (test_08, test_09).
    - Open, not blocking: trim's side-convention warnings and tangential meetings (no
      generator needs them yet); full round, so a sharp root with a root fillet
      (z=6) can't be built yet.
  - **M3c. Pattern and closure (2D).** [done] `GearSection.boundary()`: full gear,
    disc with missing teeth, sector, rack with plain ends, inside ring (second loop
    at `h_o`), from `ToothRange` + `Closure`. Replaces `generate_boundary*` and the
    `profile_closed` variants (TODO.md "Core") on the new path. The roots-sliver case
    is now testable: `CycloidToothSide` exists (2026-12-24).
  - **M3d. Gear and width law.** [done] `Gear` (section, width law, scale,
    placement), `Placement`, `OverlayLaw`, `WidthFunc` (`Offset_WF`, `Gain_WF`,
    `Override_WF`), `straight_extrusion`, path validation. A helix by
    `placement.yaw` and fillet radii varying along `w` work as sections
    (examples/engine_demo.py, plots only).
  - **M3e. Output: engine `Gear` to solid.** [done, `output/`; open: the last check
    below, the new path is only compared with the old wrapper in the tests]
    - Adapter from `Gear` to today's `GearToSplines`, which reads `z_vals`,
      `curve_gen_at_z` and `shape_recipe(z).cone`: stations in `w`, sections from
      `section_at(w)` in the gear frame, scale and placement at the end.
    - The segment structure has to be the same at every station (same active slots):
      check per station in gear terms (ENGINE_DESIGN 4.4). Topology changes along
      `w` stay out of scope.
    - Body, minimal: planar ends = first and last section; stations = the fit's own
      plus none extra.
    - Scope: full circular gears, partial and asymmetric ones included. Inside rings
      if two loops are cheap in the adapter. A 3D rack needs the pattern transform
      instead of the hard-coded `rot_z` in `conv_build123d` plus end faces: only if
      small, otherwise M5.
    - Check: the symmetric spur cases of `tests/gear_cases.py` built on the new path
      against the snapshots and fit metrics (section 7).
  - **M3f. `SpurGear` preset.** [done 2026-12-27, with `HelicalGear` and `BevelGear`
    from M5, and `SpurRack` and `HelicalRack`; `CycloidGear` and the ring presets too] In `py_gearworks.presets` (not exported from
    the top level until M5), thin subclass (2.3): `InvoluteNominal` → domain,
    involute or undercut side (undercut when needed, as today), mods,
    `straight_extrusion(b / m)`, scale. `build_part()` through M3e.
  - **M3 cleanup.** [open] Before the review.
    - Ruff test in the default pytest run; `engine/` has 27 pydocstyle findings
      (TODO.md "Tooling").
    - Lazy length lookup and `trimmed()` (M2 carry-over, 2.4 item 3). [done
      2026-12-28]
    - `profile_unit()` recomputed per call: at least reuse it within one
      `boundary()` / adapter run; real caching stays later (2.4 item 2).
    - Labels: the engine reuses `defs` labels (`LABEL_UNDERCUT` on a generated root
      without undercut, unlabelled base-circle extension); rethink with contact
      ratio in M3g.
    - Developer docs: architecture page for the engine (6.3), replacing
      `docs/source/development/architecture.rst`.
  - **Architecture review** after M3f and the cleanup, before widening.
  - **M3g. Pair and analysis.** [pairs done 2026-12-27, transverse contact ratio 2026-12-28, see
    M3.5] `GearPair` and `mesh/` (2.5),
    positioning by meshing two `GearSection`s at their anchors (2.5, ENGINE_DESIGN 5),
    `mesh_to` on the preset, `contact_ratio` in the registry reading
    `GearSection.heights()` label ranges. Positioning is compared with the old
    `mesh_to` here, not earlier.
  - **Checks.** Done: involute normals tangent to the base circle, large gear
    approaches the rack, sides and fillets match the old code, undercut and octoid
    surveys (TODO.md "Engine"). Still to add: asymmetric with equal sides equals
    symmetric; partial equals full with teeth removed; rack flank is a straight line
    at the pressure angle; 3D against snapshots (M3e); no interference with the mate
    (M3g).
- **M3.5. Finish the new API before strength.** [2026-12-27: the content is decided, the
  order is proposed] Includes what is left of M3 and M5. The old code is needed as the
  reference for speed and geometry, so it is retired after those are checked.
  Steps 2 to 6 in detail, with the parity list and the open decisions:
  [RETIREMENT_PLAN.md](RETIREMENT_PLAN.md) (2026-12-28, proposed). It puts the examples
  and docs before the switch.
  1. *M3 cleanup and architecture review*, as listed in M3. Also the package list in
     `pyproject.toml` (TODO.md "Subpackages probably missing").
  2. *Parity.* What the old API can do and the new one can't yet: inside rings (preset,
     `mesh/`, pair), contact ratio, planetary sets. Go through `wrapper.py` for a
     complete list, and decide what is dropped on purpose.
  3. *Performance.* A repeatable benchmark script, old against new. First measurement in
     TODO.md "Speed of the new path". Agree on a target, then optimize.
  4. *Tests.* Review and extend. Many tests compare with the old wrapper: freeze those
     values as reference data. Run the snapshots, fit metrics and the slow matrices
     (test_03, test_04) on the new API.
  5. *Switch.* Export the new classes from the top level, delete the old ones. All tests
     run and pass on the new API.
  6. *Examples and docs.* Clean up and port every example, the README and the user docs.
     Examples that need a missing feature show up in step 2 already.
- **M4. Strength and the first design loop.** After M3.5. `InvoluteNominal`, ISO 21771 geometry
  formulas, ISO 6336-2 pitting and ISO 6336-3 root bending (method level to be decided),
  `GearMaterial` with ISO 6336-5 values, `LoadCase`, units at the boundary. Design
  helper: optimize the profile shifts `x1, x2` for a pair. The objective is contact
  ratio and/or safety factors. Constraints: no undercut, tip thickness above a limit,
  minimum safety factors, a given center distance if one is required. The result is
  checked once with geometry-based contact ratio. Validate against published worked
  examples.
- **M5. Widen.** Presets and 3D for what the 2D engine already covers, plus new
  sides:
  - helical and herringbone: paramaps (helix from β, normal → transverse;
    herringbone apex as a body station);
  - bevel: the pitch cone, `PitchSurface` (`scale` + `placement.z`, ENGINE_DESIGN 4.3,
    4.5); the spherical involute and octoid sides exist;
  - internal gears (κ < 0) and rack (κ = 0) in 3D, rack end faces;
  - cycloid: pair design (mates share rolling circles); the tooth side exists;
  - planetary as the first `GearTrain`.
  Re-point presets, and delete old classes once they reach parity.
- **M6. Output layer.**
  1. Define the neutral BRep description; `conv_spline` outputs it.
  2. Move all OCP construction from `conv_build123d.py` into a backend returning
     `TopoDS_Shape`.
  3. Reduce the build123d module to an adapter; implement `BasePartObject`; optional
     material.
  4. Merge segments into single B-spline faces to remove seam edges. The backend
     converts a Bézier chain to one OCCT B-spline: degree-elevate to a common degree,
     internal knots of multiplicity `p`. Exact, no refit. The result is C0 at the
     knots, so watch fillets and offsets.
  5. Optional: 2D DXF / SVG export.
- **M7. Generated flanks.** Move `cut_sim.py` into the engine as a generated source (rack
  cutter first). Compare it against analytic involute + undercut, then decide whether
  the analytic undercut stays. Strength gains the exact root geometry from the cutter.
  Revisit the fitting method for tangency here (section 5.1, "Tangency at joins").
- **M8. Analysis expansion.** TCA core → efficiency (pair and train). Add
  curvature-based wiggle detection to the fit metrics (5.2) here.
- **M9. New gear types** from the table in 2.11.

M0–M5 are the backbone; M3.5 takes over the rest of M5. M6–M9 can be reordered by interest.

---

## 4. Code quality tooling  [decided 2026-12-02: ruff, locally]

Decision: ruff for lint and format, run locally (the branch isn't pushed during the
rework, section 0). Scope: new modules and `curves/`; other old modules join as they
move. Triggered by a test in the default pytest run. CI stays as it is until the
branch is published. Status 2026-12-23: configured in pyproject.toml, `curves/`
clean; `engine/` findings and the pytest trigger are open (M3 cleanup).

Original proposal and state, for reference:

Supports GOALS principle 5. Current state:

- `pyproject.toml` configures black (88 columns), isort, ruff and mypy, but CI runs
  none of them.
- CI flake8 fails only on syntax errors and undefined names, with a 127-column limit
  that conflicts with black's 88.
- The codebase relies on `from x import *` (ruff ignores F403 / F405).

Proposal: ruff for lint and format (replacing black, isort and flake8) as a failing CI
check, including the docstring rules (`D`, numpydoc convention) for new modules. Add
mypy gradually, module by module, starting with new `engine/` code. Remove star imports
as modules move, not as a separate big-bang change.

---

## 5. Splines and fitting

### 5.1 Rational Bézier chains, renamed  [decided, done in M1]

State: `RationalBezier` is one segment, `RationalBezierChain` a `CurveChain` of them
with per-segment degree, `segment_breaks` the pole index where each segment starts.
Each analytic curve (flank, undercut, fillet, ...) becomes one segment, fitted as in
5.2. Lines and arcs under 180° are exact. The build123d converter still makes one face
per segment (seam edges, M6).

**Decision: no standard NURBS type for now.** The representation is right, only the
names are wrong.

- A Bézier chain *is* a B-spline whose internal knots have multiplicity `p`. A
  standard knot vector adds no expressiveness.
- Fitting with free knots gains nothing in accuracy. For the same segments, a smoother
  B-spline only has fewer degrees of freedom. Free-knot optimization is badly
  conditioned. The segment breaks are already in the best places: the exact
  transitions between analytic curves.
- Fixed breaks at the analytic transitions give every profile in a z-stack the same
  pole structure, which the surface fit (`fit_bezier_rows`) depends on. Per-profile
  knots would break that.
- Seam edges are an output problem. They're solved in the OCP backend (M6, step 4) by
  converting a chain to one OCCT B-spline.

**M1 rename table** (kept for finding old names in history and issues):

| Today | New |
|---|---|
| `NurbCurve` | `RationalBezier` |
| `NURBSCurve` | `RationalBezierChain` |
| `NURBSCurve.knots`, `NurbSurfaceData.knots` | `segment_breaks` (pole index where each segment starts) |
| `NurbSurfaceData` | `RationalBezierSurfaceData` |
| `GearToNurbs`, `generate_nurbs` | `GearToSplines`, `generate_splines` |
| `gearprofile_to_nurb`, `convert_curve_nurbezier` | `gearprofile_to_spline`, `convert_curve_ratbezier` |
| `fit_nurb_points`, `fit_nurb_optim` | `fit_ratbezier_points`, `fit_ratbezier_curve` |
| `nurbezier*`, `calc_nurbezier_arc` (`functions.py`) | `ratbezier*`, `calc_ratbezier_arc` |

The word NURBS is kept only for things that really are NURBS: OCCT B-splines in the
backend.

**Tangency at joins**  [decided, done 2026-11-22]

End tangents are pinned in the profile fit: `P1 = P0 + a·T0`, `P(n-1) = Pn − b·T1`,
`a, b >= 0` (a rational Bézier's end tangent follows `P1 − P0` whatever the weights).
Fitted joins are tangent to 1e-7..5e-5 rad (were up to 0.085 rad), and the deviation
did not grow. Splitting hard segments was not needed. Cut-sim flanks (M7) get the same
treatment; if one is too hard for one segment, split it into several tangent pieces
instead of raising the degree.

### 5.2 Measure fitting, don't rewrite it  [decided]

Status 2026-11-22: the measurements showed the fit was optimizer-limited, and the
curve and surface fitters were reworked against a global target
(`fit_defs.FIT_TOLERANCE`); see "Fit rework record" below. The measurement part
below stands.

**Fit rework record (2026-11-22)**  [done]

Record of the decisions; details in the `fit_defs` docstrings.
- Target `fit_defs.FIT_TOLERANCE = 1e-4` module (about 1 micron at module 10),
  `PROFILE_BUDGET` 0.3 of it for the profile fit. All gear cases are within: profile
  deviation 2.7e-7..8.4e-6, surface deviation up to 8.4e-6.
- Profile fit (`curve_ops.fit_ratbezier_samples`): the old BFGS fit stopped early
  (default gtol against a cost of ~1e-8). Now samples in the natural parameter
  (Chebyshev-Lobatto nodes), linear polynomial fit as initial guess, `least_squares`
  over inner points, weights and sample parameters, end tangents pinned to the exact
  curve (fitted joins tangent to 1e-7..5e-5 rad, were 1e-2). Fits that stop at
  `max_nfev` but are accurate, and zero end speed at cusps (accepted by OCCT), are
  fine as they are.
- Degrees: `recommend_n_points` per curve type from the natural parameter span (from
  ~640 sampled tooth curves); per tooth segment the max over all z levels.
- Surface fit (`conv_spline.fit_bezier_rows`): loft through the profile slices,
  columns in homogeneous coordinates, shared slice parameters solved by variable
  projection; seams match by construction. Slices at Chebyshev positions,
  oversampling 2.
- `recommend_n_points_vert` from the left / right flank angle offsets of the recipe
  (twist, crowning, bevel scaling); checked on 64 gears.
- Comparison with build123d / OCCT surface construction:
  design/CAD_KERNEL_COMPARISON.md.
- Bevel fits still have no notion of the sphere, but the off-sphere error is now at
  most 2.4e-6 (was 5.8e-4).

The fitting method stays. What's added is measurement, reported per gear case and
per segment, labelled by its role and source curve type (`tooth[0].InvoluteCurve`,
`rd.ArcCurve`, ...). Hard regions (deep undercut, tip and root transitions) are then
just the corresponding segment and join rows. [implemented, M0]

- Max and RMS deviation vs. the exact geometry, two-sided closest-point distance,
  measured at points that are not the fit samples. Split in two, so the error budget
  shows which fitter to work on:
  - profile: each 2D segment (`fit_ratbezier_curve`) at fitted z levels,
  - surface: each side patch (`fit_bezier_rows`) against the exact profile at z levels
    between the fitted ones (total error of the side faces).
- Tangent-direction error along each whole segment, not only at joins. Cheap
  first-derivative stand-in for wiggle detection: it catches low-amplitude
  oscillation that stays within the distance tolerance but tilts the normal.
  Curvature-based wiggle detection is deferred to M8 (TCA), where contact needs it.
- Bevel profiles: radial distance of the fitted segments from the profile's sphere
  (the off-sphere part of the deviation), and of the exact ones as a sanity check.
  First numbers: up to 5.8e-4 module, most of the bevel flank deviation (2.4e-6 after the fit rework).
- Tangent angle at segment joins and normal angle across patch seams, where the
  exact curves are tangent (input for the tangency decision in 5.1). Position gaps
  at joins, exact and fitted.
- Fit health: weight range, scipy status and iteration count, fit time.
- Solid validity, face and edge count: in the geometry snapshots (`test_06`).

These make the GOALS.md "quality bar" measurable. Thresholds get set from the first
results, not guessed. Until then, `test_07_fit_metrics.py` only checks for regression
against stored baselines (no worse than recorded, with margin; weights positive).

Implementation: `tests/fit_metrics.py` reads the `GearToSplines` data after
`build_part()`, so it measures exactly what was built. It stays in tests/ until the
output layer (M6) gives it a home; M7 needs it as a tool. Report and fit parameter
sweep: `scripts/fit_report.py`.

The M0 baseline numbers (profile deviation up to 1.4e-3, join angles up to 0.085 rad)
are superseded by the fit rework record above; the current baselines are in
`tests/snapshots/fit/`.

### 5.3 Dependency notes (kept for reference)

| Package | Use | Notes |
|---|---|---|
| OCP / OCCT (already installed via build123d) | B-spline curves and surfaces from given poles (Bézier chain → B-spline conversion), merging, sewing, healing, booleans, STEP | Backend layer only, plus an evaluation cross-check in tests. Its fitters are not used for flanks. |
| scipy.interpolate | B-spline evaluation (homogeneous coordinates for rational) | Already a dependency. Only if an in-package NURBS type is ever needed. |
| shapely | 2D booleans and distances for cut-sim checks | Optional extra. Already used in `examples/cut_sim.py`. |
| pint | units at the API boundary | Optional extra. |
| py-materials (`pymat`) | material properties, build123d material integration | Optional, via adapter. To confirm (2.7). |
| geomdl / splipy | NURBS reference implementations | Not needed while there's no in-package NURBS type. At most as test references. Check maintenance first. |
| manifold3d | 3D mesh booleans | Only for cross-checking a 3D material-removal cut sim. Never output. |

### 5.4 Surface-generated gears (background)

Hypoids and worm wheels follow the analytic route (Litvin, *Gear Geometry and Applied
Theory*): cutter surface + machine kinematics → solve the equation of meshing → point
grid → fit with the project's fitter into rational Bézier surface patches → bound by
face and root cones. That needs a surface sampler and a surface fitter, not a full
`Surface` kernel. If surface fitting by `scipy.optimize.minimize` gets slow, fixed
weights and sample parameters make pole fitting a linear least-squares problem.

---

## 6. Documentation  [proposed]

### 6.1 What the design/ files are

They're **working documents**, not documentation. They record goals, decisions and
plans, and they're written for the maintainers (and for Claude) while the work is in
progress. Documentation explains the *result* to its readers. The two overlap
exactly where a decision has been implemented.

| File | Nature | Goes into the docs? |
|---|---|---|
| GOALS.md | project philosophy, stable | yes, as a short "project principles" page |
| CODING_CONVENTIONS.md | developer reference, stable | yes, included in the developer docs |
| GEOM_CONVENTIONS.md | developer reference, and partly user reference | yes, included in the developer docs |
| REWORK_PLAN.md | plan, decisions in progress | no. Implemented parts *migrate* (6.2) |
| IDEAS.md, TODO.md | private / working lists | no |

Single source, no copies: add `myst-parser` to the Sphinx setup and pull the stable .md
files into the docs with MyST's `{include}` directive. They stay in design/ (where
CLAUDE.md points) and render in the docs.

### 6.2 When text moves from the plan to the docs

When a milestone lands, the *what and why* of its decisions moves into the developer
docs (architecture pages). The plan entry shrinks to a one-line pointer
("[decided, implemented in M3] see docs: Engine / Sections"). So the plan only ever
holds open and in-progress items, and the docs never describe something that doesn't
exist yet. The current `docs/source/development/architecture.rst` describes the old
structure. It gets replaced in M3.

### 6.3 Documentation in the definition of done

Every milestone is done only when:

- **API**: public functions and classes have numpydoc docstrings, with units for
  physical quantities and shapes for arrays (enforced by ruff `D` rules on new
  modules).
- **Developer docs**: each new mechanism (tooth side generator, profile mod, width
  law, pair kind, registry, ...) has an architecture page section with a diagram, covering what it is,
  how to extend it, and an example extension.
- **User docs**: each user-visible feature has a short page or section and an example
  in `examples/`, which is already run by `test_example`. Snippets in docs are tested
  (doctest or the README sync script).
- **Analyses**: a method page stating the standard and method level, the assumptions,
  and a validation case against published numbers.
- **Build**: Sphinx builds in CI with warnings as errors.
- **Plan**: implemented decisions have migrated (6.2).

Figures: generate them from code (matplotlib scripts run at docs build time) where
possible, so drawings stay current as geometry changes. CAD screenshots are taken by
hand.

---

## 7. Open questions

### M3

Decided 2026-12-02:
- Preset form: thin subclasses (2.3).
- New path side by side with the old one: new modules (`engine/`, `pairs/`,
  `analysis/`, `presets/`, `paramaps.py`; `flanks/` once it leaves `engine/`). The new `SpurGear` lives in
  `py_gearworks.presets` and isn't exported from the package top level until M5
  parity. The old `wrapper.SpurGear` stays the default and the comparison reference.
- Ruff: yes, locally, run as a test in the default pytest run (section 4, TODO.md
  "Tooling").
- M3 split: reformulated 2026-12-23 into M3a–M3g after the engine work (section 3).
- Engine design questions (carrier surface for crown gears, varying γ, specific
  laws, trim robustness, caching, where slices live) are tracked in ENGINE_DESIGN 6.
- Comparison with the old code (for now): geometry only. The symmetric spur
  cases in `tests/gear_cases.py`, built on the new path, are compared with the
  existing snapshots (M3e). Positioning is compared only in M3g. Where the old and new
  structures differ too much for a fair comparison, don't force it. Check the new
  gears from principles instead (interference, transmission error, textbook
  values; M3 "Checks"). Still being thought over.

### Later

- **Material library**: is py-materials the one meant (2.7)?
- **ISO 6336 sources**: no access to the standards (2026-12-27), so M4 works from
  textbooks with worked examples, to be chosen. Which method level: B for root and flank
  with simplified factors, or C-style shortcuts first?
- **Design-loop objective**: maximize contact ratio subject to minimum safety factors,
  or balance root safety between pinion and wheel (a common shift-split criterion)?
  Probably both, as options.
- **Analytic undercut**: does it stay once generated flanks exist (M7)?
- **3D in analyses**: start with 2D section + standard factors (face load, helix
  overlap), or plan 3D load sharing early?
- **Project name** if the branch forks into a new project.
