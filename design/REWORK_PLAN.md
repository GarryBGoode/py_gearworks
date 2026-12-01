# Rework plan

Working document for the strategic rework. IDEAS.md is the free-form idea list and
TODO.md tracks ongoing work items. This file records decisions, reasoning and the
agreed plan. The high-level goals it serves are in [GOALS.md](GOALS.md).

Status legend: **[open]** under discussion, **[proposed]** recommendation awaiting decision,
**[decided]** agreed.

Focus of the rework: **architecture**. File, class and function organization, coding
patterns, and a structure that lets new gear types, options and calculations be added
without touching the core each time.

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
  (scipy-optimized control points) stays. It's revisited at the cut-sim stage, mainly
  for tangency at joins (milestone M7). Fitting accuracy gets measured (section 5.2).
  No ambition for novel fitting research.
- **Units: mm, N, MPa, s, °C** (angles in radians internally, GEOM_CONVENTIONS). Plain
  floats inside the package, no home-grown unit handling. Unit-aware input and output
  goes through an existing library at the API boundary (section 2.7).
- **Strength first among the new analyses.** It completes the first real design loop:
  profile-shift optimization trading contact ratio against root and flank strength
  (section 3, milestone M4).
- **`GearPair` and `GearTrain` are separate classes.** A pair is exactly two gears in
  mesh. A train is a many-gear system: planetary first, others later (section 2.5).
- **No new hard dependency.** shapely as an optional extra for cut-sim checking.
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

---

## 2. Target architecture  [proposed]

### 2.1 Overview

Four questions, kept apart:

- **What the gear is**: geometry spec, built by the engine.
- **Where it is**: placement.
- **What it meshes with**: pair or train.
- **What we know about it**: analyses.

```
 presets: SpurGear, HelicalGear, BevelGear, CycloidGear, Rack, ...   (user API)
     │  translate user parameters (module, cone_angle, normal system, ...)
     ▼
 GearSpec ── engine ──► section stack ──► spline fit ──► BRep description ──► OCP ──► build123d
 (flank sources, section rules, face-width law, pattern)
     │
 Gear = GearSpec + nominal parameters + Placement (+ cached geometry)
     │
 GearPair (kind, arrangement, backlash, phase) ──► positioning
 GearTrain (gears, pairs, shafts, constraints) ──► ratios, assembly checks
     │
 analyses (registry with requirements): contact ratio, backlash, TCA, strength, efficiency
     │
 design helpers: choose parameters from requirements (principle 3)
```

### 2.2 Geometry engine (the mechanism)

Four concepts. Each is a small protocol with a library of implementations kept in
separate modules.

**1. Flank source.** Produces one tooth side in the standard section frame
(GEOM_CONVENTIONS: primary flank below the X axis). Input is a `SectionContext`
(pitch radius, cone angle, pitch angle, limits) at one face-width station. Output is a
`CurveChain` whose segments carry **role labels** (`ROOT`, `FILLET`, `FLANK`,
`UNDERCUT`, `TIP`, ...). There are two kinds:

- *Analytic*: involute, spherical involute, octoid, cycloid, any user curve.
- *Generated*: the envelope of a cutter profile moving with generation kinematics.
  Rack cutter or hob first, then pinion cutter (shaper), later face mill for spiral
  bevels. Undercut, root fillet, protuberance and tip relief come out of the tool,
  not out of special cases.

This is how additive and subtractive definitions combine. They are two
implementations of the same protocol, not two pipelines. Everything downstream is
shared.

Role labels matter twice. The section assembler only adds what the source didn't
provide: an analytic source gives `FLANK`, so the assembler adds fillets and closing
arcs, while a generated source already gives the whole gap side. Analyses also find
"the active flank" by label instead of `isinstance` checks, which today's
`LABEL_INVOLUTE_FLANK` already does in one place.

Asymmetric teeth: a section takes a left and a right flank source. Symmetric is the
same source mirrored. This is cheap to build in now and expensive to retrofit later
(IDEAS.md).

**2. Section assembly.** `build_section(spec: SectionSpec) -> ToothSection`. A fixed
pipeline of pure functions: flank → tip reduction → fillets → trim against reference
circles → second flank → closing arcs and connectors. This is today's
`generate_reference_profile` + `trim_reference_profile` + `generate_profile_extensions`,
split into named steps. `SectionSpec` is a plain dataclass of **values**, with no
callables.

**3. Face-width law.** Describes how the section changes along the face width. It's a
callable `law(s) -> (SectionSpec, SectionTransform)` with `s ∈ [0, 1]` normalized,
which settles the "z values are weird" item in IDEAS.md. A law is built by composition:

```python
law = FaceWidthLaw(section=spec, body=Cylinder(width=10))
law = law.with_(Helix(beta=0.3), Crowning(amount=0.02))
```

Each modifier is a small callable `(s, spec, transform) -> (spec, transform)`. Library:

- bodies: `Cylinder`, `Cone`, `Plane` (rack, crown)
- tooth traces: `Helix`, `Herringbone`, `ArchimedeanSpiral`, `CircularArcSpiral`
  (face-milled bevel), ...
- modifications: `Crowning`, `ProgressiveShift`, `ConstantHeightTooth`, ...

Only the top-level law is callable. Everything it returns is values. This replaces
`ZFunctionMixin` recipes and the "callable anywhere" typing (IDEAS.md "Typing of shape
recipe"). Modifiers can also report breakpoints (the herringbone apex). The body adds
stations where segment roles appear or disappear (the topology-change problem), so the
`z_vals` juggling in `HelicalGear.__init__` moves into the engine.

**4. Pattern.** How the tooth repeats. `CircularPattern(n_teeth, inside, n_cutout)`
or `LinearPattern(n_teeth)`. A rack is a gear with a linear pattern and a planar body
(IDEAS.md "Rack is gear?"). A partial gear is `n_cutout > 0`.

`GearBody(spec)` combines law + pattern + face width + station selection and yields the
section stack the output layer consumes. **This is the exposed engine.** Users can make
a gear from a custom flank curve or a custom cutter profile without subclassing
anything.

**Surface-generated gears** (hypoid, worm wheel, exact face-milled spiral bevel) aren't
section sweeps. They need a second path: meshing equation → tooth-surface point grid →
surface fit → the same BRep description. The output layer's input type should allow
"section stack *or* surface patches" from the start. The path itself isn't built in this
rework. Background in section 5.4.

### 2.3 Gear object, spec, nominal parameters, placement

- **`GearSpec`**: the complete geometric definition (flank sources, law, pattern, face
  width, module). Treated as immutable. A parameter change makes a new spec
  (`dataclasses.replace`). How this stays cheap in design loops is in section 2.4.
- **Nominal parameters**: a family-specific dataclass the preset fills in, e.g.
  `InvoluteNominal(z, m_n, alpha_n, beta, x, b, ...)`, `CycloidNominal`,
  `BevelNominal`. The engine never reads it. Analyses and design helpers do. A gear
  made directly from the engine has no nominal parameters, so standard-formula analyses
  are unavailable for it while geometry-based ones still work.
- **`Placement`**: center, orientation, rotation angle. Mutable. No module scaling in
  it (module scaling belongs to the spec).
- **`Gear`** = spec + nominal + placement + cached geometry. Thin. It offers
  `build_part()`, sections at `s`, and reference circles.
- **Presets**: translate user parameters into `GearSpec` + nominal. Normal-to-transverse
  conversion, module, cone angle vs. half-cone angle (GEOM_CONVENTIONS) happen here and
  only here.

**Preset form  [proposed].** There are two ways to write a preset.

*A. Thin subclass:* a class whose only job is translation in `__init__`, plus named
accessors.

```python
class SpurGear(Gear):
    def __init__(self, number_of_teeth, module=1.0, height=1.0,
                 pressure_angle=20 * PI / 180, profile_shift=0.0, ...):
        nominal = InvoluteNominal(z=number_of_teeth, m_n=module,
                                  alpha_n=pressure_angle, x=profile_shift, b=height)
        super().__init__(spec=involute_spec(nominal), nominal=nominal)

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
    return Gear(spec=involute_spec(nominal), nominal=nominal)

gear = spur_gear(number_of_teeth=12, module=2)
gear.nominal.z                                  # family data through the nominal
```

| | A. subclass | B. factory |
|---|---|---|
| Today's `SpurGear(...)` calls | keep working | need an alias, and `isinstance` breaks |
| IDE completion of family attributes | yes (`gear.helix_angle`) | through `gear.nominal` |
| Docs | one class page per gear type | one function page per gear type |
| Risk | logic creeps back into subclasses (the old god-class problem) | none of that |
| Type honesty | a `SpurGear` whose spec was replaced with a helix is a lie | none of that |

**Recommendation: A, with two rules.**

- No library code checks `isinstance(gear, SpurGear)`. Capabilities, analyses and pair
  classification read the nominal type and the spec. So a hand-built `Gear` with
  `InvoluteNominal` behaves exactly like a `SpurGear`.
- A preset holds no geometry or calculation logic, only translation and accessors.

`SpurGear` and `HelicalGear` then differ only in defaults, since both produce
`InvoluteNominal`.

### 2.4 Immutable specs in iterative design  [proposed]

Concern: iterative design means many small changes. Immutable specs must not mean
recomputing everything. The answer has four parts.

1. **Immutable core, mutable shell.** Users may still write `gear.module = 2`. The
   setter replaces the spec (`self.spec = replace(self.spec, module=2)`). Inside, every
   stage works on unchanging values, so caching is safe. Outside, the object feels
   mutable.
2. **Layered caches keyed by the sub-spec that matters.** Each stage depends only on
   part of the spec:

   | Stage | Depends on | Cost |
   |---|---|---|
   | nominal formulas (ISO 21771 geometry, ISO 6336) | nominal | µs |
   | flank curve at a station | flank source + section context | ms |
   | section | `SectionSpec` | ms |
   | section stack | law, stations | 10s of ms |
   | spline fit, BRep | stack + fit settings | seconds |

   `dataclasses.replace` shares unchanged sub-specs, so changing the face width or
   helix doesn't recompute the flank, and changing the module recomputes nothing at
   all (it's a scale applied at output). Specs are frozen dataclasses of scalars,
   tuples and other specs, so they're hashable and can be cache keys. numpy arrays stay
   out of spec fields, or are converted to tuples. Caches are per object (a dict on
   `Gear` or `functools.lru_cache` on pure stage functions), not global state.
3. **Lazy evaluation.** Nothing is computed at construction. Curves compute their
   length lookup on first use (`functools.cached_property`), not in `__init__`.
   Trimming returns a new curve (`trimmed()`, CODING_CONVENTIONS 4.1) whose lookup is
   again computed only if needed. Closed-form lengths are used where they exist (line,
   arc, involute: `L = r·t²/2`). This removes the bottleneck from section 1, item 8.
4. **Design loops run on the cheap levels.** A profile-shift optimizer evaluates
   nominal formulas thousands of times and never touches curves. Geometry-based
   analysis checks the chosen result once at the end. The architecture should make this
   the natural path: analyses declare which level they need.

### 2.5 Pairs, trains and positioning

**`GearPair(gear1, gear2, ...)`**: exactly two gears in mesh.

- **`PairKind`** is classified from the two bodies and nominals: `ParallelExternal`,
  `ParallelInternal`, `RackPinion`, `Intersecting` (bevel), `Crossed` (crossed helical,
  worm), `Offset` (hypoid). Unsupported combinations raise `NotImplementedError` in gear
  terms when the pair is created (CODING_CONVENTIONS 6), not deep inside a solver.
- **Positioning** is one function per kind. It owns center distance, backlash, angle
  bias, axial offset and the reference station `s_ref`. Using `s_ref = 0.5` by default
  fixes the crowning issue.
- **Mate-dependent geometry**: some gears are defined by their mate. Examples are
  cycloid rolling circles, a pinion-cutter-generated internal gear, and profile shift
  split for a given center distance. These become pair-level *design* functions that
  return new specs. They don't mutate both gears (today's `adapt_cycloid_radii`).
- `gear.mesh_to(other, ...)` stays as a convenience: create a pair, place it.

**`GearTrain`**: a many-gear system. Planetary first (today's `planetary_gearset.py`),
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
  flank source already has.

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
optional material) and 2D export (DXF / SVG) directly from sections. The rack's
build123d code disappears because the rack goes through the engine. Migration steps in
section 3, milestone M6.

### 2.9 Package layout (draft)

Mechanism vs. library is visible in the layout. Names are placeholders.

```
py_gearworks/
  __init__.py          public API re-exports (presets, Gear, GearPair, GearTrain, analyses)
  defs.py              constants, labels/roles
  funcs/               pure math: vectors, involute, cycloid, octoid, spherical, bezier
  curves/
    base.py            Curve, CurveChain                         (mechanism)
    ratbezier.py       rational Bézier segment, chain and surface patch types
    ops.py             intersect, fillet, nearest point, fit
    library.py         Line, Arc, Involute, Cycloid, Transformed...    (library)
  engine/              (mechanism)
    section.py         SectionSpec, ToothSection, build_section steps
    flank.py           FlankSource protocol, SectionContext, roles
    law.py             FaceWidthLaw, modifier protocol, stations
    pattern.py         CircularPattern, LinearPattern
    body.py            GearBody, topology events
    generation.py      envelope / cut-sim machinery
  flanks/              (library) involute, octoid, cycloid, generated cutters
  laws/                (library) bodies, tooth traces, modifications
  gear.py              GearSpec, Gear, Placement
  pairs/               PairKind, classification, positioning, pair design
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
| Strategy | tooth generators, `swap_tooth_generator` | becomes `FlankSource` |
| Facade | wrapper classes over core + builder | becomes presets |
| Builder | `GearToSplines` / `GearBuilder` assemble a solid step by step | becomes the output pipeline |

**Already in use, to retire:**

| Pattern | Where today | Why it goes |
|---|---|---|
| Mixin for callable parameters | `ZFunctionMixin` | callables at any depth, confusing types. Replaced by one composed law. |
| Template method | `GearToothGenerator.generate_tooth_curve` / `check_lower_curve_limit` overridden through 3 levels | deep inheritance. Replaced by protocol + pipeline steps. |
| Mixin for shared accessors | `GearInfoMixin` | accessors move onto `Gear` itself |

**New:**

| Pattern | Used for |
|---|---|
| Value object (frozen dataclass) | `GearSpec`, `SectionSpec`, nominal parameters, results |
| Protocol-based strategy | `FlankSource`, law modifiers, `Pattern` (`typing.Protocol`, no ABC trees, inheritance depth ≤ 2) |
| Pipeline | section assembly, output (named pure functions in fixed order) |
| Function composition | face-width law modifiers |
| Factory | presets (thin subclasses, section 2.3) |
| Registry | analyses with requirement predicates |
| Adapter | build123d, CadQuery, 2D export, pymat |
| Memoization + lazy evaluation | stage caches, curve length lookup (section 2.4) |
| Graph | `GearTrain` |

General rules:

- No object mutates another object. Pair- and train-level design returns new specs.
- Keep the existing naming split: `...Param` for user input, `...Data` for computed
  values (comment in `base_classes.py`).
- Presets hold no geometry logic, only translation.

### 2.11 Acceptance test for the design

Where each planned feature lands. If a row needs a change to an `engine/` module
(mechanism), the abstraction is wrong, and that's the cheapest time to find out.

| Feature | Lands in |
|---|---|
| Spiral bevel, circular-arc trace (approx.) | law: `CircularArcSpiral` trace; preset option |
| Spiral bevel, exact face-milled | surface path + generated flank (face mill) |
| Conic instead of spherical bevel end faces | body option / output |
| Constant-height (non-tapered) bevel teeth | law modifier on limits vs. `s` |
| Asymmetric teeth | section (left/right sources); analyses read per-side nominal |
| Protuberance, tip relief, 2-angle cutter | generated flank with a custom cutter |
| Crowning + correct meshing | law modifier + pair `s_ref` |
| Cycloid drive | flank (offset epitrochoid), pair design, analysis |
| Rack, crown gear | pattern + body |
| Partial gear | pattern (`n_cutout`) |
| Worm, hypoid | surface path + `Crossed` / `Offset` pair kinds |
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
  - Tooling: ruff lint + format as a failing CI check (section 4). Sphinx build in CI.
- **M1. Rational Bézier rename** (section 5.1). Rename the "NURBS" classes, functions
  and the `knots` attribute to rational-Bézier names. No behaviour change: M0
  snapshots pass unchanged. [done]
- **M2. Curve engine cleanup.** Mechanism/library split of `curve.py`, lazy length
  lookup, non-mutating trims. A mechanical move with little behaviour change, which
  also exercises the star-import cleanup.
- **M3. Vertical slice: spur gear end to end on the new structure.** This covers an
  involute flank source, `build_section`, `Cylinder` law, `CircularPattern`,
  `GearBody` into the existing output, `Placement`, a `ParallelExternal` pair,
  `contact_ratio` in the registry, and stage caching. Compare it with the old
  `SpurGear`. **Review the architecture after this slice, before widening.**
- **M4. Strength and the first design loop.** `InvoluteNominal`, ISO 21771 geometry
  formulas, ISO 6336-2 pitting and ISO 6336-3 root bending (method level to be decided),
  `GearMaterial` with ISO 6336-5 values, `LoadCase`, units at the boundary. Design
  helper: optimize the profile shifts `x1, x2` for a pair. The objective is contact
  ratio and/or safety factors. Constraints: no undercut, tip thickness above a limit,
  minimum safety factors, a given center distance if one is required. The result is
  checked once with geometry-based contact ratio. Validate against published worked
  examples.
- **M5. Widen.** Helical and herringbone (laws), bevel (cone body), internal gears,
  cycloid (pair design), rack (linear pattern), planetary as the first `GearTrain`.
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

M0–M5 are the backbone. M6–M9 can be reordered by interest.

---

## 4. Code quality tooling  [proposed]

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

### 5.1 Rational Bézier chains, renamed  [decided; names proposed]

Today:

- `NurbCurve` is one rational Bézier segment.
- `NURBSCurve` is a `CurveChain` of them, with mixed degree per segment (lines 2
  poles, arcs 3, flanks 4).
- Its `knots` are pole-index breakpoints between segments, and `NurbSurfaceData`
  carries the same breakpoints.
- The build123d converter turns each segment into its own face, which causes seam
  edges.
- Fitting: each analytic curve (flank, undercut, fillet, ...) becomes one segment.
  End poles are the exact end points. Inner poles, weights and the sample parameters
  `t` are fitted with scipy `least_squares` (BFGS until 2026-11-22, see 5.2 "Fit
  rework record"). Lines and arcs under 180° are exact.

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

**M1 scope: rename only, no behaviour change.** [done] Names:

| Today | New |
|---|---|
| `NurbCurve` | `RationalBezier` |
| `NURBSCurve` | `RationalBezierChain` |
| `NURBSCurve.knots`, `NurbSurfaceData.knots` | `segment_breaks` (pole index where each segment starts) |
| `NurbSurfaceData` | `RationalBezierSurfaceData` |
| `GearToNurbs`, `generate_nurbs` | `GearToSplines`, `generate_splines` |
| `gearprofile_to_nurb`, `convert_curve_nurbezier` | `gearprofile_to_spline`, `convert_curve_ratbezier` |
| `fit_nurb_points`, `fit_nurb_optim` | `fit_ratbezier_points`, `fit_ratbezier_curve` |
| `nurbezier*`, `calc_nurbezier_arc` (`function_generators.py`) | `ratbezier*`, `calc_ratbezier_arc` |

The word NURBS is kept only for things that really are NURBS: OCCT B-splines in the
backend. Done when M0 snapshots pass unchanged and nothing in `src/` is called "nurb"
except backend code that builds OCCT B-splines.

**Tangency at joins**  [open, revisit at M7]

Status 2026-11-22: end tangents are now pinned as described below (`P1 = P0 + a·T0`,
a >= 0) in the curve fit rework; fitted joins are tangent to 1e-7..5e-5 rad and the
error did not grow (5.2 "Fit rework record"). Splitting hard segments was not needed.

Only the end points of each segment are fixed. The end tangents start from a Hermite
guess but are free in the fit. Where the exact curves are tangent (flank to fillet,
fillet to root circle), the fitted joins are only nearly tangent.

- How to enforce it: `P1 = P0 + a·T0` and `P(n-1) = Pn − b·T1`, one scalar unknown per
  end. A rational Bézier's end tangent points along `P1 − P0`, whatever the weights.
- Cost: the constraint removes freedom, so the error may grow elsewhere in the
  segment. How much is unknown. Measure it before deciding.
- Where it matters: probably for roots-type cycloid lobes, where the whole profile
  is in contact. Probably not for the undercut, which has no contact. Cut-sim flanks
  will be more complex and may well need it.
- A hard segment can be split at a parameter and fitted as several tangent cubics,
  instead of raising the degree.

Revisit together with M7, using the 5.2 metrics (join angle, deviation). First
numbers: fitted joins are off by 0.03 to 0.045 rad at undercut joins and up to
0.085 rad on the roots cycloid lobe (5.2, first results).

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
`build_part()`, so it measures exactly what was built. It stays in tests/ until
M2/M3 give it a home in the engine (M7 needs it as a tool). Report and fit parameter
sweep: `scripts/fit_report.py`.

First results (M0 baseline, module units): profile deviation 7e-6 (bevel z60 flat)
to 1.4e-3 (roots cycloid z3), typically 2e-4 to 9e-4. Fitted tangent angle at
exactly tangent joins up to 0.085 rad (roots), 0.03 to 0.045 rad at undercut joins,
3e-3 at bevel flank-to-fillet joins. The surface fit adds little on top of the
profile fit for the twisted helical case (surface 3.7e-5 vs. profile 7.1e-5).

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
- **Developer docs**: each new mechanism (flank source, law, pattern, pair kind,
  registry, ...) has an architecture page section with a diagram, covering what it is,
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

- **Presets**: thin subclasses with the two rules (recommended, 2.3)?
- **Material library**: is py-materials the one meant (2.7)?
- **ISO 6336 sources**: the standard is paywalled. Do you have access to ISO 6336-1/2/3/5
  and ISO 21771 (or DIN 3990 / a textbook like Niemann–Winter) for implementing and
  validating M4? Which method level: B for root and flank with simplified factors, or
  C-style shortcuts first?
- **Design-loop objective**: maximize contact ratio subject to minimum safety factors,
  or balance root safety between pinion and wheel (a common shift-split criterion)?
  Probably both, as options.
- **Analytic undercut**: does it stay once generated flanks exist (M7)?
- **3D in analyses**: start with 2D section + standard factors (face load, helix
  overlap), or plan 3D load sharing early?
- **Project name** if the branch forks into a new project.
