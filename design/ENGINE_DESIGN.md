# Engine design

Foundation of the new geometry engine: what a gear is, in construction terms, and
how the pieces relate. Worked out in discussion in place of M3a. Summarized in
[REWORK_PLAN.md](REWORK_PLAN.md) section 2 (synced 2026-12-23) and
[GEOM_CONVENTIONS.md](GEOM_CONVENTIONS.md). Where they disagree, this file is newer.

Status legend as in the plan: **[open]** under discussion, **[proposed]**
recommendation awaiting decision or trial, **[decided]** agreed.

In one line: `Gear = GearSection swept along a WidthLaw`, plus body, scale and
placement.

---

## 1. Terminology

### 1.1 Parameters

| Symbol | Name | Meaning | Status |
|---|---|---|---|
| `w` | width parameter | Position along the face width, `w ∈ [0, 1]`. Replaces today's `z`. Input (running parameter) of the `WidthLaw`. | [decided] |
| `b` | face width | Literal distance, not a module coefficient (GEOM_CONVENTIONS). | [decided] |
| `s` | profile parameter | The curve parameter of a section's segments. Same meaning as in `curves/`, length-proportional input, see `Curve.__call__`. | [decided] |
| `κ` | curvature | Signed pitch curvature at unit module, `κ = 2 / z_equiv` (section 2.2). | [decided] |
| `γ` | gamma | Half-cone angle. Per section (section 2.6). | [decided] |
| `h` | height coordinate | hpv coordinate from dedendum to addendum (section 2.5). | [decided] |
| `p` | pitch coordinate | hpv coordinate from one tooth to the next, as arc length along the pitch circle: one tooth is `π` (section 2.5). | [decided] |
| phase | phase | Pitch position in tooth units, `p / π`: one tooth is 1 (section 2.5). | [decided] |
| `v` | normal coordinate | Distance off the carrier surface (section 2.5). Not `w`: `v` is a length, `w` is normalized to [0, 1]. Two references: in section-local hpv, off the section's own carrier (`v ≈ 0` on the surface); along the width, off the base section's carrier, in the gear frame (`PitchSurface.v_at_w`, 4.5). | [decided] |


### 1.2 Objects and concepts

| Term | Meaning | Status |
|---|---|---|
| `Bend` | Signed curvature of the gear: gear, rack or inside ring (2.2). Same for the whole gear. | [decided] |
| `ToothRange` | Which teeth exist, as a continuous range in phase (2.3). Same for the whole gear. | [decided] |
| `GearDomain` | Bend + tooth range + limits + γ + closure: answers geometric questions in the unit frame, independent of the flank shape (2.5). "Domain" for short. | [decided] |
| `GearSection` | A valid 2D gear on a carrier surface (section 2). | [decided] |
| `Gear` | A 3D gear: a `GearSection` swept by a `WidthLaw`, with body, scale and placement (section 3). | [decided] |
| `WidthLaw` | How the section changes along the face width (section 4). Default: straight extrusion. | [decided] |
| `WidthFunc` | How one section parameter varies: `(w, base) -> value` (4.2). | [decided] |
| paramap | Parameter map: an adapter from user-level parameters to width-law entries, usually several paths at once (4.5). Library, not engine. | [decided] |
| `PitchSurface` | The backbone paramap: the pitch cylinder or pitch cone between the gear's ends. Places the sections along the width, and is the shared context (`v_at_w`, `scale_at_w`, `radius_at_w`) the other paramaps are built from (4.5). Not `Sweep`: that is the whole gear, and a build123d / OCCT operation. | [decided] |
| modifier | A named building block of a `WidthLaw`: `Helix`, `Herringbone`, `Crowning`, ... | [rejected] |

We'll make families of WidthFuncs for common tasks, such as helical stuff, but I wouldn't name them here.

| Term | Meaning | Status |
|---|---|---|
| `Placement` | Rotation + translation, stored as yaw, pitch, roll, x, y, z. On `Gear` (world, reassigned to move the gear) and on `GearSection` (gear frame, varied by the `WidthLaw`) (3.4). | [decided] |
| carrier surface | The surface a `GearSection` lies on: plane, sphere (cone of angle γ). | [decided] |
| `HLimits` | `h_a`, `h_d`, `h_o` contained in `HLimits` dataclass. These are parameters for lines of constant `h`. Signed h-coordinates, checked `h_o < h_d < h_a` (2.5). | [decided] |
| `ToothSide` | One flank as a generator produces it: role-labelled, monotone in `h` (2.7). Primary and secondary. | [proposed] |
| root transition / tip transition | Flank end modifications: fillet, undercut / round, chamfer, tip relief. | [rejected] |

I wouldn't differentiate root and tip transition for modifications or special segments of tooth-side.
Fillets and chamfers are profile mods, applied to the trimmed `Profile`, not to sides (2.7).

| Term | Meaning | Status |
|---|---|---|
| tooth unit | Primary side + tip land + secondary side. | [rejected] |
`Profile` is more-or-less the same, I'd rather keep that.

| Term | Meaning | Status |
|---|---|---|
| root land (connector) | Joins one tooth unit to the next, built at assembly. | [rejected] |
| `Closure` | Toothless parts before and after the `ToothRange`, in phase units (2.8). Same for the whole gear. | [decided] |
| section | Short for GearSection object. `SectionBoundary` for a curve that forms the outline of a section. | [decided] |
| station | One of the discrete `w` values the body selects for output and fitting. E.g. midpoint for herringbones. Not the same as tween evaluations for fitting. | [decided] |
| slice | Intersection of a gear with an arbitrary surface. A planar cut of a bevel is a slice, not a section. | [decided] |
| end surface | One of the two surfaces bounding the tooth region of a `Gear` (3.3). | [decided] |
| scale | Gear-level size factor. Called module in presets and nominal parameters. | [decided] |
| nominal parameters | User-facing gear definition (tooth count, module, pressure angle, ...). Presets only (3.2). | [decided] |
| drive / coast | Pair-level side names: they depend on the direction of rotation. | [rejected] |


---
drive-coast can be good terms, but this is related to gear pairs. Core engine focuses on 1 gear's creation which can't drive or coast on its own. So this does not belong here.

## 2. GearSection

### 2.1 What it is  [decided]

A `GearSection` is a valid gear in its own right, constrained to a surface. A plane
`GearSection` is a complete 2D gear (laser cutting, 2D export). A `Gear` is built
from `GearSection`s, and meshing can use `GearSection`s (section 5).

It holds (field names as used in `WidthLaw` paths, 4.2):

- `domain` (2.5):
  - `bend` (2.2), `range` (`ToothRange`, 2.3) and `closure` (2.8): must be equal for
    all sections of a gear;
  - `h_limits` (`HLimits`) and `gamma`: may vary between sections.
- `placement` and `scale`: the section's position in the gear frame (3.4).
- `primary_side`, `secondary_side`: a **tooth side generator** for each side (the same one,
  mirrored, for symmetric teeth) that brings its own natural parameters (involute,
  cycloid, sprocket, cut simulation, ...).
- `mods` (`ProfileMods`): fillets, chamfers, tip reduction, one per profile slot,
  applied to the trimmed profile (2.7).

Everything in it can be varied along `w` by the `WidthLaw`, except `domain.bend`,
`domain.range` and `domain.closure`.

Its job is to return point coordinates of the gear boundary on its surface. Helpers
return the same geometry in other forms: the whole boundary, one `Profile`, an
enclosed `Profile`, an enclosed partial gear or rack, one flank by role, sampled
arrays. Most variants are filters on a role-labelled `CurveChain`, not new methods.

### 2.2 Bend: gear, rack and inside ring in one number  [decided]

`Bend` holds the signed pitch curvature `κ` at unit module.

- `z_equiv = 2 / κ`: like a tooth count, but may be non-integer (13.5) and
  negative. Property, `∞` for a rack. `κ` is the stored value.
- `κ > 0`: external gear. `κ = 0`: rack. `κ < 0`: inside ring.
- Pitch radius `r = 1 / κ`, gear center at `(-r, 0, 0)` in the unit frame (2.4):
  to the left (-X) for an external gear, to the right (+X) for an inside ring.
- Pitch angle `π κ`: one tooth step.
- `motion(n)`: transform that moves `n` tooth units in the unit frame: rotation by
  `n π κ` about the gear axis, translation by `n π` along Y for a rack.
  `motion_center(n)`: the same in the center frame.
- `transform_to_center()`: shift the origin to the gear center. Identity for a rack.

The gear axis is parallel to Z in the unit frame for every gear kind, bevels
included (2.4). That's why `Bend` can own the motions without knowing γ.

**Formulas in κ, not r.** Written with κ, the plane maps have no branch for racks
and are numerically stable near `κ = 0`:

```
h = (2x + κ(x² + y²)) / (sqrt((1 + κx)² + (κy)²) + 1)    → x  as κ → 0
p = atan2(κy, 1 + κx) / κ                                 → y  as κ → 0
```

The same holds for pair math with signed values: ratio `ω₂/ω₁ = -z₁/z₂` has the
right sign for external and internal pairs, center distance is `|r₁ + r₂|`. In both
pair types the mating section's unit frame is the first one rotated by π.

**Material side.** The tooth points to +X in the unit frame for gears, racks and
inside rings alike, so material is always on the −h side of the dedendum. This
replaces the `inside` flag and most of the inside-ring branching in today's code.

Smoothness in κ, checked on `InvoluteToothSide` (TODO.md): the geometry is
continuous through κ = 0 (the side's distance from the rack line is ~4.3 κ, linear
down to κ = 1e-8), but the code still branches for the rack, and below ~1e-9 float
cancellation takes over. Inside rings come out of the same formula; the undercut and
octoid sides build an inside ring from its complement external gear
(`GearDomain.inside_out()`): the same shape, as a cutout.

**Rotation sign.** Tooth index grows towards +p, i.e. +Y in the unit frame. For an
external gear that is positive rotation, for an inside ring it is a negative angle
(positive motion times negative curvature). GEOM_CONVENTIONS "tooth counting
proceeds anti-clockwise" is replaced by "tooth counting proceeds towards +p".

Complete gear: `before + ToothRange.span + after == |z_equiv|` (within `DELTA`), with
the `Closure` lengths (2.8). More than `|z_equiv|` overlaps and raises when the
`GearDomain` is built, as the check needs all three; `is_complete()` is then a plain
predicate. `z_equiv` doesn't have to be an integer: 13 teeth and
half a tooth of closure complete a `z_equiv = 13.5` gear.

### 2.3 ToothRange  [decided]

Which teeth exist, as a continuous range in phase (tooth units). Stored as lower
limit + span, so a whole-number span is easy to check; the upper limit is a
property.

- Default `[-0.5, 0.5]`: one tooth with half a root land on each side.
- The limits are whole or half phases: the range starts and ends at the middle of a
  tooth (integer) or of a gap (half-integer). Anything else raises
  `NotImplementedError` when the `ToothRange` is built; the span has to be positive.
- "Middle" goes by role: the middle of the addendum or dedendum arc, or the sharp tip
  or root. For symmetric teeth that is exactly the phase. An asymmetric sharp tip
  can be slightly off.
- Where the range ends decides the level of the closure (2.8).
- For a complete gear the start only decides which tooth side the chain starts with.

*Why no cut at any phase:* around an undercut the profile has more than one point at
the same phase, so the cut isn't unique.

`ToothRange` is user intent and doesn't change with the `WidthLaw`. The end points
follow the section: they move with crowning or tip reduction, the phase stays.

**No extra seams.** Arcs at the ends of the range aren't cut in half and continued by
another arc at the same height. They are built as one curve, together with the closure.

### 2.4 Frames  [decided]

All construction happens at unit module (module = 1).

- **Unit frame**: the reference tooth (index 0) on the origin.
  - Reference pitch point on the origin. `h_a`, `h_d` are measured from it.
  - Y along the local pitch direction.
  - Gear axis parallel to Z, through the gear center `(-r, 0, 0)`.
  - Bevel: the pitch circle lies in the XY plane, the cone apex is on the gear
    axis. The carrier surface (sphere around the apex) is tangent to Y at the
    origin, but **not** to X: the `h` direction and X make the angle γ. So X is
    not `h` on a bevel; the `(h, p, v)` coordinates (2.5) do the navigation.
- **Center frame**: still module 1, origin at the gear center. `Bend.transform_to_center`
  maps unit frame to center frame (identity for a rack).

Ownership:

- Tooth side generators work in the unit frame. They must produce a valid flank
  near `(0, 0, 0)`, not at some radius along +X.
- Trimming, patterning and closure also work in the unit frame.
- The center frame is for scaling and placing a section, the last step of
  `GearSection` output.
- Scaling is applied about the gear center (origin of the center frame), never
  about the pitch point. Cones keep their apex with a z shift (4.3).

Reference profile in the unit frame (standard tooth):

- primary flank below the X axis, from dedendum to addendum;
- addendum arc (tip land);
- secondary flank, from addendum to dedendum, reversed for continuity;
- dedendum arc (root land) to the next tooth.

The inside ring uses the same sequence: the chain still advances towards +Y, it
just bends the other way. A rack's teeth go towards +Y.

p = 0 is the middle of the reference tooth by convention. For asymmetric teeth it
is the generator's job to place the tooth sensibly around p = 0; trimming does no
re-centering. Asymmetric teeth usually come in matched pairs anyway.

### 2.5 Domain  [decided]

`GearDomain` answers questions about the gear's geometry at unit module that don't
depend on the flank shape. Contains `Bend`, `ToothRange`, `HLimits`, γ and the
`Closure` (2.8).

`HLimits` holds `h_a`, `h_d`, `h_o` as signed h-coordinates (a standard tooth has
`h_d < 0`), validated `h_o < h_d < h_a` on construction. Nominal specs keep positive
depths as users expect them; presets flip the sign.

The `GearDomain` adds the checks that need κ and γ, on construction: every limit
must stay on the near side of the gear axis, where the h-map is valid
(`axis_distance(h) > 0`). On a plane that is `1 + κ h > 0`; on a sphere the meridian
must not reach the pole on the axis (`h > −|R| |γ|` for an external bevel). For an
external gear that bounds `h_o` (silently clamped in the old
`generate_reference_circles`), for an inside ring it bounds `h_a`.

hpv coordinates on the carrier surface:

- `h`, height: from dedendum towards addendum, measured along the surface.
- `p`, pitch: arc length along the pitch circle, from one tooth to the next. One tooth
  is `π` (unit module), so `h`, `p` and `v` are all lengths.
- Phase is `p / π`: the same position in tooth units. `ToothRange`, `motion(n)` and
  `motion_center(n)` use phase. It is not one of the `(h, p, v)` coordinates.
- `v`, normal: off the carrier surface. Lets a check report "not on the surface"
  (`|v| > DELTA`). Not to be confused with `w`.

| Gear kind | Surface | `h` | `p` |
|---|---|---|---|
| spur, external, inside ring | plane | signed radius offset (2.2) | `r` · angle |
| rack | plane | x | y |
| bevel | sphere | along the great circle through the axis | `r` · azimuth |

In these coordinates every gear looks like a rack: the limits are lines of constant
`h`, and the tooth repeat is `p → p + π`
(phase + 1).

Protocol, as implemented (`_unit` / `_center` for the frame):

- `xyz_to_hpv_unit()`, `hpv_to_xyz_unit()` and the `_center` variants (math in
  `functions.xyz_to_hpv` / `hpv_to_xyz`); `phase_unit()`, `phase_center()`
  (`p / π mod 1`).
- Curve queries: `h_of_s()`, `p_of_s()`, `s_at_h()` (extrapolates a side past its
  ends to reach a height).
- Lines of constant `h`: `h_curve_unit(p0, p1)` (always towards +p, the long way
  around if needed), `h_circle_unit(h)`. Pitch, addendum, dedendum and `h_o` lines
  are these at the respective `h`.
- Lines of constant `p`: `p_curve_unit(p0, p1)` (end caps of a rack or partial gear).
- `move_to_h_unit()`, `axis_distance()`, `resolved_closure()`, `is_complete()`.
- `create_external()`: creator method, a complete external gear from z and γ, with
  default limits.
- `inside_out()`: the complement domain, whose teeth are this one's gaps (κ, γ and h
  change sign, `h_a` and `h_d` swap, `h_o` keeps its distance below `h_d`).
- Pattern transform: one tooth over, `Bend.motion(1)` in the unit frame.

**Bookkeeping, not metric.** hpv coordinates locate things: limits, tooth
positions, material side, pattern, phase. Metric operations are done on the
carrier surface itself: flank definition, fillets (a fillet circle is not a circle
in `(h, p)`), offsets, normals, distances. On a sphere that means great and small
circles: a fillet is a small circle with a 3D radius, a chamfer a great circle (2.7).

### 2.6 γ per section  [decided]

γ is a section parameter and may vary along `w`, e.g. to approximate worms or
globoid worms. `Bend` stays fixed for the whole gear: with the axis along Z and the
pitch circle radius `1/κ` at unit module, changing γ only changes the cone (sphere
radius `r / sin γ`), not the tooth step. The tension is in how sections are
stacked along `w` (the pitch surface, 4.3, 4.5), not in `Bend`.

### 2.7 Tooth sides, trim, profile modifications  [proposed]

Pipeline of a section:

1. generate the two sides,
2. trim them into a `Profile`,
3. profile mods, in the order given: tip reduction, fillets, chamfers,
4. pattern over the `ToothRange`,
5. closure (2.8).

#### Generators [decided]

A generator has **natural parameters, and only the necessary ones**: pressure
angle for an involute, roller diameter for a sprocket, cutter geometry for a
generated flank. It is formulated in whatever way is natural for its curve.
Translating a nominal spec into generator parameters happens once, at creation, in
the spec family or the preset.

- Call: `gen_tooth_curve(domain=None)`. The section always passes its `Domain` as
  an argument, because it changes along `w`. The generator reads only what it
  uses (κ, γ, `HLimits`); quantities the `Domain` holds are never copied into the
  generator, so a `WidthLaw` that varies γ can't leave a stale copy behind.
- The argument is optional, so a simple generator can ignore the `Domain` and be used
  without one. Generators that can't do without it derive from `DomainToothSideGen`:
  they implement `gen_on_domain(domain)` and aim to handle every kind of `Domain`
  (external, rack, inside ring; plane and sphere). A kind not covered yet raises
  `NotImplementedError`, and the generator's docstring says which (the involute
  sides stop at |γ| ≤ π/2).
- Other generators may cover only some kinds. Such a generator states what it supports (plane only, `κ > 0` only, ...) and raises
  `NotImplementedError` outside it. A sprocket never reads γ and refuses a sphere.
- Output: a primary-oriented side in the unit frame (below the X axis, dedendum
  towards addendum, near the origin), with role labels (`FLANK`, `UNDERCUT`, ...).
  The secondary side is the same contract, mirrored about X and reversed.
  Symmetric teeth: one generator used twice. Asymmetric: two generators.
- **Side conventions** (not enforced; trim is to check and warn, *not in the code
  yet*):
  - A side should be monotone in `h` along `s`, where possible. A generator that
    knows enough to build an undercut removes its own non-monotone parts: the
    swallowtail where the trochoid crosses the involute, and the branch of the
    trochoid that turns around below the root and comes back up. E.g. it adds a
    small dedendum arc at the lowest point of the undercut.
  - A side reaches at least as far as trim needs it: down to `h_d` or to where it
    meets its neighbour, up to `h_a` or to where it meets the other side.
  - Gear types that want smooth joints between sides (Roots blowers, cycloids
    meeting at the tip) set `h_a` and `h_d` clearly beyond where the sides meet,
    so a limit never sits near a tangential meeting point.

Nothing in this step knows the other side (REWORK_PLAN 2.2, "No mirror plane").

#### Trim [proposed]

A method of `GearSection`. A plane `GearSection` is a complete 2D gear, so it must be
trimmable without a `Gear`. Custom implementation, no polygon library: it exploits
the monotonicity of the sides and works in `(h, p)`. Curves stay in xyz; trim only
finds parameter values to cut at (bookkeeping, not metric, 2.5).

The material rule, in two directions:

- **Material is connected to the root.** Sweeping up from `h_d`, the tooth exists
  as long as its primary side is left of its secondary side. The tooth ends at the
  **lowest** crossing of primary and secondary above `h_d`, or at `h_a`, whichever
  comes first.
- **Void is connected to the outside.** Sweeping down from `h_a`, the gap exists as
  long as the secondary side of tooth k is left of the primary side of tooth k+1.
  The gap ends at the **highest** crossing of the two below `h_a`, or at `h_d`,
  whichever comes first.

Because the sides are monotone in `h`, each side is a single-valued `p(h)` and a
crossing is a 1D root find of `p_secondary(h) − p_primary(h)` over `h`. Bracket by
sampling, then a scalar solver. The neighbour tooth's primary side is the primary
side moved by `motion(1)`, i.e. `p + π`.

Implemented as `trim_sides()` (`engine/profile.py`): 16 samples over `[h_d, h_a]`
(`first_crossing_h`), then `brentq`. Sides that don't reach a limit are extended by
their own curve's extrapolation (`GearDomain.s_at_h`).

**Tangential meetings** (full-round hob roots, cycloid and Roots tips, sprocket
roller seats): the sides touch at an `h` extremum, where `dh/ds = 0` and the root
find in `h` is badly conditioned. `CycloidToothSide` avoids it: past the end of the
cycloid it continues with a 45 deg line, so the sides cross there. For other generators,
best effort (*not in the code yet*):

- Symmetric teeth: the meeting point is known to lie on the symmetry line (`p = 0`
  at the tip, `p = π/2` at the root). Solve for where the side reaches that `p`,
  which is well conditioned there.
- Asymmetric teeth: general solver, accepting the poor conditioning. A side that
  ends on its neighbour within `DELTA` counts as meeting it.

What the rule covers:

| Case | Result |
|---|---|
| Standard tooth | Both limits reached: addendum arc and dedendum arc. |
| Pointed tooth | Sides cross below `h_a`: sharp tip, no addendum arc. |
| Fillets meet / sharp root | Gap closes above `h_d`: sharp root, no dedendum arc. |
| Roots-style cycloid | Both of the above: no arcs at all, only sides. |
| Extreme undercut, sides cross several times | The lowest crossing wins: a small nub. |
| Trochoid returning above `h_d` | Removed by the generator (side contract). |

The inside ring and the rack are the same case: in `(h, p)` material is always on
the `−h` side.

The `Profile` (today's `GearRefProfile`) is the result: primary side, addendum arc
or sharp tip, secondary side, dedendum arc or sharp root to the next tooth. Trim
labels its corners by the curves meeting there (next section).

The final `Profile`, after the profile mods, reports [decided 2026-12-21]:

- the reached tip and root heights (they differ from `h_a`, `h_d` in the sharp
  cases and after tip reduction);
- per slot, the `h` range of its curve, and per side and label, the range of the
  labelled members: e.g. the realized involute range that contact ratio needs
  (fillets eat into it, hence taken after the mods).

`GearSection.heights()` computes these from the profile (`ProfileHeights`), they are
not stored in it: mods replace curves, stored values could go stale. The extremes are
searched along each curve, not read at its ends: a chord on a curved domain dips
below its ends.

Limitation: a side that is not monotone in `h` (a mushroom-shaped tooth) needs a
general region algorithm. Not planned.

#### Profile corners [decided 2026-12-21]

The `Profile` names its corner curves, with a side prefix, since primary and
secondary corners run in opposite directions. In chain order:

`primary`, `primary_tip`, `addendum`, `secondary_tip`, `secondary`,
`secondary_root`, `dedendum`, `primary_root`.

`primary_root` joins the dedendum to the next tooth's primary side, like the
dedendum itself runs to the next tooth. An unmodified corner is an inactive curve,
as a vanished land already is. The profile always has the same 8 slots; roles come
from the slot, not from labels.

Corners are named by the curves that meet there, not by convexity. Other corners
(undercut meets flank, ...) are not touched. There is no need to decide whether a
gear "already has a root transition".

#### Profile modifications [decided 2026-12-21]

Mechanism (`ProfileSlot`, `GearProfile`, `ProfileMods`) in `engine/profile.py`,
the mods in `engine/profile_mods.py`.

Separate mod types, each a frozen dataclass of float parameters. They are held by
`ProfileMods`, a container with the same slots as the `Profile`, one mod (or
`None`) per slot. A mod sits in the slot of the segment it mainly affects, even if
it acts on more of the profile:

```python
ProfileMods(
    addendum=TipReduction(0.1),
    primary_tip=Chamfer(0.05, target=PRIMARY_TIP),
    secondary_tip=Chamfer(0.05, target=SECONDARY_TIP),
    secondary_root=Fillet(0.3, target=SECONDARY_ROOT),
    primary_root=Fillet(0.3, target=PRIMARY_ROOT),
)
```

- One mod per slot, so a corner can't get both a fillet and a chamfer.
- The container exists for `WidthLaw` paths: `"mods.primary_root.radius"`. The mod
  takes its target segment from an enum; the container checks that the target
  matches the slot.
- Protocol: `apply(profile, ctx) -> Profile`. `ctx` holds the domain and the
  untrimmed sides, for mods that need to re-trim (tip reduction).
- Fixed order: land slots first (tip reduction re-trims), then corners.
- Symmetric teeth need the same mod in both corners of a pair. A helper builds that
  (`ProfileMods.symmetric(tip=..., root=...)`). Varying both along `w` takes two
  paths, or a paramap (4.5).
- Side slots (`primary`, `secondary`) are reserved, unused for now.

The mods [decided 2026-12-21]:

- **Tip reduction**: as before. Find where the sides cross; the tip is at
  `min(h_a, h_cross − tip_reduction)`. Only acts on pointed or nearly pointed teeth.
  A minimum tip land width is a later variant, as another mod or closer to user
  level. No root reduction.
- **Fillet**: tangent arc at the corner, `radius` at unit module. On a sphere it is
  the 3D radius of the small circle (not the geodesic one); the arc lies on the
  sphere. The mirror-plane fallback (`sharp_root` in `apply_fillet`) goes away.
- **Chamfer**: one `length`, measured along the curve length from the corner on both
  curves. Straight on a plane, great circle on a sphere.

Degenerate outcomes [decided 2026-12-21]. There are many (root meets tip, fillet
meets chamfer, ...). For a first implementation, one simple rule covers them:

- **Half rule**: each corner owns the half of each neighbouring curve that touches
  it. A neighbouring curve is a whole tooth side (the constant-p connector below an
  involute may be eaten completely) or a land. The midpoints are fixed once, after
  trim and tip reduction, before any corner mod runs. A fillet or chamfer whose
  contact passes the midpoint raises `NotImplementedError`.
  - Corner mods can't overlap, so they are applied one by one, independently, and
    their order doesn't matter.
  - The lands keep their midpoints, which `ToothRange` ends and the closure use.
- **Sharp corners**: a corner mod on a corner whose land is inactive (sharp tip or
  sharp root from trim) raises `NotImplementedError` for now. A fillet there would be
  one arc tangent to both sides.
- A fillet that isn't found at all (radius doesn't fit): `FilletError`, in gear terms.

Later, not in the first implementation:

- **Full round**: a mod on the addendum (or dedendum) slot that makes one arc tangent
  to both sides, without a land. Covers what tip fillets large enough to eat the
  land would do, and sharp corners. Possibly controlled by height rather than
  radius. Until then, a sharp root with a root fillet (small gears, the z=6 case in
  TODO.md) can't be built in the engine.

Topology changes along `w` (a land that vanishes at some stations) are left aside
for now. A warning at every change would be noise where it is intended.

### 2.8 Closure  [decided]

A `GearSection` is a valid 2D gear, so `boundary()` always returns a closed outline.
The closure is part of the section.

`Closure(before, after)`: lengths of the toothless parts on both sides of the
`ToothRange`, in phase units. Held by the `Domain`, the same for the whole gear. Works
the same for gears, inside rings and racks.

- The closure continues at the height where the teeth end. A range ending in a gap
  gives root level (missing teeth), one ending on a tooth gives tip level (missing
  cuts). Sharp tips and roots are no exception, their own height is used.
- The lengths can be any number, half steps are needed only for the `ToothRange`.
- **Complete circle** (2.2): the closure joins the last tooth side to the first. If the
  two ends are at different levels, `before` and `after` meet in a constant-`p` step.
- **Incomplete** (sector, rack): constant-`p` lines down to `h_o`, and the `h_o` line.
- Default (`None`): fill up the circle, half before and half after. Nothing for a
  rack.

| Case | Teeth | Closure (z = 20) |
|---|---|---|
| Full gear | 20 | 0 + 0 |
| Full disc with 7 teeth | 7 | default, 6.5 + 6.5 |
| Sector | 7 | 2 + 2 |
| Rack with plain ends | 7 | 2 + 2 |

**Loops and direction.** `boundary()` returns a list of closed loops, the toothed one
first. A complete inside ring has a second loop, the outside circle at `h_o`: without
it the outline would be a hole, not a part. Teeth run in +p direction, the `h_o` line
runs back. Material is on the left of every loop, for external gears, racks and
inside rings alike.

The `Domain` supplies the curves: `h_curve` (constant `h`, always in +p direction, the
long way around if needed), `h_circle` and `p_curve` (constant `p`).

Not covered: both ends cut on a tooth, with root level between them. It would need an
explicit closure height.

---

## 3. Gear

### 3.1 Responsibility  [decided]

`Gear` returns point coordinates of the gear surface, in different forms: a
section at `w`, a `Profile`, a flank by role, a slice, numpy arrays. It also
answers reference geometry questions (axis, frame, pitch surface) that positioning
needs.

Curves and points are returned in world coordinates by default. [decided]

It does **not** do meshing (`mesh_to`), strength, efficiency or other analyses.
Those take gears as input.

### 3.2 Contents  [decided]

The core `Gear` holds:

- the base **`GearSection`**, the one the `WidthLaw` modifies. `Gear` is its only
  owner; the law receives it as an argument (4.2);
- a **`WidthLaw`**, required: the face width has no sensible default.
  `straight_extrusion(b / m)` is the plain extrusion, `placement.z` linear in `w`
  up to the unit face width. A plain extrusion of the base section is a valid gear;
- a **body**: end surface spec (3.3) and `w` stations. Stations here are not for
  fitting in-betweens, but for places of topology change or sharp change in the
  geometry (herringbone apex). *Not in the code yet.*
- **scale** and **`Placement`**, for the whole gear, independent of the section.

**Mutability.** The value objects are frozen dataclasses: `Placement`, `Bend`,
`ToothRange`, `Closure`, `HLimits`, `GearDomain`, `GearSection`, the tooth side
generators, the mods and `ProfileMods`. Changes go through
`dataclasses.replace`, which is also how the `WidthLaw` works, and which reruns the
construction checks. `Gear` stays mutable: moving a gear means assigning a new
`Gear.placement` (or `scale`, `section`, `width_law`).

Caching of unscaled, unplaced sections is a later optimization, not part of M3. It
needs hashable sections; frozen dataclasses hash by their fields, so generators with
curve or array parameters (cut simulation, custom flank curves) are not hashable and
would be left out. Scale and placement on `Gear` are kept outside the unit geometry
so that a cache never needs invalidating when the gear moves.

`Bend` and `ToothRange` are part of the default section and the `WidthLaw` can't
vary them (4.2).

**No spec, no nominal parameters in the core.** The native language of `Gear` is
`Bend`, `ToothRange`, limits, γ and a tooth side generator with its own parameters.
Nominal parameters (tooth count, inside-ring type, module, pressure angle, ...)
belong to presets (`SpurGear`, `HelicalGear`, ...), which translate them into these
objects (REWORK_PLAN 2.3, preset form A). Any custom gear can be built from the core
objects directly; you need to know what to put into them.

This replaces the `GearSpec` / Body / `Gear` layering and the open question
"nominal parameters on `Gear` or presets only" of earlier versions.

Scale lives on `Gear`, not in the definition. Face width is literal, so the
`WidthLaw` stores `b / m`: changing the module at fixed `b` changes the unit face
width. Unavoidable for bevels (a cone can't be scaled in 2D alone).

`mesh_to` stays available on presets as a one-line call into pair positioning, so
the user API keeps working. [proposed]

### 3.3 End surfaces  [proposed]

The generation parameter `w` and the bounding surfaces are separate concepts.
Today bevels get spherical ends because the end surface coincides with a section
surface. A back cone does not: it cuts tip and root at different `w`.

- End surfaces are surfaces of revolution about the gear axis, given by a
  **meridian** in the (r, z) half-plane: plane (horizontal line), sphere (arc
  around the apex), back or toe cone (line), chamfered edge (kinked meridian).
  Rack: planes.
- The intersection with the tooth surface is a 1D root find per profile
  parameter: find `w` where `(r, z)` of `point(t, w)` lies on the meridian.
- Same machinery as a slice: `slice(surface_of_revolution)`. End faces are the
  slices at the two bounds.
- Using the result, to decide in M5: (a) OCCT trim against an exactly placed
  surface, (b) hand OCCT the computed trim curve, (c) make the outermost rows lie
  on the end surface, so no trim is needed.
- M3: the concept in the body, planes only. *Not in the code yet: a gear's ends are
  its first and last sections.* For these, (c) holds by itself: the end profile lies on
  the section's carrier surface, plane or sphere, and bounds the end face without
  trimming (`output/cad.py`). (a) to (c) are still open for any other end surface.

Later idea, not proposed: the meridian is a gear **blank**, which could also own
the tip cone and bore.

### 3.4 Placement, scale and frames  [decided]

**`Placement`**: rotation + translation, a frozen dataclass of float fields
`x, y, z, roll, pitch, yaw` (in that positional order), so the `WidthLaw` can vary
them by path (`"placement.yaw"`). The rotation
matrix is a derived property. Kernel-neutral (not build123d `Location`), built on
the `curves` transforms (`crv.AffineTransform`, in `engine/domain.py`).

Rotation order [decided 2026-12-21]: yaw first, around the gear's own axis, then
pitch and roll tilt that axis: `R = Rx(roll) @ Ry(pitch) @ Rz(yaw)` (the extrinsic
convention of `functions.rotation_matrix_from_euler`, same as `ArcCurve`). So yaw is
the gear's rotation angle at any tilt, and pitch/roll only set where the axis
points. Caveat: gimbal lock is at pitch = ±90°, a gear with its axis along world X.
There yaw and roll mix, and angles read back from a matrix (`invert()`, `*`) put
the rotation into yaw with roll 0. Meshing should compose a spin
(`placement * Placement(yaw=phase)`) rather than rely on read-back angles.

Scale and placement are stored separately; on output they combine into one
similarity: first scale, then rotate, then move. Similarity, not general affine, so
arcs stay arcs. Scaling is always about the origin of the frame it applies in: the
gear center for a section, never the pitch point or the apex.

The same `Placement` type is used at two levels:

- **on `GearSection`**: the section's position in the gear frame. Varied along `w` by
  the `WidthLaw`, restricted to `yaw` and `z` (with the section `scale`);
- **on `Gear`**: the whole gear in the world. All six fields free; the gear is moved
  by assigning a new `Placement`.

Frames:

1. **Unit frame / center frame** (2.4): one section at local module 1.
2. **Gear frame**: the gear at unit module. Each section is placed by its own
   `scale` (about the gear center), `placement.yaw` and `placement.z`.
   A cone keeps its sections on spheres around one apex by scaling and shifting in
   z together: that is the pitch cone of the `WidthLaw` (4.3, 4.5), not a special
   transform. γ itself is not used by the transform, like the unit frame that
   doesn't follow the sphere's tangent plane.
3. **World frame**: × gear scale, then gear `Placement`.

Every step is a similarity, so a section's world position is one similarity
applied to unit geometry. A `GearSection` in a `Gear` is unit geometry + that
similarity, transformed on retrieval. Meshing works in the world frame and writes back
into `Gear` placement by inverting the section's similarity.

- **No anchor in the engine** [decided]: the gear frame is the center frame of the base section
  (GEOM_CONVENTIONS). The base section therefore has identity placement and scale 1;
  `Gear` raises an error otherwise. The frame doesn't depend on any width law: what a
  law returns at `w = 0` doesn't move it. `w = 0` is only the −Z end of the gear.
- **Anchor in the presets** [decided 2026-12-27]: `PitchSurface.anchor` is the `w` of
  the **reference section** of the gear, 0 (bottom, default) to 1 (top). The width law
  leaves that section unplaced and unscaled: it is in the XY plane of the gear frame,
  with yaw 0, so the reference tooth lines up there. It is the reference for both the
  default placement and meshing (5). `SpurGear` and `HelicalGear` expose it as
  `anchor`. `BevelGear` doesn't: it stays 0, so the module is the one at the large end.
- The **section placement is visible** (`section.placement`, `section.scale`).
  Among other things it gives the gear angle (twist) at a station.
- The surface fit stacks sections in the gear frame, so its tolerance is relative to
  the module of the base section, i.e. the nominal module.

---

## 4. WidthLaw

### 4.1 Requirement  [decided]

Any parameter of the 2D section can be a function of `w`, for any tooth side
generator (involute, cycloid, rack, later cutter-defined). Integer and boolean
parameters may be excluded. Generator-specific parameters stay addressable (e.g.
lead crowning as the angular position of an involute flank).

Approach: general first, then restrict the cases that cause errors.

### 4.2 Mechanism  [proposed]

`WidthLaw` is a protocol: `section_at(section, w) -> GearSection`. It receives the
base section from `Gear` (3.2) and returns a section of plain values. This is the
only place where something callable is evaluated along the width.

**Core implementation: path overlay.** Section parameters are plain values.
Variations are recorded next to them, keyed by path (field names in 2.1):

```python
law = OverlayLaw(
    vary={
        "placement.z": Offset_WF(lambda w: w * b / m),    # straight extrusion
        "placement.yaw": Offset_WF(lambda w: w * twist),  # helix
        "mods.primary_root.radius": Gain_WF(lambda w: 1 - 0.2 * w),
        "domain.gamma": Override_WF(lambda w: 0.1 + 0.2 * w),
    },
)
law.section_at(base_section, w=0.4)   # plain values, variations applied
```

- Evaluating at `w` is a nested `dataclasses.replace` along each path. Generic code,
  no generator-specific support.
- Callables live in one place, the `vary` mapping, and are all `WidthFunc`. Nothing
  downstream sees a callable. Replaces `ZFunctionMixin`.
- Contract for a tooth side generator and for profile mods: their parameters are
  frozen dataclasses of values.
- Tooth side parameters: `primary_side.` in the path, for both sides of a symmetric
  tooth. Asymmetric teeth also have `secondary_side.`.
- Paths are validated in two steps. When the law is built, paths that may never
  vary are rejected: `domain.bend.*`, `domain.range.*` and `domain.closure.*`
  (fixed for the gear), and placement fields other than `yaw` and `z`. When the
  `Gear` is built, `WidthLaw.validate(section)` checks the rest against the base
  section: each step is a dataclass field (`ValueError` otherwise, e.g. an empty mod
  slot), and the leaf is annotated `float` (`NotImplementedError` otherwise). The
  second step needs the section, since generator and mod fields depend on the actual
  objects.
- Placement and scale don't change the section's unit geometry, so the profile
  computation can ignore them. A spur gear computes one profile.

**Paramaps.** One user-level parameter often maps to several section-level values:
a profile shift moves `h_a`, `h_d` and the tooth thickness; β sets the twist and,
in a normal system, the module. These translations are **paramaps** (4.5): plain
functions that return a small overlay, composed with `+`. They replace the earlier
"translating laws", "bundles" and "specific laws" of this section. A paramap that
has to see the whole section (progressive profile shift) can still be a `WidthLaw`
of its own; the core never sees user-level parameters either way.

**WidthFunc** [decided]: `(w, base) -> value`. It receives the base value of its
parameter and decides what to do with it: offset, gain, something nonlinear, or
ignore it.

- `Offset_WF(f)`, `Gain_WF(f)` and `Override_WF(f)` turn a plain function of `w` into
  a `WidthFunc`. Nonlinear cases implement `(w, base)` directly.
- No predefined function shapes (linear, parabola, ...) for now. The complexity is in
  coordinating several variations, which is the job of paramaps (4.5). If shapes
  are needed later, they belong in the math library.
- `Gain_WF` has no effect on a base value of 0 (`placement.z`, `placement.yaw`). Use
  `Offset_WF` there.
- A `WidthFunc` sees only its own parameter, never the section. Variations that
  couple several parameters belong to a paramap, which writes all of them (4.5).
- The base is the value in the section the law receives. When entries are stacked
  on one path (`+`, 4.5), that is the result of the entry below, so an `Offset_WF`
  adds to a preset's variation. Order matters once offsets and gains are mixed.
- Reporting breakpoints (herringbone apex), value equality and hashing are left for
  later. Lambdas provide none of these.

Rejected: a parallel "recipe" class per spec with `float | WidthFunc` fields.
Types correctly, but doubles every parameter dataclass in every family.

### 4.3 Section placement along the width  [proposed]

Placement is part of the section and goes through the same mechanism: `placement.z`
(axial position, `b / m` lives here), `placement.yaw` (twist), `scale`.
Common traces (helix, herringbone, spiral) come as paramaps (4.5).

**Cone stacking.** Sections of a cone stay on spheres around one apex. With the
scale about the gear center (3.4) and the apex at height `z_A` on the axis, a
section scaled by `s(w)` is shifted by `z(w) = z_A (1 − s(w))`, which keeps the
apex fixed. `s(w) = R(w) / R_base`, with `R_base` of the base section. So a cone is
two coupled entries (`scale`, `placement.z`), not a special transform: the conic
`PitchSurface` writes them (4.5). With varying γ (worms) there is no common apex,
and a different pitch surface (globoid) decides the stacking.

The mechanism stays small: overlay with stacked entries + paramaps.

### 4.4 Safety net  [proposed]

General mechanisms push errors deep (broadcast errors, invalid OCCT solids).
Per-station check in gear terms: same roles in the same order as the neighbouring
stations, limits ordered, flank spans dedendum to addendum. Restricting a failing
case means adding a check, not special handling.

### 4.5 Paramaps  [decided 2026-12-25: name, form, `+`, location; the rest proposed]

A **paramap** (parameter map) translates user-level parameters into width-law
entries. It is an adapter, written for the convenience of presets and developers:
it doesn't have to be a user-facing layer, nor follow one standard. Scope is every
family (involute, cycloid, cycloid drive, ...), not only involutes and ISO.

**Form** [decided]. A paramap is a plain function that returns a small
`OverlayLaw`. Paramaps are composed with `+`:

```python
pitch = PitchSurface.cone(kappa=2 / z, gamma=gamma, unit_width=b / m)
law = (
    pitch.law()
    + helix(pitch, beta)
    + profile_shift(x, alpha, undercut=True)
)
```

The first exploration (`paramaps.py`, 2026-12-25) returns plain dicts, composed
with `|` (`PitchSurface.vary()`, for now); to be moved to this form.

**Composition with `+`** [decided, implemented 2026-12-25 in `engine/gear.py`].
Each path of an `OverlayLaw` holds a stack of `WidthFunc`s, applied in order:
`f2(w, f1(w, base))`. `+` joins the stacks of shared paths, the left operand's
functions first, and never overwrites, since several paramaps writing one path is
the normal case. `+` because most entries are offsets and their combination is a
sum. Offsets commute, so order doesn't matter until gains or overrides are mixed
in. An `Override_WF` discards everything below it on its path: use it only where
the base value has no meaning, and say so in the docstring.

- A path takes a single `WidthFunc` or a tuple of them; `vary` holds tuples after
  construction.
- `+` returns a new law and changes neither operand. Both operands are
  `OverlayLaw`s: paramaps return overlays, not dicts.
- `add_widthfunc(path, func)` appends to a stack in place.
- The forbidden-path check runs on every result.

Paths with several writers, as expected so far:

- `primary_side.half_thickness`: profile shift (x tan α), backlash and thinning,
  crowning(w), progressive shift x(w).
- `domain.h_limits.h_a`, `.h_d`: depth coefficients, shift, tip shortening, cone
  taper(w); scaled by the normal system, sign-flipped for a ring.
- `placement.yaw`: helix, herringbone fold, spiral bevel trace.
- `scale`, `placement.z`: the pitch surface (cylinder or cone), anchor included.
- generator pressure angle: normal α, β (transverse), asymmetry per side.
- coupled values that have to follow another, e.g. `cutter_tip_h` of the undercut
  side follows `h_d`: the paramap writes both.

**Scope** [decided 2026-12-27]. Paramaps are a tool, not a convention for every
parameter. A constant offset is a lot of interface for something simple, and once
gains are in the sum, the order starts to matter. Tooth thinning is in the base
section for that reason. Profile shift stays a paramap for now, to be revisited.

**Structure vs values** [proposed; see Scope for constant values]. Paramaps write values along `w`, constant ones
included. What can't vary is set up once in the base section by the preset, with
helper functions: `Bend`, `ToothRange`, `Closure`, the generator type, which mod
slots are filled, integers and booleans. A helper may set up both: corners fill a
mod slot (structure) whose size a paramap can vary.

The base section is then a **reference** that is convenient per family (e.g.
unshifted, without backlash). It need not be valid or meaningful geometry by itself;
analyses and output read `section_at(w)`.

**PitchSurface** [decided 2026-12-25, first implementation in `paramaps.py`]. The
backbone paramap and the shared context of the others: the pitch cylinder or pitch
cone between the gear's ends.

```python
@dataclass(frozen=True)
class PitchSurface:
    kappa: float          # base pitch curvature
    unit_width: float     # b / m, along the pitch surface
    gamma: float = 0.0
    anchor: float = 0.0   # w of the reference section (3.4)

    # classmethods
    cylinder(kappa, unit_width, anchor), cone(kappa, gamma, unit_width, anchor)
    apex_height, cone_distance          # inf for a cylinder
    v_at_w(w), w_at_v(v)                # v = (w - anchor) * unit_width
    scale_at_w(w)                       # 1 - v sin(gamma) kappa   (1 on a cylinder)
    z_at_w(w)                           # v cos(gamma)
    radius_at_w(w)                      # pitch radius in the gear frame, signed
    vary()                              # placement.z, and scale on a cone
```

- Conic: `s(w) = 1 − v(w) sin γ κ`, `z(w) = v(w) cos γ`, which keeps the apex fixed
  (4.3). A face width that reaches past the apex raises `ValueError`.
- `v` along the width is the signed distance off the base section's carrier surface,
  in the gear frame (base section's unit module): `v_at_w(w) = (w − anchor) · b / m`.
  Distances from the end faces (end chamfers) don't use `v`. Sections on
  parallel planes or concentric spheres are the same `v` apart at every `h`.
- The pitch surface records design intent. Engine code (meshing, end surfaces,
  output) reads the actual sections, since a user overlay can change them. If the
  engine needs `v`, `Gear` gets a query computed from the sections, tested against
  `PitchSurface.v_at_w` for gears built with one.
- Not on `Gear`: `Gear` stays section + width law + scale + placement. A pitch
  surface field on `Gear` would change that structure; not planned.
- Later shapes: globoid (worms, varying γ), hyperboloid (hypoids, surface path).

**Conic correctors.** Both come from sections being scaled by `s(w)` in the gear
frame.

1. Gear-frame length → section units: `÷ s(w)`. Constant tooth height on a bevel:
   `h_section = h / s(w)`. Standard tapered depth needs nothing, the scaling gives
   it. Crowning given as a length goes through the same division.
2. Arc along the pitch circle → yaw: `÷ r(w)`. A tooth trace given as `p(v)`, arc
   length on the pitch surface, gives `yaw(w) = p(v(w)) / r(w)`. Helix: `p = v tan β`,
   `r` constant. Cone, in the crown-gear plane (cone distance `R`, developed angle
   `θ`): `p = R θ`, `r = R sin γ`, so `yaw = θ / sin γ`. Spiral bevel families differ
   only in the trace curve: circular arc (Gleason), epicycloid (cyclo-palloid),
   involute (palloid), logarithmic spiral (constant spiral angle), straight offset
   line (skew bevel).

**Building blocks to expect** [proposed]. Paramaps combine about ten functions:

1. to unit module: literal length ÷ m;
2. ring sign: flip depths, backlash, helix hand for κ < 0;
3. normal → transverse: m, α, x, depth coefficients projected by β (optional per
   family: a helical cycloid may twist the transverse profile);
4. thickness offset: an amount on the pitch line → Δ`half_thickness`, by family;
5. depth offset: Δ`h_a`, Δ`h_d`;
6. follower: a coupled value kept in step (`cutter_tip_h` with `h_d`);
7. trace: yaw from `p(v)`: linear (helix), folded (herringbone, double helix with
   a gap), spiral bevel curves;
8. pitch surface: cylinder or cone, optionally with constant tooth height;
9. lead shape: thickness offset along `w`: parabola (crowning), linear ends (end
   relief);
10. placement helpers: center and angle into `Gear.placement`. The anchor is part of
    the pitch surface (8), and traces (7) start from yaw 0 there.

Multiplicative steps (normal system, ring sign) are plain conversions inside a
paramap, before anything becomes an entry, not stacked gains.

**Pair paramaps** [replaced 2026-12-27: the parameters are on the pair, which generates
both gears, REWORK_PLAN 2.5]. Some parameters depend on the mate: cycloid rolling
circles, everything of a cycloid drive (the eccentricity is the center distance),
splitting a center distance into `x1`, `x2`. They write into two gears and belong
to the pair (REWORK_PLAN 2.5), replacing `adapt_cycloid_radii`.

**Location** [decided]. `src/py_gearworks/paramaps.py`, one module, a library in the
sense of CODING_CONVENTIONS 2.4; split only when it grows. The mechanism (stacks,
`+`) is in `engine/gear.py`. The cone relations are one-liners and stay on
`PitchSurface`; they move to the math module if they grow (CODING_CONVENTIONS 2.1).

Rejected names: translator (too generic), aspect, characteristic, definition,
mapping (taken by `typing.Mapping`), spec, recipe, feature, facet, adapter (taken by
the CAD output). For the pitch surface: `Sweep` (the whole gear is the sweep;
build123d / OCCT operation; fit parameter sweeps), `Spine`, `Rail` (CAD sweep terms),
`Stacking` (clashes with stacked entries), `FaceWidth` (the scalar b), `Blank`
(reserved, 3.3), `ReferenceSurface` ("reference" is the base section). Rejected: `|` for composition, it reads as "overwrite".

---

## 5. Meshing on sections  [proposed]

Today 3D gears are represented by their parameters at `z = 0` for meshing and
positioning. Gears of different width, or a mesh at a chosen position ("`w = 0.5` of
gear 1 meshes with `w = 0` of gear 2"), are hard to express.

With `GearSection`s:

- A pair is positioned by meshing two `GearSection`s, one from each gear, at
  chosen `w` values. The 3D placement of the second gear follows from its section
  transform.
- Each section knows its twist from its transform (3.4), so the mesh angle accounts
  for helix or spiral without extra logic.
- Signed `κ` makes external, internal and rack pairs one case (2.2).
- Natural validity check: after placement, the two sections must lie on a common
  carrier surface (same plane for parallel axes, same sphere for bevels).
- The section to mesh is the reference section of each gear, at its `anchor` (3.4)
  [decided 2026-12-27]. There is no separate pair setting for it.
- Crowning and end chamfers thin the teeth at the ends, so with an anchor there (the
  default) the actual reference section is thinner than the middle of the gear. The pair
  takes the thickness from the base section plus the nominal profile shift instead
  [proposed 2026-12-27, REWORK_PLAN 2.5].

---

## 6. Open questions

- Carrier surface for crown gears: sphere at γ = 90°, or a cylinder? The engine uses
  the sphere: `InvoluteToothSide` and `OctoidToothSide` build crown gears at γ = π/2.
- Varying γ (worms): which pitch surface stacks sections of different cones (2.6, 4.3).
- Paramaps (4.5): function names and signatures; whether every paramap takes the
  `PitchSurface`; reporting breakpoints (herringbone apex) and constant entries for
  station selection and profile reuse, likely on `OverlayLaw`; `+` with paramaps
  that are full `WidthLaw`s (`OverlayLaw.__add__` takes only overlays); how a preset exposes stacking to the user.
- Helix on a cone: a constant twist rate is not a constant spiral angle, the spiral
  bevel trace needs `p(v) / r(w)` (4.5).
- Trim robustness: sampling density for bracketing crossings (16 samples now);
  tangential meetings, symmetric and asymmetric (2.7).
- Caching: later, hashable sections only (3.2). The sections are frozen now.
- Wider use of shapely in source code: see IDEAS.md. Until then, trim is a custom
  monotone algorithm.
- Slice and end-face intersection: free functions in `engine/`, called by `Gear`?

## 7. To sync elsewhere

- ~~REWORK_PLAN 2.2 item 4 (Pattern) and 2.3 (`GearSpec`)~~: synced 2026-12-23, the
  plan's section 2 now uses the engine terms and points here.
- GEOM_CONVENTIONS already has the frames and the +p tooth counting. Possibly
  missing: signed `HLimits` (engine) vs. positive depths (nominal, presets), 2.5.
