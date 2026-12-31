# Engine design

What a gear is, in construction terms, and how the pieces relate. Describes the engine as
it is; what is planned or open is marked **[open]**. Frames and coordinates are defined in
[GEOM_CONVENTIONS.md](GEOM_CONVENTIONS.md).

In one line: `Gear = GearSection swept along a WidthLaw`, plus scale and placement.

---

## 1. Terminology

### 1.1 Parameters

| Symbol | Name | Meaning |
|---|---|---|
| `w` | width parameter | Position along the face width, `w ∈ [0, 1]`. Input of the `WidthLaw`. |
| `b` | face width | Literal distance, not a module coefficient. |
| `s` | profile parameter | Curve parameter of a section's segments, as in `curves/`. |
| `κ` | curvature | Signed pitch curvature at unit module, `κ = 2 / z_equiv` (2.2). |
| `γ` | gamma | Half-cone angle, per section (2.6). |
| `h` | height coordinate | From dedendum to addendum (2.5). |
| `p` | pitch coordinate | Arc length along the pitch circle: one tooth is `π` (2.5). |
| phase | phase | Pitch position in tooth units, `p / π`: one tooth is 1. |
| `v` | normal coordinate | Distance off the carrier surface, a length (2.5). Within a section: off its own carrier. Along the width: off the base section's carrier, in the gear frame (4.5). |

### 1.2 Objects and concepts

| Term | Meaning |
|---|---|
| `Bend` | Signed curvature of the gear: gear, rack or inside ring (2.2). |
| `ToothRange` | Which teeth exist, as a continuous range in phase (2.3). |
| `Closure` | Toothless parts before and after the `ToothRange` (2.8). |
| `HLimits` | `h_a`, `h_d`, `h_o`: signed h-coordinates, `h_o < h_d < h_a` (2.5). |
| `GearDomain` | All of the above + γ: answers geometric questions in the unit frame, independent of the flank shape (2.5). "Domain" for short. |
| carrier surface | The surface a `GearSection` lies on: plane, or sphere (cone of angle γ). |
| tooth side | One flank as a generator produces it: labelled, monotone in `h` (2.7). Primary and secondary. |
| `GearProfile` | One trimmed tooth: 8 named slots (2.7). |
| `GearSection` | A valid 2D gear on a carrier surface (2). |
| `WidthLaw`, `WidthFunc` | How the section, or one parameter of it, changes along the width (4). |
| paramap | Translates user-level parameters into width-law entries (4.5). Library, not engine. |
| `PitchSurface` | The backbone paramap: pitch cylinder or cone between the gear's ends (4.5). |
| `Gear` | A `GearSection` swept by a `WidthLaw`, with scale and placement (3). |
| `Placement` | Rotation + translation, on `Gear` (world) and on `GearSection` (gear frame) (3.4). |
| scale | Gear-level size factor. Called module in presets and nominal parameters. |
| station | A `w` value where the geometry changes sharply (herringbone apex). Not the slices of the surface fit. |
| slice | Intersection of a gear with an arbitrary surface. A planar cut of a bevel is a slice, not a section. |
| end surface | One of the two surfaces bounding the tooth region of a `Gear` (3.3). |
| nominal parameters | User-facing gear definition (tooth count, module, ...). Presets only. |

Drive and coast side depend on the direction of rotation, so they belong to pairs, not here.

---

## 2. GearSection

### 2.1 What it is

A `GearSection` is a valid gear in its own right, constrained to a surface. A plane one is a
complete 2D gear (laser cutting, 2D export). A `Gear` is built from `GearSection`s, and
meshing uses them (5). It holds (field names as used in `WidthLaw` paths, 4.2):

- `domain`: `bend`, `range` and `closure` are equal for all sections of a gear, `h_limits`
  and `gamma` may vary.
- `placement` and `scale`: the section's position in the gear frame (3.4).
- `primary_side`, `secondary_side`: a tooth side generator for each side, with its own
  natural parameters. `None` for the secondary means the primary mirrored.
- `mods` (`ProfileMods`): fillets, chamfers, tip reduction, one per profile slot (2.7).

Its job is to return point coordinates of the gear boundary on its surface.

### 2.2 Bend: gear, rack and inside ring in one number

`Bend` holds the signed pitch curvature `κ` at unit module.

- `κ > 0`: external gear. `κ = 0`: rack. `κ < 0`: inside ring.
- `z_equiv = 2 / κ`: like a tooth count, but may be non-integer (13.5) and negative.
- Pitch radius `r = 1 / κ`, gear center at `(-r, 0, 0)` in the unit frame: to the left (-X)
  for an external gear, to the right (+X) for an inside ring.
- `motion(n)`: moves `n` tooth units in the unit frame: rotation by `n π κ` about the gear
  axis, translation by `n π` along Y for a rack. `motion_center(n)`: the same in the center
  frame. `transform_to_center()` shifts the origin to the gear center.

The gear axis is parallel to Z in the unit frame for every gear kind, bevels included.
That's why `Bend` can own the motions without knowing γ.

**Formulas in κ, not r.** Written with κ, the plane maps have no branch for racks and are
numerically stable near `κ = 0`:

```
h = (2x + κ(x² + y²)) / (sqrt((1 + κx)² + (κy)²) + 1)    → x  as κ → 0
p = atan2(κy, 1 + κx) / κ                                 → y  as κ → 0
```

The same holds for pair math with signed values: ratio `ω₂/ω₁ = -z₁/z₂` has the right sign
for external and internal pairs, center distance is `|r₁ + r₂|`.

**Material side.** The tooth points to +X in the unit frame for gears, racks and inside
rings alike, so material is always on the −h side of the dedendum. There is no `inside`
flag. The undercut and octoid sides build an inside ring from its complement external gear
(`GearDomain.inside_out()`): the same shape, as a cutout.

**Rotation sign.** Tooth index grows towards +p, i.e. +Y in the unit frame. For an external
gear that is positive rotation, for an inside ring a negative angle.

**Complete gear**: `before + ToothRange.span + after == |z_equiv|` (within `DELTA`), with the
`Closure` lengths. More than `|z_equiv|` overlaps and raises when the `GearDomain` is built.
`z_equiv` doesn't have to be an integer: 13 teeth and half a tooth of closure complete a
`z_equiv = 13.5` gear.

### 2.3 ToothRange

Which teeth exist, as a lower limit + span in phase.

- Default `[-0.5, 0.5]`: one tooth with half a root land on each side.
- The limits are whole or half phases: the range starts and ends at the middle of a tooth
  (integer) or of a gap (half-integer). Anything else raises `NotImplementedError`. *Why:*
  around an undercut the profile has more than one point at the same phase, so a cut there
  isn't unique.
- "Middle" goes by role: the middle of the addendum or dedendum arc, or the sharp tip or
  root. An asymmetric sharp tip can be slightly off the phase.
- Where the range ends decides the level of the closure (2.8).

Arcs at the ends of the range are built as one curve together with the closure, so there
are no extra seams.

### 2.4 Frames

All construction happens at unit module. The frames are defined in GEOM_CONVENTIONS.

- Tooth side generators, trimming, patterning and closure work in the **unit frame**. A
  generator must produce a valid flank near `(0, 0, 0)`, not at some radius along +X.
- On a bevel the carrier sphere is tangent to Y at the origin, but **not** to X: the `h`
  direction and X make the angle γ.
- Scaling is applied about the gear center (origin of the **center frame**), never about
  the pitch point. Cones keep their apex with a z shift (4.3).

p = 0 is the middle of the reference tooth by convention. For asymmetric teeth it is the
generator's job to place the tooth sensibly around p = 0; trimming does no re-centering.

### 2.5 Domain

`GearDomain` answers questions about the gear's geometry at unit module that don't depend
on the flank shape.

`HLimits` are signed h-coordinates (a standard tooth has `h_d < 0`). Nominal parameters keep
positive depths as users expect them; presets flip the sign. The `GearDomain` checks on
construction that every limit stays on the near side of the gear axis, where the h-map is
valid (`axis_distance(h) > 0`). For an external gear that bounds `h_o`, for an inside ring
`h_a`.

hpv coordinates on the carrier surface:

| Gear kind | Surface | `h` | `p` |
|---|---|---|---|
| spur, external, inside ring | plane | signed radius offset (2.2) | `r` · angle |
| rack | plane | x | y |
| bevel | sphere | along the great circle through the axis | `r` · azimuth |

In these coordinates every gear looks like a rack: the limits are lines of constant `h`, and
the tooth repeat is `p → p + π`. `v` lets a check report "not on the surface".

**Bookkeeping, not metric.** hpv coordinates locate things: limits, tooth positions,
material side, pattern, phase. Metric operations are done on the carrier surface itself:
flank definition, fillets (a fillet circle is not a circle in `(h, p)`), offsets, normals,
distances. On a sphere that means great and small circles.

The methods come in `_unit` and `_center` variants for the frame. `s_at_h()` extrapolates a
side past its ends to reach a height. `h_curve_unit(p0, p1)` always runs towards +p, the
long way around if needed.

### 2.6 γ per section

γ may vary along `w`, e.g. to approximate worms or globoid worms. `Bend` stays fixed for
the whole gear: changing γ only changes the cone (sphere radius `r / sin γ`), not the tooth
step. **[open]** Which pitch surface stacks sections of different cones (4.3).

### 2.7 Tooth sides, trim, profile modifications

Pipeline of a section:

1. generate the two sides,
2. trim them into a `GearProfile`,
3. profile mods: tip reduction, then fillets and chamfers,
4. pattern over the `ToothRange`,
5. closure (2.8).

Nothing assumes a mirror plane, so asymmetric teeth need no special case.

#### Generators

A generator has **natural parameters, and only the necessary ones**: pressure angle for an
involute, roller diameter for a sprocket, cutter geometry for a generated flank.

- Call: `gen_tooth_curve(domain=None)`. The section passes its domain as an argument,
  because it changes along `w`. Quantities the domain holds are never copied into the
  generator, so a `WidthLaw` that varies γ can't leave a stale copy behind.
- Generators that need the domain derive from `DomainToothSideGen` and implement
  `gen_on_domain(domain)`. They aim to handle every kind (external, rack, inside ring; plane
  and sphere). A kind not covered raises `NotImplementedError`, and the docstring says which.
- Output: a primary-oriented side in the unit frame (below the X axis, dedendum towards
  addendum, near the origin), with role labels. The secondary side is the same contract,
  mirrored about X and reversed.
- **Side conventions** (not enforced; trim doesn't check them yet **[open]**):
  - A side should be monotone in `h` along `s`, where possible. A generator that knows
    enough to build an undercut removes its own non-monotone parts: the swallowtail where
    the trochoid crosses the involute, and the branch of the trochoid that comes back up.
  - A side reaches at least as far as trim needs it: down to `h_d` or to where it meets its
    neighbour, up to `h_a` or to where it meets the other side.
  - Gear types with smooth joints between sides (Roots blowers) set `h_a` and `h_d` clearly
    beyond where the sides meet, so a limit never sits near a tangential meeting point.

#### Trim

`trim_sides()` in `engine/profile.py`. No polygon library: it uses the monotonicity of the
sides and only finds parameter values to cut at. The material rule, in two directions:

- **Material is connected to the root.** The tooth ends at the **lowest** crossing of primary
  and secondary above `h_d`, or at `h_a`, whichever comes first.
- **Void is connected to the outside.** The gap ends at the **highest** crossing of the
  secondary side and the next tooth's primary side below `h_a`, or at `h_d`, whichever comes
  first.

Each side is a single-valued `p(h)`, so a crossing is a 1D root find of
`p_secondary(h) − p_primary(h)`: bracket with 16 samples over `[h_d, h_a]`, then a scalar
solver. Sides that don't reach a limit are extended by their own curve's extrapolation.

| Case | Result |
|---|---|
| Standard tooth | Both limits reached: addendum arc and dedendum arc. |
| Pointed tooth | Sides cross below `h_a`: sharp tip, no addendum arc. |
| Fillets meet / sharp root | Gap closes above `h_d`: sharp root, no dedendum arc. |
| Roots-style cycloid | Both of the above: no arcs at all, only sides. |
| Extreme undercut, sides cross several times | The lowest crossing wins: a small nub. |
| Trochoid returning above `h_d` | Removed by the generator. |

**[open]** Tangential meetings (full-round hob roots, sprocket roller seats): the sides
touch at an `h` extremum, where the root find is badly conditioned. `CycloidToothSide`
avoids it: past the end of the cycloid it continues with a 45 deg line, so the sides cross
there. For other symmetric teeth: solve for where the side reaches the symmetry line
(`p = 0` at the tip, `p = π/2` at the root), which is well conditioned. Asymmetric: general
solver, and a side that ends on its neighbour within `DELTA` counts as meeting it.

Not planned: a side that is not monotone in `h` (a mushroom-shaped tooth). It needs a
general region algorithm.

`GearSection.heights()` reports the reached tip and root heights and the `h` range per slot
and label, after the mods: e.g. the realized involute range that contact ratio needs. They
are computed from the profile and not stored in it, because mods replace curves.

#### Profile slots

In chain order: `primary`, `primary_tip`, `addendum`, `secondary_tip`, `secondary`,
`secondary_root`, `dedendum`, `primary_root`. The last two run to the next tooth.

The profile always has the same 8 slots. An unmodified corner or a vanished land is an
inactive curve. Roles come from the slot, not from labels. Corners are named by the curves
that meet there; other corners (undercut meets flank, ...) are not touched.

#### Profile modifications

Mechanism in `engine/profile.py`, the mods in `engine/profile_mods.py`. Each mod is a frozen
dataclass of float parameters, held by `ProfileMods` in the slot of the segment it mainly
affects:

```python
ProfileMods(
    addendum=TipReduction(0.1),
    primary_tip=Chamfer(0.05, target=PRIMARY_TIP),
    secondary_tip=Chamfer(0.05, target=SECONDARY_TIP),
    secondary_root=Fillet(0.3, target=SECONDARY_ROOT),
    primary_root=Fillet(0.3, target=PRIMARY_ROOT),
)
```

- One mod per slot, so a corner can't get both a fillet and a chamfer. The slots also give
  the `WidthLaw` its paths: `"mods.primary_root.radius"`.
- Protocol: `apply(profile, ctx) -> GearProfile`. `ctx` holds the domain and the untrimmed
  sides, for mods that re-trim.
- Symmetric teeth need the same mod in both corners: `ProfileMods.symmetric(tip=..., root=...)`.
- **Tip reduction**: the tip is at `min(h_a, h_cross − tip_reduction)`. Only acts on pointed
  or nearly pointed teeth.
- **Fillet**: tangent arc, `radius` at unit module. On a sphere it is the 3D radius of the
  small circle.
- **Chamfer**: one `length`, measured along both curves from the corner. Straight on a plane,
  great circle on a sphere.

**Half rule**: each corner owns the half of each neighbouring curve that touches it. The
midpoints are fixed once, after trim and tip reduction. A fillet or chamfer whose contact
passes the midpoint raises `NotImplementedError`. So corner mods can't overlap, their order
doesn't matter, and the lands keep their midpoints, which `ToothRange` ends and the closure
use.

A corner mod on a sharp tip or root raises `NotImplementedError`. A fillet that isn't found
at all raises `FilletError`. Filleting an undercut has no use case, an error is fine there.
(The presets limit root fillets that don't fit.)

**[open]** Full round: a mod on a land slot that makes one arc tangent to both sides, also
for sharp corners. Possibly controlled by height rather than radius.

### 2.8 Closure

A `GearSection` is a valid 2D gear, so `boundary()` always returns closed outlines.
`Closure(before, after)` are the lengths of the toothless parts on both sides of the
`ToothRange`, in phase units. Works the same for gears, inside rings and racks.

- The closure continues at the height where the teeth end. A range ending in a gap gives
  root level (missing teeth), one ending on a tooth gives tip level (missing cuts).
- The lengths can be any number, half steps are needed only for the `ToothRange`.
- **Complete circle** (2.2): the closure joins the last tooth side to the first. If the two
  ends are at different levels, they meet in a constant-`p` step.
- **Incomplete** (sector, rack): constant-`p` lines down to `h_o`, and the `h_o` line.
- Default (`None`): fill up the circle, half before and half after. Nothing for a rack.

| Case | Teeth | Closure (z = 20) |
|---|---|---|
| Full gear | 20 | 0 + 0 |
| Full disc with 7 teeth | 7 | default, 6.5 + 6.5 |
| Sector | 7 | 2 + 2 |
| Rack with plain ends | 7 | 2 + 2 |

**Loops and direction.** `boundary()` returns a list of closed loops, the toothed one first.
A complete inside ring has a second loop, the outside circle at `h_o`. Material is on the
left of every loop, for external gears, racks and inside rings alike.

Not covered: both ends cut on a tooth, with root level between them. It would need an
explicit closure height.

---

## 3. Gear

### 3.1 Responsibility

`Gear` returns point coordinates of the gear surface, in world coordinates by default, and
answers reference geometry questions (axis, frame, radii). It does **not** do meshing,
strength or other analyses. Those take gears as input. (`mesh_to` on the presets is a short
call into `mesh/`.)

### 3.2 Contents

- the base **`GearSection`**. `Gear` is its only owner; the law receives it as an argument;
- a **`WidthLaw`**, required: the face width has no sensible default.
  `straight_extrusion(b / m)` is the plain extrusion;
- **scale** and **`Placement`**, for the whole gear, independent of the section.

**Mutability.** All value objects are frozen dataclasses. Changes go through
`dataclasses.replace`, which reruns the construction checks. `Gear` is mutable: moving a gear
means assigning a new `placement`.

**No nominal parameters in the core.** The native language of `Gear` is `Bend`,
`ToothRange`, limits, γ and generators. Any custom gear can be built from these directly.
Presets translate nominal parameters into them (REWORK_PLAN 2.3).

Face width is literal, so the `WidthLaw` stores `b / m`: changing the scale at fixed `b`
changes the unit face width. Unavoidable for bevels.

### 3.3 End surfaces

Today a gear's ends are its first and last sections: planes, or spheres on bevels. The end
profile lies on the section's carrier surface and bounds the end face without trimming.

**[open]** Any other end, e.g. a back cone, cuts tip and root at different `w`:

- End surfaces are surfaces of revolution about the gear axis, given by a **meridian** in
  the (r, z) half-plane: horizontal line, arc around the apex, back or toe cone, chamfered
  edge. Rack: planes.
- The intersection with the tooth surface is a 1D root find per profile parameter: the `w`
  where `(r, z)` of `point(t, w)` lies on the meridian. The same as a slice.
- Using the result: (a) OCCT trim against an exactly placed surface, (b) hand OCCT the
  computed trim curve, (c) make the outermost rows lie on the end surface, so no trim is
  needed.
- Later idea: the meridian is a gear **blank**, which could also own the tip cone and bore.

### 3.4 Placement, scale and frames

**`Placement`**: frozen dataclass of floats `x, y, z, roll, pitch, yaw`, so the `WidthLaw`
can vary them by path. Kernel-neutral, not a build123d `Location`.

Rotation order: yaw first, around the gear's own axis, then pitch and roll tilt that axis:
`R = Rx(roll) @ Ry(pitch) @ Rz(yaw)`. So yaw is the gear's rotation angle at any tilt.
Gimbal lock is at pitch = ±90°, a gear with its axis along world X: angles read back from a
matrix (`invert()`, `*`) put the rotation into yaw there. Meshing composes a spin
(`placement * Placement(yaw=phase)`) rather than rely on read-back angles.

Scale and placement are stored separately. On output they combine into one similarity: first
scale, then rotate, then move. Similarity, not general affine, so arcs stay arcs. Scaling is
always about the origin of the frame it applies in.

Frames:

1. **Unit frame / center frame**: one section at local module 1.
2. **Gear frame**: the gear at unit module. Each section is placed by its own `scale`,
   `placement.yaw` and `placement.z` (`placement.y` instead of yaw on helical racks).
3. **World frame**: × gear scale, then gear `Placement`.

- **No anchor in the engine.** The gear frame is the center frame of the base section, which
  therefore has identity placement and scale 1; `Gear` raises an error otherwise. `w = 0` is
  only the −Z end of the gear.
- **Anchor in the presets.** `PitchSurface.anchor` is the `w` of the **reference section**,
  0 (bottom) by default. The width law leaves that section unplaced and unscaled, so the
  reference tooth lines up there. It is the reference for the default placement and for
  meshing (5). `BevelGear` doesn't expose it: it stays 0, so the module is the one at the
  large end.
- The surface fit stacks sections in the gear frame, so its tolerance is relative to the
  module of the base section.

---

## 4. WidthLaw

### 4.1 Requirement

Any float parameter of the 2D section can be a function of `w`, for any tooth side
generator. General first, then restrict the cases that cause errors.

### 4.2 Mechanism

`WidthLaw` is a protocol: `section_at(section, w) -> GearSection`. It returns a section of
plain values. This is the only place where something callable is evaluated along the width.

**Core implementation: path overlay.** Variations are recorded by path (field names in 2.1):

```python
law = OverlayLaw({
    "placement.z": Offset_WF(lambda w: w * b / m),    # straight extrusion
    "placement.yaw": Offset_WF(lambda w: w * twist),  # helix
    "mods.primary_root.radius": Gain_WF(lambda w: 1 - 0.2 * w),
    "domain.gamma": Override_WF(lambda w: 0.1 + 0.2 * w),
})
law.section_at(base_section, w=0.4)   # plain values, variations applied
```

- Evaluating at `w` is a nested `dataclasses.replace` along each path, without
  generator-specific support.
- `primary_side.` varies both sides of a symmetric tooth. Asymmetric teeth also have
  `secondary_side.`.
- Paths are validated in two steps. When the law is built: `domain.bend`, `domain.range`,
  `domain.closure` and placement fields other than `yaw`, `z` and `y` are rejected. When the
  `Gear` is built: each path has to lead to a `float` field of the actual base section.
- `stations` of the law are the `w` values with a sharp change, e.g. a herringbone apex.
- A `WidthLaw` of its own is only needed for something that has to see the whole section.

**WidthFunc**: `(w, base) -> value`. It receives the base value of its parameter.
`Offset_WF(f)`, `Gain_WF(f)` and `Override_WF(f)` turn a plain function of `w` into one.

- `Gain_WF` has no effect on a base value of 0 (`placement.z`, `placement.yaw`).
- It sees only its own parameter. Variations that couple several parameters belong to a
  paramap.

**Composition with `+`.** Each path holds a stack of `WidthFunc`s, applied in order:
`f2(w, f1(w, base))`. `+` joins the stacks of shared paths, the left operand's first, and
never overwrites, since several paramaps writing one path is the normal case. Offsets
commute, so order doesn't matter until gains or overrides are mixed in. An `Override_WF`
discards everything below it: use it only where the base value has no meaning.

### 4.3 Cones

Sections of a cone stay on spheres around one apex. With the scale about the gear center and
the apex at height `z_A` on the axis, a section scaled by `s(w)` is shifted by
`z(w) = z_A (1 − s(w))`. So a cone is two coupled entries (`scale`, `placement.z`), not a
special transform: the conic `PitchSurface` writes them.

**[open]** With varying γ (worms) there is no common apex, and a different pitch surface
(globoid) decides the stacking.

### 4.4 Safety net

General mechanisms push errors deep (broadcast errors, invalid OCCT solids). The output
checks per station that the same slots are active with the same segments, and raises
`NotImplementedError` in gear terms. Restricting a failing case means adding a check, not
special handling.

### 4.5 Paramaps

A **paramap** (parameter map) translates user-level parameters into width-law entries: a
plain function that returns a small `OverlayLaw`. In `paramaps.py`, a library.

```python
PS = PitchSurface.cone(kappa=2 / z, gamma=gamma, unit_width=b / m)
law = OverlayLaw(PS.vary()) + spiral_bevel_paramap(beta, PS) + profile_shift_paramap(...)
```

**Scope.** Paramaps are a tool, not a convention for every parameter. Constant values go
directly into the base section where that is simpler (e.g. tooth thinning). Profile shift
stays a paramap for now, to be revisited. What can't vary is set up in the base section by
the preset: `Bend`, `ToothRange`, `Closure`, the generator type, which mod slots are filled.

The base section is a **reference** that is convenient per family (e.g. unshifted, without
backlash). Analyses and output read `section_at(w)`.

Coupled values have to be written together: `cutter_tip_h` of the undercut side follows
`h_d`. Multiplicative steps (normal system, ring sign) are plain conversions inside a
paramap or preset, not stacked gains.

**PitchSurface** is the shared context of the other paramaps: `kappa`, `unit_width`, `gamma`,
`anchor`, and `v_at_w`, `scale_at_w`, `z_at_w`, `radius_at_w`.

- `v(w) = (w − anchor) · b / m`, conic: `s(w) = 1 − v(w) sin γ κ`, `z(w) = v(w) cos γ`. A face
  width that reaches past the apex raises `ValueError`.
- It records design intent. Engine code (meshing, output) reads the actual sections, since
  a user overlay can change them. So it isn't a field of `Gear`.
- Later shapes: globoid (worms, varying γ), hyperboloid (hypoids, surface path).

**Conic correctors.** Both come from sections being scaled by `s(w)` in the gear frame.

1. Gear-frame length → section units: `÷ s(w)`. Constant tooth height: `h_section = h / s(w)`.
   Standard tapered depth needs nothing. Crowning given as a length goes through the same
   division.
2. Arc along the pitch circle → yaw: `÷ r(w)`. A tooth trace `p(v)` gives
   `yaw(w) = p(v(w)) / r(w)`. Helix: `p = v tan β`, `r` constant. Cone, in the crown-gear plane
   (cone distance `R`, developed angle `θ`): `yaw = θ / sin γ`. A constant twist rate on a
   cone is not a constant spiral angle. Spiral bevel families differ only in the trace curve:
   circular arc (Gleason), epicycloid (cyclo-palloid), involute (palloid), logarithmic spiral
   (constant spiral angle), straight offset line (skew bevel).

Names not to reuse: `Sweep` (the whole gear, and a CAD operation), `Spine` / `Rail` (CAD
sweep terms), `Blank` (reserved, 3.3), "reference surface" ("reference" is the base section).

---

## 5. Meshing on sections

A pair is positioned by meshing two `GearSection`s, the reference section of each gear at
its anchor (3.4). The 3D placement of the second gear follows from its section transform,
which includes the twist. The two sections must lie on a common carrier surface: the same
plane for parallel axes, the same sphere for bevels. Signed `κ` makes external, internal and
rack pairs one case.

Implemented in `mesh/`, see `docs/source/development/pairs.rst`.

---

## 6. Open questions

Besides the ones marked above:

- Carrier surface for crown gears: sphere at γ = 90° (used now), or a cylinder?
- `+` with paramaps that are full `WidthLaw`s (it takes only overlays); how a preset exposes
  stacking to the user.
- Trim robustness: sampling density for bracketing crossings.
- Caching: hashable sections only (REWORK_PLAN 2.4).
- Slice and end-face intersection: free functions in `engine/`, called by `Gear`?
