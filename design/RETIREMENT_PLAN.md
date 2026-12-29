# Retiring the old engine

Plan for deleting `wrapper.py` and the engine below it, and making `presets/`, `pairs/`
and `engine/` the package. Details step 2 to 6 of REWORK_PLAN M3.5. Checked against
commit 2c1bf96 on 2026-12-28.

**Scope until the migration is done and cleaned up** [decided 2026-12-28]: a feature set
focused on sections. No new features that point towards 3D contact; crossed helical gears
and the overlap ratio are postponed for this reason (TODO "3D contact features").

Status legend as in REWORK_PLAN: **[open]**, **[proposed]**, **[decided]**, **[done]**.

## 1. Where it stands

The new engine doesn't need the old one, apart from a few helpers. Tried in a scratch
clone: moved 6 functions and classes (about 200 lines), deleted the 8 modules below,
exported the new classes from the top level. All 7 new-engine demos ran.

What is left is around the engine: some features, the tests, the examples and docs.

| Deleted | Lines | Moves out first |
|---|---|---|
| `wrapper.py` | 2864 | |
| `core.py` | 1083 | |
| `conv_build123d.py` | 730 | done, `output/shapes.py` |
| `base_classes.py` | 751 | |
| `gearteeth.py` | 646 | |
| `conv_spline.py` | 327 | done, `output/bezier_surface.py` |
| `gearmath/meshing.py` | 386 | nothing in the new code uses it |
| `planetary_gearset.py` | 184 | |

Also old-only: `flank_reference_trajectories` and `recommend_n_points_vert` in
`fit_defs.py`.

### Geometry, old against new

The cases of `tests/gear_cases.py`, built both ways with matching parameters. All solids
are valid.

| Case | Volume, new / old - 1 | Note |
|---|---|---|
| spur z10, spur z35 | -1e-8, 7e-10 | |
| cycloid z18, roots z3 | 3e-14, 1e-14 | |
| ring z120 | -4e-11 | addendum / dedendum and the fillets swapped, see 3 |
| bevel z12, z60, z16 undercut | -4e-6, 9e-6, -2e-5 | |
| bevel z16 sharp root, fillets | -1.1e-3, -9e-4 | known: flank below the octoid's cusp (TODO "New output") |
| helical z3 (worm) | 3.4e-5 | logs a `max_shift` warning, 164 faces instead of 38 |
| herringbone z6, sharp | 1e-9 | was -4e-2 before the dedendum was limited, see 2.1 |

## 2. Missing before the switch

### 2.1 Has to be fixed

1. **Packaging** [done 2026-12-28]. The wheel had no subpackage at all, so
   `import py_gearworks` failed. `pyproject.toml` finds all packages under `src` now, and
   test_05 checks it. The README example runs from a wheel in a clean environment.
2. **Cutter deeper than its pointed tooth** [done 2026-12-28]. With `dedendum_coefficient` above 2.158
   (20 deg) the rack cutter's tooth comes to a point before it reaches the depth. The old
   code stops there, the new one goes on: root radius 2.122 instead of 2.335 on the z=6
   case. Below that height the sections match to 3e-8.
   In the engine the dedendum and the cutter tip are separate parameters on purpose, so
   the check is in `SpurGear` and `HelicalGear`: a warning, and the dedendum is limited.
   Bevels are open (TODO).
3. **Accessors** [done 2026-12-28]. The presets had no `number_of_teeth`, `module`, radii,
   center or locations. 9 of the old examples place bores or parts with those locations,
   the README one included. See section 6.
4. **nanocct** [done 2026-12-28]. build123d uses nanocct instead of `cadquery-ocp` since
   0.15.0. All OCCT names in the package come from `_occt.py` now, which picks the binding
   build123d uses. Taken from `main` (pull request #42), plus the names `output/cad.py`
   needs. `build123d >= 0.12.0`, `requires-python >= 3.12`, `insert()` in the examples.
   - Tested with build123d 0.12.0 (OCP 7.9), 0.14.0 (OCP 8.0) and 0.15.0 (nanocct): the
     default tests, with the same snapshots for all.
   - `ocp_vscode` 4.4.0 works next to build123d 0.15.0 (checked by hand in VSCode).
   - `misc/nanocct/` was left on `main`: its converted build123d isn't needed since 0.15.
5. **CI** [done 2026-12-28]. `flake8` isn't in the `dev` extra any more. `check.yml` runs ruff
   now, failing on the same rules as before: syntax errors and undefined names.

### 2.2 Old features, one by one

| Old | New | Proposal |
|---|---|---|
| `center_location_*`, `face_location_*` | only `output.cad.to_location(placement)` | done, section 6 |
| `addendum_radius`, `radii_data_*`, `build_*_circle` | `section.heights()`, `circles()`, `build_circles()` | done, section 6 |
| `build_boundary_wire` | `boundary_wires` | done |
| `copy()` | `copy.copy`, or a pair | drop |
| `get_contact_ratio_2D`, line of action / contact | `GearMesh`, `build_contact_curves` | done |
| `adapt_cycloid_radii` | rolling circles are on the pair | done |
| `PlanetaryGearset` | `PlanetarySet`, `gearmath/planetary.py` | done, drop `min_sun_ratio_from_planets` |
| Crossed helical gears (`helical_gears`, `worm_approx`) | `NotImplementedError` | postponed |
| Overlap ratio in `get_contact_ratio` | `transverse_contact_ratio` only | postponed |
| `CycloidGear(cone_angle=...)`, herringbone too | engine parts build valid solids, no preset | postponed, see 3 |
| Inside bevel (`InvoluteGear`, `CycloidGear` with `inside_teeth` and `cone_angle`) | engine parts build valid solids (test_03), no preset | postponed, like the cycloid bevel |
| Full round: a root fillet too large for the gap becomes one arc from flank to flank | the radius is limited, with a warning | done, see 3. The arc is postponed |
| Herringbone bevel (`fishbone_bevels`) | works with an extra `placement.yaw` overlay | port as an engine example |
| `z_anchor` on bevels | none, the apex is the reference | drop |
| Split-ring planetary | separate gears, `InvoluteBacklash` | port the example by hand |
| Callable parameters (`shape_recipe`) | `OverlayLaw`, paramaps | done |

### 2.3 Not checked yet

- Speed, see decision 8. Latest numbers in TODO "Speed of the new path": 0.5 to 1.7
  times the old build time, but 4.7 times for a spur z=100.
- Interference in rings with a plain pinion root (TODO "Ring gears and planetary sets").

## 3. Decisions

1. **Positional arguments change meaning silently** [decided and done 2026-12-28].
   `SpurGear(20, 5)` was height 5, then module 5. Now everything after `number_of_teeth`
   is keyword-only on the presets, so old calls raise. The pairs have no old meaning and
   still take `module` and `width` by position. `height=` already raises (it is `width=` now).
   The same kind of trap, for the migration note:
   - `root_fillet=0` was undercut (`enable_undercut=True`), now it is a sharp root
     without undercut. `None` is the generated root.
   - Rings: addendum and dedendum, tip and root fillet are swapped, the sign of the
     profile shift is opposite.
   - `HelicalRack`: opposite helix angle to its gear, was the same.
2. **Unit of `mesh_to(backlash=...)`** [decided and done 2026-12-28]: the module
   coefficient of the pairs, the arc on the operating pitch circles. For the migration
   note: the old one is a coefficient too, but along the line of action. The same number
   is about 6 % less play now (cos of the working pressure angle).
3. **Crossed helical gears** [decided 2026-12-28]: dropped for now, with a line in the
   migration note. `helical_gears` and `worm_approx` in `examples.py` go with it.
4. **Cycloid bevels and inside bevels** [decided 2026-12-28]: no presets now, with a line
   in the migration note. They can be made from engine parts, see `engine_bevel` in test_03.
5. **Top-level names** [open]. `from py_gearworks import *` exports everything now, `np` included.
   Proposal: an explicit `__all__` with presets, pairs, `Placement`, the constants and
   `cone_angle_from_teeth`; the rest from its subpackage.
6. **`cut_sim.py`** [open] imports from the old top level and test_02 runs every example. It isn't
   to be touched, so test_02 has to skip it from step 5 on.
7. **Root fillets that don't fit** [decided and done 2026-12-28]. The old engine made a full
   round. The presets limit the radius to what fits now, with a warning, and `nominal` has
   the limited value. The engine itself still raises.
   - A fillet can take up to half of the root land and of the flank (ENGINE_DESIGN 2.7).
     0.01 modules of the land are left (`MIN_ROOT_LAND`): with 1e-7 left, some solids were
     not valid.
   - On a sharp root no fillet fits, so the radius becomes 0.
   - Costs about 40 ms on a gear with a root fillet, more if it has to be limited.
8. **Speed target** [decided 2026-12-28]: at most 2 times the old time is enough for the
   switch. After the review and rework of the tests, the full matrix has to run at least as
   fast as it did with the old code: 20 to 30 min locally, 60 to 80 min on GitHub.

## 4. Steps  [proposed]

The old code stays usable until step 6. Each step ends with a passing default test run.
Different from M3.5: examples and docs come before the deletion, because test_02 runs
the examples.

1. **Independent fixes.** Packaging, nanocct, ruff in CI and the Windows path in
   test_13 are done. Left: a CI job that installs the wheel in a clean environment and imports
   it. CI should also cover the oldest and the newest build123d.
2. **API gaps** [done 2026-12-28]. Accessors and locations, see section 6.
3. **Reference from `main`** [decided 2026-12-28]. The project-level reference is the last
   `main` before the rework (tag v0.0.26), not the old engine as it is on this branch.
   - `scripts/make_main_reference.py` runs that version and stores 24 gears, 6 racks, the
     positions of pairs and 21 bare flanks in `tests/reference/main.json`.
     `tests/test_23_main_reference.py` compares the new API with it. [done 2026-12-28]
   - Exact profiles agree to 1e-6 modules, flanks to 1e-7. Solids are only compared roughly,
     `main`'s own fit is off by up to 1.4e-3. The known differences are all below the pitch
     circle, and listed with their reasons in the test (`DIFFERENT_ROOTS`).
   - The comparisons with the old engine are removed from test_08, 09, 11 to 15 and 17 to 22.
     [done 2026-12-28]
   - test_03 and test_04 are on the new API, with the same parameters. [done 2026-12-28] Full
     run of the slow matrices: 6528 cases in 6.6 min on 24 threads. 188 of them were expected
     failures because of root fillets that don't fit. They pass since decision 7.
   - `gear_cases.py` is on the new API, and test_23 uses the same cases. [done 2026-12-28]
   - Snapshots and fit baselines are regenerated from the new engine, after a comparison
     with the old ones. [done 2026-12-28] Everything that differs is explained: the
     root differences of test_23, places of the seams (2 or 3 faces more), and join angles
     of 1e-5 rad that the exact curves have too, at the cusp of the octoid. The worm has
     joins of 4e-5 rad at its small cutter blend. Fit deviations are the same or close.
   - `fit_metrics.py`, `fit_report.py` and `fit_report_pdf.py` read `GearSplineData`.
     [done 2026-12-28]
   - Speed table: in TODO "Speed of the new path". 0.8 to 1.8 times the old build time for
     most gears. Above 2 times: spur z=100 (6.2), crowned (3.6) and filleted (2.7) spur
     gears, 0.3 to 0.5 s each.
4. **Move the helpers** out of `conv_spline.py` and `conv_build123d.py`. [done 2026-12-28]
   They are in `output/bezier_surface.py` and `output/shapes.py`. The old modules import them
   from there until step 6. Outside of the old modules and examples, only the `__init__.py`
   of the package and of `gearmath` import old code, to re-export it.
   In the tests it is test_02 (doctests of the old modules) and
   `test_old_gearset_uses_the_same_calculations` in test_20, both go in step 6.
5. **Port the users.** The old examples but `cut_sim.py` (the user cleans them up), the README snippet,
   `docs/source/examples.py` with its images, `architecture.rst`, `testing.rst`, the
   `gendocs` pages. Imports from `py_gearworks.presets` until step 6. Write the migration
   note: old name, new name, changed meaning.
6. **Switch.**
   - Tag the last commit with the old engine.
   - New top-level `__init__.py`, delete the modules of section 1, the ruff exceptions for
     them, and `backlash_from_ax_distance` with its TODO entry.
   - Merge `main` (`rack_fix`, `nanocct_compatibility`). With `rack_fix` alone 7 files
     conflict, all in old code or `examples.py`. The curve and flank fixes are here already,
     the rack is replaced, and `_occt.py` here has all names of the one on `main`: keep
     our side.
   - `grep` for the deleted names in `src`, `tests`, `examples`, `scripts`, `docs`, README.
   - Close the TODO entries about the old engine.
7. **Speed**: the full matrix within 30 min locally, see decision 8. Reached: 6.6 min.
8. **Release.** New version with the migration note, after installing the wheel in a clean
   environment and running the README example with it.

## 5. Done when

- No import of a deleted module anywhere, and the default run and the slow matrices pass.
- Every gear case agrees with `main`, or the difference is explained in test_23.
- The speed targets of decision 8 are met.
- The default tests pass with build123d on `OCP` and on nanocct (true on 2026-12-28).
- The README example runs from an installed wheel.
- Every row of 2.2 is implemented, or listed as dropped or postponed in the migration note.

## 6. Accessors  [decided and done 2026-12-28]

Three places, by what the value depends on:

| Where | What | Accessors |
|---|---|---|
| `Gear` (`engine/gear.py`) | Measured on the geometry, world frame, real lengths. No build123d. Works for hand-built gears too. | `reference_w`, `center`, `pitch_angle`, `pitch_radius(w)`, `tip_radius(w)`, `root_radius(w)`, `center_placement(w)`, `face_placement(w)` |
| `PresetGear` (`presets/common.py`) | Read-only shortcuts to `nominal` | `number_of_teeth`, `module`, `width` |
| `PresetGear` | build123d output, local import as in `build_part` | `center_location(w)`, `face_location(w)` |

The rest of the nominal parameters stay at `gear.nominal`. The pairs need nothing: their
gears have the accessors.

### Rules

- **What depends on `w` is a method.** `w=0` is the bottom, `w=1` the top. This replaces
  the `_bottom`, `_middle`, `_top` and `_at_z` variants. Tip and root
  are computed from the finished profile (20 to 100 ms), another reason against properties.
- **Without `w`, it is the anchor** (`reference_w`), 0 for gears that have none. The gear is
  at its own placement there, so `center_location()` is `gear.placement`. The engine has no
  anchor: `reference_w` is 0 on `Gear`, and `PresetGear` returns its anchor. The preset's
  `boundary_wires()` has the same default now, it was `w=0`.
- An end chamfer counts at the end face, which is the default place with anchor 0. For the
  full tip radius of such a gear use `tip_radius(0.5)`.
- **Radii are positive**, for rings too. Infinite for a rack.
- **Tip and root**, not addendum and dedendum: where the teeth really end, after fillets,
  sharp tips and `tip_reduction`. This is also the unambiguous name for rings.
- **No setters.** A gear is moved with `gear.placement = ...`, `gear.center = ...` goes away.
- **Nominal values can be outdated** if the fields of the gear are changed afterwards, the
  ones on `Gear` can't. The docstrings say which one it is.

### How

- Radii: `GearDomain.axis_distance(h)`, scaled. h is 0 for the pitch circle, tip and root are
  from `section_at(w).heights()`.
- `center_placement(w)`: `gear.placement` times the placement of the section, its translation
  scaled. It turns with the teeth: x points to tooth no. 0 at that height, as before.
- `face_placement(w)`: the same, moved to the center of the circle at `h_o`, where the flat
  face of a bevel is. On cylindrical gears and racks it equals `center_placement`.
- `center_location(w)`, `face_location(w)`: `to_location()` of these.
- `circles(w)` replaces `radii_data_*`, and `build_circles(w)` the `build_*_circle` methods
  [2026-12-29, before: `mesh.reference_curves`]. `base_radius` isn't added:
  `circles().base` has it.

On a helical gear and a bevel both locations are the same as the old ones, at both ends.

### Migration

| Old | New |
|---|---|
| `center_location_top`, `_bottom`, `_middle` | `center_location(1)`, `(0)`, `(0.5)` |
| `face_location_top`, `_bottom` | `face_location(1)`, `(0)` |
| `addendum_radius`, `dedendum_radius` | `tip_radius()`, `root_radius()`; the other way round for rings |
| `pitch_radius`, `rp` | `pitch_radius()` |
| `r_base` | `circles(0).base.radius` |
| `angle` | `placement.yaw`, and `placement * Placement(yaw=...)` to turn it |
| `build_boundary_wire()` | `boundary_wires()`, at the anchor instead of the bottom |
| `module` | `module`. **Changed meaning** on helical gears: the normal module as given, it was the transverse one. That is `scale` now. |
| `p2z(...)` | not needed, `w` is the ratio |
| `max_outside_radius`, `cone_data`, `cone_angle_limits_*`, `center_location_at_z` | dropped |

### Tests

`tests/test_22_accessors.py`. The locations and radii are also compared with `main`
in test_23.
