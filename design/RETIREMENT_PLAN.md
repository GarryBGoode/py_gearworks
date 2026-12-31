# Retiring the old engine

Plan for deleting `wrapper.py` and the engine below it, and making `presets/`, `pairs/`
and `engine/` the package. Part of REWORK_PLAN M3.5. Finished steps are removed from here;
section 4 is the raw material for the migration note.

Status legend as in REWORK_PLAN: **[open]**, **[proposed]**, **[decided]**.

## 1. Where it stands

The new code doesn't need the old one. Only the `__init__.py` of the package and of
`gearmath` import it, to re-export it. Tests, snapshots and fit baselines are on the new
API, compared with the last release before the rework (v0.0.26) in `test_23`. Speed and
features are good enough for the switch. What is left are the examples, the docs and the
switch itself.

To be deleted: `wrapper.py`, `core.py`, `conv_build123d.py`, `base_classes.py`,
`gearteeth.py`, `conv_spline.py`, `gearmath/meshing.py`, `planetary_gearset.py`, and
`flank_reference_trajectories` and `recommend_n_points_vert` in `fit_defs.py`.

## 2. Open decisions

1. **Top-level names.** `from py_gearworks import *` exports everything now, `np` included.
   Proposal: an explicit `__all__` with presets, pairs, `Placement`, the constants and
   `cone_angle_from_teeth`; the rest from its subpackage.
2. **`cut_sim.py`** imports from the old top level, and test_02 runs every example. It
   isn't to be touched, so test_02 has to skip it from the switch on.

## 3. Steps  [proposed]

The old code stays usable until step 3. Each step ends with a passing default test run.
Examples and docs come before the deletion, because test_02 runs the examples.

1. **CI.** A job that installs the wheel in a clean environment and imports it. CI should
   also cover the oldest and the newest build123d (`OCP` and nanocct).
2. **Port the users.** The old examples but `cut_sim.py` (the user cleans them up), the
   README snippet, `docs/source/examples.py` with its images, `architecture.rst`,
   `testing.rst`, the `gendocs` pages. Imports from `py_gearworks.presets` until step 3.
   Write the migration note.
   - Split-ring planetary: port by hand, with separate gears and `InvoluteBacklash`.
   - Herringbone bevel (`fishbone_bevels`): works with an extra `placement.yaw` overlay,
     port as an engine example.
   - `helical_gears` and `worm_approx` (crossed helical) are dropped.
3. **Switch.**
   - Tag the last commit with the old engine.
   - New top-level `__init__.py`, delete the modules of section 1, their ruff exceptions,
     and the tests that need them: the doctests of the old modules in test_02 and
     `test_old_gearset_uses_the_same_calculations` in test_20.
   - Merge `main` (`rack_fix`, `nanocct_compatibility`). The conflicts are all in old code
     or `examples.py`. The curve and flank fixes are here already, the rack is replaced,
     and `_occt.py` here has all names of the one on `main`: keep our side.
   - `grep` for the deleted names in `src`, `tests`, `examples`, `scripts`, `docs`, README.
   - Delete the TODO section "Old engine".
4. **Release.** New version with the migration note, after installing the wheel in a clean
   environment and running the README example with it.

**Done when**

- No import of a deleted module anywhere, and the default run and the slow matrix pass.
- The default tests pass with build123d on `OCP` and on nanocct.
- The README example runs from an installed wheel.
- Everything in section 4 is in the migration note.

## 4. For the migration note

### Changed meaning

- Everything after `number_of_teeth` is keyword-only on the presets, so old positional
  calls raise. `height` is `width` now.
- `root_fillet=0` was undercut (`enable_undercut=True`), now it is a sharp root without
  undercut. `None` is the generated root.
- A root fillet that doesn't fit is limited, with a warning. The old engine made one arc
  from flank to flank.
- Rings: addendum and dedendum, tip and root fillet are swapped, the sign of the profile
  shift is opposite.
- `HelicalRack`: opposite helix angle to its gear, was the same.
- `HelicalGear`: all lengths are coefficients of the normal module. Fillet radii and
  `tip_truncation` were coefficients of the transverse one.
- `module` on helical gears is the normal module as given, it was the transverse one. That
  is `scale` now.
- `mesh_to(backlash=...)`: a module coefficient as before, but of the arc on the operating
  pitch circles instead of the line of action. The same number is about 6 % less play now.
- Bevels with a plain root are slightly different below the cusp of the octoid (0.1 % in
  volume).

### New names

| Old | New |
|---|---|
| `center_location_top`, `_bottom`, `_middle` | `center_location(1)`, `(0)`, `(0.5)` |
| `face_location_top`, `_bottom` | `face_location(1)`, `(0)` |
| `addendum_radius`, `dedendum_radius` | `tip_radius()`, `root_radius()`; the other way round for rings |
| `pitch_radius`, `rp` | `pitch_radius()` |
| `r_base` | `circles(0).base.radius` |
| `radii_data_*`, `build_*_circle` | `circles(w)`, `build_circles(w)` |
| `angle` | `placement.yaw`, and `placement * Placement(yaw=...)` to turn it |
| `gear.center = ...` | `gear.placement = ...` |
| `build_boundary_wire()` | `boundary_wires()`, at the anchor instead of the bottom |
| `get_contact_ratio_2D`, line of action / contact | `pair.contact` |
| `adapt_cycloid_radii` | `rolling_radius` of the cycloid pairs |
| `PlanetaryGearset` | `SpurPlanetarySet`, ...; formulas in `gearmath/planetary.py` |
| Callable parameters (`shape_recipe`) | `OverlayLaw`, paramaps |
| `copy()` | `copy.copy`, or a pair |
| `p2z(...)` | not needed, `w` is the ratio |

### Dropped

`max_outside_radius`, `cone_data`, `cone_angle_limits_*`, `center_location_at_z`,
`min_sun_ratio_from_planets`, `z_anchor` on bevels (the apex is the reference).

### Postponed

- Crossed helical gears, and the overlap ratio of `get_contact_ratio`.
- Presets for cycloid bevels (herringbone too) and inside bevels. They can be made from
  engine parts, see `engine_bevel` in test_03.
