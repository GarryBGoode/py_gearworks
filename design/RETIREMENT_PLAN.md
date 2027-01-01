# Retiring the old engine

`wrapper.py` and the engine below it are deleted, `presets/`, `pairs/` and `engine/` are the
package (2026-12-31). Part of REWORK_PLAN M3.5. This is what is left until the release.
Finished steps are removed from here; section 4 is the raw material for the migration note.

Status legend as in REWORK_PLAN: **[open]**, **[proposed]**, **[decided]**.

## 1. Decisions  [decided]

- **Top-level names:** an explicit `__all__` with presets, pairs, `Placement`, the
  directions, `PI`, `DEG2RAD`, `RAD2DEG` and `cone_angle_from_teeth`. The rest comes from its
  subpackage. Without `np`. More can be added if needed.
- **`cut_sim.py`** doesn't run until its rework, test_02 skips it.
- **`main` is not merged.** `rack_fix` only concerns the old rack. The content of
  `nanocct_compatibility` is on this branch, except for `misc/nanocct/` (report and scripts
  of the comparison).

## 2. Steps left  [proposed]

1. **Docs.** `index.rst`, `architecture.rst`, `testing.rst`,
   the `gendocs` pages, the README feature list. Write the migration note.
2. **CI.** A job that installs the wheel in a clean environment and imports it. CI should
   also cover the oldest and the newest build123d (`OCP` and nanocct).
3. **Examples.** `helical_gears` and `worm_approx` (crossed helical) are empty, to be
   dropped. Split-ring planetary and herringbone bevel (`fishbone_bevels`) could be ported.
4. **Release.** New version with the migration note, after installing the wheel in a clean
   environment and running the README example with it.

**Done when**

- No mention of a deleted module in `docs`.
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
- `mesh_to(angle_bias=...)` is `bias`. 1 makes the primary flanks of both gears touch, -1 the
  secondary ones. The sign is opposite to the old one for external gears and bevels, the
  same for rings and racks.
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
| `get_contact_ratio` | `pair.contact.total_ratio()` |
| `adapt_cycloid_radii` | `rolling_radius` of the cycloid pairs |
| `PlanetaryGearset` | `SpurPlanetarySet`, ...; formulas in `gearmath/planetary.py` |
| `np2v(...)` | `Vector(*...)` of build123d |
| Callable parameters (`shape_recipe`) | `OverlayLaw`, paramaps |
| `copy()` | `copy.copy`, or a pair |
| `p2z(...)` | not needed, `w` is the ratio |

### Dropped

`max_outside_radius`, `cone_data`, `cone_angle_limits_*`, `center_location_at_z`,
`min_sun_ratio_from_planets`, `z_anchor` on bevels (the apex is the reference).

### Postponed

- Crossed helical gears.
- Presets for cycloid bevels (herringbone too) and inside bevels. They can be made from
  engine parts, see `engine_bevel` in test_03.
