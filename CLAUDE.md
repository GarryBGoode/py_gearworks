# py_gearworks

A gear geometry library in Python: gear math and smooth spline B-rep gear models,
with build123d as the CAD output.

## Design documents

Project design documents in .md format live under design/.
Read design/GOALS.md, design/CODING_CONVENTIONS.md and design/GEOM_CONVENTIONS.md
before changing code.

- IDEAS.md: don't write into it, I want to maintain it myself. The other documents we edit together.
- TODO.md: ongoing work items and known bugs. Add findings here instead of fixing them
  silently.
- REWORK_PLAN.md: plans, decisions and reasoning for the rework.

## Working agreements

- I want to be in charge of git commits and push-pull.
- A larger rework is being planned (REWORK_PLAN.md). Ask before big refactors or
  changes to public API signatures.

## Commands

Windows, PowerShell. The virtual environment is in `venv/`.

- Install: `pip install -e .[all]`
- Tests: see Testing below.
- README examples: `python scripts/sync_readme_examples.py --check`. CI fails if the
  README code examples and their source drift apart.
- Parameter docs of pairs and planetary sets: `python scripts/sync_parameter_docs.py`
  after changing a field of a targets class or its docstring. `test_24` fails if they
  drift apart.

## Codebase map (src/py_gearworks/)

- `__init__.py`: the user API. Exports presets, pairs, `Placement`, directions and `PI`,
  `cone_angle_from_teeth`; everything else is imported from its subpackage.
- `presets/`: gears from nominal parameters (SpurGear, HelicalGear, BevelGear,
  CycloidGear, racks, rings, `mesh_to()`).
- `pairs/`: gear pairs and planetary sets. Inputs in `targets`, the rest are results.
- `mesh/`: placement, backlash and contact of finished gears.
- `engine/`: gear engine. `Gear`, `GearSection`, `WidthLaw`, `Placement`, profile mods,
  tooth sides in `flanks/` (involute, octoid, cycloid).
- `paramaps.py`: user-level parameters to width-law entries (helix, crowning, ...).
- `output/`: `spline.py` and `bezier_surface.py` (fitting), `cad.py` (build123d solids),
  `shapes.py`, `animation.py`.
- `_occt.py`: OCCT names from the binding build123d uses, `OCP` or nanocct.
- `curves/`: curve engine. `curve_base.py` (`Curve`, `AnalyticCurve`, `CurveChain`,
  transforms), `curve_lib.py` (concrete curves), `curve_ops.py` (intersections,
  fillets, rational Bézier fitting).
- `fit_defs.py`: fit tolerance and degree (n_points) rules.
- `gearmath/`: pure gear calculations (normal / transverse conversions, cone angles,
  backlash, contact, planetary).
- `functions.py`: vector helpers and math functions, `vectorize` decorator.
- `defs.py`: constants (`UP`, `RIGHT`, `OUT`, `PI`, ...).

## Examples
`examples` folder contains not just user examples, but also miscelaneous tests of the package.
`examples/cut_sim.py` is an experiment in gear-cutting simulation. It produces smooth
curves and uses shapely only for checking. It will later be split into package and
test content. It still imports from the deleted old engine, so it doesn't run until its
rework, and test_02 skips it.

Examples use `ocp_vscode` for viewing.

## Testing
The default run deselects the `slow` marker: the matrix of gear pairs in
`test_26_pair_matrix.py` (~2100 pairs, 13 min locally). A small selection of gears
(`test_03_gear.py`) and the geometry snapshots run by default.

- Default (selected gears, snapshots, examples, doctests; ~1 min): `pytest -n auto`.
  Fine as a routine check after a change.
- Targeted: run only the file or test for the area touched, e.g.
  `pytest tests/test_06_snapshot.py -n auto` (geometry snapshots, ~35 s).
- Slow matrix: `pytest -m slow -n auto`. Manual only, when asked or before a merge. Not
  run in CI for now. Every pair turns through one pitch, the overlap or gap between the
  flanks is measured (`tests/pair_checks.py`) on the exact profiles and on the solids.
  A failure says in words what is wrong and prints the pair to reproduce it.
  Documented limits of the library skip.
- Representative gears live in `tests/gear_cases.py`; reuse them instead of defining
  gears inline. Run it directly to view all cases in ocp_vscode.
- Snapshots (`tests/snapshots/`): regenerate with
  `pytest tests/test_06_snapshot.py --update-snapshots` only when a geometry change
  is intended. A snapshot failure is a finding to report, not something to update
  away.
- Fit metrics (REWORK_PLAN 5.2): `tests/fit_metrics.py`, regression-checked by
  `tests/test_07_fit_metrics.py` against `tests/snapshots/fit/` (same
  `--update-snapshots` rule). Report: `python scripts/fit_report.py [cases] [--detail]
  [--json out.json] [--sweep]`.