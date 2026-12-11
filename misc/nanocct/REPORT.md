# py_gearworks on nanocct: findings

Date: 2026-12-09. Context: build123d is moving from OCP (`cadquery-ocp`) to
[nanocct](https://pypi.org/project/nanocct/); see
[build123d PR #1523](https://github.com/build123d/build123d/pull/1523) (branch
`nanocct_prep`).

## Result

**nanocct adoption works.** py_gearworks now runs unchanged on build123d built on
either binding. All 22 example jobs produce identical geometry on OCP and on
nanocct. No fallback to build123d-only methods was needed.

| Check | OCP (build123d 0.14.0, old code) | OCP (build123d 0.14.0, ported code) | nanocct (converted `nanocct_prep`, ported code) |
|---|---|---|---|
| Example jobs OK | 22 / 22 | 22 / 22 | 22 / 22 |
| Geometry vs. baseline | baseline | identical (22 / 22) | identical (22 / 22) |
| Invalid shapes | 0 | 0 | 0 |
| Bindings loaded in process | OCP only | OCP only | nanocct only |
| Sum of example times | 174 s | 179 s | 162 s |

"Identical" means that for every shape the examples pass to `show()` (or
return), the type, face count, edge count, volume, area, bounding box and
`is_valid` agree to a relative tolerance of 1e-6. Warnings were identical too.
That includes the pre-existing bevel "attempt 1 failed, retrying" warnings,
which appear on both bindings.

Not run here: the pytest suite (too heavy for this session). Run it on both
setups before merging; see "Reproducing".

## What changed in py_gearworks

- New `src/py_gearworks/_occt.py`. It finds out which binding build123d uses,
  from the module of `bd.Vector().wrapped` (`OCP.OCP.gp` or `nanocct.gp`), and
  imports the OCCT names py_gearworks needs from that binding. The choice must
  follow build123d rather than whatever is installed: shapes from one binding
  cannot be passed to the other, and both can be installed side by side.
- `conv_build123d.py` imports those names from `py_gearworks._occt` instead of
  `OCP.*`. `TopTools_ListOfShape()` became `new_shape_list()`. Nothing else
  changed: every call site was already binding-neutral.
- No dependency change in `pyproject.toml`. The binding comes in through
  build123d (`build123d >= 0.11.0` still holds, and so does the OCP 7.x
  `TopTools_ListOfShape` fallback).

Direct OCCT use in py_gearworks (all in `conv_build123d.py`):

| OCCT name | Used for | Same call in nanocct? |
|---|---|---|
| `BRepPrimAPI_MakePrism` | prismatic gears: extrude bottom cover | yes |
| `BRepAlgoAPI_BuilderAlgo` + `.Modified/.IsDeleted` | bevel gears: General Fuse of side faces against spherical covers, keeping fragments by history | yes |
| `BRepBuilderAPI_Sewing`, `_MakeSolid`, `ShapeFix_Solid` | `solid_from_faces`: sew faces into a solid, orient it without point classification | yes |
| `BRepBuilderAPI_MakeWire`, `_MakeFace(gp_Pln, wire)`, `ShapeFix_Face` | fast ordered wires and planar faces | yes |
| `BRepBuilderAPI_MakeFace(gp_Sphere, u0, u1, v0, v1)` | spherical cover rings | yes |
| `TopoDS.Solid/Face/Shell` casts | downcasting results | class with static methods in OCP; module functions in nanocct (same call syntax) |
| list of shapes | General Fuse arguments | `TopTools_ListOfShape` (OCP 7), `OCP.collections.List_TopoDS_Shape` (OCP 8), `NCollection_List[TopoDS_Shape]` (nanocct) |

None of these use the API areas that change in nanocct (out-parameters returned
as tuples, stream writers, `Set*` accessors, `_s` static suffixes).

Known cosmetic issue: Pylance may mark some names imported from
`py_gearworks._occt` as "unknown import symbol", because the names are
defined in `if BINDING == ...` branches. Imports work at runtime on both
bindings.

## build123d / nanocct state (2026-12-09)

- No build123d branch or release ships with nanocct yet. `nanocct_prep`
  (head `ff3c3ee6`) still imports OCP. You get nanocct by running
  `tools/convert_to_nanocct.py --apply` on it. That ran cleanly on build123d
  itself: 341 `from nanocct` imports, no OCP left, no calls reported as
  unrewritable.
- The converter does not edit `pyproject.toml`. Swap
  `cadquery-ocp-novtk` for `nanocct` and drop `cadquery-ocp-stubs` by hand.
- **build123d's own dependencies `ocpsvg` (0.7.0) and `ocp_gordon` (0.3.1) are
  still OCP-only.** build123d imports both at module level (`importers.py`,
  `topology/two_d.py`), so without OCP installed `import build123d` fails. For
  this test I converted the installed copies with the same script
  (`--root <site-packages> ocp_gordon ocpsvg`). These need nanocct releases
  before build123d can drop OCP. py_gearworks uses neither.
- nanocct 8.0.2.1 (stable-ABI wheels, Python 3.14 on Windows tested).

### Converter bugs found (worth reporting on PR #1523)

Running `convert_to_nanocct.py --root <py_gearworks> src/py_gearworks`
produced a file that does not import. The hand-written `_occt.py` above avoids
both issues, but other downstream packages will hit them:

1. **Imports inside `try:` lose their indentation, and `as` aliases are
   dropped.** Input:
   ```python
   try:
       from OCP.collections import List_TopoDS_Shape as TopTools_ListOfShape
   except ImportError:
       from OCP.TopTools import TopTools_ListOfShape
   ```
   Output (a `SyntaxError`, and the alias that later code uses is gone):
   ```python
   try:
       from nanocct.NCollection import NCollection_List
   from nanocct.TopoDS import TopoDS_Shape
   except ImportError:
       from nanocct.TopTools import TopTools_ListOfShape
   ```
   Cause: `collections_import()` joins the generated import lines with `"\n"`
   without the original statement's indentation, and builds them from
   `alias.name` only, ignoring `alias.asname`. So the usage
   `TopTools_ListOfShape()` is neither rewritten nor bound.
2. **Every double blank line in a changed file becomes a single one**
   (between all top-level defs, not only where an import was removed).
   Cause: `Converter.apply()` runs `re.sub(r"\n[ \t]*\n(?=\n)", "\n", source)`
   over the whole file. It only looks right when `black` is on `PATH`, because
   `run_black()` then restores the spacing. Without black, and whenever black
   fails (as with bug 1's syntax error), the whole file gets reformatted.

## Fallback (not needed, for reference)

Moving to build123d-only methods would mean:

- `BRepPrimAPI_MakePrism`: `bd.Solid.extrude(face, direction)`.
- Sewing/solid orientation: `bd.Shell(faces)` + `bd.Solid(shell)`, with
  build123d's own fixing. This is slower; it gives up the ShapeFix_Solid
  shortcut in `solid_from_faces`.
- Wire/planar face fast paths: `bd.Wire(edges)` and `bd.Face(outer, inners)`.
  Also slower; these were added to skip build123d's sorting and planarity
  checks.
- General Fuse with history (bevel gears): no public one-call equivalent. The
  converted build123d has `build123d.topology.history.ShapeHistory`, which
  wraps a `BRepAlgoAPI_BuilderAlgo` and offers `modified()`/`generated()`.
  That would be the starting point; otherwise fragments must be classified by
  geometry after a split.

Since nanocct works with a one-module shim, this is only worth doing if a future
binding change breaks `_occt.py`.

## Reproducing

Files in this folder:

- `setup_nanocct_venv.sh WORKDIR [PYTHON]`: clones `nanocct_prep` (pinned to
  `ff3c3ee6`; set `BUILD123D_REF=` to use the branch tip), converts it, installs
  it into `WORKDIR/venv_nanocct` without OCP, and converts `ocpsvg` and
  `ocp_gordon` in place. Ends by asserting that `import build123d` does not
  load OCP.
- `run_examples.py`: runs every example in `examples/` headless, each in its
  own subprocess (`ocp_vscode` replaced by the recording stub in `stub/`, files
  written to a scratch `work/` folder), and saves per-shape fingerprints to JSON.
- `compare.py A.json B.json`: diffs two such runs.

```bash
bash misc/nanocct/setup_nanocct_venv.sh ../nanocct_work "C:/Program Files/Python314/python"

# OCP: the project venv (editable install of this repo)
venv/Scripts/python.exe misc/nanocct/run_examples.py \
    --python venv/Scripts/python.exe --examples examples --out ../nanocct_work/ocp/results.json

# nanocct: the new venv, with this repo's src on PYTHONPATH
../nanocct_work/venv_nanocct/Scripts/python.exe misc/nanocct/run_examples.py \
    --python ../nanocct_work/venv_nanocct/Scripts/python.exe --pythonpath "$(pwd)/src" \
    --examples examples --out ../nanocct_work/nanocct/results.json

python misc/nanocct/compare.py ../nanocct_work/ocp/results.json ../nanocct_work/nanocct/results.json
```

For the test suite on nanocct: install the test deps into the nanocct venv
(`pip install pytest pytest-xdist shapely matplotlib`) and run
`PYTHONPATH=src ../nanocct_work/venv_nanocct/Scripts/python.exe -m pytest`.
