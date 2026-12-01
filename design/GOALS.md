# py_gearworks: goals and principles

The high-level goals of the project. Short on purpose: it should change rarely.
Detailed plans and reasoning go in [REWORK_PLAN.md](REWORK_PLAN.md).

## Purpose

An engineering-grade gear geometry library for Python: accurate, smooth B-rep gear
models and the gear calculations behind them, usable from Python CAD tools.

## Principles

1. **Write what makes the project distinctive, import what's already well solved.**
   Gear geometry, gear math, cut simulation and the spline construction of gear
   surfaces are the project, so they're written here. Generic infrastructure (B-rep
   building, sewing, booleans, file export, polygon operations) is imported.

2. **Exact, smooth geometry.** Output is analytic curves and surfaces or splines, never
   triangulations or polylines. Smoothness and accuracy of the B-rep are the main
   quality feature.
   - Fitting quality is owned by the project. Control points are computed by the
     project's own fitting and passed to the kernel directly. Generic fitters,
     OCCT's included, aren't trusted for gear flanks unless they meet the same bar.
   - Hard regions (deep undercut, tip and root transitions) are not an excuse for
     wavy artifacts.
   - Polygons, meshes or samples may be used *internally* (e.g. cut simulation), but
     anything that reaches the output is turned back into smooth curves by the
     project's fitting.

   *Why:* gear-engineering tools work this way. Geometry is defined by equations,
   sampled with exact normals for simulation, and delivered as a spline B-rep.
   Contact and stress analysis need normals and curvature, which facets don't
   provide. Profile modifications are in the micron range, and splines hold that
   accuracy with far less data. Machining, EDM and inspection consume B-rep, and
   only B-rep supports fillets, offsets and clean booleans in CAD. The cost is
   harder construction (fitting, topology changes, kernel robustness), and that
   cost is accepted.

3. **A design environment, not just a model generator.** Gear drives are designed by
iterating between requirements, parameters and their consequences. The library
supports that loop: it helps choose parameters from a few requirements, and for any
design it reports the consequences (fit, backlash, contact ratio, sliding, stresses,
losses). It's aimed at engineers and makers who design gear drives without being gear
specialists.

- Analyse what you make. Calculations use the same exact geometry that's exported, including non-standard profiles and the shapes particular manufacturing methods produce.
- Transparency over certifications. Results are explainable and documented with their assumptions. They support design decisions, and they don't replace a certified rating where one is required.

*Why:* There is a large number of various gear generators. There are some common simplifications, e.g. undercut is only modeled on spur or helical gears but not bevels. Or tip-relief, lead-crowning are not modeled at all.
Only modeling small features gives little benefit over the others.
Providing analysis and optimization frameworks around those features is a better proposition.
On certification: it is simply too expensive and out of reach for a small open-source project like this.

4. **Kernel-neutral core, CAD as output.** Gear math and geometry description don't
   depend on a CAD package. CAD libraries (build123d first) are output targets
   behind thin adapters.

5. **Good, idiomatic Python.** The project started as a way to learn Python and the
   maths behind gears, and code quality stays a goal in its own right.
   - When Python, numpy or scipy already solve a problem well, use them:
     vectorised numpy over loops, dataclasses, enums, standard typing, scipy
     solvers.
   - Prefer simple, familiar constructs over clever ones. Add an abstraction only
     when it pays for itself in clarity or reuse.
   - One consistent style across all sub-packages: same naming, structure, docstring
     format and type hints, enforced automatically in CI rather than by discipline.
   - The core stays readable and explainable, and is documented for users *and*
     developers.
   - Concrete rules on data types, classes, callables, inheritance and mutation are in
     [CODING_CONVENTIONS.md](CODING_CONVENTIONS.md). Gear and geometry definitions
     (orientation, naming, units) are in [GEOM_CONVENTIONS.md](GEOM_CONVENTIONS.md).

## Quality bar (to be made measurable)

- Fitted curves and surfaces within a stated tolerance of the exact geometry.
- No curvature oscillation (wiggles) beyond what the exact geometry has.
- Valid, closed solids. Avoidable seam edges are avoided.

## Non-goals

- Mesh-based modelling or mesh output as the primary product.
- Becoming a general-purpose CAD or geometry kernel.
- A GUI application.
