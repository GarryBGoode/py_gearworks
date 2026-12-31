# Coding conventions

How code in py_gearworks is built: choice of data types, classes vs. functions,
callables, inheritance, mutation. Formatting is left to the formatter. This file is
about decisions a formatter can't make.

These are supposed to be guidelines and suggestions, not hard rules.
Reason *why* should be given.

An item belongs here only if the alternative is also a reasonable choice. That way
the document records which route was picked among valid ones. General good practice,
where the alternative is simply a mistake, is left out.

Supports [GOALS.md](GOALS.md) principle 5.

---

## 1. Data types

**1.1 Geometric data is numpy arrays.**
- A point or vector is a float array of shape `(3,)`. 
- Stack arrays on dimension 0. Set of points: `(N,3)`, e.g. bezier control points: `(4,3)`. 5 segments of 4-point beziers: `(5,4,3)`
- Lists and tuples can be used typically for *objects*, but are not preferred for numbers.
- *Why:* one representation means no conversion layers, and it enables vectorised math.

**1.2 Vectorise with numpy**
- Mathematical functions should comply with natural extension to numpy ndarrays. Like numpy functions, math functions should produce scalar output for scalar input, and ndarray output for ndarray input.
- Common decorators will be available to help with this (currently in development)
- When possible, use numpy ndarray-operations instead of looping
- *Why:* style consistency, speed gains from numpy

## 2. Functions vs. classes

**2.1 Named or reusable math is functions.**
Math that is reusable (projections, angles, coordinate transforms), has a textbook name (involute, octoid), or deserves a test with plain numbers goes into a math module (`gearmath/`, or a geometry module).
Keep it in place if it is short and reads as part of a derivation, or if extracting it would mean passing most of an object's state.
*Why:* Tangled math is hard to read and verify. It helps to verify math on its own. Forced extraction of class-bound math hurts readability too, so don't over-do it.

**2.2 A class needs a reason.** Write a class when at least one applies:
- it holds state with invariants to protect,
- it's one of a family of interchangeable implementations with a shared interface
  (`Curve` and its subclasses),
- it's a parameter bundle (use a dataclass).
*Why:* The package does use classes, but had a problem with god-classes before.


**2.3 Parameter bundles are dataclasses.** Use plain `@dataclass`, with keyword
arguments for anything with more than a couple of fields. Validation goes in
`__post_init__`.
Properties and simple data manipulation methods are welcome in dataclasses. However, keep an eye on bloat and when a dataclass should rather be a regular class.
*Why:* Simply prefer dataclasses over dictionary or other similar structures.

**2.4 Separate mechanism definition and libraries of said mechanism**
General definitions of a mechanism, e.g. Curve class shouldn't intermingle with realizations of that mechanism, e.g. LineCurve, ArcCurve, etc.
Putting them in separate files, or at least clearly separated sections of the same file is preferred.
*Why:* The project had issues with files getting too large when everything curve-related is in 1 file. Also helps keeping inheritance structure clear and relatively shallow.

## 3. Callables

**3.1 Callable objects can be used for mathematical functions.** A curve *is* a function
`t → point`, so `curve(t)` is natural. Curve also needs parameters and methods to manipulate the curve.
A number of similar mechanisms are used throughout the project.
*Why:* taking note of callable class implementations, they are okay and relatively common in this project.

**3.2 Type callables precisely.** Use `Callable[[float], np.ndarray]` or a `Protocol`
for anything stored or passed around, so the expected signature is documented.
*Why:* reduce chaos and entropy.

## 4. Mutation vs. returning a copy

**4.1 Follow Python's `sort` / `sorted` convention, which build123d also uses
(`move` / `moved`):**
- An imperative verb mutates in place and returns `None`: `reverse()`,
  `apply_transform()`, `move()`.
- A past participle (or adjective) returns a new object and leaves the original alone:
  `reversed()`, `transformed()`, `moved()`.
- Don't mutate *and* return `self`.
*Why:* Clarity. Preference for one or the other method has not been decided, both are OK.

## 5. Interfaces and modules


**5.1 Type hints on the public API.** Array arguments use `np.ndarray` or
`numpy.typing.NDArray[np.float64]`, with the expected shape stated in the docstring.

**5.2 One docstring format** (numpydoc, as most of the code already uses) across all
modules.

**5.3 Inputs are readable in one jump.** "Jump to definition" on a class that users create shows what all of its inputs mean. If inputs come from inheritance and the ancestor has the docstring, still list them in a Parameters section.
Base classes and results don't strictly need one, though doc strings are encouraged in general.
For pairs and planetary sets, scripts/sync_parameter_docs.py generates the section from the field docstrings: edit those, not the section. `test_24` checks these and the presets.

*Why:* Users look at the definition for usage clues. Parameters inherited via multiple steps are difficult to track down. IDEs might have difficulty parsing inherited parameters' docstring.

**5.4 Inputs state their unit.** The description of every number says what it is measured in: mm, module coefficient, radians, tooth pitches, or whatever is applicable. In a field docstring this belongs in the first sentence. `test_24` checks it.
Where a length can be measured in more than one way, say which: arc or straight, along what, and in the normal or the transverse section.

*Why:* Clarity, readability. Large creator classes have a variety of dimensions for their inputs, these need to be stated clearly to avoid confusion.

## 6. Errors and warnings

Stay permissive, prefer warnings.
Raise not-implemented error where appropriate, e.g. tooth_count = 11.5: don't say that the user is wrong to try this, say that you haven't made it possible yet.

Do raise errors when it helps understanding the problem in gear-terms.
A progressive profile shift along z can make the undercut disappear, which causes an unsupported topological change (as of writing this document). Without raising an error, this either leads to ndarray 'shape XY couldn't be broadcast together' or OCCT invalid geometry.

Do check results of solvers and complex OCCT operations.
