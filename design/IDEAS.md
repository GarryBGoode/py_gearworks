This is an unstructured collection of problems and ideas for future development.

# NURBS library
My earlier implementation of NURBS was wrong.
I made rational bezier chains, which could be close, but the knot vector was wrong.
My 'knots' were more like section break points in point-index values.
Actual NURBS knots describe t-value ranges or gates (I guess?).
I need to learn more about De-Boor algorithm. It's the extension of De-Casteljau and it uses the knot values.

Decided to rename my implementation to avoid confusion with actual NURBS.
Having rational beziers already pays off (exact arcs), the non-uniform knot vector maaaybe could give a small additional edge in accuracy but doubtful.
Optimizing knot placement is a known hard problem.

Will keep an eye on use cases for a NURBS library, but it seems that just converting to CAD nurbs is enough.
Currently I doubt that developing a proper NURBS Curve, with or without library is beneficial.
Maybe for importing from other places?

# shapely library
Need to investigate, consider using shapely more widely in the project, not just for testing.

# Topology change along Z
This is a long standing issue.
3D construction is built on "extruding" spline segments into 4 sided spline patches.
If, for example, profile shift changes along Z, it is possible that the undercut appears / disappears.
This changes the number of 2D segments of a profile, breaks the spline conversion.
Even if zero-length curve is inserted for non-existent undercut, need to find the exact location in Z where it appears / disappears and insert a Z-point there (create edge). Otherwise the spline conversion creates faces that won't sew in CAD kernel.

# Animation helper
Some helper function or class for ocp_viewer animations.

# Z values are weird
Gears are described as 2D gear profiles extruded into the 3rd dimension. Initially, z values were coordinates in z direction.
This changed into a more generic "running variable" for the extrusion.
How the profile changes, travels, twists, scales along the extrusion operation is a function of z-vals.
But now this gives too many degrees of freedom. Z values can be anything and the resulting gear can be anything.
"Z ratios" are used to get the 2D profile at 0 or 1 or in the middle - but at least the naming is incosistent, sometimes called z-level.

Maybe internal z-values should be normalized to [0,1]. Generator functions should be adjusted to form the proper shape.

# Mixing engine and library
There's a lot of code that develops a kind of engine. E.g. curve, curve-array.
Then there's code that uses that engine, e.g. ArcCurve, LineCurve, etc. A library-like collection of subclasses or objects using the baseline engine. These should be less mixed (same file).
Gear core is a bit like this.

# Typing of shape recipe
Shape recipe can be a dataclass or a callable dataclass, and each element inside can be a value or a callable...
It seemed clever but might not be necessary, and keeps confusing type hints.
Maybe the top level data-class can be callable, everything under it can or should appear as a value.
We need helper methods to register callable functions into deeper structures, but don't actually add the callable into the member value, but rather reconfigure the top-level object.

# gearcore is weird
The core Gear class at one point was meant to be the ancestor to other gears, but I ended up adding it instead of inheritance.
It does contain important utility functions but having something like SpurGear.gearcore.shape_recipe... feels too many layers.
Maybe Gear can be eliminated, cut up to a more loosely connected function collection.


# implement BasePartObject
Change build_part() to somehow subclass BasePartObject. This is the recommended method to be compatible with build123d. There are side-effects in build123d Builder mode.

# separate involute gears and cycloids (and others)
wrapper.py is getting too large.
Trying to manage cycloids on the same page, have the same features as involutes might not be helpful. Cycloids have different quirks.

# !!!DOCS!!!
Need nice set of docs, with lots of drawings and models. Not just user content, developer content too. Otherwise the project can't be maintained.

# BIG REFACTOR
## separate aspects of gear design
Geometric design and connection-positioning (mesh_to()) are too closely linked.
Mesh_to, together with backlash control, should somehow separate from gear creation.
Just like contact ratio is kind of separate, tacked on.
If strength and transmission loss calculations get introduced, those will be somewhat separate as well.

## Expose gear-creation engine more
Py-gearworks was at one point developed as a create-any-gear type "engine", with some standard gear examples added on top.
The idea was to supply a tooth-flank profile, and the engine puts it into a gear-shaped thing.
This is why the profile fillets and tirmming and the lambda-infested shape recipes are so complicated and trying to be general.
But this was never exposed to any user example or documentation.
With a bit more work it could be cleaned and exposed / encouraged for users.
Especially if gear-cutting simulation is added, and user provided cutter profiles can be made into gears.

## Gear creation with higher abstraction: Rack is gear?
Racks are in an awkward place, they are kind of created in-place in wrapper.py using build123d.
They don't use the profile generation chain, because... they're flat, straight, not cricle.
But what if we generalized, and parameterized the repeating pattern of a gear?
Could handle regular gears, racks at the same time. 
Crown gears might need a variant of the circular repeating, not sure.

# GEAR CONTENT

## Gear-cutting simulation.
Tip relief, protuberance, etc. More accurate results.

## Bevel gears are not realistic
Bevels are constructed with ideal curves. Tooth height, both addendum and dedendum proportionally decrease along the length of the tooth, perfectly following the conic geometry.
I don't know enough about bevels, but this might not be possible to cut.
Spiral bevels follow a simple archimedian spiral -> not possible to cut. Spiral should be circular... I think.
Bevel top/bottom faces are also conic (I guess) in real life, not spherical. 
Options should be introduced for these variants.

## Cycloid drive
I have the cycloid gears. Cycloid drive, with the pins, needs a curve-offset mechanism on top of the cycloid curve.
Maybe a modification of the cycloid as well to have reduced (?) cycloid (drawing point is not on the edge of the rolling circle).
Then add some cycloid-drive design calculations and done.

## crowning improvement
Crowning messes up mesh_to(). The function takes a reference gear-slice at z=0 but the point of crowning is that it bows out at the middle. So mesh_to() should consider the middle of the gear as reference. Also should research how crowning works in real life. Crowning modeling is neat, but if it's only ever 1 micron... may not be worth it.

## asymmetric teeth
There are some weird gears that are made chonky on one side using different pressure angles on one and the other side. This benefits gears that only ever work in 1 direction.
This is one of the things that has been embedded in probably multiple layers, simply mirroring the tooth flank, but otherwise shouldn't be hard to change.

## incomplete gears
A gear segment that has the size of a 20 tooth gear but is actually 5 teeth (arc).
This was supported at one point, but now not really.

## chamfer top-bot face
CAD kernel can actually do it for spur gears, not sure if it makes sense to do on helicals or bevels.
Tried it once, need separation of z-tweens. A large helical might need a degree 5 or 6 spline. The chamfer on top is considered a new segment that tries to be degree 5 but gets messed up in optimization. Segment separation and different degrees (n_vert per segment) needed.

## backlash designer class
Backlash is typically something that is 1 thing, but gets represented by many values and dimensions.
Currently defined as module coeff gap. But it could be absolute gap. And users want to know backlash angle.
This could be a class of sorts, define it 1 way, query all other aspects.

## profile modifications, tip relief, gear cut sim 2D
There is a method of noise reduction (I think) that uses a cutter that has 2 segments with slightly different pressure angles.
This needs to be modeled by simulated cut operation - but would be cool.

## worm gear, hypoid gear
Hypoids are the hardest geometry, need simulated 3D cutting procedure. But I haven't seen any other free gear design tool supporting them, so it could give me a boost in users.

## better racks
Racks feel like a tacked-on feature. Need review, better integration.

## Crown gears
A rack, but in a circle?
Need to figure out their geometry.

# Strength calculation

# Efficiency / loss calculation