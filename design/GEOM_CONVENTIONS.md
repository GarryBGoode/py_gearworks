# GEOM CONVENTIONS
Definitions and choices used inside the project: naming, orientation, units, how parameters are represented. They're here to help developers read and reason about the core code.

The public API follows user expectations instead, and may differ. For example, users pass the full cone_angle, while internals work with the half-cone angle gamma. Where the two differ, the translation happens at the API boundary and the docstring says so.

Many of these choices are historical. Keeping and documenting them is cheaper than changing them, but they're open to revision.

## Common terms
alpha: pressure angle
beta: helix angle
gamma: half-cone angle

_a : addendum related
_d : dedendum related
_o : outside ring (or inside ring) related
_x : profile shift related

RIGHT: X direction unit vector
UP: Y direction unit vector
OUT: Z direction unit vector
LEFT, DOWN, IN: negative X, Y, Z unit vectors

## Units
Radians are preferred over degrees.
Distances are unitless (for now).

## Standard gear orientation
2D gear segments lie on XY plane, extruded in Z direction.
In default construction orientation:
- Tooth 0 lies on the X line. Reference line (center line) of tooth on X axis.
- Primary tooth flank lies under the X line. Secondary tooth flank (if symmetric) is mirrored around X axis, lies above X line.
- Standard tooth profile segment has full dedendum section below X line. Addendum section connects the 2 tooth flanks. Standard tooth profile starts with the lower end of dedendum, progresses through dedendum, primary flank, addendum arc, secondary flank. Secondary flank is not only mirrored from primary, also reversed to keep continuity.
- Tooth counting procedes anti-clockwise (positive rotation) from tooth 0.

## Bevel gears, conics
On user level, cone_angle parameter is used.
gamma is the half-cone angle, gamma = cone_angle/2.
- gamma=0 means straight or cylindrical gear
- gamma=PI/4 (45deg): typical miter gear pair, 90 deg bevel gear pair without speed change
- gamma=PI/2 (90deg): flat / crown gear
- gamma>PI/2: keeps going, turns inwards, sort of inside-ring-bevel
- gamma<0: similar to normal bevel, but points down, spherical center is in -Z

Standard bevel position:
- spherical center in +Z direcion, on Z axis
- Pitch circle of bottom segment in XY plane
- Tooth 0 center-plane in XZ plane

Height / width:
- height parameter is understood as face width. When user adds the same height parameter for 2 bevels, they shall mesh properly with equal tooth or face width.

## Module
Module should act as a scaling factor of 2D gear profile. Parameters that modify tooth flank should be defined as module coefficient.(addendum, dedendum, root fillet radius... coefficients)
Gear height (or face width) is not module coefficient, it is literal distance.
Features that don't neatly align with these can either be module coefficient or literal, but should always be well documented.
Module should be a surface-level parameter close to the user, under the hood, things should be literal (math focused).