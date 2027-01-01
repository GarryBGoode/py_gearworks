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

## Standard gear frames and orientation
### Coordinate frames
- **unit frame**: Origin at the gear pitch point on tooth index 0, tooth index 0 is aligned in the XZ plane, gear teeth are drawn towards +Y. For flat 2D gear, tooth 0 lies on X axis. For bevel gears, spherical center is above or below the gear-center in Z direction, thus the h-direction tangent at the pitch point in the origin does not align with X axis, but it is in the XZ plane. The pitch curve's tangent at the origin aligns with Y axis. Unit-module lengths. Lowest level frame, used as common ground for racks, incomplete or complete gear-arcs, both outside and inside ring types.
- **center frame**: Unit frame shifted to the pitch circle center (no shift for racks). Used for scaling and placing a finished GearSection. Spherical center of bevel gears lies on the Z axis.
- **gear frame**: center frame of the base GearSection of a Gear, the one the width law modifies. The base itself is not placed or scaled. Sections along the width (w) may be moved and scaled relative to it. Used for stacking sections for spline conversion.
- **world frame** User-level world frame with real lengths. Gears are scaled by module, then placed here.
- **hpv coordinates** Natural coordinates of a gear, in which every gear looks like a rack. Based on unit module and appropriate polar coordinate transform. 'h' represents height, as in tooth-height. Zero on the pitch curve. 'p' represents pitch, arc-length on the pitch circle, at any h. Standard tooth repetition length in p is pi. 'v' represents vertical, or normal. The direction perpendicular to the local surface of the GearSection. For spur gears, 'v' is aligned with Z axis, for conventional bevel gears, 'v' aligns with spherical center. As a coordinate, 'v' is the distance off a carrier surface: within a section, off its own carrier (0 on the surface); along the face width, off the base section's carrier, in the gear frame. The latter is the length counterpart of 'w': v = w * b / m for a plain extrusion or cone (ENGINE_DESIGN 4.5).

### Convention for tooth curves and profiles
Primary tooth side is below the X axis in unit frame, secondary side is above.
Standard gear profile order: primary side (root to tip), addendum, secondary side (tip to root), dedendum to the next tooth.
Teeth are counted towards +p: anti-clockwise for external gears, clockwise for inside rings, +Y for racks.
So the primary side is always the -p side of a tooth.

In a mesh, primary sides only touch primary sides, and secondary ones secondary ones: two teeth that face each other are turned by half a turn, which swaps left and right for both. This holds for external pairs, rings, racks and bevels. It would be the other way around if one gear was upside down, which the meshes don't allow. Curves of a mesh that come in twos (e.g. path of contact) are in the order primary, secondary.
A bias of 1 makes the primary sides touch, -1 the secondary ones. So 1 moves gear 2 towards its own -p.

### Convention for motion
Base case: all gear axes stand still. In a planetary set that means the carrier. Contact, phases and the path of contact are calculated in this case.
The motion is one number then, `turn`, in tooth pitches: every gear turns by the same number of teeth around its own axis, a rack moves along its teeth. Mating gears go in opposite p directions, so with a positive `turn` the first gear (pinion, sun) and a ring of a planetary set go towards +p, gear 2 of a pair and the planets towards -p.
Special cases (fixed rack, fixed ring or sun, a gear that rolls around another one) are the same motion, followed by a rigid transform of the whole pair or set that undoes the motion of the fixed part. `turn` stays the motion relative to the axes.

### Convention for 3D gear construction
Gears in 3D are described as GearSections (2-dimensional gear surfaces) lofted or extruded while their parameters (may) vary.
The running variable 'w' is used for expressing functions of parameter-variation along the loft.
'w' is derived from 'width' or 'width-law'. For example, helical gears modify yaw angle as a function of 'w'.
However, 'w' is not the actual width of a gear, 'w' is in the range of [0,1].
The range is nominal and not enforced: sections and anchors outside of it continue the gear past its end faces.
w=0 is the -Z end of the gear.


## Bevel gears, conics
On user level, cone_angle parameter is used.
gamma is the half-cone angle, gamma = cone_angle/2.
- gamma=0 means straight or cylindrical gear
- gamma=PI/4 (45deg): typical miter gear pair, 90 deg bevel gear pair without speed change
- gamma=PI/2 (90deg): flat / crown gear
- gamma>PI/2: keeps going, turns inwards, sort of inside-ring-bevel
- gamma<0: similar to normal bevel, but points down, spherical center is in -Z

Standard bevel position:
- spherical center in +Z direcion, on Z axis (for positive gamma)
- Pitch circle of bottom segment in XY plane
- Tooth 0 center-plane in XZ plane

Height / width:
- height parameter is understood as face width. When user adds the same height parameter for 2 bevels, they shall mesh properly with equal tooth or face width.

## Module
Module should act as a scaling factor of 2D gear profile. Parameters that modify tooth flank should be defined as module coefficient.(addendum, dedendum, root fillet radius... coefficients)
Gear height (or face width) is not module coefficient, it is literal distance.
Features that don't neatly align with these can either be module coefficient or literal, but should always be well documented.
Module should be a surface-level parameter close to the user, under the hood, things should be literal (math focused).