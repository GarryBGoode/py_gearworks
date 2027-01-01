Gear pairs and planetary sets
=============================

A pair in :py:mod:`py_gearworks.pairs` holds the *parameters* of two mating gears, and
generates both gears from them::

    parameters ──► pair ──► gears, backlash, CAD parts

    GearPair                       targets, ratio, thinning, backlash, contact,
     │                             gears(), build_parts(), from_gears()
     ├─ SpurGearPair, HelicalGearPair                 also center_distance,
     ├─ SpurRingPair, HelicalRingPair                 working_pressure_angle
     ├─ SpurRackPair, HelicalRackPair                 the same, travel_per_turn
     ├─ CycloidGearPair, CycloidRingPair              also center_distance
     └─ BevelGearPair                                 also cone_angles

The inputs are in ``pair.targets``. Everything else on a pair is a result, which can only be
read. The planetary sets work the same way, see below.

Using a pair
------------

The parameters are the ones of the gear presets. Those that can differ between the gears
take one value for both, or two values:

>>> import numpy as np
>>> from py_gearworks.pairs import SpurGearPair
>>> pair = SpurGearPair((20, 40), module=2, width=10)
>>> pair.targets.width
[10, 10]
>>> parts = pair.build_parts()  # doctest: +SKIP

The parts are labelled ``gear1`` and ``gear2``, which is how viewers and the animations of
``ocp_vscode`` find them. ``build_parts(labels=("pinion", "wheel"))`` gives them other names.
A gear built on its own gets its type and tooth number, e.g. ``spur_gear_z20``, or the
``label`` given to ``build_part``.

``animate_gears`` turns them in ``ocp_vscode``, one tooth per second. It finds the gears by
their labels, and works for planetary sets too:

>>> from py_gearworks.output.animation import animate_gears
>>> show(*parts)  # doctest: +SKIP
>>> animation = animate_gears(pair)  # doctest: +SKIP

Parameters can be changed at any time, for both gears or for one of them. Results follow
when they are read:

>>> pair.targets.module = 2.5
>>> pair.targets.profile_shift[0] = 0.3
>>> pair.targets.crowning = 0.01
>>> round(pair.center_distance, 4)
75.7214
>>> gear1, gear2 = pair.gears()
>>> gear1.nominal.profile_shift, gear2.nominal.profile_shift
(0.3, 0.0)

The generated gears are results. Changing them doesn't change the pair, so take both from
the same call of ``gears()`` to modify them further, e.g. with a paramap. For a variant
next to the original, use ``copy.copy(pair)``.

Parameters are checked when the pair is made, and again whenever the gears are generated.
They are not checked when they are set, because the others may have to change too.

Backlash and center distance
----------------------------

``backlash`` is the arc gap on the operating pitch circles in modules, 0.1 by default.
The same number works for every kind of pair and every module.

Numbers are kept as they are, and ``None`` is calculated. Involute gears can be moved
apart, so either value can be left open:

=============  =================  ====================================================
``backlash``   center_distance    result
=============  =================  ====================================================
None           None               the backlash that ``thinning`` gives
given          None               the center distance follows
None           given              the backlash follows
given          given              the profile shifts that are ``None`` follow. Without
                                  any, the teeth get thinner where ``thinning`` is
                                  ``None``
=============  =================  ====================================================

By default, ``thinning`` is 0.025: the teeth are thinner by as much as the default backlash
needs at the nominal center distance. It is a number like any other. For another
``backlash`` the gears move, unless ``thinning`` is ``None`` and ``center_distance`` is
given.

Backlash is one quantity with many views. All of them can be read:

>>> pair = SpurGearPair((20, 40), module=2, width=10)
>>> backlash = pair.backlash
>>> round(backlash.coefficient, 6), round(backlash.circumferential, 6)
(0.1, 0.2)
>>> round(float(np.degrees(backlash.angle1)), 4), round(backlash.along_line_of_action, 4)
(0.573, 0.1879)

``backlash_type`` selects the one that ``backlash`` prescribes, e.g. 1 degree of play on
gear 1:

>>> pair.targets.backlash, pair.targets.backlash_type = np.radians(1), "angle1"
>>> round(pair.backlash.coefficient, 4)
0.1751

With a fixed center distance the teeth get thinner for it:

>>> pair.targets.center_distance, pair.targets.thinning = 60, None
>>> round(float(np.degrees(pair.backlash.angle1)), 6)
1.0
>>> round(pair.thinning[0], 6)
0.043633

Teeth only get thinner. If they are too thin already, that is an error, and a profile
shift is the way to make them thicker. ``None`` calculates it:

>>> pair = SpurGearPair(  # doctest: +ELLIPSIS
...     (20, 40), module=2, center_distance=61, backlash=0.05, thinning=0
... )
Traceback (most recent call last):
...
ValueError: A backlash of 0.05 (coefficient) doesn't fit the other parameters: ...
>>> pair = SpurGearPair(
...     (20, 40),
...     module=2,
...     center_distance=61,
...     backlash=0.05,
...     thinning=0,
...     profile_shift=(None, 0),
... )
>>> round(pair.profile_shift[0], 4), pair.profile_shift[1], pair.thinning
(0.4622, 0, (0, 0))

Cycloid and bevel gears have only one correct position. Their targets have no
``center_distance``, and they reach the backlash with thinner teeth, on the gears with
``thinning`` None. Their backlash has no
length along the line of action, only the values that every tooth form has.

Contact
-------

The transverse contact ratio is the average number of tooth pairs in contact, in one
section: the angle the gears turn while two teeth touch, over the angle of one tooth. This
works for every tooth form.

>>> pair = SpurGearPair((20, 40), module=2, thinning=0, backlash=0)
>>> round(pair.contact.transverse_ratio(), 3)
1.635
>>> from py_gearworks.pairs import BevelGearPair, CycloidGearPair
>>> round(BevelGearPair((20, 40), module=2, width=8).contact.transverse_ratio(), 3)
1.707
>>> cycloid = CycloidGearPair((20, 40), module=2, rolling_radius=5)
>>> round(cycloid.contact.transverse_ratio(), 3)
1.777

The flanks are measured on the finished profile, so fillets, chamfers and undercut count.
The teeth are taken as rigid and aligned: crowning along the width doesn't lower it.

On helical and spiral teeth the contact starts at one end of the width and ends at the other.
The overlap ratio is how many teeth they turn by along the common width, and the total contact
ratio is the sum of both:

>>> from py_gearworks.pairs import HelicalGearPair
>>> helical = HelicalGearPair((20, 40), module=2, width=20, helix_angle=np.radians(20))
>>> round(helical.contact.overlap_ratio(), 3)
1.089
>>> total = helical.contact.transverse_ratio() + helical.contact.overlap_ratio()
>>> bool(np.isclose(helical.contact.total_ratio(), total))
True

The two halves of herringbone teeth touch at the same time, so only one half counts.

Two curves describe where the teeth touch, one for each side of the teeth. Both are on
``pair.contact``:

- ``path()`` (``path_of_contact()`` on the mesh) is where they really touch.
- ``line_of_action()`` is the theoretical line of involute teeth, from one base circle to
  the other. The path of contact is a part of it.

================== ============================ =======================================
tooth form         path of contact              contact ratio
================== ============================ =======================================
involute           line                         length / base pitch
cycloid            arcs of both rolling circles length / circular pitch
octoid             figure-eight on the sphere   roll angle / tooth pitch angle
spherical involute great circle arc             length / base pitch, on the sphere
================== ============================ =======================================

(A *contact line* is something else: the line along the width where two flanks touch at
one moment, see below. The old ``generate_line_of_contact`` is the path of contact.)

Where the teeth are on that path now is in ``crossings()``, for the gears in their current
places. A *crossing* is where the flank of one gear crosses the path. It is a contact only if
the flank of the other gear is there too, so each gear has its own, and ``gap`` is the distance
between them. ``points()`` has only the ones that touch:

>>> touching = SpurGearPair((20, 40), module=2, width=10, backlash=0.1, bias=1)
>>> crossing_side = touching.contact.crossings().primary
>>> crossing_side.gear1.points.shape == (len(crossing_side.gap), 3)
True
>>> len(touching.contact.points().primary), len(touching.contact.points().secondary)
(2, 0)

A row is a pair of facing teeth, in the order from the root to the tip of gear 1. If only one
of the two gears reaches the path there, the other one has NaN.

The *phase* is the position on the path: how many tooth pitches the gears turn while a contact
moves there from the pitch point. ``phase_range()`` has the two ends of the path, and its
length is the transverse contact ratio. To bring a contact to a phase, here to the end of the
path, turn the gears:

>>> start, end = touching.contact.phase_range().primary
>>> turn = (end + crossing_side.phase_offset) * crossing_side.turn_per_phase
>>> phases = touching.turned(turn).contact.crossings().primary.gear1.phase
>>> bool(np.isclose(phases, end).any())
True

The points of all sections together are lines along the width. ``lines()`` has the contact
lines, where the teeth touch now, and ``crossing_lines()`` the crossings of every tooth of each
gear. On involute cylindrical gears they are straight. On helical ones they are tilted, and
they start or end inside the width, where the teeth reach the end of the path:

>>> helical = HelicalGearPair(
...     (20, 40), module=2, width=20, helix_angle=np.radians(20), bias=1
... )
>>> [round(float(line.length), 2) for line in helical.contact.lines().primary]
[0.51, 19.91, 10.99]
>>> show(helical.build_contact_lines(), *helical.build_parts())  # doctest: +SKIP

Crowned teeth only touch at a point, so their line is very short. With a ``tolerance``, as
in ``lines(tolerance=0.005)``, a gap of up to 5 microns counts as contact too.

``contact.curves()`` has the paths together with the tip, pitch, root, outside and base circles of
both gears, by name. A single gear has ``circles()``:

>>> pair = SpurGearPair((20, 40), module=2, width=10)
>>> curves = pair.contact.curves(0)
>>> round(float(curves.circles[1].tip.radius), 6)
42.0
>>> path = curves.common.path_of_contact[0]
>>> gear1, gear2 = pair.gears()
>>> round(float(gear1.circles(0).root.radius), 6)
17.6

``outside`` is the end of the body on the other side of the teeth: the outer circle of a
ring, the back of a rack, the edge of the flat end face of a bevel gear. Other gears have
no edge there, but they have the circle.

``common.operating_pitch`` has the two circles that roll on each other. They touch at the
pitch point, so their radii add up to the center distance. They differ from the reference
pitch circles if the center distance does:

>>> shifted = SpurGearPair((20, 40), module=2, profile_shift=(0.3, 0.2), backlash=None)
>>> circle1, circle2 = shifted.contact.curves().common.operating_pitch
>>> bool(np.isclose(circle1.radius + circle2.radius, shifted.center_distance))
True
>>> round(float(circle1.radius), 3), round(float(shifted.gears()[0].pitch_radius()), 3)
(20.316, 20.0)

``build_contact_curves()`` and ``build_circles()`` have the same structure with build123d
objects. ``compound()`` puts all of them in one:

>>> edge = pair.build_contact_curves(0).circles[1].tip
>>> round(edge.radius, 6)
42.0
>>> show(pair.build_contact_curves(1).compound(), *pair.build_parts())  # doctest: +SKIP

Turning the gears
-----------------

Normally the axes of the gears stand still, in a planetary set that is the carrier. Their
motion is one number then, the ``turn``: every gear turns by the same number of teeth, and a
rack moves by as many pitches. ``turned`` gives a copy of the pair or set after that:

>>> pair = SpurGearPair((20, 40), module=2)
>>> gear1, gear2 = pair.turned(5).gears()  # a quarter turn of gear 1
>>> round(float(np.degrees(gear1.placement.yaw)), 6)
90.0

If something else stands still, the whole pair is moved back by as much as that part has moved.
So the other parts move around it, and the teeth stay in mesh. With a fixed rack the pinion
rolls along it, and with a fixed ring the planets go around the sun:

>>> from py_gearworks.pairs import SpurPlanetarySet
>>> planetary = SpurPlanetarySet((20, 20, 60), module=2)
>>> sun, planets, ring = planetary.turned(5, fixed="ring").gears()
>>> float(np.round(np.degrees(np.arctan2(*planets[0].center[1::-1])), 6))  # the carrier
30.0

The ``turn`` is always measured with standing axes. Here that is 90° for the sun relative to
the carrier, which has turned by 30°, so the sun has turned by 120° in total.

Results like the backlash, the contact ratio and the phases don't depend on what is fixed. The
path of contact only stands still together with the axes.

``turn`` is also an input in ``targets``, measured from ``placement``. ``turned(fixed=...)``
changes ``placement`` and ``direction`` too.

Ring gears
----------

The ring presets are ``SpurRingGear``, ``HelicalRingGear`` and ``CycloidRingGear``. Their
parameters are seen from the teeth of the ring, so they mean the same as on other gears:

- The addendum points inwards, the dedendum outwards. ``rim_thickness`` is the material
  outside of the dedendum.
- A positive ``profile_shift`` moves the teeth inwards and makes them thicker. Shifts that
  add up to 0 keep the center distance of a pair. The old ring gears have the opposite
  sign.
- ``helix_angle`` is the hand of the teeth: a ring and its pinion have the same.

In a ring pair the pinion is gear 1. ``direction`` points from its center to the center of
the ring, so the teeth meet on the other side. The backlash grows when the center distance
gets *smaller*:

>>> from py_gearworks.pairs import SpurRingPair
>>> pair = SpurRingPair((20, 60), module=2, width=10, thinning=0)
>>> distances = []
>>> for pair.targets.backlash in (0, 0.05, 0.1):
...     distances.append(round(pair.center_distance, 2))
>>> distances
[40.0, 39.86, 39.72]

With few teeth of difference, the tips of the pinion hit the tips of the ring beside the
mesh. This gives a warning. For cycloids the limit is exact: the two rolling radii can add
up to at most the center distance.

Planetary sets
--------------

A set works like a pair, with the inputs of three gears: sun, planet, ring::

    PlanetarySet                   targets, sun_planet, planet_ring, center_distance,
     │                             thinning, planet_angles, max_number_of_planets,
     │                             planet_play, speeds(), ratio(), gears(), build_parts()
     ├─ SpurPlanetarySet, HelicalPlanetarySet
     └─ CycloidPlanetarySet

>>> from py_gearworks.pairs import SpurPlanetarySet
>>> planetary = SpurPlanetarySet((20, 20, 60), module=2, width=10, number_of_planets=4)
>>> planetary.targets.profile_shift = (0.2, 0, -0.2)
>>> sun, planets, ring = planetary.gears()
>>> len(planets)
4

The built parts are labelled ``sun``, ``planet1``, ``planet2``... and ``ring``.

A planet only fits at ``z_sun + z_ring`` places around the sun. The planets go to the ones
closest to even spacing:

>>> np.degrees(planetary.planet_angles).round(2).tolist()
[0.0, 90.0, 180.0, 270.0]
>>> planetary.targets.number_of_planets = 3
>>> np.degrees(planetary.planet_angles).round(2).tolist()
[0.0, 121.5, 238.5]

``speeds`` calculates all speeds from two of them, ``ratio`` is the short form for a fixed
member. Speeds are signed:

>>> planetary.speeds(sun=1000, ring=0).carrier
250.0
>>> planetary.ratio(driver="sun", driven="ring", fixed="carrier")
-3.0

Both meshes share one center distance, so it can't set the backlash of both. By default it
is where the two are equal, and the teeth of the gears with ``thinning`` None get thinner
for ``backlash``. If the tooth counts don't add up (``z_ring = z_sun + 2 z_planet``), involute gears need profile
shifts to make up for it: ``x_sun + 2 x_planet + x_ring`` has to be about
``(z_ring - z_sun) / 2 - z_planet``. A cycloid set needs the exact tooth counts.

A profile shift of ``None`` is calculated for ``backlash`` instead, without thinner teeth.
If several are ``None``, they get the same value:

>>> uneven = SpurPlanetarySet((8, 33, 75), module=2, backlash=0, profile_shift=(None, 0, 0))
>>> [round(shift, 3) for shift in uneven.profile_shift]
[0.543, 0, 0]
>>> uneven.targets.profile_shift = None
>>> [round(shift, 3) for shift in uneven.profile_shift]
[0.124, 0.124, 0.124]

``sun_planet`` and ``planet_ring`` have the results of the two meshes, for the first planet.
The names are the ones of a pair:

>>> round(planetary.sun_planet.backlash.normal, 4)
0.1861
>>> round(planetary.planet_ring.contact.transverse_ratio(), 3)
1.861
>>> show(planetary.sun_planet.build_contact_curves(1).compound())  # doctest: +SKIP

``bias`` turns every planet around its own axis, while the sun, the ring and the carrier stay
in place. At 1 the primary flanks of the planets touch, at -1 the secondary ones, so the backlash can be measured between the flanks
on the other side of the teeth in a CAD viewer. With profile shifts the play of a planet can
be slightly different at the sun and at the ring. It stops at the smaller one,
``planet_play``.

In ``mesh/`` a set is a ``PlanetaryMesh``, with two ``CylindricalMesh`` objects. The formulas for speeds and
positions are in :py:mod:`py_gearworks.gearmath.planetary`.

From existing gears
-------------------

``from_gears`` reads the nominal parameters of two presets. The gears are not changed or
kept, and the teeth stay as they are unless a ``backlash`` is given:

>>> from py_gearworks.presets import SpurGear
>>> gear1, gear2 = SpurGear(20, module=2, width=10), SpurGear(40, module=2, width=10)
>>> pair = SpurGearPair.from_gears(gear1, gear2, backlash=0.1)

To place just one gear on another, the presets have a shortcut. It moves the gear it is
called on. Its ``backlash`` is the module coefficient that the pairs have by default, for
the play on the operating pitch circles:

>>> gear2.mesh_to(gear1, backlash=0.1)

How it works: ``mesh/``
-----------------------

:py:mod:`py_gearworks.mesh` does the calculations on two finished gears, of any origin. It
never changes or moves them. The pairs and ``mesh_to`` are built on it, and it can be used
directly for gears made from engine parts::

    GearMesh                       gear1, gear2, backlash,
     │                             transverse_contact_ratio(), overlap_ratio(),
     │                             total_contact_ratio(), path_of_contact(),
     │                             phase_range(), crossings(), contact_points(),
     │                             crossing_lines(), contact_lines(),
     │                             line_of_action(), operating_pitch_circles()
     ├─ CylindricalMesh            mating_placement(), also with a ring
     ├─ RackMesh                   mating_rack_placement(), mating_pinion_placement()
     └─ BevelMesh                  mating_placement()

    PlanetaryMesh                  planet_placements(), ring_placement(), planet_play

    Backlash                       any tooth form, read-only
     └─ InvoluteBacklash           adjustable with the center distance

There is one mesh class per arrangement of the axes. The tooth form (involute, octoid,
cycloid) is not a reason for another one: ``mesh/tooth_form.py`` reads it from the tooth
sides, checks that the gears fit, and picks the backlash class.

What holds for every tooth form is the arc gap on the *operating pitch circles*, the ones
that roll on each other. ``Backlash`` calculates it from the tooth thickness, and the play
angles from that. The rest needs a straight line of action, which only involutes have:
``InvoluteBacklash`` adds the gap along the line of action, the normal gap, and setters
that solve for the center distance.

``mesh/contact.py`` finds the path of contact. Every tooth form has a theoretical path,
long enough for any flank. It is trimmed where the flank of either gear ends, by height, so
fillets and undercut need no special treatment. The gears have to be in their places.
A wrong center distance gives a warning, and the contact at the distance of the mesh.

``mesh/crossings.py`` finds the teeth on that path. It measures the flank of tooth 0 on the
profile at ``w``, which gives its phase, and the other teeth are whole pitches away. Bias,
crowning, end chamfers and different widths are all in that one measurement.

``mesh/lines.py`` follows the crossings along the width. The turn of the helix is calculated at
every ``w``. What crowning and end chamfers add to it, and how far the flanks reach, comes from
a few measured sections between two stations of the width laws. A line is where a tooth is on
its flank, and for a contact line also where the gap is zero.

Rings have a negative pitch radius (and tooth pitch angle) in the calculations, as in the
engine. With that, most formulas are the same as for external gears.

Adding a pair
-------------

A pair has two classes. ``...Targets`` is a mutable dataclass with the inputs, a subclass of
``PairTargets``. It generates the gears:

- ``GEARS`` and ``MESH`` are the preset classes it generates and the mesh class.
- Fields declared as ``PerGear`` have a value for each gear. ``SHARED`` and ``OPPOSITE``
  list the fields with the same value, or with opposite signs on gear 2. These all go to
  the preset parameters with the same name.
- Parameters that only exist on the pair (shaft angle, rolling circles) are translated in
  ``_gear_parameters``, and back in ``_read_nominals`` for ``from_gears``.
- ``_place`` puts both gears in their places.

``...Pair`` is a subclass of ``GearPair``, or of ``InvolutePair``, which adds the center
distance and more views of the backlash. It names its targets class in ``TARGETS``, and
takes the signature of its constructor from there with ``inputs_of``. Results that only
this pair has are properties, which read them from ``_mesh``.

Describe each input in the docstring under its field, and nowhere else. Then run
``python scripts/sync_parameter_docs.py``: it writes the ``Parameters`` sections of the pair
(in full) and of its targets class (first sentences, shown by IDEs when hovering over a
call of the pair). A test fails if they are out of date.

A new arrangement of axes needs a new ``GearMesh`` first, with an error in gear terms if
the gears can't mesh. Its placement builds on ``mesh/base.py``:

- ``mesh_yaw`` lines up a tooth with a gap,
- ``aligned_traces`` finds how far helical or spiral teeth have turned where the gears
  meet, and warns if they don't follow each other along the width.

A new tooth form is a branch in ``mesh/tooth_form.py``, with its own mate check, and a
theoretical path in ``mesh/contact.py``.

Test new meshes by contact, like ``tests/test_17_mesh.py``: the actual profiles have to
touch at a ``bias`` of 1 (primary flanks) and -1 (secondary ones), and be apart between.
