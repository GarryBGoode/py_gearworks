Gear pairs and planetary sets
=============================

A pair in :py:mod:`py_gearworks.pairs` holds the *parameters* of two mating gears, and
generates both gears from them::

    parameters ──► pair ──► gears, backlash, CAD parts

    GearPair                       mesh(), gears(), build_parts(), from_gears()
     ├─ SpurGearPair, HelicalGearPair
     ├─ SpurRackPair, HelicalRackPair
     ├─ SpurRingPair, HelicalRingPair
     ├─ CycloidGearPair, CycloidRingPair
     └─ BevelGearPair

Using a pair
------------

The parameters are the ones of the gear presets. Those that can differ between the gears
take one value for both, or two values:

>>> import numpy as np
>>> from py_gearworks.pairs import SpurGearPair
>>> pair = SpurGearPair((20, 40), module=2, width=10)
>>> pair.width
[10, 10]
>>> parts = pair.build_parts()  # doctest: +SKIP

Parameters can be changed at any time, for both gears or for one of them. Everything is
generated again when it is asked for:

>>> pair.module = 2.5
>>> pair.profile_shift[0] = 0.3
>>> pair.crowning = 0.01
>>> gear1, gear2 = pair.gears()
>>> gear1.nominal.profile_shift, gear2.nominal.profile_shift
(0.3, 0.0)

The generated gears are results. Changing them doesn't change the pair, so take both from
the same call of ``gears()`` to modify them further, e.g. with a paramap. For a variant
next to the original, use ``dataclasses.replace(pair, module=3)`` or ``copy.copy(pair)``.

Parameters are checked when the pair is made, and again whenever the gears are generated.
They are not checked when they are set, because the others may have to change too.

Backlash and center distance
----------------------------

``backlash`` is the arc gap on the operating pitch circles in modules, 0.1 by default.
The same number works for every kind of pair and every module.

Involute gears can be moved apart, so either value can be left open with ``None``:

=============  =================  ====================================================
``backlash``   center_distance    result
=============  =================  ====================================================
None           None               the backlash that ``thinning`` gives
given          None               the center distance follows
None           given              the backlash follows
given          given              the teeth get thinner, the same on both gears
=============  =================  ====================================================

``mesh()`` returns the gears together with the calculated values. Backlash is one quantity
with many views. All of them can be read:

>>> pair = SpurGearPair((20, 40), module=2, width=10)
>>> backlash = pair.mesh().backlash
>>> round(backlash.coefficient, 6), round(backlash.circumferential, 6)
(0.1, 0.2)
>>> round(float(np.degrees(backlash.angle1)), 4), round(backlash.along_line_of_action, 4)
(0.5704, 0.1871)

``backlash_type`` selects the one that ``backlash`` prescribes, e.g. 1 degree of play on
gear 1:

>>> pair.backlash, pair.backlash_type = np.radians(1), "angle1"
>>> round(pair.mesh().backlash.coefficient, 4)
0.1759

With a fixed center distance the teeth get thinner for it:

>>> pair.center_distance = 60
>>> mesh = pair.mesh()
>>> round(float(np.degrees(mesh.backlash.angle1)), 6)
1.0
>>> round(float(mesh.gear1.nominal.thinning), 6)
0.043633

Cycloid and bevel gears have only one correct position. Their pairs have no
``center_distance``, and reach the backlash with thinner teeth.

Contact
-------

``transverse_contact_ratio`` is the average number of tooth pairs in contact, in one
section: the angle the gears turn while two teeth touch, over the angle of one tooth. This
works for every tooth form.

>>> pair = SpurGearPair((20, 40), module=2, backlash=None)
>>> round(pair.transverse_contact_ratio(), 3)
1.635
>>> from py_gearworks.pairs import BevelGearPair, CycloidGearPair
>>> round(BevelGearPair((20, 40), module=2, width=8).transverse_contact_ratio(), 3)
1.707
>>> cycloid = CycloidGearPair((20, 40), module=2, rolling_radius=5)
>>> round(cycloid.transverse_contact_ratio(), 3)
1.777

The flanks are measured on the finished profile, so fillets, chamfers and undercut count.
The teeth are taken as rigid and aligned: crowning along the width doesn't lower it. The
overlap of helical teeth along the width is not included yet.

Two curves describe where the teeth touch, one for each side of the teeth. Both are on the
object that ``mesh()`` returns:

- ``path_of_contact()`` is where they really touch.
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

(*Line of contact* is something else: the line along the width where two flanks touch at
one moment. The old ``generate_line_of_contact`` is the path of contact.)

``build_contact_curves()`` makes labelled build123d curves of them, together with the tip,
pitch, root and base circles of both gears:

>>> show(pair.build_contact_curves(w=1), *pair.build_parts())  # doctest: +SKIP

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
>>> pair = SpurRingPair((20, 60), module=2, width=10, backlash=None)
>>> distances = []
>>> for pair.backlash in (0, 0.05, 0.1):
...     distances.append(round(pair.mesh().backlash.center_distance, 2))
>>> distances
[40.0, 39.86, 39.72]

With few teeth of difference, the tips of the pinion hit the tips of the ring beside the
mesh. This gives a warning. For cycloids the limit is exact: the two rolling radii can add
up to at most the center distance.

Planetary sets
--------------

A set works like a pair, with the parameters of three gears: sun, planet, ring::

    PlanetarySet                   mesh(), gears(), build_parts(), speeds(), ratio()
     ├─ SpurPlanetarySet, HelicalPlanetarySet
     └─ CycloidPlanetarySet

>>> from py_gearworks.pairs import SpurPlanetarySet
>>> planetary = SpurPlanetarySet((20, 20, 60), module=2, width=10, number_of_planets=4)
>>> planetary.profile_shift = (0.2, 0, -0.2)
>>> sun, planets, ring = planetary.gears()
>>> len(planets)
4

A planet only fits at ``z_sun + z_ring`` places around the sun. The planets go to the ones
closest to even spacing:

>>> np.degrees(planetary.planet_angles()).round(2).tolist()
[0.0, 90.0, 180.0, 270.0]
>>> planetary.number_of_planets = 3
>>> np.degrees(planetary.planet_angles()).round(2).tolist()
[0.0, 121.5, 238.5]

``speeds`` calculates all speeds from two of them, ``ratio`` is the short form for a fixed
member. Speeds are signed:

>>> planetary.speeds(sun=1000, ring=0).carrier
250.0
>>> planetary.ratio(driver="sun", driven="ring", fixed="carrier")
-3.0

Both meshes share one center distance, so it can't set the backlash of both. By default it
is where the two are equal, and the teeth of all gears get thinner for ``backlash``. If the
tooth counts don't add up (``z_ring = z_sun + 2 z_planet``), involute gears need profile
shifts to make up for it: ``x_sun + 2 x_planet + x_ring`` has to be about
``(z_ring - z_sun) / 2 - z_planet``. A cycloid set needs the exact tooth counts.

The mesh of a set is a ``PlanetaryMesh``. It has two ``CylindricalMesh`` objects,
``sun_planet`` and ``planet_ring``, with their backlash. The formulas for speeds and
positions are in :py:mod:`py_gearworks.gearmath.planetary`.

From existing gears
-------------------

``from_gears`` reads the nominal parameters of two presets. The gears are not changed or
kept, and the teeth stay as they are unless a ``backlash`` is given:

>>> from py_gearworks.presets import SpurGear
>>> gear1, gear2 = SpurGear(20, module=2, width=10), SpurGear(40, module=2, width=10)
>>> pair = SpurGearPair.from_gears(gear1, gear2, backlash=0.1)

To place just one gear on another, the presets have a shortcut. It moves the gear it is
called on. Its ``backlash`` is a real length along the line of action, not the coefficient
of the pairs:

>>> gear2.mesh_to(gear1, backlash=0.1)

How it works: ``mesh/``
-----------------------

:py:mod:`py_gearworks.mesh` does the calculations on two finished gears, of any origin. It
never changes or moves them. The pairs and ``mesh_to`` are built on it, and it can be used
directly for gears made from engine parts::

    GearMesh                       gear1, gear2, backlash,
     │                             transverse_contact_ratio(), path_of_contact(),
     │                             line_of_action()
     ├─ CylindricalMesh            mating_placement(), also with a ring
     ├─ RackMesh                   mating_rack_placement(), mating_pinion_placement()
     └─ BevelMesh                  mating_placement()

    PlanetaryMesh                  planet_placements(), ring_placement()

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

Rings have a negative pitch radius (and tooth pitch angle) in the calculations, as in the
engine. With that, most formulas are the same as for external gears.

Adding a pair
-------------

A pair is a mutable dataclass, a subclass of ``GearPair``:

- ``GEARS`` and ``MESH`` are the preset classes it generates and the mesh class.
- Fields declared as ``PerGear`` have a value for each gear. ``SHARED`` and ``OPPOSITE``
  list the fields with the same value, or with opposite signs on gear 2. These all go to
  the preset parameters with the same name.
- Parameters that only exist on the pair (shaft angle, rolling circles) are translated in
  ``_gear_parameters``, and back in ``_read_nominals`` for ``from_gears``.

A new arrangement of axes needs a new ``GearMesh`` first, with an error in gear terms if
the gears can't mesh. Its placement builds on ``mesh/base.py``:

- ``mesh_yaw`` lines up a tooth with a gap,
- ``aligned_traces`` finds how far helical or spiral teeth have turned where the gears
  meet, and warns if they don't follow each other along the width.

A new tooth form is a branch in ``mesh/tooth_form.py``, with its own mate check, and a
theoretical path in ``mesh/contact.py``.

Test new meshes by contact, like ``tests/test_17_mesh.py``: the actual profiles have to
touch at a ``bias`` of 1 and -1, and be apart between.
