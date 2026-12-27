Gear pairs
==========

:py:mod:`py_gearworks.pairs` puts two gears of the new engine in mesh. A pair does two
things: it calculates the backlash, and it places one gear on the other. It never changes
the teeth.

::

    GearPair                       gear1, gear2, backlash, ratio
     ├─ CylindricalPair            place()
     ├─ RackPinion                 place_rack(), place_pinion()
     └─ BevelPair                  place()

    Backlash                       any tooth form, read-only
     └─ InvoluteBacklash           adjustable with the center distance

There is one pair class per arrangement of the axes. The tooth form (involute, octoid,
cycloid) is not a reason for another class: ``pairs/tooth_form.py`` reads it from the
tooth sides, checks that the gears fit, and picks the backlash class.

Using a pair
------------

>>> import numpy as np
>>> from py_gearworks.defs import UP
>>> from py_gearworks.pairs import CylindricalPair
>>> from py_gearworks.presets import SpurGear
>>> gear1, gear2 = SpurGear(20, module=2, width=10), SpurGear(40, module=2, width=10)
>>> pair = CylindricalPair(gear1, gear2)

Backlash is one quantity with many views. Setting one of them solves for the center
distance, and the others follow. No gear moves until ``place()`` is called:

>>> pair.backlash.line_of_action = 0.1
>>> round(pair.backlash.center_distance, 4)
60.1449
>>> round(float(np.degrees(pair.backlash.angle2)), 4)
0.1524
>>> pair.place(direction=UP)
>>> round(float(gear2.placement.y), 4)
60.1449

If the center distance is given, the teeth have to be thinner instead. The pair
calculates by how much, and new gears are made with it:

>>> pair.backlash.center_distance = 60.0
>>> thinning = pair.backlash.thinning_for(circumferential=0.1)
>>> round(thinning, 6)
0.025
>>> thinner = SpurGear(40, module=2, width=10, thinning=thinning)
>>> round(CylindricalPair(gear1, thinner).backlash.circumferential, 6)
0.1

The presets have a shortcut, which makes a pair and places the gear it is called on:

>>> gear2.mesh_to(gear1, direction=UP, backlash=0.1)

General and involute backlash
-----------------------------

What holds for every tooth form is the arc gap on the *operating pitch circles*, the ones
that roll on each other. ``Backlash`` calculates it from the tooth thickness, and the play
angles from that.

The rest needs a straight line of action, which only involutes have. ``InvoluteBacklash``
adds the gap along the line of action, the normal gap, and the setters. Cycloid and bevel
gears have only one correct position, so their backlash is set by thinning alone.

Adding a pair or a tooth form
-----------------------------

A new arrangement is a new subclass of ``GearPair``. Its constructor raises an error in
gear terms if the gears can't mesh, and its placement methods build on ``pairs/base.py``:

- ``mesh_yaw`` lines up a tooth with a gap,
- ``aligned_traces`` finds how far helical or spiral teeth have turned where the gears
  meet, and warns if they don't follow each other along the width.

A new tooth form is a branch in ``pairs/tooth_form.py``, with its own mate check.

Test new pairs by contact, like ``tests/test_17_pairs.py``: the actual profiles have to
touch at a ``bias`` of 1 and -1, and be apart between.
