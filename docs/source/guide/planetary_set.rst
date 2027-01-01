Planetary set
=============

A sun gear in the middle, planets around it, and a ring around them. The planets are held by a
carrier, which is not a gear, so it is not part of the set.

.. image:: ../assets/guide/13_planetary_set.svg
   :align: center
   :width: 65%
   :alt: A planetary set with four planets

.. literalinclude:: ../../../examples/guide/13_planetary_set.py
   :language: python

It prints:

.. code-block:: text

   Center distance: 42.000 mm
   Largest number of planets: 6
   Sun to carrier, fixed ring: 3.500
   Sun to ring, fixed carrier: -2.500
   Speed of the carrier: 285.7 rpm
   Speed of the planets: -666.7 rpm
   Angles of 4 planets: [  0.  90. 180. 270.]
   Angles of 5 planets: [  0.    72.86 145.71 214.29 287.14]

Choosing the numbers of teeth
-----------------------------

**The planets have to fit between the sun and the ring.** The pitch circles touch if the ring has
as many teeth as the sun and two planets:

.. math::

   z_{ring} = z_{sun} + 2 \, z_{planet} = 24 + 2 \cdot 18 = 60

Other numbers are possible within limits, see :doc:`planetary_profile_shift`.

**The planets can only be evenly spaced if** :math:`z_{sun} + z_{ring}` **can be divided by the
number of planets.** It is 84 here, so 3, 4 and 6 planets are fine. With 5 planets the teeth don't
fit at exactly 72 degrees. The set puts them at the closest places where they do, without a
warning. The forces on the sun are not balanced then, so check
:py:attr:`~py_gearworks.pairs.planetary.SpurPlanetarySet.planet_angles`.

**The ratio depends on the sun and the ring**, not on the planets. With a fixed ring it is
1 + 60 / 24 = 3.5.

What to notice
--------------

- **The ratio is the turns of the driver for one turn of the driven part.** Negative means that
  they turn in opposite directions.
- **The speed of the planets is seen from outside.** For their bearings, the speed relative to the
  carrier matters: ``speeds.planet - speeds.carrier``, -952.4 rpm here.
- **The default backlash works as in a spur pair**: 0.1 modules, at the nominal center distance,
  with thinner teeth. It is the same between the sun and the planets and between the planets and
  the ring.
- **The planets come as a tuple** from
  :py:meth:`~py_gearworks.pairs.planetary.SpurPlanetarySet.build_parts`. Note the ``*`` before
  ``planets`` in ``show()``.
- **max_number_of_planets is for evenly spaced planets.** Planets that are moved to a place where
  the teeth fit can still run into each other if there are many of them. There is a warning then.

See also
--------

- :py:class:`~py_gearworks.pairs.planetary.SpurPlanetarySet`: all parameters of the set.
- :py:class:`~py_gearworks.pairs.planetary.HelicalPlanetarySet` and
  :py:class:`~py_gearworks.pairs.planetary.CycloidPlanetarySet` for other teeth.
- :doc:`machine_part`: ``center_location`` of the planets gives the places of the pins on the
  carrier.
