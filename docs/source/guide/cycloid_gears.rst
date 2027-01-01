Cycloid gears
=============

Cycloid teeth are drawn by a point on a circle that rolls along the pitch circle. They are
found in clocks and in some pumps. Almost all other gears are involute, like the ones on the
previous pages.

.. plot:: plots/guide/cycloid.py
   :align: center
   :alt: Two cycloid gear pairs with their pitch circles, rolling circles and path of contact

.. literalinclude:: ../../../examples/guide/12_cycloid_gears.py
   :language: python

.. image:: ../assets/guide/12_cycloid_gears.svg
   :align: center
   :width: 60%
   :alt: The two cycloid pairs of the example

It prints:

.. code-block:: text

   Default rolling circles
     Center distance: 36.000 mm
     Backlash: 0.200 mm
     Contact ratio: 1.22
   Larger rolling circles
     Center distance: 36.000 mm
     Backlash: 0.200 mm
     Contact ratio: 1.55

Rolling circles
---------------

There is a rolling circle inside each gear, and both draw a part of the teeth of both gears. The
circle inside gear 1 draws the teeth of gear 1 below the pitch circle, and those of gear 2 above
it. The circle inside gear 2 does the opposite. The teeth touch each other on these two circles,
which is the red line in the figure.

``rolling_radius`` has the radius of the two circles, as a module coefficient. Two values are
worth remembering:

- **The same radius for every gear**, like the default of 2. Then any two gears with the same
  module fit together.
- **A quarter of the number of teeth.** The rolling circle is half as large as the pitch circle
  then, and the teeth are straight below the pitch circle, pointing at the center. The path of
  contact gets longer too, but these two gears only fit each other.

What to notice
--------------

- **The center distance can't be changed.** Cycloid teeth only work properly at one distance,
  where the pitch circles touch. So a cycloid pair has no ``center_distance`` input and no
  profile shift, and the backlash always comes from thinner teeth.
- **The circle has to be smaller than the pitch circle that it is in.** Otherwise there is an
  error.
- **The roots are sharp by default.** Set ``root_fillet`` to a radius for rounded ones. There is
  no generated root as on involute gears, so it can't be ``None``.
- **Single gears have to match.** A :py:class:`~py_gearworks.presets.cycloid.CycloidGear` has
  ``rolling_radius_d`` for its teeth below the pitch circle, and ``rolling_radius_a`` for above.
  Each one has to be the same as the other one on the mating gear. A pair takes care of it.

See also
--------

- :py:class:`~py_gearworks.pairs.cycloid.CycloidGearPair`: all parameters, also
  ``helix_angle`` for helical teeth.
- :py:class:`~py_gearworks.pairs.cycloid.CycloidRingPair`: a pinion in a ring. The rolling
  circles have a different meaning there.
- :doc:`contact_ratio`: what the path of contact is.
