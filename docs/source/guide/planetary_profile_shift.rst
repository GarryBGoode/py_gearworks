Planetary set with profile shift
================================

The ratio of a planetary set depends on the teeth of the sun and the ring. The ratio you need may
leave no planet that fits exactly. Profile shift makes up for the difference.

.. image:: ../assets/guide/14_planetary_profile_shift.svg
   :align: center
   :width: 65%
   :alt: A planetary set with three planets

.. literalinclude:: ../../../examples/guide/14_planetary_profile_shift.py
   :language: python

It prints:

.. code-block:: text

   Ratio: 3.857
   Center distance: 40.473 mm
   Profile shift of the planets: 0.111
   Center distance: 40.500 mm
   Profile shift of the sun: 0.027
   Profile shift of the planets: 0.099
   Backlash at the sun: 0.200 mm
   Backlash at the ring: 0.200 mm

Which planet to choose
----------------------

With 21 teeth on the sun and 60 on the ring, there is room for planets with 19.5 teeth. This is
what happens with the numbers around it:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Planet teeth
     - Result with ``profile_shift=(0, None, 0)``
   * - 19
     - Profile shift 0.111. The planets are a bit larger than normal.
   * - 20
     - Profile shift -0.386. The planets are smaller than normal, and their teeth are weakened at
       the root.
   * - 17
     - An error: the planets don't fit between the sun and the ring.

A small positive shift is usually the better choice, so take the number of teeth just below.

What to notice
--------------

- **The set has to know what it may change.** With the default profile shift of 0 on all gears,
  19 teeth are an error: the teeth can only be made thinner, but these would have to be thicker.
  ``None`` lets the set calculate the shift.
- **The shift already includes the backlash.** The teeth have their full thickness here, and the
  shift is chosen so that the default backlash is left on both sides of the planets.
- **One shift is not enough for a given center distance.** The backlash has to be right at the sun
  and at the ring, so two of the three shifts have to be ``None``.
- **If a warning says that tips and roots overlap**, the profile shifts are not right for the
  numbers of teeth. The message has the sum that they should have.

See also
--------

- :doc:`profile_shift`: what it does to a single gear.
- :doc:`changing_a_design`: how ``targets`` and ``None`` work.
- :py:class:`~py_gearworks.pairs.planetary.InvolutePlanetaryTargets`: all inputs of the set.
