Profile shift
=============

Teeth of small gears are weakened by undercut: the tool that cuts the gear removes material
at the root. Profile shift moves the teeth outwards, away from the problem.

.. plot:: plots/guide/profile_shift.py
   :align: center
   :alt: A tooth without profile shift, with two profile shifts, and with a lowered tip

The dashed line is the pitch circle. It is the same for all four gears.

.. literalinclude:: ../../../examples/guide/05_profile_shift.py
   :language: python

It prints:

.. code-block:: text

   Tip radius without shift: 5.000 mm
   Tip radius with 0.3 shift: 5.300 mm
   Tip radius with 0.6 shift: 5.482 mm
   Tip radius with 0.6 shift, lowered tip: 5.282 mm

What to notice
--------------

- **Profile shift is a module coefficient.** 0.3 moves the teeth outwards by 0.3 times the
  module. The module is 1 mm here, the default.
- **The teeth get thicker at the pitch circle**, and the undercut gets smaller.
- **The tips get narrower.** With a shift of 0.6 the two sides of a tooth would meet in a
  point. The tip is always kept a bit below that point, by
  :py:attr:`~py_gearworks.pairs.involute.SpurGearTargets.tip_reduction` (0.1 modules by
  default). This is why the tip radius is 5.482 mm and not 5.6 mm.
- **The mating gear has to make room.** Profile shift changes the center distance of a
  pair, see :doc:`backlash`.

See also
--------

- :py:class:`~py_gearworks.presets.cylindrical.SpurGear`: all parameters of a gear.
- :doc:`contact_ratio`: what undercut does to the contact of the teeth.
