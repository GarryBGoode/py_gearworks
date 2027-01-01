Ring gear
=========

A ring gear has its teeth on the inside. The pinion runs inside of it, and both turn in the
same direction.

.. image:: ../assets/guide/11_ring_gear.svg
   :align: center
   :width: 60%
   :alt: A pinion inside a ring gear

.. literalinclude:: ../../../examples/guide/11_ring_gear.py
   :language: python

It prints:

.. code-block:: text

   Center distance: 40.000 mm
   Backlash: 0.200 mm
   Tip radius of the ring: 58.0 mm
   Root radius of the ring: 62.4 mm
   Backlash at 40.1 mm: 0.127 mm

What to notice
--------------

- **The center distance comes from the difference of the tooth numbers**, and not from their sum:
  2 * (60 - 20) / 2 = 40 mm.
- **A larger center distance makes the backlash smaller.** Moving the pinion away from the center
  of the ring pushes it into the teeth. It is the other way around with external gears.
- **The tips of a ring are inside**, so its tip radius is smaller than its root radius.
- **The pinion is at the origin by default.** ``placement`` moves the pinion, and
  ``direction`` points from the pinion to the center of the ring. The example moves the pinion
  so that the ring is centered on the origin.
- **Positive profile shift makes the teeth thicker on both gears.** It moves the teeth of the
  pinion outwards and those of the ring inwards, so both make the center distance smaller. With
  shifts like ``(0.3, -0.3)`` it stays the same.
- **The ring has no generated root.** ``root_fillet`` can't be ``None`` for it. The default is 0,
  a sharp corner.

Limits
------

- **The tooth numbers can't be too close.** The tips of the pinion and the ring would collide
  beside the mesh, and there is a warning. For a ring with 40 teeth, this happens from 32 pinion
  teeth on. A smaller ``addendum_coefficient`` helps: 33 and 40 teeth work with 0.8.
- **Keep the default root on small pinions.** The tips of the ring reach deep between the teeth
  of the pinion. The default root has room for them. With a number for ``root_fillet`` they can
  collide, for example with 8 pinion teeth in a ring of 60. There is no warning for this.

See also
--------

- :py:class:`~py_gearworks.pairs.involute.SpurRingPair`: all parameters of the pair.
- :py:class:`~py_gearworks.pairs.involute.HelicalRingPair` for helical teeth. The pinion and the
  ring have the same helix angle, not opposite ones.
