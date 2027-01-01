Rack and pinion
===============

A rack is a straight row of teeth. The pinion that turns on it moves it in a straight line.

.. image:: ../assets/guide/10_rack.svg
   :align: center
   :width: 50%
   :alt: A pinion on a rack, and the same pair after the pinion has rolled along the rack

On the left, the pinion is in the middle of the rack. On the right, it has rolled 30 mm along
it.

.. literalinclude:: ../../../examples/guide/10_rack.py
   :language: python

It prints:

.. code-block:: text

   Center distance: 16.000 mm
   Backlash: 0.200 mm
   Travel for one turn of the pinion: 100.531 mm

What to notice
--------------

- **The center distance goes to the pitch line of the rack**, because a rack has no center. It is
  the pitch radius of the pinion, 2 * 16 / 2 = 16 mm. The tips of the rack are 1 module closer to
  the pinion than the pitch line.
- **One turn moves the rack by the pitch circumference of the pinion**: π * 2 * 16 = 100.531 mm.
  The distance between two teeth is π * 2 = 6.283 mm, so this rack with 20 teeth is 125.664 mm
  long.
- **Either the pinion or the rack is at** ``placement``, the pinion by default. Set
  ``placed="rack"`` to give the place of the rack, and the one of the pinion along it with
  ``pinion_travel``. It rolls, so the teeth stay in mesh.
- **Use** ``turned`` **to move the gears.** ``pair.turned(3)`` turns the pinion by 3 teeth and
  moves the rack, ``pair.turned(3, fixed="rack")`` rolls the pinion along the rack.
- **Turning the pinion with** ``placement`` **doesn't move the rack far.** The pair only looks for
  the nearest place where the teeth fit, which is at most half a tooth away.
  ``rack_tooth_offset`` moves the rack by whole teeth.
- **pinion_travel doesn't stop at the end of the rack.** Check that the rack is long enough.
- **The rack has no profile shift**, because that would be the same as moving it. So
  ``profile_shift`` is one number here, the one of the pinion. It moves the rack away.
- **rim_thickness is a module coefficient**, like the other tooth parameters. The rack has
  2 * 2 = 4 mm of material behind its teeth.

See also
--------

- :py:class:`~py_gearworks.pairs.involute.SpurRackPair`: all parameters of the pair, also
  ``end_length`` for toothless ends.
- :py:class:`~py_gearworks.pairs.involute.HelicalRackPair` for slanted teeth.
- :doc:`backlash`: the ways to get backlash are the same for a rack.
