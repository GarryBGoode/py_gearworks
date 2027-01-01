Changing a design
=================

What you ask for and what you get are kept apart in a pair. The inputs are in ``targets``,
where they can be changed at any time. The results are on the pair itself, and follow the
inputs.

.. image:: ../assets/guide/03_changing_a_design.svg
   :align: center
   :width: 60%
   :alt: The first design of a pair, and the changed one next to it

.. literalinclude:: ../../../examples/guide/03_changing_a_design.py
   :language: python

It prints:

.. code-block:: text

   First design
     Center distance: 36.000 mm
   Gear 1 shifted
     Center distance: 36.564 mm
   Center distance given
     Center distance: 37.000 mm
     Profile shift of gear 2, target: None
     Profile shift of gear 2, result: 0.252

What to notice
--------------

- **None means "calculate this one".** The center distance is ``None`` by default, so it
  follows the profile shift. In the last step it is given, and the profile shift of gear 2 is
  calculated instead.
- **The target stays None, the result has the number.** Read
  ``pair.targets.profile_shift`` to see what was asked for, and ``pair.profile_shift`` to see
  what came out.
- **Something has to be left to calculate.** The center distance, the profile shifts, the
  thickness of the teeth and the backlash depend on each other. If all of them are given and
  they don't fit together, there is an error that lists what could be set to ``None``.
- **Errors come when a result is read**, not when a target is set. This way several targets
  can be changed one after the other, like the center distance and the profile shift here.
- **Results can't be set.** ``pair.center_distance = 37`` is an error that points to
  ``targets.center_distance``.
- **Parts and gears that were already made don't change.** Call
  :py:meth:`~py_gearworks.pairs.involute.SpurGearPair.build_parts` or
  :py:meth:`~py_gearworks.pairs.involute.SpurGearPair.gears` again after a change.

See also
--------

- :py:class:`~py_gearworks.pairs.involute.SpurGearTargets`: all inputs of a pair.
- :doc:`profile_shift`: why the small gear gets a profile shift.
- :doc:`backlash`: the ways to reach a backlash or a center distance.
