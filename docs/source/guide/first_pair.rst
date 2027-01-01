A first pair of gears
=====================

A :py:class:`~py_gearworks.pairs.involute.SpurGearPair` makes two gears that fit, and
puts them in mesh.

.. image:: ../assets/guide/02_first_pair.svg
   :align: center
   :width: 70%
   :alt: Two spur gears in mesh

.. literalinclude:: ../../../examples/guide/02_first_pair.py
   :language: python

It prints:

.. code-block:: text

   Center distance: 36.000 mm
   Backlash: 0.200 mm

What to notice
--------------

- **The pair has backlash by default**, because gears without any play would jam. The
  center distance is still the textbook value, ``module * (12 + 24) / 2 = 36`` mm. The room
  comes from the teeth: they are made slightly thinner, as it is usual for standard gears.
- **The default backlash is 0.1, a module coefficient.** With a module of 2 mm that is 0.2 mm,
  measured as an arc length on the pitch circles. The matching default of ``thinning`` is
  0.025 modules on each of the four tooth sides that share the gap. See :doc:`backlash` to
  change them.
- **Lengths are in mm or in modules.** ``module`` and ``width`` are in mm. The
  parameters of the tooth shape are multiplied by the module: a ``tip_fillet`` of 0.1
  is 0.2 mm here. The :py:class:`parameter list
  <py_gearworks.pairs.involute.SpurGearPair>` says which is which. Angles are in
  radians.
- **Gear 1 stays at the origin** and gear 2 goes in ``direction`` from it.
  ``placement`` moves both.

See also
--------

- :py:meth:`~py_gearworks.pairs.involute.SpurGearPair.build_parts` makes the build123d
  parts, and :py:meth:`~py_gearworks.pairs.involute.SpurGearPair.gears` the gears they
  are built from.
- :py:attr:`~py_gearworks.pairs.involute.SpurGearPair.center_distance` and the other
  results of the pair.
