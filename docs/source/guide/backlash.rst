Backlash and center distance
============================

Backlash is the play between the teeth. Real gears need some, for lubrication and
manufacturing errors.

By default, pairs have a backlash of 0.1 modules at the nominal center distance, because
their teeth are a bit thinner (``thinning=0.025``). This example starts from full teeth with
``thinning=0``, and makes room for the backlash in different ways.

.. image:: ../assets/guide/07_backlash.svg
   :align: center
   :width: 60%
   :alt: Two spur gears in mesh

.. literalinclude:: ../../../examples/guide/07_backlash.py
   :language: python

It prints:

.. code-block:: text

   No backlash: center distance 36.746 mm
   Center distance 36.8 mm: backlash 0.043 mm
   Moved apart: center distance 36.997 mm
   Thinner teeth: thinning 0.0313 modules
   Shifted: profile shift of gear 2 is -0.172
   normal: 0.2000 mm
   along_line_of_action: 0.2000 mm
   circumferential: 0.2187 mm
   coefficient: 0.1094 modules
   angle1: 0.0177 rad
   angle2: 0.0089 rad
   radial: 0.2514 mm

Center distance with profile shift
----------------------------------

Without profile shift, the center distance is 36 mm. Gear 1 has a shift of 0.4 and the
module is 2 mm, so its teeth are 0.8 mm further out. It is tempting to use 36.8 mm then, but
that leaves a small gap of 0.043 mm between the teeth. The shifted teeth are thicker too, but
not quite enough to fill all of the extra space.

The pair calculates the exact distance, where the teeth touch on both sides: **36.746 mm**.
Read it from :py:attr:`~py_gearworks.pairs.involute.SpurGearPair.center_distance` instead of
calculating it by hand.

Three ways to get backlash
--------------------------

Numbers are kept as they are, and ``None`` means "calculate this one". So set the parameter
that may change to ``None``, and give the others.

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Set to ``None``
     - What happens
   * - ``center_distance`` (default)
     - The gears move until the backlash is reached.
   * - ``thinning``
     - The teeth get thinner until the backlash is reached.
   * - ``profile_shift`` of a gear
     - The teeth move outwards or inwards, and get thicker or thinner.
   * - ``backlash``
     - Nothing changes, the backlash is what the other parameters give.

.. warning::

   Only the center distance is ``None`` by default. This has two consequences:

   - **If you set** ``center_distance``, **set another one to None too**, usually
     ``thinning=None``. Otherwise there is nothing left to calculate, and the pair raises an
     error unless the numbers happen to fit.
   - ``backlash=0`` **alone is less than the nominal center distance.** The teeth are still
     thinner by default, so the gears move closer until they touch: 35.717 mm instead of
     36 mm for the pair of :doc:`first_pair`. Use ``thinning=0, backlash=0`` for full teeth.

``thinning=None`` never makes the teeth thicker than full teeth. If the center distance is
too large for the backlash, use a ``profile_shift`` of None.

What backlash measures
----------------------

There are many ways to measure the same play.
:py:attr:`~py_gearworks.pairs.involute.SpurGearTargets.backlash_type` says which one the
number in ``backlash`` is. The values are the ones of ``moved_pair`` in the example, all for
the same position of the gears.

.. list-table::
   :header-rows: 1
   :widths: 26 46 14 14

   * - ``backlash_type``
     - Definition
     - Unit
     - Example
   * - ``"coefficient"`` (default)
     - Arc length of the gap on the operating pitch circles, divided by the module.
     - modules
     - 0.1094
   * - ``"circumferential"``
     - The same arc length in mm. In the transverse section, for helical gears.
     - mm
     - 0.2187
   * - ``"normal"``
     - Shortest gap between the tooth surfaces. This is what a feeler gauge measures.
     - mm
     - 0.2000
   * - ``"along_line_of_action"``
     - The same gap in the transverse section. Equal to ``"normal"`` on spur gears, larger
       on helical gears.
     - mm
     - 0.2000
   * - ``"angle1"``
     - How far gear 1 can turn while gear 2 is held.
     - rad
     - 0.0177
   * - ``"angle2"``
     - How far gear 2 can turn while gear 1 is held.
     - rad
     - 0.0089

All of them are the total play, from contact on one side of the teeth to contact on the
other. The results also have ``radial``: how far the gears can move closer until the backlash
is gone, 0.2514 mm here. It can't be used as a ``backlash_type``.

The operating pitch circles are the ones that roll on each other at the actual center
distance. They are larger than the pitch circles if the gears are moved apart.

Bias: where the gap is
----------------------

``bias`` turns gear 2 within the backlash. With 1 the primary flanks of both gears touch, with
-1 the secondary ones, and with 0, the default, the gaps are equal. The primary flank of an
external tooth is its clockwise side. The backlash itself stays the same: the two gaps
always add up to the ``"normal"`` backlash, 0.5 mm in this figure.

.. plot:: plots/guide/bias.py
   :align: center
   :alt: The same teeth with a bias of -1, 0 and 1, with the size of the gaps

See also
--------

- :py:class:`~py_gearworks.pairs.involute.SpurGearTargets`: all inputs of the pair.
- :py:class:`~py_gearworks.pairs.results.InvoluteBacklashValues`: the backlash of a pair,
  measured in every way.
