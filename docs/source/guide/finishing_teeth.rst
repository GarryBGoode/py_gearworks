Finishing the teeth
===================

Rounded and chamfered edges, and flanks that are a bit curved along the width.

.. plot:: plots/guide/finishing.py
   :align: center
   :alt: Teeth with tip fillet, tip chamfer and root fillet, and the shape of a crowned flank

The dashed lines are the gear without any of these.

.. literalinclude:: ../../../examples/guide/06_finishing_teeth.py
   :language: python

.. image:: ../assets/guide/06_finishing_teeth.svg
   :align: center
   :width: 70%
   :alt: The six gears of the example

What to notice
--------------

- **All of these are module coefficients.** The module is 1 mm here, so 0.2 is 0.2 mm. With a
  module of 2 mm it would be 0.4 mm.
- **The tip can have a fillet or a chamfer, not both.** They also shorten the flank, which
  lowers the contact ratio, see :doc:`contact_ratio`.
- **root_fillet has a special value, None.** This is the default: the root is the one that a
  rack-shaped cutter makes, with undercut on small gears. With a number, the flank goes down to
  the root and ends in a fillet of that radius. 0 is a sharp corner, not the default root.
- **There is no undercut with a root_fillet number.** The third picture shows the extra
  material on a gear with 8 teeth. The tips of the mating gear may run into it: without
  backlash they do here. With 6 teeth even the default backlash is not enough. So keep the
  default root on small gears.
- **A root fillet that is too large is made smaller**, with a warning. On a gear
  with 12 teeth, ``root_fillet=1`` becomes 0.62. ``gear.nominal.root_fillet`` has the value that is used.
- **end_chamfer goes around the whole outline on both faces**, the tips and the roots too. It
  helps when gears are pushed together along their axis.
- **Crowning makes the teeth thinner towards both ends.** Each flank moves inwards by the given
  amount at the ends, and stays in place in the middle. So the teeth touch in the middle of the
  width, and not at the edge if the shafts are not quite parallel. The value of 0.2 is only that
  large to be visible here. Real crowning is much smaller, about 0.01 mm.

See also
--------

- :py:class:`~py_gearworks.presets.cylindrical.SpurGear`: all parameters of a gear.
- Pairs have the same parameters, with one value for both gears or one for each:
  :py:class:`~py_gearworks.pairs.involute.SpurGearPair`.
