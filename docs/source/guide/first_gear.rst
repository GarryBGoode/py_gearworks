A first gear
============

A :py:class:`~py_gearworks.presets.cylindrical.SpurGear` needs a number of teeth, a module
and a width.

.. image:: ../assets/guide/01_first_gear.svg
   :align: center
   :width: 50%
   :alt: A spur gear with 20 teeth

.. literalinclude:: ../../../examples/guide/01_first_gear.py
   :language: python

It prints:

.. code-block:: text

   Pitch radius: 20.0 mm
   Tip radius: 22.0 mm
   Root radius: 17.6 mm

What to notice
--------------

- **The module sets the size of the teeth.** The pitch diameter is ``module`` times the
  number of teeth, 40 mm here. Gears that mesh need the same module.
- **The teeth reach 1 module above the pitch circle and 1.2 modules below it**: 2 mm and
  2.4 mm here. These are ``addendum_coefficient`` and ``dedendum_coefficient``.
- **The gear stands on the XY plane.** Its axis is the Z axis, the bottom face is at z = 0 and
  the top face at z = 10 mm. The middle of a tooth is on the X axis.
- **A gear is a description, a part is a solid.**
  :py:meth:`~py_gearworks.presets.common.PresetGear.build_part` makes a build123d ``Part``
  from the gear. It takes most of the time, the radii are available without it.
- **A single gear has full teeth.** Two of them at the theoretical center distance touch on
  both sides of the teeth, without any backlash. To get two gears that run together, start
  with a pair: :doc:`first_pair`.

See also
--------

- :py:class:`~py_gearworks.presets.cylindrical.SpurGear`: all parameters of a gear.
- :doc:`machine_part`: placing the gear, adding a bore, export.
