Helical gears
=============

Helical teeth engage gradually, so these gears run smoother and quieter than spur gears.
Everything from the previous pages works the same way. New are the helix angle, and the
module that has two versions.

.. image:: ../assets/guide/09_helical_gears.svg
   :align: center
   :width: 60%
   :alt: A pair of spur, helical and herringbone gears

.. literalinclude:: ../../../examples/guide/09_helical_gears.py
   :language: python

It prints:

.. code-block:: text

   Center distance, spur: 36.000 mm
   Center distance, helical: 38.310 mm
   Center distance, herringbone: 38.310 mm
   Helix angle of gear 1: 20 degrees
   Helix angle of gear 2: -20 degrees
   Transverse module: 2.1284 mm
   Contact ratio, spur: 1.20
   Contact ratio, helical: 2.13
   Contact ratio, herringbone: 1.69

Why 38.310 mm?
--------------

``module`` is the **normal module**, measured perpendicular to the teeth. It is the size of the
cutting tool, so the same tool can cut spur and helical gears. The end face of the gear cuts
the teeth at an angle, and they look wider there. This is the **transverse module**:

.. math::

   m_t = \frac{m_n}{\cos \beta} = \frac{2}{\cos 20°} = 2.1284 \text{ mm}

The pitch circles and the center distance come from the transverse module:
2.1284 * (12 + 24) / 2 = 38.310 mm. So a helical pair doesn't fit in place of a spur pair with
the same module and numbers of teeth.

To reach a given center distance, try another helix angle, or let the pair calculate a profile
shift as in :doc:`changing_a_design`. The helix angle itself is never calculated.

What to notice
--------------

- **The default helix angle is 30 degrees**, so set it if you want another one. Angles are in
  radians, ``DEG2RAD`` converts from degrees.
- **The two gears have opposite helix angles.** A pair takes care of it: ``helix_angle`` is that
  of gear 1. If you make single gears with
  :py:class:`~py_gearworks.presets.cylindrical.HelicalGear`, set the opposite sign yourself.
- **Helical gears push each other along their axes**, so they need axial bearings. The two halves
  of herringbone teeth push in opposite directions, and the forces cancel.
- **The helix adds to the contact ratio**, the average number of tooth pairs that touch. On
  helical teeth the contact starts at one end of the width and moves to the other, so a pair of
  teeth stays in contact for longer. ``total_ratio`` includes this, and a larger width or helix
  angle increases it. The halves of herringbone teeth touch at the same time, so each one only
  counts with its own width, 8 mm here.
- **The contact is a slanted line on each tooth.** On spur teeth it goes straight across the
  width. To see it, make the pair with ``bias=1`` so that the teeth touch, and show
  ``pair.build_contact_lines()`` together with the gears.
- **Tooth shape parameters use the normal module**: a ``tip_fillet`` of 0.1 is 0.2 mm here.
  :py:attr:`~py_gearworks.presets.common.PresetGear.module` is the normal module of a gear, and
  ``scale`` is the transverse one.

See also
--------

- :py:class:`~py_gearworks.pairs.involute.HelicalGearPair`: all parameters of the pair.
- :doc:`contact_ratio`: what the contact ratio of one section means.
