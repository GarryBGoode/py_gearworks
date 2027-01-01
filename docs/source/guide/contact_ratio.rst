Contact ratio
=============

The contact ratio is the average number of tooth pairs that are in contact. It has to be
above 1: the next pair of teeth has to touch before the last one separates. Otherwise the
gears don't run smoothly.

.. plot:: plots/guide/contact_ratio.py
   :align: center
   :alt: Two pairs of gears at the start of the path of contact, with one and two contact points

While the gears turn, the point where two teeth touch moves along the **path of contact**.
The next pair of teeth follows one **base pitch** behind. The contact ratio is the length of
the path divided by the base pitch.

Both pairs are shown with a contact at one end of the path. On the right the path is longer
than the base pitch, so a second pair of teeth touches too, until one of them gets to the
end of the path. On the left the path is shorter: the other teeth are already apart, and
there are moments without proper contact. Only a tooth corner may touch then, and the driven
gear slows down and jumps.

The figure has 0.4 mm backlash from thinner teeth on the large gear, so only one side of the
teeth touches.

.. literalinclude:: ../../../examples/guide/08_contact_ratio.py
   :language: python

It prints:

.. code-block:: text

   No profile shift: contact ratio 0.86
   Profile shift 0.5: contact ratio 1.23
   With 0.3 mm backlash: contact ratio 1.11

What to notice
--------------

- **Undercut costs contact ratio.** It removes a part of the flank that would be in contact.
  :doc:`Profile shift <profile_shift>` brings it back.
- **So does a larger center distance.** The teeth reach less far into each other. Check the
  contact ratio again after changing the :doc:`backlash <backlash>`.
- **Helical teeth have more.** ``transverse_ratio`` is for one section. The teeth also overlap
  along the width, which ``overlap_ratio`` measures. ``total_ratio`` is the sum of both, see
  :doc:`helical_gears`.
- **A low contact ratio is not an error.** The pair is still made, without a warning.
- **The curves can be shown with the gears.**
  :py:meth:`~py_gearworks.pairs.involute.SpurGearPair.build_contact_curves` has the path of
  contact, the line of action and the circles of the gears.
- **So can the points where the teeth touch now**, with ``pair.contact.points()``. They only
  touch with a :doc:`bias <backlash>` of 1 or -1, or without backlash. Across the whole width
  they are lines, see :doc:`helical_gears`.

See also
--------

- :py:class:`~py_gearworks.pairs.results.Contact`: contact ratio, path of contact and line
  of action of a pair.
