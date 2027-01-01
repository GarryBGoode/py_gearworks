From gear to machine part
=========================

The built gear is an ordinary build123d part, so everything else is made with build123d. The
gear helps with the locations: it knows where its axis and its faces are.

.. image:: ../assets/guide/04_machine_part.svg
   :align: center
   :width: 50%
   :alt: A gear with a hub, a bore and a keyway

.. literalinclude:: ../../../examples/guide/04_machine_part.py
   :language: python

It writes ``gear.step`` and ``gear_outline.dxf`` to the current folder.

What to notice
--------------

- **Placement is where the gear is.** ``x``, ``y`` and ``z`` are in mm. The angles are in
  radians: ``yaw`` turns the gear around its own axis, ``pitch`` and ``roll`` tilt the axis.
- **Use** :py:meth:`~py_gearworks.presets.common.PresetGear.center_location` **for bores and
  hubs.** It moves and tilts with the gear. The hub, the bore and the keyway stay in the right
  place if you change the placement, or if the gear comes from a pair.
- **Its argument goes from 0 to 1 along the width**, it is not in mm. 0 is the bottom face and
  1 is the top face.
- **The X axis of the location points at a tooth**, so the keyway is in line with a tooth.
- **Without an argument, you get the anchor.** This is the point of the gear that
  ``placement`` moves: the bottom face by default, the middle of the gear with ``anchor=0.5``.
- **The outline follows the placement too.**
  :py:meth:`~py_gearworks.presets.common.PresetGear.boundary_wires` gives the outline where
  the gear is. A DXF drawing has to be flat, so it is made from a gear without a placement.

.. note::

   Both build123d and py_gearworks have the name ``IN``: an inch in build123d, a direction
   here. If you import everything from both with ``*``, the second import wins. The example
   imports only what it needs from build123d.

See also
--------

- :py:class:`~py_gearworks.engine.domain.Placement`: the order of the rotations.
- `build123d documentation <https://build123d.readthedocs.io>`_ for modeling and for other
  export formats.
