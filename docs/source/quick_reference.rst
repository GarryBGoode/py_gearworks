Quick reference
===============

One short script for each type of gear, to copy and change. The :doc:`guide/index`
explains the parameters and the results.

Lengths are in mm and angles in radians. ``show()`` displays the gears in
`OCP CAD Viewer <https://github.com/bernhard-42/vscode-ocp-cad-viewer>`_. To save a part
to a file, use the export functions of build123d, for example
``export_step(gear_part_1, "gear1.step")``.

.. contents::
   :local:

Spur gears
----------

Two spur gears in mesh, already in their places.

.. image:: assets/quick_reference/spur_pair.svg
   :align: center
   :width: 50%
   :alt: Two spur gears in mesh

.. literalinclude:: ../../examples/quick_reference/spur_pair.py
   :language: python
   :start-at: from ocp_vscode

More: :doc:`guide/first_pair`, all parameters: :py:class:`~py_gearworks.pairs.involute.SpurGearPair`

Helical gears
-------------

Add ``herringbone=True`` for herringbone gears.

.. image:: assets/quick_reference/helical_pair.svg
   :align: center
   :width: 50%
   :alt: Two helical gears in mesh

.. literalinclude:: ../../examples/quick_reference/helical_pair.py
   :language: python
   :start-at: from ocp_vscode

More: :doc:`guide/helical_gears`, all parameters: :py:class:`~py_gearworks.pairs.involute.HelicalGearPair`

Ring gear
---------

A pinion inside a ring gear. ``HelicalRingPair`` is the helical version.

.. image:: assets/quick_reference/ring_pair.svg
   :align: center
   :width: 50%
   :alt: A pinion inside a ring gear

.. literalinclude:: ../../examples/quick_reference/ring_pair.py
   :language: python
   :start-at: from ocp_vscode

More: :doc:`guide/ring_gear`, all parameters: :py:class:`~py_gearworks.pairs.involute.SpurRingPair`

Planetary set
-------------

A sun, planets and a ring. ``HelicalPlanetarySet`` is the helical version.

.. image:: assets/quick_reference/planetary_set.svg
   :align: center
   :width: 50%
   :alt: A planetary set with four planets

.. literalinclude:: ../../examples/quick_reference/planetary_set.py
   :language: python
   :start-at: from ocp_vscode

More: :doc:`guide/planetary_set`, all parameters: :py:class:`~py_gearworks.pairs.planetary.SpurPlanetarySet`

Rack and pinion
---------------

A pinion on a straight rack.

.. image:: assets/quick_reference/rack_pair.svg
   :align: center
   :width: 50%
   :alt: A pinion on a rack

.. literalinclude:: ../../examples/quick_reference/rack_pair.py
   :language: python
   :start-at: from ocp_vscode

More: :doc:`guide/rack`, all parameters: :py:class:`~py_gearworks.pairs.involute.SpurRackPair`

Helical rack and pinion
-----------------------

The same with slanted teeth.

.. image:: assets/quick_reference/helical_rack_pair.svg
   :align: center
   :width: 50%
   :alt: A helical pinion on a rack

.. literalinclude:: ../../examples/quick_reference/helical_rack_pair.py
   :language: python
   :start-at: from ocp_vscode

More: :doc:`guide/rack`, all parameters: :py:class:`~py_gearworks.pairs.involute.HelicalRackPair`

Bevel gears
-----------

Straight bevel gears. The cone angles are calculated from the numbers of teeth and the
angle between the shafts.

.. image:: assets/quick_reference/bevel_pair.svg
   :align: center
   :width: 50%
   :alt: Two straight bevel gears in mesh

.. literalinclude:: ../../examples/quick_reference/bevel_pair.py
   :language: python
   :start-at: from ocp_vscode

All parameters: :py:class:`~py_gearworks.pairs.bevel.BevelGearPair`

Spiral bevel gears
------------------

The same pair class, with a spiral angle and curved teeth.

.. image:: assets/quick_reference/spiral_bevel_pair.svg
   :align: center
   :width: 50%
   :alt: Two spiral bevel gears in mesh

.. literalinclude:: ../../examples/quick_reference/spiral_bevel_pair.py
   :language: python
   :start-at: from ocp_vscode

All parameters: :py:class:`~py_gearworks.pairs.bevel.BevelGearPair`

Cycloid gears
-------------

Gears with cycloid teeth.

.. image:: assets/quick_reference/cycloid_pair.svg
   :align: center
   :width: 50%
   :alt: Two cycloid gears in mesh

.. literalinclude:: ../../examples/quick_reference/cycloid_pair.py
   :language: python
   :start-at: from ocp_vscode

More: :doc:`guide/cycloid_gears`, all parameters: :py:class:`~py_gearworks.pairs.cycloid.CycloidGearPair`
