Welcome to py_gearworks's documentation! 
============================================================

(version |release|)

Introduction
------------
`Python Gearworks <https://github.com/GarryBGoode/py_gearworks>`_ is a Python module for accurate and feature-rich gear geometry generation.
It is built upon the `build123d <https://github.com/gumyr/build123d>`_ Python package, but can be used with any CAD workflow via STEP export.

Many gear generators exist, and most of them cover common cases well. They often simplify details or pose arbitrary limitations on features and parameters.
Py_gearworks aims to provide accurate, detailed gear geometry and a design framework that allows managing the complexity of gear and drivetrain design.

Create a simple :py:class:`~py_gearworks.pairs.involute.SpurGearPair` and export them to a STEP file.


::

    from py_gearworks import *
    from build123d import export_step

    gear_pair = SpurGearPair(number_of_teeth=(12, 25), module=1.2, width=5)
    gear_part_1, gear_part_2 = gear_pair.build_parts()
    export_step(gear_part_1, "gear1.step")
    export_step(gear_part_2, "gear2.step")


Features
---------

Py_gearworks is currently focused on geometry generation of gears, and geometric alignment functions.
Gear strength calculations, efficiency calculations are work-in-progress.

+-------------------------------------+-------------------------------+-------------------------------------+---------------------+
| Gear Types                          | Profile Mods                  | Position & Alignment                | Analysis            |
+=====================================+===============================+=====================================+=====================+
| Spur                                | Undercut                      | Std. position                       | Reference curves    |
+-------------------------------------+-------------------------------+-------------------------------------+---------------------+
| Helical                             | Profile shift                 | Backlash-controlled position        | Path of contact     |
+-------------------------------------+-------------------------------+-------------------------------------+---------------------+
| Bevel                               | Root/tip fillet and chamfer   | Axis alignment (bevels)             | Contact ratio       |
+-------------------------------------+-------------------------------+-------------------------------------+---------------------+
| Cycloid                             | Crowning                      | Rotation to align teeth to mesh     |                     |
+-------------------------------------+-------------------------------+-------------------------------------+---------------------+
| Inside-ring and planetary sets      |                               | Axial offset (only spur and helical)|                     |
+-------------------------------------+-------------------------------+-------------------------------------+---------------------+

Not implemented
^^^^^^^^^^^^^^^^

- Worm gears
- Hypoid gears
- Face / Crown gears
- Crossed helical


.. toctree::
   :maxdepth: 2
   :caption: Contents:

   install
   guide/index
   quick_reference
   build123d_examples
   development
   curves
   api
   



Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
