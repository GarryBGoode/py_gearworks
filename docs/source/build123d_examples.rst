Workflow Examples with Build123d
================================

Two small projects that use py_gearworks together with
`build123d <https://github.com/gumyr/build123d>`_. Both scripts are in the ``examples``
folder of the repository. For the basics, start with :doc:`guide/machine_part`.

The scripts display the parts in `OCP CAD Viewer
<https://marketplace.visualstudio.com/items?itemName=bernhard-42.ocp-cad-viewer>`_, an
extension of Visual Studio Code. They need the ``ocp_vscode`` Python package for that. In
another viewer, replace the ``show()``, ``show_all()`` and ``animate()`` calls.

Simple gears on a backplate
----------------------------

Two helical gears with a sleeve, a bore and a pin hole, attached to a base plate with
build123d joints.

.. image:: ./assets/gears_on_plate.png
  :align: center
  :alt: Two helical gears with sleeves on a base plate

Highlights:

* **The sleeves are placed with**
  :py:meth:`~py_gearworks.presets.common.PresetGear.center_location`. Its argument goes from
  0 at the bottom face to 1 at the top face, so ``center_location(1)`` is the center of the top
  face. It turns with the gear, its X axis points at a tooth.
* **Bevel gears also need** :py:meth:`~py_gearworks.presets.common.PresetGear.face_location`.
  Their pitch circle is not in the plane of the flat end face: ``center_location`` is the center
  of the pitch circle, ``face_location`` is on the face. They are the same for the gears here.
* **The holes of the plate come from the positions of the gears.** The pair has already placed
  them at the right center distance, and the difference of their
  :py:attr:`~py_gearworks.engine.gear.Gear.center` values is the vector between the axes. If you
  only need the number, use
  :py:attr:`~py_gearworks.pairs.involute.HelicalGearPair.center_distance` of the pair.
* **Positions are numpy arrays.** ``Vector(*gear1.center)`` converts one to a build123d
  ``Vector``.

.. literalinclude:: ../../examples/build123d_example.py
   :language: python
   :start-at: import py_gearworks


Crescent Gear Pump
-------------------

An internal gear pump. The pinion drives the ring gear, and both carry oil from the inlet to
the outlet in the spaces between their teeth. The crescent seals the teeth on the way. On the
other side, the meshing teeth keep the oil from flowing back.

.. image:: ./assets/gearpump.svg
  :align: center
  :width: 90%
  :alt: The open pump: the gears and the crescent in the body, and the cover turned over

On the left are the gears in the body, on the right is the cover, turned over. It has the
pockets of the inlet and the outlet. The crescent, the pockets and the land between them are
made from the curves of the gears:

.. plot:: plots/guide/gearpump.py
   :align: center
   :alt: The crescent and the pockets between the circles of the gears, and the land

Highlights:

* **The crescent is the space between the tip circles**, minus a clearance. The tips of a ring
  gear point inwards, so its :py:meth:`~py_gearworks.engine.gear.Gear.tip_radius` is smaller
  than its :py:meth:`~py_gearworks.engine.gear.Gear.root_radius`. The crescent is as long as 5
  teeth of the pinion, from ``pitch_angle``.
* **The pockets are between the root circles**, so they open the tooth spaces of both gears.
* **The land is where the teeth seal.** While the gears turn, the contact moves along the
  :doc:`path of contact <guide/contact_ratio>`, and the next one follows one base pitch behind.
  In the position of the figure, two contacts are at the same distance from the pitch point. The
  edges of the land go through them. On a narrower land the outlet would be open to the inlet for
  a moment. On a wider one, oil would be trapped between the contacts while the space for it
  changes, which causes pressure peaks and cavitation.
* **The flow rate comes from the volumes of the parts.** A cylinder at the tip circle minus the
  gear is the volume of its tooth spaces. For every tooth, one space of each gear goes to the
  outlet, and the space between the two contacts goes back to the inlet. Without that last part
  the result would be 13 % too high. Leaks are not included, a real pump delivers less.
* **The gears turn in the viewer** with
  :py:func:`~py_gearworks.output.animation.animate_gears`. It finds the parts by their labels, so
  the pinion gets its label again after the bore is cut.

It prints:

.. code-block:: text

   Contact ratio: 1.58
   Width of the land: 5.55 mm
   Flow per tooth: 238.5 mm3
   Flow per turn of the pinion: 3.10 cm3
   Flow at 1500 rpm: 4.65 l/min

.. literalinclude:: ../../examples/build123d_crescent_gearpump.py
   :language: python
   :start-at: import numpy

The bearings, the bolts, the threads and the seals themselves are left out, and the strength of
the parts is not checked.
