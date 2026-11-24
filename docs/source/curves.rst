Curve library
=============

The named curves of :py:mod:`py_gearworks.curves.curve_lib`: their definitions,
the closed forms the classes use, and where they show up in gear geometry.

Common notation
---------------

All curves are callables ``curve(s) -> point`` with the length-proportional parameter
:math:`s \in [0, 1]`. Internally they are defined by a *natural* parameter :math:`t`,
which runs from ``t0`` to ``t1`` (constructor arguments). The formulas on this page
are all in :math:`t`. The map :math:`s \mapsto t` comes from the arc length. For
an :py:class:`~py_gearworks.curves.curve_base.AnalyticCurve` with an exact arc
length antiderivative :math:`F(t)` it is exact:

.. math::

   s = \frac{F(t) - F(t_0)}{F(t_1) - F(t_0)}.

Symbols used throughout:

- :math:`\mathbf{e}_x, \mathbf{e}_y, \mathbf{e}_z`: unit vectors ``RIGHT``, ``UP``,
  ``OUT``.
- :math:`\mathcal{R}(\theta)`: rotation by :math:`\theta` around :math:`\mathbf{e}_z`.
- :math:`J`: rotation by :math:`+90°` in the XY plane,
  :math:`J(x, y, z) = (-y, x, 0)`. Note :math:`\frac{d}{d\theta}\mathcal{R}(\theta)
  = \mathcal{R}(\theta) J` on the XY components.

Angles are in radians. For orientation and naming conventions, see
``design/GEOM_CONVENTIONS.md`` in the repository.


Involute and trochoid
---------------------

:py:class:`~py_gearworks.curves.curve_lib.InvoluteCurve`

A straight line, the *generating line*, rolls without slipping on a circle of
radius :math:`r`, the *base circle*. A point fixed to the line traces a curve:

- the point on the line itself traces the **involute of the circle**, the flank of
  spur and helical involute gears (with :math:`r` the base radius
  :math:`r_b = r_p \cos\alpha`);
- a point off the line traces a **trochoid**. With :math:`r` the pitch radius and the
  rack's pitch line as the generating line, the rack tip corner traces the
  **undercut** curve of the gear (see ``gearteeth.py``).

Both are the same class. The offset vector ``v_offs`` selects the traced point.

Definition
^^^^^^^^^^

.. math::

   \mathbf{p}(t) = \mathcal{R}(t + \varphi)\,
       \bigl( r\,\mathbf{e}_x - r t\,\mathbf{e}_y + \mathbf{v} \bigr)
       + z_0\,\mathbf{e}_z

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   * - Symbol
     - Argument
     - Meaning
   * - :math:`r`
     - ``r``
     - Radius of the circle the line rolls on. Base radius for an involute flank,
       pitch radius for an undercut trochoid.
   * - :math:`t`
     - ``t0``, ``t1``
     - Roll angle: the line touches the circle at polar angle :math:`t + \varphi`.
       It is also the rolled length divided by :math:`r`.
   * - :math:`\varphi`
     - ``angle``
     - Polar angle where the involute starts on the base circle (:math:`t = 0`).
   * - :math:`\mathbf{v}`
     - ``v_offs``
     - Offset of the traced point in the frame of the rolling line, at
       :math:`t = 0`: :math:`v_x` normal to the line (positive away from the
       circle center), :math:`v_y` along the line. :math:`v_z` is a constant
       z offset. :math:`\mathbf{v} = 0` gives the involute.
   * - :math:`z_0`
     - ``z_offs``
     - Constant offset in z.

For :math:`\mathbf{v} = 0` and with :math:`\theta = t + \varphi`, componentwise:

.. math::

   x(t) = r\,(\cos\theta + t\sin\theta), \qquad
   y(t) = r\,(\sin\theta - t\cos\theta).

.. plot:: plots/curves/involute.py
   :include-source: false

   Plain involute (:math:`\mathbf{v} = 0`). The generating line touches the base
   circle at polar angle :math:`t + \varphi`. The traced point is the point of
   the line that was at the touching point at :math:`t = 0`, now a distance
   :math:`r t` from it. Line: ``InvoluteCurve``. Circles: the formula above,
   evaluated independently.

Involute properties
^^^^^^^^^^^^^^^^^^^

These link the roll angle to the usual gear quantities. With :math:`\mathbf{v} = 0`:

.. math::

   |\mathbf{p}(t)| = r\sqrt{1 + t^2}, \qquad
   \angle\mathbf{p}(t) = \varphi + t - \arctan t.

At radius :math:`|\mathbf{p}|`, the profile's pressure angle :math:`\alpha` satisfies
:math:`\cos\alpha = r / |\mathbf{p}|`, so

.. math::

   t = \tan\alpha, \qquad
   \angle\mathbf{p} = \varphi + \operatorname{inv}\alpha, \quad
   \operatorname{inv}\alpha = \tan\alpha - \alpha.

The radius of curvature is :math:`\rho = r\,|t|`, and the center of curvature is
the touching point on the base circle.

Derivatives
^^^^^^^^^^^

Every derivative has the same form as the point itself, a rotated linear function
of :math:`t`:

.. math::

   \mathbf{p}^{(n)}(t) = \mathcal{R}(t + \varphi)\,(\mathbf{a}_n + t\,\mathbf{b}_n),

   \mathbf{a}_0 = r\,\mathbf{e}_x + \mathbf{v}, \quad
   \mathbf{b}_0 = -r\,\mathbf{e}_y, \qquad
   \mathbf{a}_{k+1} = \mathbf{b}_k + J\mathbf{a}_k, \quad
   \mathbf{b}_{k+1} = J\mathbf{b}_k.

In particular the first derivative is

.. math::

   \mathbf{p}'(t) = \mathcal{R}(t + \varphi)\,
       \bigl( (r t - v_y)\,\mathbf{e}_x + v_x\,\mathbf{e}_y \bigr).

This is :math:`J` applied to the vector from the touching point (the instantaneous
center of rotation) to the traced point. For the involute, the tangent is normal to
the generating line, which is why the generating line is the line of action.

Speed and arc length
^^^^^^^^^^^^^^^^^^^^

With :math:`u = r t - v_y` and :math:`h = |v_x|`:

.. math::

   |\mathbf{p}'(t)| = \sqrt{u^2 + h^2},

.. math::

   F(t) = \int |\mathbf{p}'|\,dt
        = \frac{u\sqrt{u^2 + h^2} + h^2 \operatorname{asinh}(u / h)}{2r},
   \qquad
   F(t) \big|_{h=0} = \frac{u\,|u|}{2r}.

:math:`F` is odd in :math:`u` and zero at :math:`u = 0`. For the plain involute
it is :math:`F = r t^2 / 2` for :math:`t \geq 0`.

The inverse :math:`t(F)` is closed form for :math:`h = 0`:

.. math::

   t = \frac{\operatorname{sign}(F)\sqrt{2r|F|} + v_y}{r}.

For :math:`h \neq 0` it is solved by Newton's method in :math:`u`. The iteration
starts from the bound :math:`|u| \leq \min\bigl(\sqrt{2r|F|},\; r|F|/h\bigr)` and
converges monotonically after at most one overshoot, see
:py:func:`~py_gearworks.function_generators.involute_circle_arc_length_inverse`.

Cusps and loops
^^^^^^^^^^^^^^^

- :math:`h = 0`: the speed is zero at :math:`t = v_y / r`. That's the cusp of the
  involute on the base circle. A curve spanning both signs of :math:`u` contains
  the two mirrored branches. An offset :math:`v_y` along the line only moves the
  cusp: the curve is the same involute rotated by :math:`v_y / r`.
- :math:`h \neq 0`: the speed is at least :math:`h`, so the curve is regular.
  For :math:`v_x < 0` (traced point on the circle's side of the line) the trochoid
  forms a loop. This is the undercut case: the rack tip corner lies inside the
  pitch circle.

.. plot:: plots/curves/involute_trochoid.py
   :include-source: false

   Trochoids for a normal offset :math:`h = v_x`, over roll angles of both signs.
   The dots mark the traced point at :math:`t = 0`.

API
^^^

.. autoclass:: py_gearworks.curves.curve_lib.InvoluteCurve
   :members: base_radius, speed, arc_length_at, natural_from_arc_length, natural_derivative
   :no-index:
   :no-inherited-members:

The underlying functions are
:py:func:`~py_gearworks.function_generators.involute_circle`,
:py:func:`~py_gearworks.function_generators.involute_circle_derivative`,
:py:func:`~py_gearworks.function_generators.involute_circle_speed`,
:py:func:`~py_gearworks.function_generators.involute_circle_arc_length` and
:py:func:`~py_gearworks.function_generators.involute_circle_arc_length_inverse`.
