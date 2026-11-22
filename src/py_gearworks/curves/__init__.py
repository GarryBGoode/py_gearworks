# Copyright 2026 Gergely Bencsik
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#     http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.


"""Curve engine.

- curve_base: mechanism (Curve, CurveChain, CurveLenMap)
- curve_lib: concrete curves (LineCurve, ArcCurve, InvoluteCurve, RationalBezier, ...)
- curve_ops: operations on curves (intersections, fillets, rational Bezier fitting)

Import the package (``import py_gearworks.curves as crv``) to get all three.
"""

from py_gearworks.curves.curve_base import *
from py_gearworks.curves.curve_lib import *
from py_gearworks.curves.curve_ops import *
