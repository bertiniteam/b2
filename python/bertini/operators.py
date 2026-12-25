# This file is part of Bertini 2.
#
# python/bertini/operators.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/operators.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/operators.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The symbolic math vocabulary, for a star import.

::

    from bertini.operators import *

    f = sin(x) + Pi*y - E          # x, y Variables -> an expression
    g = sqrt(2)/2 * x              # sqrt(2) is the exact square root of two, a node
    h = exp(I*Pi*x)

Every function here builds a node, whatever it is given: an expression, or an exact number
(``int``, ``fractions.Fraction``, an exact string such as ``'1/3'``, or a bertini multiprecision
number), which becomes its exact node first.  A float is refused, as everywhere an expression is
built.  ``E``, ``Pi`` and ``I`` are the exact constants.

**To compute with numbers, use numpy.**  The multiprecision types are numpy dtypes with their own
loops, so ``np.sin(bertini.real_mp('0.5'))`` and ``np.exp(mp_array)`` keep every digit;
``bertini.real``, ``imag``, ``abs``, ``arg``, ``conj``, ``norm`` and ``is_real`` fill the places
where numpy cannot (its ``.real`` and ``np.angle`` on a multiprecision array).  One name never
means both a symbol and a number (ADR-0105).
"""

from .symbolics import sin, cos, tan, asin, acos, atan, exp, log, sqrt  # noqa: F401
from . import E, Pi, I  # noqa: F401


__all__ = [
    'sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'exp', 'log', 'sqrt',
    'E', 'Pi', 'I',
]
