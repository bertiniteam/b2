# This file is part of Bertini 2.
#
# python/bertini/multiprec/__init__.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/multiprec/__init__.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/multiprec/__init__.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""
Multiprecision types, and functions that operate on them.

Numeric types exposed are

* complex_mp (Boost.Multiprecision mpc)
* real_mp (Boost.Multiprecision mpfr)
* int_mp (Boost.Multiprecision mpz)
* rational_mp (Boost.Multiprecision.mpq)

For the elementary functions of these numbers use numpy: ``np.sin(real_mp('0.5'))`` keeps every
digit, gives a ``real_mp`` for a ``real_mp``, and works on arrays (ADR-0105).  The names ``sin``,
``exp`` and the rest build expressions in bertini, so they are not numeric functions here.
"""

import types as _types

from bertini._pybertini import multiprec as _pybmp

from bertini._pybertini.multiprec import *

# The bound scalar functions of these names, kept for bertini's own use and its tests, out of the
# public namespace: they give a complex_mp for a real_mp (sin(real_mp('0.5')) is complex), numpy's
# loops do not, and a public multiprec.sin beside the symbolic bertini.sin would be one name with
# two meanings, which ADR-0105 rules out.
_ELEMENTARY = ('sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'sinh', 'cosh', 'tanh',
               'asinh', 'acosh', 'atanh', 'exp', 'log', 'sqrt')
_elementary = _types.SimpleNamespace(**{_n: globals().pop(_n) for _n in _ELEMENTARY})

# (no Vector helper: eigenpy makes the mp number types work as numpy dtypes directly, so a plain
# numpy array -- e.g. np.zeros(n, dtype=bertini.complex_mp) -- is the vector.  numpy ufuncs
# (np.abs, np.exp, np.sum, ...) work on such arrays; see the "Multiprecision numbers and NumPy"
# docs page.  For the real/imaginary parts or argument of a COMPLEX ARRAY use this module's
# real()/imag()/arg() -- the ndarray .real/.imag attributes and np.angle return silently wrong
# values for user-defined dtypes, a numpy limitation.)

__all__ = dir(_pybmp)


_native_precision = _pybmp.precision


def precision(container, *digits):
    """The precision, in digits, of an array of complex_mp or real_mp: ``precision(a)``.  With
    ``digits``, ``precision(a, digits)`` is a copy of the array with every entry at that precision,
    in the shape ``a`` has.

    The native function has a vector and a matrix form, and eigenpy takes a 1-D array for a
    one-column matrix and a one-column array for a vector, so the shape that comes back depends on
    which form took the array; the copy is given the shape of the array passed (ADR-0104)."""
    result = _native_precision(container, *digits)
    if digits:
        import numpy as np
        result = np.asarray(result).reshape(np.shape(container))
    return result


# An int_mp equals the Python int of its value, and a rational_mp the Fraction of its, so each
# hashes as that does: dictionaries and sets need equal values to hash alike.
def _int_mp_hash(self):
    return hash(int(self))


def _rational_mp_hash(self):
    from fractions import Fraction
    return hash(Fraction(str(self)))


int_mp.__hash__ = _int_mp_hash
rational_mp.__hash__ = _rational_mp_hash
