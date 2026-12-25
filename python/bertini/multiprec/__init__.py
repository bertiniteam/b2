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


_native_at_precision = _pybmp.at_precision


_DOUBLE_DIGITS = 16   # a double's precision, in digits (bertini.DOUBLE_PRECISION_DIGITS)


def _numbers(value, asked_by):
    """``value`` as a number or a numpy array of numbers, multiprecision or double; a TypeError
    otherwise.  A list or tuple becomes an array."""
    import numpy as np
    if isinstance(value, (real_mp, complex_mp, float, complex)) and not isinstance(value, bool):
        return value
    if isinstance(value, (np.floating, np.complexfloating)):
        return value
    if isinstance(value, (list, tuple)):
        value = np.array(value)
    if isinstance(value, np.ndarray) and (value.dtype in (np.dtype(real_mp), np.dtype(complex_mp))
                                          or value.dtype.kind in 'fc'):
        return value
    raise TypeError(f"{asked_by} takes a number, or an array of numbers (multiprecision or double), "
                    f"not {type(value).__name__}")


def _is_double(value):
    import numpy as np
    if isinstance(value, np.ndarray):
        return value.dtype.kind in 'fc'
    return isinstance(value, (float, complex, np.floating, np.complexfloating))


def _refuse_for_double(digits):
    if digits != _DOUBLE_DIGITS:
        raise ValueError(f"a double has the precision of a double, {_DOUBLE_DIGITS} digits, "
                         f"and cannot be given {digits}")


def at_precision(x, digits):
    """A copy of a number, or of an array of them, with every entry rounded to ``digits``; ``x`` is
    left as it is.

    Rounding to more digits adds none that are correct: the new ones are zeros.  A double has one
    precision, 16 digits, and is copied as it is; asking it for another raises ValueError.

    Parameters
    ----------
    x : real_mp, complex_mp, a double, or an array (or list) of any of these
        The number or numbers.
    digits : int
        The precision of the copy, in decimal digits.

    Returns
    -------
    a number, or numpy.ndarray
        The copy, of the type and shape of ``x`` (a list gives an array).
    """
    import numpy as np
    x = _numbers(x, "at_precision")
    if _is_double(x):
        _refuse_for_double(digits)
        return x.copy() if isinstance(x, np.ndarray) else x
    if not isinstance(x, np.ndarray):
        copy = type(x)(x)
        copy.precision = digits
        return copy
    # a copy of the array itself, so that what it is (a solution, with its provenance, say) is kept:
    # a number at another precision is the same number
    result = x.copy()
    if x.size == 0:
        return result
    if x.ndim in (1, 2):
        # The native function has a vector and a matrix form, and eigenpy takes a 1-D array for a
        # one-column matrix and a one-column array for a vector, so the rounded entries are given
        # the shape of the array passed (ADR-0104).
        result[...] = np.asarray(_native_at_precision(x, digits)).reshape(x.shape)
        return result
    for index in np.ndindex(x.shape):
        result[index] = at_precision(x[index], digits)
    return result


def max_precision(x):
    """The largest precision among numbers, in digits: of a number, of every entry of an array, or
    of every entry of every item of a list (such as a solve's solutions, which can come back at
    different precisions; empty items are skipped).  A double's is 16.

    With :func:`precision`, it makes numbers alike without losing digits:
    ``bertini.precision(points, bertini.max_precision(points))``.

    Parameters
    ----------
    x : a number, an array of numbers, or a list or tuple of any of these
        The numbers, multiprecision or double.

    Returns
    -------
    int
        The largest precision, in decimal digits.

    Raises
    ------
    ValueError
        If there is no number to read a precision from.
    """
    import numpy as np
    if isinstance(x, (list, tuple)) and any(isinstance(item, (list, tuple, np.ndarray)) for item in x):
        found = [max_precision(item) for item in x
                 if not (isinstance(item, (list, tuple, np.ndarray)) and len(item) == 0)]
        if not found:
            raise ValueError("there is no number here to read a precision from")
        return max(found)
    value = _numbers(x, "max_precision")
    if isinstance(value, np.ndarray) and value.size == 0:
        raise ValueError("there is no number here to read a precision from")
    if _is_double(value):
        return _DOUBLE_DIGITS
    if not isinstance(value, np.ndarray):
        return value.precision
    return max(e.precision for e in value.flat)


def precision(x, digits=None):
    """The precision of a number or of an array of numbers, or set it in place.

    ``precision(x)`` reads it, in digits; for an array, that of its first entry.
    ``precision(x, digits)`` rounds ``x`` itself, every entry, to ``digits`` and returns None, as
    ``x.precision = digits`` does for a number.  For a rounded copy, use :func:`at_precision`.  A
    double's precision is 16 and cannot be set to another.

    Parameters
    ----------
    x : real_mp, complex_mp, a double, or a numpy array (or list) of any of these
        The number or numbers.  A list is changed item by item: an array in it in place, a number
        in it replaced by its rounded copy.
    digits : int, optional
        The precision to set, in decimal digits.  Omit to read the precision.

    Returns
    -------
    int or None
        The precision when ``digits`` is omitted; otherwise None.

    Raises
    ------
    ValueError
        Reading the precision of an empty array, which has none; or asking a double for another
        precision than its own.
    """
    import numpy as np
    if digits is not None and isinstance(x, list):
        for index, item in enumerate(x):
            if isinstance(item, (list, np.ndarray)):
                precision(item, digits)
            else:
                x[index] = at_precision(item, digits)
        return None
    value = _numbers(x, "precision")
    if isinstance(value, np.ndarray) and digits is None and value.size == 0:
        raise ValueError("an empty array has no precision")
    if _is_double(value):
        if digits is None:
            return _DOUBLE_DIGITS
        _refuse_for_double(digits)
        return None
    if not isinstance(value, np.ndarray):
        if digits is None:
            return value.precision
        value.precision = digits
        return None
    if digits is None:
        return value.flat[0].precision
    if value is not x:
        raise TypeError("precision(x, digits) changes x in place, so x must be a numpy array or a list, not a tuple")
    if value.size:
        value[...] = at_precision(value, digits)
    return None


# An int_mp equals the Python int of its value, and a rational_mp the Fraction of its, so each
# hashes as that does: dictionaries and sets need equal values to hash alike.
def _int_mp_hash(self):
    return hash(int(self))


def _rational_mp_hash(self):
    from fractions import Fraction
    return hash(Fraction(str(self)))


int_mp.__hash__ = _int_mp_hash
rational_mp.__hash__ = _rational_mp_hash
