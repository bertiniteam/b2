# This file is part of Bertini 2.
#
# python/bertini/_points.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/_points.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/_points.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Private: the one place a point vector handed in from Python is put into a shape the native
overloads accept.

The native functions that take a point take an ``Eigen::Matrix`` of ``complex<double>`` or of
``complex_mp``, and Boost.Python matches those by the array's dtype.  A caller has several
faithful ways to write the same vector that do *not* match:

* a plain ``list`` or ``tuple`` of numbers;
* an OBJECT-dtype array of multiprecision values.  ``np.array`` over ``complex_mp`` values infers
  the registered ``complex_mp`` dtype, which does match -- but an array built with
  ``dtype=object``, or grown by assignment, or sliced out of a larger object array, holds the same
  values behind a dtype no overload matches.

Unconverted, each produces an argument error quoting C++ Eigen types, which is a bug by the rule
that no C++ converter error reaches a Python caller raw (issues #348, #367).

This module holds the conversion once, rather than in each module that owns such a seam.
"""

import numpy as _np


def coerce_point_vector(value):
    """A point vector in a shape the native overloads accept.

    Returns the value unchanged unless it is a list/tuple, or a one-dimensional object-dtype
    numpy array whose every entry is a number or an interval.  Converted vectors come back as a
    numpy array: ``complex_iv_mp`` when any entry is an interval (a box: the other entries become
    the single points they are, and a float among them is refused), ``complex_mp`` when any entry
    is already multiprecision, double otherwise -- so the same call reaches the interval overload,
    the multiprecision one or the double one according to what the caller supplied.  An array of
    ``real_iv_mp`` comes back as ``complex_iv_mp``, and a two-dimensional array with a single row
    or a single column comes back one-dimensional.

    Anything else passes through untouched, including an object array holding something other than
    numbers: widening what works must not silently reinterpret what did not.

    Parameters
    ----------
    value : object
        The candidate point vector, or any other argument.

    Returns
    -------
    object
        The value, converted if it was a convertible vector and unchanged otherwise.
    """
    from bertini._pybertini.multiprec import complex_mp as _complex_mp, real_mp as _real_mp
    from bertini._pybertini.interval import complex_iv_mp as _complex_iv_mp, real_iv_mp as _real_iv_mp

    if isinstance(value, _np.ndarray):
        if value.ndim == 2 and 1 in value.shape:
            value = value.reshape(-1)                # a point written as one row or one column
        if value.dtype == _np.dtype(_real_iv_mp):
            return value.astype(_complex_iv_mp)      # real intervals are boxes with no imaginary extent
        if value.dtype != object or value.ndim != 1:
            return value
        if not all(isinstance(e, (_complex_iv_mp, _real_iv_mp, _complex_mp, _real_mp, int, float, complex))
                   for e in value):
            return value
        value = list(value)
    elif not isinstance(value, (list, tuple)):
        return value

    if any(isinstance(e, (_complex_iv_mp, _real_iv_mp)) for e in value):
        if any(isinstance(e, (float, complex)) for e in value):
            raise TypeError("a box holds intervals and exact points, not a float: 0.1 is not one tenth.  "
                            "Write complex_iv_mp(x) for the double itself, or give a decimal string.")
        return _np.array([e if isinstance(e, _complex_iv_mp) else _complex_iv_mp(e) for e in value])
    if any(isinstance(e, (_complex_mp, _real_mp)) for e in value):
        return _np.array([e if isinstance(e, _complex_mp) else _complex_mp(e) for e in value])
    return _np.asarray(value, dtype=complex)


# --- points compared as the solve compares its endpoints (#304, #670) -----------------------------

_native_measures = None


def _measures():
    """The native module holding the point measures, imported at first use."""
    global _native_measures
    if _native_measures is None:
        from bertini._pybertini import multiprec
        _native_measures = multiprec
    return _native_measures


def _same_type_arrays(p, q):
    """Whether two arguments are numpy arrays of one number dtype, which the native measures take as
    they are: the common case, kept free of the conversions (#670)."""
    return (type(p) is _np.ndarray and type(q) is _np.ndarray and p.dtype == q.dtype
            and p.dtype != object)

def _common_point_type(p, q):
    """Two point vectors as arrays of one number type, the wider of the two: multiprecision over double,
    complex over real.  The native measures take two points of one type."""
    from bertini._pybertini.multiprec import complex_mp as _complex_mp, real_mp as _real_mp

    p, q = coerce_point_vector(p), coerce_point_vector(q)
    p, q = _np.asarray(p), _np.asarray(q)
    if p.dtype == q.dtype:
        return p, q

    def kind(a):
        if a.dtype == _np.dtype(_complex_mp):
            return True, True
        if a.dtype == _np.dtype(_real_mp):
            return True, False
        return False, _np.iscomplexobj(a)

    (p_mp, p_complex), (q_mp, q_complex) = kind(p), kind(q)
    multiprecision, complex_ = p_mp or q_mp, p_complex or q_complex
    if multiprecision:
        target = _complex_mp if complex_ else _real_mp
        convert = lambda a: a if a.dtype == _np.dtype(target) else _np.array([target(v) for v in a], dtype=_np.dtype(target))
    else:
        convert = lambda a: a.astype(complex if complex_ else float)
    return convert(p), convert(q)


def norm_inf(p):
    """The infinity norm of a point, ``max_i |p_i|``, as a float (#670).

    One core call: a multiprecision point's entries are measured from their parts rounded to doubles,
    so nothing is allocated per entry, and the result is accurate to a double.

    Parameters
    ----------
    p : array_like
        The point: a numpy array of ``complex_mp``, ``real_mp``, complex or float, or a list of numbers.

    Returns
    -------
    float
        ``max_i |p_i|``; 0.0 for an empty point.
    """
    if type(p) is _np.ndarray and p.dtype != object:
        return _measures().norm_inf(p)
    return _measures().norm_inf(_np.asarray(coerce_point_vector(p)))


def relative_distance(p, q):
    """The distance between two points relative to their size, as a float (#670).

    ``max_i |p_i - q_i| / max(1, norm_inf(p), norm_inf(q))``: absolute for points of size up to 1,
    relative beyond, and symmetric in ``p`` and ``q``.  It is the measure the zero-dimensional solve
    groups its endpoints by, and :func:`is_distinct_up_to` compares it to a tolerance; a caller
    looking for the nearest of several points wants the value.  A multiprecision difference is taken
    at the higher of the two numbers' precisions, never the default precision, so points known to
    more digits than the default are compared to all of them.

    Parameters
    ----------
    p, q : array_like
        The points, of one length.  Of any number types: a double point compared with a multiprecision
        one is converted to multiprecision, exactly.

    Returns
    -------
    float
        The relative distance.

    Raises
    ------
    InvalidArgument
        If the points differ in length.
    """
    if _same_type_arrays(p, q):
        return _measures().relative_distance(p, q)
    return _measures().relative_distance(*_common_point_type(p, q))


def is_distinct_up_to(p, q, tol):
    """Whether two points differ by more than ``tol`` relative to their size (#304, #670).

    True when ``relative_distance(p, q) > tol``, that is when
    ``max_i |p_i - q_i| > tol * max(1, norm_inf(p), norm_inf(q))``; False when they are the same to
    within it.  The solve groups its endpoints by the same measure.  Points of different lengths are
    distinct.  (Before 5.0 the tolerance was absolute: ``max_i |p_i - q_i| > tol``.)

    Parameters
    ----------
    p, q : array_like
        The points, of any number types, as for :func:`relative_distance`.
    tol : float
        The relative tolerance.

    Returns
    -------
    bool
        Whether the points are distinct.
    """
    if _same_type_arrays(p, q):
        return _measures().is_distinct_up_to(p, q, float(tol))
    return _measures().is_distinct_up_to(*_common_point_type(p, q), float(tol))
