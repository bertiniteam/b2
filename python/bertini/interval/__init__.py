# This file is part of Bertini 2.
#
# python/bertini/interval/__init__.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/interval/__init__.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/interval/__init__.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""
Interval types: numbers replaced by sets that are guaranteed to contain them.

* ``real_iv_mp`` -- a real interval at any precision.
* ``complex_iv_mp`` -- a box in the complex plane: a real interval for each of the real and
  imaginary parts.

Every operation on intervals returns an interval that contains the exact result for every point
of its operands, rounding outward.  Evaluating a system over a box of intervals
(``System.eval``, ``System.eval_jacobian``) therefore returns intervals that contain the system's
values, and its Jacobian, at every point of the box -- a statement about infinitely many points,
proved by one evaluation.  That is the ingredient of certifying a solution.

The arithmetic is FLINT's Arb.  Both types are numpy dtypes, so a box is a plain numpy array:
``np.array([complex_iv_mp(...), ...])``.

An interval is a set and not a number: it has no ordering, and it does not convert to a float.
Take ``mid`` for a point of it.  ``==`` means *certainly equal* (both the same single point); to
ask whether two intervals could be the same number, use ``overlaps``.
"""

import numpy as _np

from bertini._pybertini import interval as _native
from bertini._pybertini.interval import real_iv_mp, complex_iv_mp
from bertini._pybertini.interval import abs, sqrt, exp, log, sin, cos, tan   # noqa: A004 (interval versions, on purpose)
from bertini._pybertini.multiprec import real_mp as _real_mp, complex_mp as _complex_mp

__all__ = ['real_iv_mp', 'complex_iv_mp',
           'precision', 'box', 'mid', 'rad', 'is_finite', 'contains', 'contains_interior', 'overlaps',
           'abs', 'sqrt', 'exp', 'log', 'sin', 'cos', 'tan']


def _is_interval(value):
    return isinstance(value, (real_iv_mp, complex_iv_mp))


def _intervals(value, asked_by):
    """``value`` as an interval or an array of intervals, or a TypeError naming who asked."""
    value = _as_array(value)
    if isinstance(value, _np.ndarray):
        if value.dtype in (_np.dtype(real_iv_mp), _np.dtype(complex_iv_mp)):
            return value
        raise TypeError(f"{asked_by} takes an interval or an array of intervals, not an array of {value.dtype}")
    if _is_interval(value):
        return value
    raise TypeError(f"{asked_by} takes an interval or an array of intervals, not a {type(value).__name__}")


def _elementwise(function, dtype, first, *rest):
    """``function`` applied to a scalar, or entry by entry to an array into a new array of ``dtype``.

    ``rest`` holds further arguments: an array of the same shape is taken entry by entry, anything
    else is passed whole to every call.
    """
    if not isinstance(first, _np.ndarray):
        return function(first, *rest)
    for other in rest:
        if isinstance(other, _np.ndarray) and other.shape != first.shape:
            raise ValueError(f"shapes differ: {first.shape} and {other.shape}")
    result = _np.empty(first.shape, dtype=dtype)
    for index in _np.ndindex(first.shape):
        result[index] = function(first[index], *(other[index] if isinstance(other, _np.ndarray) else other
                                                 for other in rest))
    return result


def _as_array(value):
    """A list or tuple as a numpy array; anything else unchanged."""
    if isinstance(value, (list, tuple)):
        return _np.array(value)
    return value


def _point_as_box(center):
    """The complex box that is exactly one point."""
    if isinstance(center, complex_iv_mp):
        return center
    if isinstance(center, (real_iv_mp, _complex_mp, _real_mp, int)) and not isinstance(center, bool):
        return complex_iv_mp(center)
    if isinstance(center, (float, complex, _np.floating, _np.complexfloating, _np.integer)):
        return complex_iv_mp(complex(center))
    raise TypeError(f"cannot make a box around a {type(center).__name__}")


def _radius_as_real_mp(radius):
    if isinstance(radius, _real_mp):
        value = radius
    elif isinstance(radius, bool):
        raise TypeError("a radius is a number, not a bool")
    elif isinstance(radius, (int, str)):
        value = _real_mp(radius)
    elif isinstance(radius, (float, _np.floating)):
        value = _real_mp(repr(float(radius)))
    else:
        raise TypeError(f"a radius is a real_mp, an int, a decimal string or a float, not a {type(radius).__name__}")
    infinity = _real_mp("inf")
    if value != value or value == infinity or value == -infinity:      # value != value: not a number
        raise ValueError("a radius is a finite number")
    if value < 0:
        raise ValueError("a radius is not negative")
    return value


def box(center, radius):
    """The complex box of a given radius around a point, or around each point of an array.

    The box around ``c`` holds every complex number whose real part is within ``radius`` of
    ``c``'s and whose imaginary part is within ``radius`` of ``c``'s: a square of side
    ``2 * radius`` centered at ``c``.  The result is rounded outward, so it contains that square.

    Parameters
    ----------
    center : complex_mp, real_mp, int, complex, float, an interval, or an array or list of them
        The point (or points) to put a box around.  Held exactly; a float or complex is taken as
        the double it is.  An interval given here is widened by ``radius``.
    radius : real_mp, int, str or float
        The half-width of the box, the same for every entry.  A string is read as a decimal
        (``"1e-10"``); a float is read through its shortest decimal form.  Not negative.

    Returns
    -------
    complex_iv_mp or numpy.ndarray
        One box for one point; for an array, an array of boxes of the same shape.

    Examples
    --------
    >>> import bertini
    >>> from bertini.interval import box
    >>> b = box(bertini.complex_mp("1.5", "-0.25"), "1e-3")
    >>> b.contains(bertini.complex_mp("1.5005", "-0.2495"))
    True
    >>> b.contains(bertini.complex_mp("1.502", "-0.25"))
    False
    """
    r = _radius_as_real_mp(radius)
    spread = real_iv_mp(-r, r)
    offset = complex_iv_mp(spread, spread)
    return _elementwise(lambda c: _point_as_box(c) + offset, complex_iv_mp, _as_array(center))


def mid(x):
    """The midpoint of an interval, or of each interval of an array.

    The midpoint is one point of the interval, held exactly.  Taking it is a choice: nothing says
    the number the interval stands for is at the middle.

    Parameters
    ----------
    x : real_iv_mp, complex_iv_mp, or an array of either
        The interval or intervals.

    Returns
    -------
    real_mp, complex_mp or numpy.ndarray
        ``real_mp`` for a real interval, ``complex_mp`` for a box; an array of them for an array.
    """
    x = _intervals(x, "mid")
    if isinstance(x, _np.ndarray):
        dtype = _real_mp if x.dtype == _np.dtype(real_iv_mp) else _complex_mp
        return _elementwise(lambda e: e.mid, dtype, x)
    return x.mid


def _one_radius(x):
    if isinstance(x, real_iv_mp):
        return x.rad
    re, im = x.real.rad, x.imag.rad
    return re if re >= im else im


def rad(x):
    """The radius of an interval, or of each interval of an array: how wide it is.

    For a real interval, half its width.  For a complex box, the larger of the radii of its real
    and imaginary parts.  Exact.  A radius of zero says the interval is a single point; an
    interval that is not finite has no finite radius.

    Parameters
    ----------
    x : real_iv_mp, complex_iv_mp, or an array of either
        The interval or intervals.

    Returns
    -------
    real_mp or numpy.ndarray
        The radius; for an array, an array of ``real_mp`` of the same shape.
    """
    return _elementwise(_one_radius, _real_mp, _intervals(x, "rad"))


def is_finite(x):
    """Whether an interval is bounded, or which intervals of an array are.

    An interval that is not finite came from an operation that could not be bounded -- a quotient
    by an interval containing zero, a logarithm across its branch cut.  It contains every value,
    so it says nothing.  Check this before reading anything else from a result.

    Parameters
    ----------
    x : real_iv_mp, complex_iv_mp, or an array of either
        The interval or intervals.

    Returns
    -------
    bool or numpy.ndarray
        For an array, a boolean array of the same shape.
    """
    x = _intervals(x, "is_finite")
    if isinstance(x, _np.ndarray):
        return _np.isfinite(x)
    return x.is_finite()


def contains(outer, inner):
    """Whether an interval contains a number or another interval, edges allowed.

    With arrays, entry by entry: ``outer`` an array, and ``inner`` an array of the same shape or
    one value tested against every entry.

    Parameters
    ----------
    outer : real_iv_mp, complex_iv_mp, or an array of either
        The containing interval or intervals.
    inner : a number, an interval, or an array of either
        What is asked about: a ``real_mp``, ``complex_mp``, ``rational_mp``, ``int`` or an interval.

    Returns
    -------
    bool or numpy.ndarray
        For an array, a boolean array of the same shape.
    """
    return _elementwise(lambda o, i: o.contains(i), bool, _intervals(outer, "contains"), _as_array(inner))


def contains_interior(outer, inner):
    """Whether an interval contains another in its interior: contained, and touching no edge.

    This is the containment a Krawczyk test asks for.  With arrays, entry by entry, as for
    :func:`contains`.

    Parameters
    ----------
    outer : real_iv_mp, complex_iv_mp, or an array of either
        The containing interval or intervals.
    inner : an interval, a multiprecision number, or an array of either
        What is asked about.  A number is strictly inside when it lies on no edge.

    Returns
    -------
    bool or numpy.ndarray
        For an array, a boolean array of the same shape.
    """
    return _elementwise(lambda o, i: o.contains_interior(i), bool, _intervals(outer, "contains_interior"), _as_array(inner))


def overlaps(a, b):
    """Whether two intervals share a point: whether they could be the same number.

    With arrays, entry by entry, as for :func:`contains`.

    Parameters
    ----------
    a : real_iv_mp, complex_iv_mp, or an array of either
        One interval or array of intervals.
    b : an interval of the same type, or an array of them
        The other.

    Returns
    -------
    bool or numpy.ndarray
        For an array, a boolean array of the same shape.
    """
    return _elementwise(lambda x, y: x.overlaps(y), bool, _intervals(a, "overlaps"), _as_array(b))


def precision(x, digits=None):
    """The working precision of an interval or an array of intervals, or a copy at another one.

    ``precision(x)`` reads it; for an array, that of its first entry.  ``precision(x, digits)``
    returns a copy whose every entry works at ``digits``; the argument is left as it is.

    The precision of an interval is what later operations on it round to (outward).  Changing it
    rounds nothing: every entry of the copy is the same set as before.

    Parameters
    ----------
    x : real_iv_mp, complex_iv_mp, or an array of either
        The interval or intervals.
    digits : int, optional
        The precision to give the copy, in decimal digits.  Omit to read the precision.

    Returns
    -------
    int, an interval, or numpy.ndarray
        The precision when ``digits`` is omitted; otherwise the copy, of the shape of ``x``.

    Raises
    ------
    ValueError
        Reading the precision of an empty array, which has none.
    """
    x = _intervals(x, "precision")
    if not isinstance(x, _np.ndarray):
        if digits is None:
            return x.precision
        result = type(x)(x)
        result.precision = digits
        return result
    if x.size == 0:
        if digits is None:
            raise ValueError("an empty array has no precision")
        return x.copy()
    if digits is None:
        return x.flat[0].precision
    if x.ndim in (1, 2):
        # through Eigen; the reshape undoes eigenpy's habit of flattening a one-row matrix
        return _np.asarray(_native.precision(x, digits)).reshape(x.shape)
    return _elementwise(lambda e: precision(e, digits), x.dtype, x)
