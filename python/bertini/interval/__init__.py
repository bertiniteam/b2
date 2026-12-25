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
proved by one evaluation.  That is the ingredient of certifying a solution, and ``krawczyk``
is the test that does it: it proves that a box holds exactly one root of a system, or none.

The arithmetic is FLINT's Arb.  Both types are numpy dtypes, so a box is a plain numpy array:
``np.array([complex_iv_mp(...), ...])``.

An interval is a set and not a number: it has no ordering, and it does not convert to a float.
Take ``mid`` for a point of it.  ``==`` means *certainly equal* (both the same single point); to
ask whether two intervals could be the same number, use ``overlaps``.
"""

import numpy as _np

from bertini._pybertini import interval as _native
from bertini._pybertini.interval import real_iv_mp, complex_iv_mp
from bertini._pybertini.interval import KrawczykVerdict
from bertini._pybertini.interval import abs, sqrt, exp, log, sin, cos, tan   # noqa: A004 (interval versions, on purpose)
from bertini._pybertini.multiprec import real_mp as _real_mp, complex_mp as _complex_mp

__all__ = ['real_iv_mp', 'complex_iv_mp',
           'precision', 'at_precision', 'max_precision', 'working_precision', 'at_working_precision', 'box', 'mid', 'rad', 'is_finite', 'contains', 'contains_interior', 'overlaps',
           'krawczyk', 'KrawczykResult', 'KrawczykVerdict',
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

    With arrays, entry by entry, as for :func:`contains`.  (:func:`krawczyk` asks for plain
    containment, edges allowed, together with a condition on a norm.)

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


def _copy_at(x, digits, native, scalar_set):
    """A copy of an interval or an array of intervals, each entry given ``digits`` by ``scalar_set``
    (a scalar) or ``native`` (a vector or matrix)."""
    if not isinstance(x, _np.ndarray):
        result = type(x)(x)
        scalar_set(result, digits)
        return result
    result = x.copy()       # a copy of the array itself, so that what it is is kept
    if x.size == 0:
        return result
    if x.ndim in (1, 2):
        # through Eigen; eigenpy takes a one-column array for a vector, so the reshape gives it its column back
        result[...] = _np.asarray(native(x, digits)).reshape(x.shape)
        return result
    for index in _np.ndindex(x.shape):
        result[index] = _copy_at(x[index], digits, native, scalar_set)
    return result


def _set_in_place(x, digits, copy_at, attribute, asked_by):
    """Give ``x`` itself, every entry, ``digits``: the in-place form of ``copy_at``."""
    if isinstance(x, list):
        for index, entry in enumerate(x):
            if isinstance(entry, (list, _np.ndarray)):
                _set_in_place(entry, digits, copy_at, attribute, asked_by)
            else:
                x[index] = copy_at(_intervals(entry, asked_by), digits)
        return None
    value = _intervals(x, asked_by)
    if not isinstance(value, _np.ndarray):
        setattr(value, attribute, digits)
        return None
    if value is not x:
        raise TypeError(f"{asked_by}(x, digits) changes x in place, so x must be a numpy array or a list, not a tuple")
    if value.size:
        value[...] = copy_at(value, digits)
    return None


def at_precision(x, digits):
    """A copy of an interval or an array of intervals, every entry rounded outward to ``digits``;
    ``x`` is left as it is.

    Each entry of the copy contains the one it was copied from, and works at ``digits``.

    Parameters
    ----------
    x : real_iv_mp, complex_iv_mp, or an array (or list) of either
        The interval or intervals.
    digits : int
        The precision of the copy, in decimal digits.

    Returns
    -------
    an interval, or numpy.ndarray
        The copy, of the shape of ``x`` (a list gives an array).
    """
    return _copy_at(_intervals(x, "at_precision"), digits, _native.at_precision,
                    lambda e, d: setattr(e, "precision", d))


def at_working_precision(x, digits):
    """A copy of an interval or an array of intervals, every entry working at ``digits``; ``x`` is
    left as it is.  No entry is rounded: each is the same set as before.

    Parameters
    ----------
    x : real_iv_mp, complex_iv_mp, or an array (or list) of either
        The interval or intervals.
    digits : int
        The working precision of the copy, in decimal digits.

    Returns
    -------
    an interval, or numpy.ndarray
        The copy, of the shape of ``x`` (a list gives an array).
    """
    return _copy_at(_intervals(x, "at_working_precision"), digits, _native.at_working_precision,
                    lambda e, d: setattr(e, "working_precision", d))


def precision(x, digits=None):
    """The precision of an interval or of an array of intervals, or set it in place.

    ``precision(x)`` reads it; for an array, that of its first entry.  ``precision(x, digits)``
    rounds ``x`` itself, every entry, outward to ``digits`` and returns None, as
    ``x.precision = digits`` does for one interval: each entry then contains what it was.  For a
    copy, use :func:`at_precision`; to change only what later operations round to, use
    :func:`working_precision`.

    Parameters
    ----------
    x : real_iv_mp, complex_iv_mp, or a numpy array (or list) of either
        The interval or intervals.  A list is read, or set entry by entry.
    digits : int, optional
        The precision to set, in decimal digits.  Omit to read the precision.

    Returns
    -------
    int or None
        The precision when ``digits`` is omitted; otherwise None.

    Raises
    ------
    ValueError
        Reading the precision of an empty array, which has none.
    """
    if digits is not None:
        return _set_in_place(x, digits, at_precision, "precision", "precision")
    x = _intervals(x, "precision")
    if not isinstance(x, _np.ndarray):
        return x.precision
    if x.size == 0:
        raise ValueError("an empty array has no precision")
    return x.flat[0].precision


def max_precision(x):
    """The largest precision among intervals, in digits: of an interval, of every entry of an
    array, or of every entry of every item of a list (empty items are skipped).

    Parameters
    ----------
    x : real_iv_mp, complex_iv_mp, an array of either, or a list or tuple of any of these
        The intervals.

    Returns
    -------
    int
        The largest precision, in decimal digits.

    Raises
    ------
    ValueError
        If there is no interval to read a precision from.
    """
    if isinstance(x, (list, tuple)) and any(isinstance(item, (list, tuple, _np.ndarray)) for item in x):
        found = [max_precision(item) for item in x
                 if not (isinstance(item, (list, tuple, _np.ndarray)) and len(item) == 0)]
        if not found:
            raise ValueError("there is no interval here to read a precision from")
        return max(found)
    value = _intervals(x, "max_precision")
    if not isinstance(value, _np.ndarray):
        return value.precision
    if value.size == 0:
        raise ValueError("there is no interval here to read a precision from")
    return max(e.precision for e in value.flat)


def working_precision(x, digits):
    """Set the working precision of an interval or of an array of intervals, in place, and return
    None: what later operations on each entry round to.  No entry is rounded: each stays exactly
    the set it was, as ``x.working_precision = digits`` leaves one interval.

    Parameters
    ----------
    x : real_iv_mp, complex_iv_mp, or a numpy array (or list) of either
        The interval or intervals.
    digits : int
        The working precision to set, in decimal digits.
    """
    return _set_in_place(x, digits, at_working_precision, "working_precision", "working_precision")


class KrawczykResult:
    """What one Krawczyk test found: returned by :func:`krawczyk`.

    Attributes
    ----------
    verdict : KrawczykVerdict
        ``UniqueRoot``: the box holds exactly one root of the system, and it is a regular root.
        ``NoRoot``: the box holds no root.  ``Undecided``: nothing is proved; the box may hold no
        root, one, or several.
    image : numpy.ndarray
        The box the Krawczyk operator returns, an array of ``complex_iv_mp``.  Every root of the
        system in the box that was tested is in it, whatever the verdict.  Empty when the operator
        was not evaluated: the box or the center is not finite, or the Jacobian at the midpoint
        could not be inverted.
    contraction_bound : real_mp
        An upper bound for ``sqrt(2) * ||1 - Y JF(box)||``.  The second condition for a unique root
        is that this is below 1, and then it is the factor by which each step of ``x - Y F(x)``
        shrinks the distance to the root.  Infinite when it was not computed.
    code : bertini.tracking.SuccessCode
        ``MatrixSolveFailure`` when the Jacobian at the midpoint could not be inverted, ``Success``
        otherwise.  ``Success`` says that nothing went wrong, not that the operator was evaluated:
        for a box or a center that is not finite it was not, and ``image`` is empty.
    is_undecided_due_to_branch_cut : bool
        Whether the box meets a branch cut of the system: somewhere over the box, what a ``log``,
        a ``sqrt``, a power or an inverse trigonometric function is applied to reaches that
        function's cut, as far as its enclosure can tell.  The system is then not known to be
        analytic on the box, the verdict is ``Undecided`` and ``image`` is empty.  A smaller box,
        or one away from the cut, may not meet it.
    """

    def __init__(self, verdict, image, contraction_bound, code, is_undecided_due_to_branch_cut=False):
        self.verdict = verdict
        self.image = image
        self.contraction_bound = contraction_bound
        self.code = code
        self.is_undecided_due_to_branch_cut = is_undecided_due_to_branch_cut

    @property
    def is_certified_unique_root(self):
        """Whether the box is certified to hold exactly one root, a regular one."""
        return self.verdict == KrawczykVerdict.UniqueRoot

    @property
    def is_certified_no_root(self):
        """Whether the box is certified to hold no root."""
        return self.verdict == KrawczykVerdict.NoRoot

    @property
    def is_undecided(self):
        """Whether the test proved nothing about the box."""
        return self.verdict == KrawczykVerdict.Undecided

    def __repr__(self):
        return f"KrawczykResult(verdict={self.verdict!s}, contraction_bound={float(self.contraction_bound):.3g})"


def _point_as_complex_mp(value, what):
    if isinstance(value, _complex_mp):
        return value
    if isinstance(value, (bool, _np.bool_)):
        raise TypeError(f"{what} holds numbers, not a bool")
    if isinstance(value, _real_mp):
        return _complex_mp(value)
    if isinstance(value, (int, _np.integer)):
        value = int(value)
        if -2**62 < value < 2**62:
            return _complex_mp(value)
        return _complex_mp(_real_mp(str(value)))      # past a machine word: by its digits, at the default precision
    if isinstance(value, (float, complex, _np.floating, _np.complexfloating)):
        return _complex_mp(complex(value))
    raise TypeError(f"{what} holds points (complex_mp, real_mp, int, float or complex), not a {type(value).__name__}")


def _points(values, what):
    """``values`` as a numpy array of ``complex_mp`` of the same shape, each entry checked on its own.

    A list goes into an object array first, so that numpy does not turn a ``True`` beside a float
    into ``1.0`` or an ``int`` into a double before the entries are looked at.
    """
    given = values if isinstance(values, _np.ndarray) else _np.array(values, dtype=object)
    converted = _np.empty(given.shape, dtype=_complex_mp)
    for index in _np.ndindex(given.shape):
        converted[index] = _point_as_complex_mp(given[index], what)
    return converted


def _krawczyk_in_double(system, box):
    """The Krawczyk test of a box of ``complex_iv_mp``, carried out in double precision interval arithmetic.

    The box is rounded outward to doubles and that box is tested.  ``UniqueRoot`` is returned only
    when the image lies in the box that was handed in, so the verdict is about that box; ``NoRoot``
    for the larger box is ``NoRoot`` for it.  ``Undecided`` says only that double precision did not
    decide: the box may be too small for doubles, or the system may use a function the double
    intervals lack (anything but sums, products, quotients and integer powers), and
    :func:`krawczyk` on the same box may decide.

    Private: :func:`bertini.certify` tries it before the multiprecision test.

    Parameters
    ----------
    system : bertini.System
        A square system without a path variable.
    box : array of complex_iv_mp
        The box to test, one interval per variable.

    Returns
    -------
    KrawczykResult
        As :func:`krawczyk` returns, the image an array of ``complex_iv_mp``.
    """
    verdict, image, bound, code, due_to_branch_cut = _native.krawczyk_in_double(system, box)
    return KrawczykResult(verdict, _np.asarray(image).reshape(-1), bound, code, bool(due_to_branch_cut))


def krawczyk(system, box, center=None, Y=None):
    """Test whether a box holds exactly one root of a square system: the Krawczyk test.

    One evaluation of the system's values at a point and of its Jacobian over the whole box, in
    interval arithmetic, gives a second box, the *image*

    .. math:: K = c - Y\\,F(c) + \\bigl(1 - Y\\,JF(X)\\bigr)(X - c),

    and what is proved is read off it:

    * if ``K`` lies in the box and ``sqrt(2) * ||1 - Y JF(X)|| < 1``, the box holds **exactly one
      root**, and it is a regular root;
    * if ``K`` and the box share no point, the box holds **no root**;
    * otherwise nothing is proved.

    Every root in the box is in ``K``, whatever the verdict (when it is finite).  That settles whether two certified
    boxes ``A`` and ``B`` hold the same root: if the image of ``A`` lies in ``B`` they do, and if
    the image of ``A`` and ``B`` share no point they do not.  Boxes that share no point hold
    different roots; boxes that merely overlap prove neither.

    The center ``c`` and the matrix ``Y`` steer the test and do not need to be exact: any point
    of the box and any matrix give a rigorous verdict, and poor ones give ``Undecided``.  Left
    out, they are the midpoint of the box and the inverse of the Jacobian there.

    The statements are Theorem 3.6 and Lemma 6.1 of Breiding, Rose and Timme, "Certifying zeros
    of polynomial systems using interval arithmetic", arXiv:2011.05000.

    The test is of one box.  It does not look for a box that certifies: make the box with
    :func:`box`, around a point refined to well within its radius.  :func:`bertini.certify` does
    the refining and the choosing, and is the function to reach for first.

    The test runs at one precision, the largest among the box and the center.  A certificate is
    about the system as it is stored: an expression simplified when it was written (``x**2 / x``
    is stored as ``x``) is certified as simplified.

    Parameters
    ----------
    system : bertini.System
        A square system (as many functions as variables) without a path variable.  For a system
        squared by randomization the certificate is about the randomized system.  It may be
        polynomial or rational, and may use ``exp``, ``sin``, ``cos`` and ``tan``.  It may also
        use ``log``, ``sqrt``, the inverse trigonometric functions and powers whose exponent is
        not written as an integer (``x**Rational('1/2')``, ``x**y``, ``2**x``): those are not
        analytic across their branch cuts, so a box over which one of them is applied to
        something that reaches its cut is not tested.  The verdict for it is ``Undecided``, and
        ``is_undecided_due_to_branch_cut`` says why.
    box : array of complex_iv_mp
        The box to test, one interval per variable.
    center : array_like, one-dimensional, optional
        A point of the box, one number per variable: ``complex_mp``, ``real_mp``, ``int``,
        ``float`` or ``complex``.  Given together with ``Y``.  Any point of the box is admissible.
        A ``float`` becomes a ``complex_mp`` at the default precision, which holds a double
        exactly from 17 digits up.
    Y : array_like, two-dimensional, optional
        A matrix with as many rows and columns as the system has variables, of the same kinds of
        number.  Given together with ``center``.

    Returns
    -------
    KrawczykResult
        The verdict, the image, the contraction bound, a success code, and whether the box was
        undecided due to a branch cut.

    Raises
    ------
    RuntimeError
        The system is not square or has a path variable; a size does not match; or the center
        is not in the box.  (A box or a center that is not finite does not raise, and neither does
        a box that meets a branch cut: the verdict is ``Undecided``.)
    TypeError
        The first argument is not a system; the box is not made of intervals; the center is not
        one-dimensional or ``Y`` not two-dimensional, or an entry of either is not a number; or
        only one of ``center`` and ``Y`` was given.

    Examples
    --------
    >>> import bertini
    >>> from bertini.interval import box, krawczyk
    >>> x = bertini.Variable('x')
    >>> system = bertini.System()
    >>> _ = system.add_variable_group(bertini.VariableGroup([x]))
    >>> _ = system.add_function(x**2 - 3)
    >>> result = krawczyk(system, box([bertini.complex_mp("1.732", "0")], "1e-2"))
    >>> result.is_certified_unique_root
    True
    >>> krawczyk(system, box([bertini.complex_mp("10", "0")], "0.5")).is_certified_no_root
    True
    """
    from bertini._points import coerce_point_vector
    from bertini._pybertini.system import System as _System

    if not isinstance(system, _System):
        raise TypeError(f"krawczyk tests a bertini.System, not a {type(system).__name__}")

    box = coerce_point_vector(_as_array(box))
    if not (isinstance(box, _np.ndarray) and box.dtype == _np.dtype(complex_iv_mp) and box.ndim == 1):
        raise TypeError("krawczyk tests a box: a one-dimensional array of complex_iv_mp, one interval per "
                        "variable.  bertini.interval.box(point, radius) makes one around a point.")

    if center is None and Y is None:
        verdict, image, bound, code, due_to_branch_cut = _native.krawczyk(system, box)
    elif center is None or Y is None:
        raise TypeError("krawczyk takes the center and the matrix Y together, or neither")
    else:
        center_array = _points(center, "the center")
        if center_array.ndim == 2 and 1 in center_array.shape:
            center_array = center_array.reshape(-1)        # a point written as one row or one column
        if center_array.ndim != 1:
            raise TypeError("the center is one-dimensional: one number per variable")
        Y_array = _points(Y, "the matrix Y")
        if Y_array.ndim != 2:
            raise TypeError("the matrix Y is two-dimensional: one row and one column per variable")
        verdict, image, bound, code, due_to_branch_cut = _native.krawczyk(system, box, center_array, Y_array)

    return KrawczykResult(verdict, _np.asarray(image).reshape(-1), bound, code, bool(due_to_branch_cut))
