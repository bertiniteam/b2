"""Random numbers, vectors, matrices and seeds: everything in bertini that draws at random.

Every draw comes from one stream per thread, so :func:`seed` reproduces all of them, and
:func:`get_state` and :func:`set_state` save and restore the stream between stages of a
computation.

A draw's name says what it gives: the field first (``real``, ``complex``, ``rational``), then the
distribution.  A ``real`` draw gives a real number (``real_mp``), never a complex one with
imaginary part 0; to hold a real number in a complex, convert it, ``complex_mp(x)``.  The
multiprecision draws are at the current default precision.

As in ``numpy.random``, ``size`` gives the shape: ``None`` (the default) is one number, an
integer a vector of that length, and a tuple an array of that shape.  ``symbolic=True`` gives
constant nodes, ready to drop into an expression, in place of numbers.

Seeds and state
    :func:`seed`, :func:`get_seed`, :func:`get_state`, :func:`set_state`, :class:`RandomState`,
    :class:`DrawStream`

Real and complex numbers
    :func:`real_bounded_modulus`, :func:`real_box`, :func:`real_unit`,
    :func:`complex_bounded_modulus`, :func:`complex_box`, :func:`complex_unit`

Exact rationals
    :func:`rational`, :func:`complex_rational`

Orthonormal matrices, exact
    :func:`real_orthonormal`, :func:`complex_orthonormal`
"""

import math as _math
import numbers as _numbers

import numpy as _np

from bertini._pybertini import random as _pybrand

seed = _pybrand.seed
get_seed = _pybrand.get_seed
get_state = _pybrand.get_state
set_state = _pybrand.set_state
RandomState = _pybrand.RandomState
DrawStream = _pybrand.DrawStream

# A solve's seed comes from the master seed and what is asked, and nothing else (ADR-0130): the solve derives it.  A solve given seed=k runs inside the scope of k and derives none;
# retrack runs a recorded solve inside the scope of its recorded seed.  Neither name is public.
_seed_for_a_solve = _pybrand._seed_for_a_solve
_ScopedSolveSeed = _pybrand._ScopedSolveSeed


def _shape(size, name):
    """The shape ``size`` asks for, as a tuple, or None for one number; raises TypeError or
    ValueError for anything that is not a shape."""
    if size is None:
        return None
    if isinstance(size, (bool, _np.bool_)):
        raise TypeError("%s: size is None, a whole number or a tuple of them; %r was given" % (name, size))
    if isinstance(size, _numbers.Integral):
        size = (size,)
    try:
        shape = tuple(size)
    except TypeError:
        raise TypeError("%s: size is None, a whole number or a tuple of them; %r was given" % (name, size)) from None
    for n in shape:
        if isinstance(n, (bool, _np.bool_)) or not isinstance(n, _numbers.Integral):
            raise TypeError("%s: size is None, a whole number or a tuple of them; %r was given" % (name, size))
        if n < 0:
            raise ValueError("%s: a size cannot be negative; %r was given" % (name, size))
    return tuple(int(n) for n in shape)


def _whole(n, what, name):
    """n as an int, if it is a whole number at least 0; raises ValueError otherwise."""
    if isinstance(n, (bool, _np.bool_)) or not isinstance(n, _numbers.Integral) or n < 0:
        raise ValueError("%s: %s is a whole number at least 0; %r was given" % (name, what, n))
    return int(n)


def _symbolic(value, symbolic):
    """value, or its constant nodes if symbolic."""
    if symbolic:
        from bertini._coefficients import to_symbolic
        return to_symbolic(value)
    return value


def _drawn(kind, size, symbolic):
    """The draws of the kind named, in the shape size asks for."""
    shape = _shape(size, kind)
    if shape is None:
        return _symbolic(_pybrand._draw(kind), symbolic)
    count = _math.prod(shape)
    values = _np.asarray(_pybrand._draws(kind, count)).reshape(shape)
    return _symbolic(values, symbolic)


def real_bounded_modulus(size=None, *, symbolic=False):
    """Real numbers of bounded modulus: ``x / sqrt(|x|)`` for ``x`` uniform on ``[-1, 1]``.

    Bertini's coefficient draw: the modulus ``sqrt(|x|)`` is at most 1 and pulled away from 0,
    so a random coefficient is neither tiny nor large.  The draw to reach for when a coefficient
    should be generic.

    Parameters
    ----------
    size : None, int or tuple of ints, default None
        The shape: None for one number, an integer for a vector of that length, a tuple for an
        array of that shape.
    symbolic : bool, default False
        False for numbers; True for constant nodes (:class:`~bertini.symbolics.Complex` leaves),
        ready to drop into an expression, each carrying the digits drawn.

    Returns
    -------
    real_mp, numpy.ndarray, or constant nodes
        One ``real_mp`` when ``size`` is None, else an array of them; nodes when ``symbolic``.
    """
    return _drawn("real_bounded_modulus", size, symbolic)


def real_box(size=None, *, symbolic=False):
    """Real numbers uniform on ``[-1, 1]``.

    Parameters
    ----------
    size : None, int or tuple of ints, default None
        The shape: None for one number, an integer for a vector of that length, a tuple for an
        array of that shape.
    symbolic : bool, default False
        False for numbers; True for constant nodes (:class:`~bertini.symbolics.Complex` leaves),
        ready to drop into an expression, each carrying the digits drawn.

    Returns
    -------
    real_mp, numpy.ndarray, or constant nodes
        One ``real_mp`` when ``size`` is None, else an array of them; nodes when ``symbolic``.
    """
    return _drawn("real_box", size, symbolic)


def real_unit(size=None, *, symbolic=False):
    """Real numbers of modulus 1: each +1 or -1, with equal chance.

    Parameters
    ----------
    size : None, int or tuple of ints, default None
        The shape: None for one number, an integer for a vector of that length, a tuple for an
        array of that shape.
    symbolic : bool, default False
        False for numbers; True for constant nodes (:class:`~bertini.symbolics.Complex` leaves),
        ready to drop into an expression, each carrying the digits drawn.

    Returns
    -------
    real_mp, numpy.ndarray, or constant nodes
        One ``real_mp`` when ``size`` is None, else an array of them; nodes when ``symbolic``.
    """
    return _drawn("real_unit", size, symbolic)


def complex_bounded_modulus(size=None, *, symbolic=False):
    """Complex numbers of bounded modulus: ``z / sqrt(|z|)`` for ``z`` uniform on the square
    ``[-1, 1] x [-1, 1]``.

    Bertini's coefficient draw: the modulus ``sqrt(|z|)`` is at most ``2**(1/4)`` and pulled away
    from 0, so a random coefficient is neither tiny nor large.  The draw to reach for when a
    coefficient should be generic.

    Parameters
    ----------
    size : None, int or tuple of ints, default None
        The shape: None for one number, an integer for a vector of that length, a tuple for an
        array of that shape.
    symbolic : bool, default False
        False for numbers; True for constant nodes (:class:`~bertini.symbolics.Complex` leaves),
        ready to drop into an expression, each carrying the digits drawn.

    Returns
    -------
    complex_mp, numpy.ndarray, or constant nodes
        One ``complex_mp`` when ``size`` is None, else an array of them; nodes when ``symbolic``.
    """
    return _drawn("complex_bounded_modulus", size, symbolic)


def complex_box(size=None, *, symbolic=False):
    """Complex numbers uniform on the square ``[-1, 1] x [-1, 1]``.

    Parameters
    ----------
    size : None, int or tuple of ints, default None
        The shape: None for one number, an integer for a vector of that length, a tuple for an
        array of that shape.
    symbolic : bool, default False
        False for numbers; True for constant nodes (:class:`~bertini.symbolics.Complex` leaves),
        ready to drop into an expression, each carrying the digits drawn.

    Returns
    -------
    complex_mp, numpy.ndarray, or constant nodes
        One ``complex_mp`` when ``size`` is None, else an array of them; nodes when ``symbolic``.
    """
    return _drawn("complex_box", size, symbolic)


def complex_unit(size=None, *, symbolic=False):
    """Complex numbers of modulus 1: ``z / |z|`` for ``z`` uniform on the square
    ``[-1, 1] x [-1, 1]``.

    Every argument can come out, but not with equal chance: arguments near the diagonals are
    likelier than ones near the axes.  Genericity asks for no more.

    Parameters
    ----------
    size : None, int or tuple of ints, default None
        The shape: None for one number, an integer for a vector of that length, a tuple for an
        array of that shape.
    symbolic : bool, default False
        False for numbers; True for constant nodes (:class:`~bertini.symbolics.Complex` leaves),
        ready to drop into an expression, each carrying the digits drawn.

    Returns
    -------
    complex_mp, numpy.ndarray, or constant nodes
        One ``complex_mp`` when ``size`` is None, else an array of them; nodes when ``symbolic``.
    """
    return _drawn("complex_unit", size, symbolic)


def rational(size=None, *, digits=16, symbolic=False):
    """Exact rational numbers ``p/q``, with ``p`` and ``q`` uniform integers of about ``digits``
    decimal digits (a ``q`` of 0 is drawn again).

    Parameters
    ----------
    size : None, int or tuple of ints, default None
        The shape: None for one number, an integer for a vector of that length, a tuple for an
        array of that shape.
    digits : int, default 16
        The size of the numerator and the denominator, in decimal digits, about: each is uniform
        on ``[-2**b, 2**b]`` for ``b = digits * log2(10)``.
    symbolic : bool, default False
        False for ``rational_mp`` numbers; True for exact :class:`~bertini.symbolics.Rational`
        nodes, ready to drop into an expression.

    Returns
    -------
    rational_mp, numpy.ndarray, or Rational nodes
        One number when ``size`` is None, else an object array of them (``rational_mp`` is not a
        numpy dtype); nodes when ``symbolic``.

    Notes
    -----
    Exact, and heavy-tailed: a ratio of two uniform integers is large when the denominator comes
    out small.  For a coefficient that should be neither large nor small, draw
    :func:`real_bounded_modulus`; a rational is for a constant that must be exact at every precision.
    """
    shape = _shape(size, "rational")
    digits = _whole(digits, "digits", "rational")
    if symbolic:
        draw = lambda: _pybrand._rational_node(digits, True)
    else:
        draw = lambda: _pybrand._rational(digits)
    if shape is None:
        return draw()
    values = _np.empty(shape, dtype=object)
    for index in _np.ndindex(*shape):
        values[index] = draw()
    return values


def complex_rational(size=None, *, digits=16, symbolic=True):
    """Exact complex rational numbers, whose real and imaginary parts are each a :func:`rational`
    draw of about ``digits`` decimal digits.

    Only nodes can hold them: bertini has no complex rational number type, so ``symbolic=False``
    raises.

    Parameters
    ----------
    size : None, int or tuple of ints, default None
        The shape: None for one node, an integer for a vector of that length, a tuple for an
        array of that shape.
    digits : int, default 16
        The size of each numerator and denominator, in decimal digits, about.
    symbolic : bool, default True
        True for exact :class:`~bertini.symbolics.Rational` nodes.  False raises
        ``NotImplementedError``.

    Returns
    -------
    Rational node, or numpy.ndarray of them
        One node when ``size`` is None, else an object array of them.

    Raises
    ------
    NotImplementedError
        If ``symbolic`` is False.

    Notes
    -----
    Exact, and heavy-tailed: a ratio of two uniform integers is large when the denominator comes
    out small.  For a coefficient that should be neither large nor small, draw
    :func:`complex_bounded_modulus`; a rational is for a constant that must be exact at every precision.
    """
    shape = _shape(size, "complex_rational")
    digits = _whole(digits, "digits", "complex_rational")
    if not symbolic:
        raise NotImplementedError("complex_rational: bertini has no complex rational number type, so only "
                                  "nodes can hold these; draw them with symbolic=True")
    if shape is None:
        return _pybrand._rational_node(digits, False)
    values = _np.empty(shape, dtype=object)
    for index in _np.ndindex(*shape):
        values[index] = _pybrand._rational_node(digits, False)
    return values


def _orthonormal(rows, cols, real, symbolic, name):
    rows = _whole(rows, "rows", name)
    cols = rows if cols is None else _whole(cols, "cols", name)
    Q = _pybrand._orthonormal(rows, cols, bool(real), bool(symbolic))
    if symbolic:
        M = _np.empty((rows, cols), dtype=object)
        for i, row in enumerate(Q):
            for j, entry in enumerate(row):
                M[i, j] = entry
        return M
    return _np.asarray(Q).reshape(rows, cols)


def real_orthonormal(rows, cols=None, *, symbolic=False):
    """A random ``rows`` x ``cols`` real orthogonal matrix, with exact rational entries.

    Its rows are orthonormal when ``rows <= cols``, and its columns when ``rows >= cols``;
    square, it is orthogonal.  It is a product of Householder reflections ``I - 2 v v^H / (v^H v)``
    (Householder 1958) with random rational vectors ``v``, each of which is orthogonal exactly, so the matrix is too,
    as Stewart builds random orthogonal matrices (Stewart 1980); each of its orthonormal vectors is then
    multiplied by a random sign.  It is built at the shape
    asked for, never cut out of a larger square one.  It is rounded to the current default
    precision only when it is handed out as numbers, so it is orthonormal at every precision;
    ``symbolic=True`` hands it out exact.

    It is not drawn from the Haar measure, as Stewart's and Mezzadri's (Mezzadri 2007) are (its vectors are
    uniform on a cube, not normal), which genericity does not need.

    Parameters
    ----------
    rows : int
        The number of rows.
    cols : int or None, default None
        The number of columns; None for a square matrix.
    symbolic : bool, default False
        False for a numpy array of ``real_mp``, each the exact entry correctly rounded to the
        current default precision.  True for a numpy object array of exact
        :class:`~bertini.symbolics.Rational` nodes, ready to drop into expressions.

    Returns
    -------
    numpy.ndarray
        The ``rows`` x ``cols`` matrix.

    Notes
    -----
    With ``k = min(rows, cols)`` and ``n = max(rows, cols)``, the matrix costs ``O(k^2 n)``
    integer operations on numbers whose size grows with ``k``.  Measured on one machine (an Apple
    M3 Max), a real 8 x 4908 matrix took 0.2 s, a real 80 x 80 one 0.4 s and a real 160 x 160 one
    4.4 s; a complex one takes about two and a half times as long.

    References
    ----------
    - A. S. Householder, "Unitary Triangularization of a Nonsymmetric Matrix", Journal of
      the ACM 5(4):339-342, 1958, doi:10.1145/320941.320947.
    - G. W. Stewart, "The Efficient Generation of Random Orthogonal Matrices with an
      Application to Condition Estimators", SIAM Journal on Numerical Analysis 17(3):403-409,
      1980, doi:10.1137/0717034.
    - F. Mezzadri, "How to generate random matrices from the classical compact groups",
      Notices of the AMS 54 (2007) 592-604, arXiv:math-ph/0609050, sections 5 and 7.
    """
    return _orthonormal(rows, cols, True, symbolic, "real_orthonormal")


def complex_orthonormal(rows, cols=None, *, symbolic=False):
    """A random ``rows`` x ``cols`` complex unitary matrix, with exact rational entries.

    Its rows are conjugate-orthonormal when ``rows <= cols``, and its columns when ``rows >= cols``;
    square, it is unitary.  It is a product of Householder reflections ``I - 2 v v^H / (v^H v)``
    (Householder 1958) with random rational vectors ``v``, each of which is unitary exactly, so the matrix is too,
    as Stewart builds random orthogonal matrices (Stewart 1980); each of its orthonormal vectors is then
    multiplied by a random unit complex rational.  It is built at the shape
    asked for, never cut out of a larger square one.  It is rounded to the current default
    precision only when it is handed out as numbers, so it is orthonormal at every precision;
    ``symbolic=True`` hands it out exact.

    It is not drawn from the Haar measure, as Stewart's and Mezzadri's (Mezzadri 2007) are (its vectors are
    uniform on a cube, not normal), which genericity does not need.

    Parameters
    ----------
    rows : int
        The number of rows.
    cols : int or None, default None
        The number of columns; None for a square matrix.
    symbolic : bool, default False
        False for a numpy array of ``complex_mp``, each the exact entry correctly rounded to the
        current default precision.  True for a numpy object array of exact
        :class:`~bertini.symbolics.Rational` nodes, ready to drop into expressions.

    Returns
    -------
    numpy.ndarray
        The ``rows`` x ``cols`` matrix.

    Notes
    -----
    With ``k = min(rows, cols)`` and ``n = max(rows, cols)``, the matrix costs ``O(k^2 n)``
    integer operations on numbers whose size grows with ``k``.  Measured on one machine (an Apple
    M3 Max), a real 8 x 4908 matrix took 0.2 s, a real 80 x 80 one 0.4 s and a real 160 x 160 one
    4.4 s; a complex one takes about two and a half times as long.

    References
    ----------
    - A. S. Householder, "Unitary Triangularization of a Nonsymmetric Matrix", Journal of
      the ACM 5(4):339-342, 1958, doi:10.1145/320941.320947.
    - G. W. Stewart, "The Efficient Generation of Random Orthogonal Matrices with an
      Application to Condition Estimators", SIAM Journal on Numerical Analysis 17(3):403-409,
      1980, doi:10.1137/0717034.
    - F. Mezzadri, "How to generate random matrices from the classical compact groups",
      Notices of the AMS 54 (2007) 592-604, arXiv:math-ph/0609050, sections 5 and 7.
    """
    return _orthonormal(rows, cols, False, symbolic, "complex_orthonormal")


__all__ = ['seed', 'get_seed', 'get_state', 'set_state', 'RandomState', 'DrawStream',
           'real_bounded_modulus', 'real_box', 'real_unit',
           'complex_bounded_modulus', 'complex_box', 'complex_unit',
           'rational', 'complex_rational',
           'real_orthonormal', 'complex_orthonormal']
