import warnings as _warnings

import numpy as _np

from bertini._pybertini import random as _pybrand
from bertini._pybertini.random import *


def derive_solve_seed():
    """The former name of :func:`advance_solve_seed`, which read as a derivative; removed in 6.0.

    Returns what :func:`advance_solve_seed` returns, and warns with a ``DeprecationWarning``.
    """
    _warnings.warn("derive_solve_seed is advance_solve_seed; the old name is removed in 6.0",
                   DeprecationWarning, stacklevel=2)
    return _pybrand.advance_solve_seed()


def random_real(symbolic=False):
    """A random real number of bounded modulus, at the current default precision.

    Box-uniform in ``[-1, 1]`` and pulled away from 0 -- the Bertini genericity draw.
    Reproducible via :func:`set_random_seed`.

    Parameters
    ----------
    symbolic : bool, default False
        When False (default) return a numeric ``multiprec.real_mp`` value.  When True return a
        constant function-tree *node* (a real :class:`~bertini.symbolics.Complex` leaf, imaginary
        part 0) ready to drop straight into an expression -- the spelling to reach for when you
        want a random coefficient rather than a random value.  ``bertini.symbolics.random_real``
        is the always-symbolic shortcut.

    Notes
    -----
    The node carries exactly the digits drawn, i.e. the current default precision -- set
    ``bertini.default_precision(1000)`` first for a 1000-digit constant.  (A random float can be no
    more precise than its draw; for a *precision-independent* exact random constant use
    ``bertini.symbolics.Rational.rand_real`` instead.)
    """
    v = _pybrand.random_real()
    if symbolic:
        from bertini._coefficients import to_symbolic
        return to_symbolic(v)
    return v


def random_complex(symbolic=False):
    """A random complex number of bounded modulus, at the current default precision.

    Modulus pulled toward 1 (away from 0 and infinity) -- the Bertini genericity draw.
    Reproducible via :func:`set_random_seed`.

    Parameters
    ----------
    symbolic : bool, default False
        When False (default) return a numeric ``multiprec.complex_mp`` value.  When True return a
        constant function-tree *node* (a :class:`~bertini.symbolics.Complex` leaf) ready to drop
        straight into an expression.  ``bertini.symbolics.random_complex`` is the always-symbolic
        shortcut.

    Notes
    -----
    The node carries exactly the digits drawn, i.e. the current default precision -- set
    ``bertini.default_precision(1000)`` first for a 1000-digit constant.  For a
    *precision-independent* exact random constant use ``bertini.symbolics.Rational.rand`` instead.
    """
    v = _pybrand.random_complex()
    if symbolic:
        from bertini._coefficients import to_symbolic
        return to_symbolic(v)
    return v


def random_vector(size, real=False, symbolic=False):
    """A random length-``size`` vector of bounded-modulus numbers, at the current default precision.

    The natural random projection / linear-functional coefficient vector (generic and
    seed-reproducible).

    Parameters
    ----------
    size : int
        The length of the vector.
    real : bool, default False
        When True the entries are real (``real_mp``); otherwise complex (``complex_mp``).
    symbolic : bool, default False
        When True return a numpy object array of constant coefficient *nodes* (via
        :func:`bertini.to_symbolic`) rather than numeric multiprecision values -- each entry a
        :class:`~bertini.symbolics.Complex` leaf.

    Notes
    -----
    As for :func:`random_real`, a symbolic entry carries the current default precision's worth of
    digits; set ``bertini.default_precision`` first if you need more.
    """
    v = _pybrand.random_vector(size, real)
    if symbolic:
        from bertini._coefficients import to_symbolic
        return to_symbolic(v)
    return v


def random_matrix(rows, cols, real=False, units=False, orthonormal=True, symbolic=False):
    """A ``rows`` x ``cols`` random matrix, at the current default precision.

    The building block for a random linear form / projection / slice / patch -- they are all just
    linear functions, and "what you use them for is up to you."  Returns a numpy array of
    arbitrary-precision values (``bertini.multiprec.Complex``); pass ``symbolic=True`` to instead
    get coefficient *nodes* ready to drop straight into function-tree expressions.

    Parameters
    ----------
    rows, cols : int
        The shape of the matrix.
    real : bool, default False
        When True the entries are real (zero imaginary part); otherwise complex.
    units : bool, default False
        When True (and not ``orthonormal``) each entry has modulus 1 (a ``real`` unit is +/-1);
        otherwise each entry is drawn with bounded modulus (box-uniform in [-1,1] per component).
    orthonormal : bool, default True
        When True the rows are conjugate-orthonormal (QR-factored from a square matrix of units,
        then truncated -- perfectly conditioned).  ``real=True`` gives a real orthogonal matrix.
        ``orthonormal`` takes precedence over ``units`` (orthonormal rows are already normalized).
    symbolic : bool, default False
        When True, return a numpy object array of coefficient *nodes*
        (via :func:`bertini.to_symbolic`); otherwise numeric ``multiprec.complex_mp``.

    Notes
    -----
    Reproducible via :func:`bertini.random.set_random_seed`.  A projection is just a linear
    functional with zero constant term, so its gradient row is exactly ``random_matrix(1, n)``.

    A real *orthonormal* matrix is QR-factored from a matrix of continuous real draws, so its
    entries are generic (they were once quantized, factored from +/-1).  For an orthonormal matrix
    with exact entries, orthonormal at every precision, use :func:`orthonormal`.
    """
    if orthonormal:
        M = _np.array(_pybrand.conjugate_orthonormal_matrix(rows, cols, real))
    else:
        if units:
            draw = _pybrand.real_unit if real else _pybrand.complex_unit
        else:
            draw = _pybrand.real_bounded_modulus if real else _pybrand.complex_bounded_modulus
        M = _np.array([[draw() for _ in range(cols)] for _ in range(rows)], dtype=object)

    # a list of no rows says nothing of the columns: (0, cols) has to be given
    M = M.reshape(rows, cols)

    if symbolic:
        from bertini._coefficients import to_symbolic
        return to_symbolic(M)
    return M


def orthonormal(n, real=True, symbolic=False):
    """A random ``n`` x ``n`` orthogonal (real) or unitary (complex) matrix with exact rational entries (#670).

    Drawn by the Cayley transform: for a random skew-symmetric ``A`` (skew-Hermitian when complex),
    ``Q = (I + A)^{-1} (I - A)``.  ``A``'s entries are rationals, so ``Q``'s are too, and ``Q`` is
    orthonormal exactly; it is rounded to the current default precision only when it is handed out,
    or handed out exact with ``symbolic=True``.  The draw comes from the random stream, so
    :func:`set_random_seed` reproduces it.

    What it adds to :func:`random_matrix`, which QR-factors a floating-point draw at the default
    precision, is exactness: the matrix is orthonormal at every precision it is rounded to, and with
    ``symbolic=True`` a randomized system's coefficients stay exact.  It is not drawn from the Haar
    measure (it never has eigenvalue -1), which genericity does not need.

    Parameters
    ----------
    n : int
        The size of the matrix.
    real : bool, default True
        True for a real orthogonal matrix, False for a complex unitary one (Gaussian-rational entries).
    symbolic : bool, default False
        False for a numpy array of numbers: ``real_mp`` when ``real``, else ``complex_mp``, each the
        exact entry correctly rounded to the current default precision.  True for a numpy object array
        of exact :class:`~bertini.symbolics.Rational` nodes, ready to drop into expressions; the
        precision is then chosen where the system is evaluated.

    Returns
    -------
    numpy.ndarray
        The ``n`` x ``n`` matrix.

    Notes
    -----
    The exact entries' numerators and denominators grow with ``n`` (their common denominator divides
    ``det(I + A)``), so the matrix costs O(n^3) operations on numbers of O(n) words: fine for the size
    of a system's function count, not meant for thousands.
    """
    if isinstance(n, bool) or not isinstance(n, (int, _np.integer)) or n < 0:
        raise ValueError("orthonormal: n is the size of the matrix, a whole number at least 0; %r was given" % (n,))
    Q = _pybrand._orthonormal(int(n), bool(real), bool(symbolic))
    if symbolic:
        M = _np.empty((int(n), int(n)), dtype=object)
        for i, row in enumerate(Q):
            for j, entry in enumerate(row):
                M[i, j] = entry
        return M
    return _np.asarray(Q).reshape(int(n), int(n))


__all__ = dir(_pybrand) + ['random_matrix', 'derive_solve_seed', 'orthonormal']
