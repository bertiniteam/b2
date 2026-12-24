# This file is part of Bertini 2.
#
# python/bertini/linalg.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/linalg.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/linalg.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team

"""Dense linear algebra that works across all four scalar types, so you never type-if on dtype.

For the multiprecision types (``complex_mp`` / ``real_mp``) numpy's ``np.linalg`` is unavailable
(LAPACK is float/complex128 only), so this module drives eigenpy's own Eigen decomposition wrappers
instantiated on the mp scalars inside the native module -- the decompositions a stock
``import eigenpy`` cannot do on these custom types.  For the native double types
(``float64`` / ``complex128``) the same entry points transparently route to ``numpy.linalg`` (the
right, fast tool there).  So one call site handles every dtype::

    x  = bertini.linalg.solve(A, b)    # square system A x = b
    x  = bertini.linalg.lstsq(A, b)    # least squares (A may be rectangular)
    lu = bertini.linalg.lu(A)          # .solve / .determinant / .inverse
    qr = bertini.linalg.qr(A)          # .solve / .rank
    s  = bertini.linalg.svd(A)         # .singularValues / .matrixU / .matrixV / .solve / .rank

The factories return objects sharing that common method surface for every dtype.  For mp arrays the
object is the full eigenpy decomposition (extra methods: ``matrixLU``, ``permutationP``, ``rcond``,
``matrixQR``, ...); for double arrays it is a thin numpy-backed adapter exposing the common methods.
"""

from decimal import Decimal as _Decimal

import numpy as _np

from bertini.multiprec import complex_mp as _complex_mp, real_mp as _real_mp

# the native mp surface: solve() (overloaded for complex_mp / real_mp) and the decomposition classes.
from bertini._pybertini.linalg import solve as _native_solve
from bertini._pybertini.linalg import (
    PartialPivLU, PartialPivLUReal,
    HouseholderQR, HouseholderQRReal,
    ColPivHouseholderQR, ColPivHouseholderQRReal,
    JacobiSVD, JacobiSVDReal,
)


def _vector_in_vector_out(native_solve):
    """Wrap a decomposition's native ``solve`` so a 1-D right-hand side gives a 1-D solution.

    eigenpy binds ``solve`` for a matrix right-hand side, and Boost.Python takes a 1-D array for
    one, as a column; the solution then comes back as that column, shape ``(n, 1)``, since b2
    returns every matrix 2-D (ADR-0104).  ``numpy.linalg.solve`` and the double adapters below
    return ``(n,)`` for a 1-D ``b``, and so does this."""
    def solve(self, b):
        """Solve with the factored matrix: ``x`` with ``A x = b``, or the least-squares ``x``
        for a QR or SVD.  ``b`` is a vector, shape ``(n,)``, giving ``x`` of shape ``(m,)``; or a
        matrix of right-hand sides, shape ``(n, k)``, giving ``x`` of shape ``(m, k)``."""
        x = native_solve(self, b)
        return x.reshape(-1) if _np.ndim(b) == 1 else x
    return solve


for _decomposition in (PartialPivLU, PartialPivLUReal, HouseholderQR, HouseholderQRReal,
                       ColPivHouseholderQR, ColPivHouseholderQRReal, JacobiSVD, JacobiSVDReal):
    _decomposition.solve = _vector_in_vector_out(_decomposition.solve)
del _decomposition

# Eigen decomposition options (Eigen/src/Core/util/Constants.h), for JacobiSVD's U/V computation.
_COMPUTE_THIN_U = 0x08
_COMPUTE_THIN_V = 0x20
_COMPUTE_FULL_U = 0x04
_COMPUTE_FULL_V = 0x10


def _classify(A):
    """Return ('complex_mp' | 'real_mp' | 'double', array) for A, casting integers to double."""
    A = _np.asarray(A)
    dt = A.dtype
    if dt == _np.dtype(_complex_mp):
        return 'complex_mp', A
    if dt == _np.dtype(_real_mp):
        return 'real_mp', A
    if _np.issubdtype(dt, _np.complexfloating) or _np.issubdtype(dt, _np.floating):
        return 'double', A
    if _np.issubdtype(dt, _np.integer):
        return 'double', A.astype(float)
    raise TypeError(f"bertini.linalg does not handle dtype {dt!r}")


def _exact_real_mp(x):
    """The double ``x`` as a ``real_mp``, exactly (its full binary value, not a decimal near it).

    At the default precision, but never fewer than 16 digits, which hold every double."""
    from bertini import default_precision
    return _real_mp(str(_Decimal(float(x))), max(default_precision(), 16))


def _to_mp(array, kind):
    """``array`` (any numeric dtype) with each entry converted exactly to ``kind``'s mp type."""
    array = _np.asarray(array)
    if kind == 'complex_mp':
        if array.dtype == _np.dtype(_complex_mp):
            return array
        if array.dtype == _np.dtype(_real_mp):
            return _np.array([_complex_mp(v) for v in array.ravel()]).reshape(array.shape)
        return _np.array([_complex_mp(_exact_real_mp(complex(v).real), _exact_real_mp(complex(v).imag))
                          for v in array.ravel()]).reshape(array.shape)
    if array.dtype == _np.dtype(_real_mp):
        return array
    return _np.array([_exact_real_mp(v) for v in array.ravel()]).reshape(array.shape)


def _in_one_scalar_family(A, b):
    """A and b in one scalar family: when either is multiprecision, both are, complex if either is.

    A double operand is raised exactly (#511): mixing a multiprecision matrix with a double
    right-hand side, or the other way around, is an ordinary call, never a missing overload."""
    kind_A, A = _classify(A)
    b = _np.asarray(b)
    kind_b, b = _classify(b)
    if kind_A == kind_b:
        return kind_A, A, b
    if 'complex_mp' in (kind_A, kind_b):
        kind = 'complex_mp'
    elif 'real_mp' in (kind_A, kind_b):
        other = A if kind_A == 'double' else b
        kind = 'complex_mp' if _np.iscomplexobj(other) else 'real_mp'
    else:
        return 'double', A, b
    return kind, _to_mp(A, kind), _to_mp(b, kind)


# --- numpy-backed adapters for the double types, mirroring the eigenpy decomposition API ---------

class _DoubleLU:
    """LU-decomposition adapter over numpy for float64 / complex128 (mirrors eigenpy PartialPivLU)."""
    def __init__(self, A):
        self._A = A
    def solve(self, b):
        return _np.linalg.solve(self._A, _np.asarray(b))
    def determinant(self):
        return _np.linalg.det(self._A)
    def inverse(self):
        return _np.linalg.inv(self._A)


class _DoubleQR:
    """Column-pivoting-QR adapter over numpy (mirrors eigenpy ColPivHouseholderQR)."""
    def __init__(self, A):
        self._A = A
    def solve(self, b):
        return _np.linalg.lstsq(self._A, _np.asarray(b), rcond=None)[0]
    def rank(self):
        return int(_np.linalg.matrix_rank(self._A))


class _DoubleSVD:
    """SVD adapter over numpy (mirrors eigenpy JacobiSVD: singularValues / matrixU / matrixV / solve).

    numpy returns ``V**H`` (``Vh``); ``matrixV()`` returns ``V`` (``= Vh.conj().T``), matching the
    eigenpy convention ``A = U S V**H``.
    """
    def __init__(self, A, full_matrices=False):
        self._A = A
        self._U, self._s, self._Vh = _np.linalg.svd(A, full_matrices=full_matrices)
    def singularValues(self):
        return self._s
    def matrixU(self):
        return self._U
    def matrixV(self):
        return self._Vh.conj().T
    def solve(self, b):
        return _np.linalg.lstsq(self._A, _np.asarray(b), rcond=None)[0]
    def rank(self):
        return int(_np.linalg.matrix_rank(self._A))


# --- the dtype-agnostic entry points ------------------------------------------------------------

def _require_square_system(A, b):
    """Raise numpy's LinAlgError, as the double path does, when A is not square or b does not fit.

    The multiprecision path hands A and b to Eigen's partial-pivot LU, whose shape preconditions
    are only asserted in debug builds; a wrong shape there corrupts the heap instead of raising
    (issue #390).  So the check lives here, before anything touches Eigen, and names the shape.
    """
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise _np.linalg.LinAlgError(
            "bertini.linalg.solve needs a square matrix, got shape {}; for a least-squares "
            "solution of a rectangular system use bertini.linalg.lstsq".format(A.shape))
    if b.ndim == 0 or b.shape[0] != A.shape[0]:
        raise _np.linalg.LinAlgError(
            "bertini.linalg.solve: the right-hand side has shape {} but the matrix is {} x {}"
            .format(b.shape, A.shape[0], A.shape[1]))


def solve(A, b):
    """Solve the square system ``A x = b`` (partial-pivot LU), for mp or double A/b.

    When one operand is multiprecision and the other double (or real and complex), the other is
    converted exactly to the first's type and the solve runs there.  Raises
    ``numpy.linalg.LinAlgError`` when ``A`` is not square or ``b`` does not fit it, for every
    dtype alike."""
    kind, A, b = _in_one_scalar_family(A, b)
    _require_square_system(A, b)
    if kind == 'double':
        return _np.linalg.solve(A, b)
    return _native_solve(A, b)


def lstsq(A, b):
    """Least-squares solution of ``A x = b`` (A may be rectangular), for mp or double A/b.

    Mixed operands are converted as :func:`solve` converts them."""
    kind, A, b = _in_one_scalar_family(A, b)
    if kind == 'double':
        return _np.linalg.lstsq(A, b, rcond=None)[0]
    return qr(A).solve(b)


def lu(A):
    """Partial-pivot LU of a square matrix; returns an object with ``.solve/.determinant/.inverse``."""
    kind, A = _classify(A)
    if kind == 'complex_mp':
        return PartialPivLU(A)
    if kind == 'real_mp':
        return PartialPivLUReal(A)
    return _DoubleLU(A)


def qr(A):
    """Column-pivoting (rank-revealing) QR; returns an object with ``.solve`` (least squares) / ``.rank``.

    For mp the object is eigenpy's ColPivHouseholderQR (also ``.matrixQR``, ``.absDeterminant``, ...);
    for double it is a numpy adapter.  The plain full-rank QR is the ``HouseholderQR`` class.
    """
    kind, A = _classify(A)
    if kind == 'complex_mp':
        return ColPivHouseholderQR(A)
    if kind == 'real_mp':
        return ColPivHouseholderQRReal(A)
    return _DoubleQR(A)


def svd(A, full_matrices=False):
    """SVD; returns an object with ``.singularValues/.matrixU/.matrixV/.solve/.rank``.

    Computes (thin, by default) U and V so least-squares ``.solve`` works.  For mp the object is
    eigenpy's JacobiSVD; for double it is a numpy adapter.  Pass ``full_matrices=True`` for full U/V.
    """
    kind, A = _classify(A)
    if kind in ('complex_mp', 'real_mp'):
        options = (_COMPUTE_FULL_U | _COMPUTE_FULL_V) if full_matrices else (_COMPUTE_THIN_U | _COMPUTE_THIN_V)
        cls = JacobiSVD if kind == 'complex_mp' else JacobiSVDReal
        return cls(A, options)
    return _DoubleSVD(A, full_matrices)


__all__ = ['solve', 'lstsq', 'lu', 'qr', 'svd',
           'PartialPivLU', 'PartialPivLUReal',
           'HouseholderQR', 'HouseholderQRReal',
           'ColPivHouseholderQR', 'ColPivHouseholderQRReal',
           'JacobiSVD', 'JacobiSVDReal']
