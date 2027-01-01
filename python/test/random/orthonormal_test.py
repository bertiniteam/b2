# This file is part of Bertini 2.
#
# python/test/random/orthonormal_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/random/orthonormal_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/random/orthonormal_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""bertini.random.real_orthonormal and complex_orthonormal: an orthogonal or unitary matrix with
exact rational entries (#670), named by its field (#519)."""

from fractions import Fraction

import numpy as np
import pytest

import bertini
from bertini.multiprec import complex_mp, real_mp
from bertini.symbolics import Rational


_DRAWS = {True: bertini.random.real_orthonormal, False: bertini.random.complex_orthonormal}


def _gram_error(M):
    """max |(M M^H - I)_ij| over the rows, or over the columns when there are more rows, from the
    entries' high-precision values."""
    A = M if M.shape[0] <= M.shape[1] else M.T
    rows, cols = A.shape
    conj = lambda e: e.conjugate() if hasattr(e, 'conjugate') else e
    worst = 0.0
    for i in range(rows):
        for j in range(rows):
            s = sum(A[i, k] * conj(A[j, k]) for k in range(cols))
            worst = max(worst, abs(complex(s - (1 if i == j else 0))))
    return worst


@pytest.mark.parametrize("real, entry_type", [(True, real_mp), (False, complex_mp)])
@pytest.mark.parametrize("precision", [30, 80])
def test_the_matrix_is_orthonormal_to_the_precision_it_is_rounded_to(real, entry_type, precision):
    bertini.default_precision(precision)
    bertini.random.seed(4)
    M = _DRAWS[real](5)
    assert M.shape == (5, 5)
    assert all(isinstance(e, entry_type) for e in M.ravel())
    assert all(e.precision == precision for e in M.ravel())
    assert _gram_error(M) < 10.0 ** (2 - precision)


@pytest.mark.parametrize("real", [True, False])
@pytest.mark.parametrize("shape", [(2, 5), (5, 2), (1, 3), (3, 1)])
def test_a_rectangular_matrix_has_orthonormal_rows_or_columns(real, shape):
    bertini.random.seed(6)
    M = _DRAWS[real](*shape)
    assert M.shape == shape
    assert _gram_error(M) < 1e-25


def test_a_seed_reproduces_it_and_another_seed_changes_it():
    bertini.random.seed(4)
    a = bertini.random.real_orthonormal(4)
    bertini.random.seed(4)
    b = bertini.random.real_orthonormal(4)
    bertini.random.seed(5)
    c = bertini.random.real_orthonormal(4)
    assert all(x == y for x, y in zip(a.ravel(), b.ravel()))
    assert any(x != y for x, y in zip(a.ravel(), c.ravel()))


@pytest.mark.parametrize("real", [True, False])
def test_symbolic_entries_are_exact_rationals_of_an_exactly_orthonormal_matrix(real):
    bertini.random.seed(4)
    numeric = _DRAWS[real](4)
    bertini.random.seed(4)
    exact = _DRAWS[real](4, symbolic=True)
    assert exact.shape == (4, 4) and exact.dtype == object
    assert all(isinstance(e, Rational) for e in exact.ravel())

    # the entries as pairs of Fractions, and Q^H Q = I in exact arithmetic
    Q = [[(Fraction(str(e.value_real())), Fraction(str(e.value_imag()))) for e in row] for row in exact]
    if real:
        assert all(im == 0 for row in Q for _, im in row)
    for i in range(4):
        for j in range(4):
            re = sum(Q[k][i][0] * Q[k][j][0] + Q[k][i][1] * Q[k][j][1] for k in range(4))
            im = sum(Q[k][i][0] * Q[k][j][1] - Q[k][i][1] * Q[k][j][0] for k in range(4))
            assert (re, im) == ((1 if i == j else 0), 0)

    # and the numeric matrix is the same one, rounded
    for (re, im), v in zip((pair for row in Q for pair in row), numeric.ravel()):
        assert abs(complex(float(re), float(im)) - complex(v)) < 1e-15


def test_the_entries_are_generic_not_quantized():
    """A real orthonormal matrix factored from signs has entries +/-1/sqrt(n); these differ in size."""
    bertini.random.seed(4)
    M = bertini.random.real_orthonormal(4)
    sizes = sorted(abs(float(e)) for e in M.ravel())
    assert sizes[-1] - sizes[0] > 0.1


def test_degenerate_and_refused_sizes():
    assert bertini.random.real_orthonormal(0).shape == (0, 0)
    assert bertini.random.complex_orthonormal(0, 3).shape == (0, 3)
    one = bertini.random.real_orthonormal(1)
    assert one.shape == (1, 1) and one[0, 0] == 1                     # the only real 1 x 1 Cayley matrix
    for bad in (-1, 2.0, True, "3"):
        with pytest.raises(ValueError, match="real_orthonormal: rows is a whole number"):
            bertini.random.real_orthonormal(bad)
        with pytest.raises(ValueError, match="complex_orthonormal: cols is a whole number"):
            bertini.random.complex_orthonormal(2, bad)
