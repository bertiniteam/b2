# This file is part of Bertini 2.
#
# python/test/classes/mp_python_int_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/mp_python_int_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this file.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team

"""The multiprecision numbers do arithmetic with a Python int of any size, exactly.

int_mp and rational_mp had no arithmetic with an int at all (``int_mp(3) + 5`` was a TypeError),
and real_mp and complex_mp took an int as a C ``int``, so one of 2**31 or more raised
OverflowError in every operator, ``==`` included.
"""

import operator
from fractions import Fraction

import pytest

import bertini as pb
from bertini.multiprec import complex_mp, real_mp, int_mp, rational_mp

INTS = [0, 5, -7, 2**31 - 1, 2**31, -2**31 - 1, 10**12, 2**70 + 1, -10**40]
RING = [operator.add, operator.sub, operator.mul]


def _exact(value):
    """A number of any of the four types as an exact Fraction (complex: its real part, checking
    the imaginary part is zero)."""
    if isinstance(value, complex_mp):
        assert _exact(value.imag) == 0
        value = value.real
    if isinstance(value, real_mp):
        return Fraction(repr(value))          # str shows 6 digits; repr every digit held
    return Fraction(str(value))


@pytest.mark.parametrize("n", INTS)
@pytest.mark.parametrize("op", RING, ids=lambda f: f.__name__)
def test_int_mp_and_rational_mp_are_exact_on_either_side(n, op):
    assert int(op(int_mp(3), n)) == op(3, n)
    assert int(op(n, int_mp(3))) == op(n, 3)
    assert _exact(op(rational_mp(1, 3), n)) == op(Fraction(1, 3), n)
    assert _exact(op(n, rational_mp(1, 3))) == op(n, Fraction(1, 3))


@pytest.mark.parametrize("n", [m for m in INTS if m])
def test_rational_mp_divides(n):
    assert _exact(rational_mp(1, 3) / n) == Fraction(1, 3) / n
    assert _exact(n / rational_mp(1, 3)) == n / Fraction(1, 3)


@pytest.mark.parametrize("n", INTS)
@pytest.mark.parametrize("op", RING + [operator.truediv], ids=lambda f: f.__name__)
def test_real_mp_and_complex_mp_take_any_int(n, op):
    pb.default_precision(60)                   # enough digits that every result here is exact
    if op is operator.truediv and n == 0:
        return
    for T in (real_mp, complex_mp):
        expected = Fraction(op(Fraction(4), n))
        got = op(T(4), n)
        if op is operator.truediv:
            assert abs(_exact(got) - expected) <= abs(expected) * Fraction(1, 10**50)
        else:
            assert _exact(got) == expected, (T, op, n)


@pytest.mark.parametrize("n", INTS)
def test_in_place(n):
    pb.default_precision(60)
    for T in (int_mp, rational_mp, real_mp, complex_mp):
        a = T(3)
        a += n
        a *= 2
        a -= n
        assert _exact(a) == 2 * (3 + n) - n, T


def test_comparison_is_exact_not_rounded():
    # boost's mixed comparison rounds the int to the current precision: 2**70 == 2**70 + 1 at 16
    # digits.  Every comparison with an int is exact.
    pb.default_precision(16)
    big = real_mp(2**70)
    assert big == 2**70 and big != 2**70 + 1
    assert big < 2**70 + 1 and big > 2**70 - 1 and big <= 2**70 and big >= 2**70
    assert 2**70 + 1 > big and 2**70 + 1 != big
    assert complex_mp(2**70) == 2**70 and complex_mp(2**70) != 2**70 + 1
    assert complex_mp(3, 1) != 3 and not complex_mp(3, 1) == 3
    assert int_mp(2**70 + 1) == 2**70 + 1 and int_mp(2**70) < 2**70 + 1
    assert rational_mp(1, 3) < 1 and rational_mp(2**70) == 2**70


def test_nan_compares_false():
    nan = real_mp('nan')
    for n in (3, 2**70):
        assert not nan == n and nan != n
        assert not (nan < n or nan <= n or nan > n or nan >= n)


def test_powers():
    assert int_mp(2) ** 70 == 2**70
    assert real_mp(2) ** 10 == 1024 and complex_mp(2) ** 10 == 1024
    with pytest.raises(OverflowError):
        int_mp(2) ** 2**40
