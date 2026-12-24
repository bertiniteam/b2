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

import numpy as np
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


def test_a_big_exponent_is_exact():
    # rounding 2**70 + 1 to 16 digits loses its parity: (-1) ** it was +1
    pb.default_precision(16)
    assert real_mp(-1) ** (2**70 + 1) == -1 and real_mp(-1) ** 2**70 == 1
    assert complex_mp(-1) ** (2**70 + 1) == -1
    assert real_mp(1) ** -(2**70) == 1


def test_a_negative_power_of_an_int_mp_is_refused():
    # it killed the interpreter: the exponent became a huge unsigned power
    for k in (-1, -2**40):
        with pytest.raises((ValueError, OverflowError)):
            int_mp(2) ** k
    with pytest.raises(ValueError, match="rational_mp"):
        int_mp(2) ** -1


@pytest.mark.parametrize("n", [np.int64(5), np.int64(-2**63), np.uint64(2**64 - 1), np.int32(-7)],
                         ids=repr)
def test_numpy_integers_construct_exactly(n):
    pb.default_precision(30)
    assert int(real_mp(n)) == int(n)
    assert int(complex_mp(n).real) == int(n)


def test_numpy_floats_construct_as_their_value():
    assert real_mp(np.float32(0.5)) == real_mp('0.5')
    assert complex_mp(np.complex64(0.5 + 0.25j)) == complex_mp('0.5', '0.25')


def test_an_int_beside_a_float_is_exact():
    # it took the (double, double) overload and rounded the int
    pb.default_precision(30)
    z = complex_mp(2**60 + 1, 0.5)
    assert int(z.real) == 2**60 + 1 and z.imag == real_mp('0.5')
    z = complex_mp(0.5, 2**60 + 1)
    assert int(z.imag) == 2**60 + 1


def test_what_a_constructor_cannot_take_is_refused_in_a_sentence():
    with pytest.raises(TypeError, match=r"real_mp\(\) takes an int, a float"):
        real_mp(Fraction(1, 3))
    with pytest.raises(TypeError, match=r"complex_mp\(\) takes an int"):
        complex_mp(Fraction(1, 3))



def test_rational_mp_integer_powers():
    assert rational_mp(2, 3) ** 3 == rational_mp(8, 27)
    assert rational_mp(2, 3) ** -2 == rational_mp(9, 4)
    assert rational_mp(-1, 2) ** -3 == -8
    assert rational_mp(2) ** -1 == rational_mp(1, 2)      # what int_mp's refusal says to write
    with pytest.raises(ZeroDivisionError):
        rational_mp(0) ** -1


def test_exact_comparison_with_an_int_mp():
    pb.default_precision(16)
    a, b = real_mp(2**70), int_mp(2**70 + 1)
    assert not a == b and a != b and a < b and b > a and not b == a
    assert complex_mp(2**70) != b and complex_mp(2**70) == int_mp(2**70)


def test_complex_numbers_are_unordered():
    for other in (3, 2**70, complex_mp(3), real_mp(3), 0.5):
        with pytest.raises(TypeError, match="no order"):
            complex_mp(2) < other


def test_in_place_operators_make_a_new_value():
    # they changed the value in place, so an alias (or a dict key) changed with it
    for a in (int_mp(1), rational_mp(1), real_mp(1), complex_mp(1)):
        b = a
        a += 2**70
        a *= 3
        assert _exact(b) == 1
        c = b
        c += type(b)(5)
        assert _exact(b) == 1


def test_hashes_agree_with_equality():
    assert hash(int_mp(5)) == hash(5) and hash(int_mp(2**70)) == hash(2**70)
    assert hash(rational_mp(1, 2)) == hash(Fraction(1, 2)) and hash(rational_mp(4, 2)) == hash(2)
    assert {int_mp(5): 'five'}[5] == 'five'


def test_division_by_zero_is_python_s():
    with pytest.raises(ZeroDivisionError):
        rational_mp(1) / 0
    with pytest.raises(ZeroDivisionError):
        rational_mp(1) / rational_mp(0)
    with pytest.raises(ZeroDivisionError):
        1 / rational_mp(0)
    with pytest.raises(ZeroDivisionError):
        pb.symbolics.Rational(1, 0, 0, 1)


def test_a_big_power_is_at_the_precision_of_its_base():
    # as a + 2, a * a and a ** 2 are
    pb.default_precision(20)
    base = real_mp('1', 50)
    assert (base ** 2**40).precision == (base ** 2).precision


def test_two_part_complex_mp_takes_any_int_and_refuses_in_a_sentence():
    pb.default_precision(30)
    z = complex_mp(np.int64(3), 2**70)
    assert int(z.real) == 3 and int(z.imag) == 2**70
    with pytest.raises(TypeError, match=r"complex_mp\(\) takes a real and an imaginary part"):
        complex_mp(1, None)


def test_eval_takes_any_int_and_fraction():
    pb.default_precision(30)
    x = pb.Variable('x')
    assert int((x + 0).eval(x=2**53 + 1).real) == 2**53 + 1
    assert int((x * 1).eval(x=np.int64(3)).real) == 3
    assert abs(complex((3 * x).eval(x=Fraction(1, 3))) - 1) < 1e-25
