# This file is part of Bertini 2.
#
# python/test/interval/interval_scalar_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/interval/interval_scalar_test.py is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this file.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The interval scalars, ``real_iv_mp`` and ``complex_iv_mp``, from Python (bertiniteam/b2#412).

What is checked is enclosure: a result contains the exact answer, which is computed here in
rationals (``rational_mp``), never in another rounded arithmetic.  The enclosure arithmetic itself
is tested in C++ (core/test/intervals/interval_mp_test.cpp); these tests are about what the Python
surface constructs, refuses and returns.
"""

import copy
import pickle

import pytest

import bertini
from bertini import complex_mp, real_mp, rational_mp, int_mp
from bertini.interval import real_iv_mp, complex_iv_mp
from bertini import interval


def q(numerator, denominator=1):
    return rational_mp(numerator, denominator)


# ---- construction: points are exact, decimals and rationals are enclosed ----

def test_an_integer_is_an_exact_point():
    x = real_iv_mp(7)
    assert x.is_exact()
    assert x.contains(q(7))
    assert not x.contains(q(8))


def test_a_decimal_string_is_enclosed():
    x = real_iv_mp("0.1")
    assert x.contains(q(1, 10))
    assert not x.is_exact()
    assert x.rad < real_mp("1e-25")


def test_a_float_is_the_point_the_float_is_and_that_is_not_the_decimal():
    x = real_iv_mp(0.1)
    assert x.is_exact()
    assert not x.contains(q(1, 10))


def test_a_rational_is_enclosed():
    x = real_iv_mp(q(2, 3))
    assert x.contains(q(2, 3))
    assert not x.is_exact()


def test_a_real_mp_is_an_exact_point_at_its_precision():
    bertini.default_precision(50)
    value = real_mp("0.3")
    bertini.default_precision(30)
    x = real_iv_mp(value)
    assert x.is_exact()
    assert x.precision == 50
    assert x.mid == value


def test_an_interval_from_its_bounds():
    x = real_iv_mp(real_mp("1.5"), real_mp("2.25"))
    assert x.contains(q(3, 2)) and x.contains(q(9, 4)) and x.contains(q(7, 4))
    assert not x.contains(q(5, 2))
    assert x.lower <= real_mp("1.5") and x.upper >= real_mp("2.25")


def test_precision_argument_sets_the_working_precision():
    x = real_iv_mp("0.1", 60)
    assert x.precision == 60
    assert x.rad < real_mp("1e-55")
    assert real_iv_mp(q(1, 3), 60).precision == 60


def test_a_complex_box_from_strings_parts_and_points():
    z = complex_iv_mp("0.1", "-0.7")
    assert z.real.contains(q(1, 10)) and z.imag.contains(q(-7, 10))

    w = complex_iv_mp(real_iv_mp("0.1"), real_iv_mp(3))
    assert w.real.contains(q(1, 10)) and w.imag.is_exact()

    point = complex_mp("1.5", "-0.25")
    p = complex_iv_mp(point)
    assert p.is_exact() and p.contains(point) and p.mid == point

    assert complex_iv_mp(5).is_exact()
    assert complex_iv_mp(real_iv_mp("0.1")).imag.is_exact()
    assert complex_iv_mp(1.5 - 0.25j).contains(point)


def test_the_default_is_an_exact_zero_at_the_default_precision():
    assert real_iv_mp().is_exact() and real_iv_mp().contains(q(0))
    assert complex_iv_mp().is_exact()
    assert real_iv_mp().precision == bertini.default_precision()


# ---- arithmetic encloses ----

def test_field_operations_enclose_the_exact_result():
    a, b = real_iv_mp("0.1"), real_iv_mp("0.7")
    assert (a + b).contains(q(8, 10))
    assert (a - b).contains(q(-6, 10))
    assert (a * b).contains(q(7, 100))
    assert (a / b).contains(q(1, 7))
    assert (-a).contains(q(-1, 10))
    assert (a ** 3).contains(q(1, 1000))


def test_exact_scalars_combine_directly():
    a = real_iv_mp("0.1")
    assert (a + 2).contains(q(21, 10)) and (2 + a).contains(q(21, 10))
    assert (a * 3).contains(q(3, 10)) and (3 - a).contains(q(29, 10))
    assert (a * q(2, 3)).contains(q(2, 30))
    assert (q(2, 3) / a).contains(q(20, 3))
    assert (a + int_mp(5)).contains(q(51, 10))


def test_in_place_operations_enclose():
    a = real_iv_mp("0.1")
    a += real_iv_mp("0.7")
    a *= real_iv_mp(3)
    assert a.contains(q(24, 10))


def test_complex_arithmetic_encloses_including_with_a_real_interval():
    z = complex_iv_mp("0.1", "0.7")          # 1/10 + 7/10 i
    w = complex_iv_mp("0.3", "-0.2")         # 3/10 - 2/10 i
    product = z * w                          # 17/100 + 19/100 i
    assert product.real.contains(q(17, 100)) and product.imag.contains(q(19, 100))

    r = real_iv_mp("0.5")
    scaled = r * z
    assert scaled.real.contains(q(1, 20)) and scaled.imag.contains(q(7, 20))
    shifted = z - r
    assert shifted.real.contains(q(-4, 10)) and shifted.imag.contains(q(7, 10))


def test_a_quotient_by_an_interval_containing_zero_is_not_finite():
    around_zero = real_iv_mp(real_mp("-0.5"), real_mp("0.25"))
    quotient = real_iv_mp(3) / around_zero
    assert not quotient.is_finite()
    assert not interval.is_finite(quotient)


def test_elementary_functions_enclose():
    two = real_iv_mp(2)
    root = interval.sqrt(two)
    assert (root * root).contains(q(2))
    assert not root.is_exact()
    assert interval.log(interval.exp(real_iv_mp("0.3"))).contains(q(3, 10))
    assert interval.abs(complex_iv_mp(3) + complex_iv_mp(real_iv_mp(0), real_iv_mp(4))).contains(q(5))
    assert isinstance(interval.abs(complex_iv_mp(3)), real_iv_mp)
    s, c = interval.sin(real_iv_mp("0.3")), interval.cos(real_iv_mp("0.3"))
    assert (s * s + c * c).contains(q(1))
    assert isinstance(interval.exp(complex_iv_mp("0.1", "0.7")), complex_iv_mp)


# ---- queries ----

def test_overlaps_and_containment():
    a = real_iv_mp(real_mp("1"), real_mp("2"))
    b = real_iv_mp(real_mp("1.5"), real_mp("3"))
    c = real_iv_mp(real_mp("1.25"), real_mp("1.75"))
    d = real_iv_mp(real_mp("5"), real_mp("6"))
    assert a.overlaps(b) and not a.overlaps(d)
    assert a.contains(c) and not a.contains(b)
    assert a.contains_interior(c)
    assert a.contains(a) and not a.contains_interior(a)
    assert interval.overlaps(a, b) and interval.contains(a, c) and interval.contains_interior(a, c)


def test_equality_is_certain_equality():
    assert real_iv_mp(3) == real_iv_mp(3)
    assert real_iv_mp(3) == 3 and not (real_iv_mp(3) != 3) and real_iv_mp(3) != 4
    assert complex_iv_mp(3) == 3 and 3 == complex_iv_mp(3)
    assert not (real_iv_mp("0.1") == 0)
    wide = real_iv_mp(real_mp("1"), real_mp("2"))
    assert not (wide == wide)          # a wide interval is not certainly equal even to itself
    assert wide != wide
    assert wide.identical(wide)
    assert wide.overlaps(wide)


def test_mid_and_rad():
    x = real_iv_mp(real_mp("1"), real_mp("2"))
    assert x.contains(x.mid)
    assert interval.mid(x) == x.mid
    assert interval.rad(x) == x.rad
    z = complex_iv_mp(x, real_iv_mp(real_mp("0"), real_mp("4")))
    assert z.contains(interval.mid(z))
    assert interval.rad(z) == z.imag.rad       # the larger of the two


# ---- what an interval refuses ----

@pytest.mark.parametrize("value", [real_iv_mp("0.1"), complex_iv_mp("0.1", "0.7")])
def test_an_interval_does_not_convert_to_a_number(value):
    for convert in (float, complex, int):
        with pytest.raises(TypeError, match="set of numbers"):
            convert(value)
    with pytest.raises(TypeError, match="byte order"):
        value.byteswap()


def test_intervals_have_no_ordering():
    a, b = real_iv_mp(1), real_iv_mp(2)
    for compare in (lambda: a < b, lambda: a > b, lambda: a <= b, lambda: a >= b):
        with pytest.raises(TypeError, match="no ordering"):
            compare()
    with pytest.raises(TypeError, match="no ordering"):
        complex_iv_mp(1) < complex_iv_mp(2)
    with pytest.raises(TypeError, match="no ordering"):
        a < 3


def test_nothing_converts_to_an_interval_implicitly():
    with pytest.raises(Exception):
        real_iv_mp("0.1") + real_mp("0.2")
    with pytest.raises(Exception):
        real_iv_mp("0.1") + 0.2


# ---- precision ----

def test_setting_the_working_precision_does_not_round_the_value():
    bertini.default_precision(60)
    x = real_iv_mp(real_mp("0.3"))
    before = x.mid
    x.working_precision = 20
    assert x.precision == 20 and x.working_precision == 20
    assert x.is_exact() and x.mid == before


def test_setting_the_precision_rounds_the_value_outward():
    bertini.default_precision(60)
    x = real_iv_mp(real_mp("0.3"))
    before = real_iv_mp(x.mid)
    x.precision = 20
    assert x.precision == 20
    assert not x.is_exact() and x.contains(before)   # the new interval contains the old
    assert x.rad < real_mp("1e-19")


def test_a_result_takes_the_larger_operand_precision():
    a = real_iv_mp("0.1", 30)
    b = real_iv_mp("0.7", 80)
    assert (a + b).precision == 80


# ---- copies ----

@pytest.mark.parametrize("value", [real_iv_mp("0.1", 70), complex_iv_mp("0.1", "0.7", 70),
                                   real_iv_mp(3) / real_iv_mp(real_mp("-1"), real_mp("1"))])
def test_pickle_and_copy_are_exact(value):
    for clone in (pickle.loads(pickle.dumps(value)), copy.copy(value), copy.deepcopy(value)):
        assert clone.identical(value)
        assert clone.precision == value.precision


def test_text_shows_midpoint_and_radius():
    assert "+/-" in str(real_iv_mp("0.1"))
    assert str(real_iv_mp("0.1")) == repr(real_iv_mp("0.1"))
