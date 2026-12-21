# This file is part of Bertini 2.
#
# python/test/interval/interval_edge_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/interval/interval_edge_test.py is distributed in the hope that it will be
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

"""Edge conditions of the interval types from Python (bertiniteam/b2#412): hostile input.

Each test is a way an interval could be built, compared, stored or evaluated wrongly without
saying so.  The rule they hold the surface to: an answer is right, or it is an exception that
says what was wrong.  Never a silent wrong answer, never a crash, never a dump of C++ signatures.
"""

import copy
import io
import pickle

import numpy as np
import pytest

import bertini
from bertini import complex_mp, real_mp, rational_mp, int_mp
from bertini.interval import real_iv_mp, complex_iv_mp
from bertini import interval

R, C = real_iv_mp, complex_iv_mp


def q(numerator, denominator=1):
    return rational_mp(numerator, denominator)


def one_to_two():
    return R(real_mp("1"), real_mp("2"))


def heap_array():
    """Three intervals at 120 digits: their midpoints live on the heap, not in the slot."""
    saved = bertini.default_precision()
    bertini.default_precision(120)
    try:
        return np.array([R(q(1, 3)), R(q(1, 7)), R(q(2, 5))])
    finally:
        bertini.default_precision(saved)


def two_variable_system():
    """f1 = x^2 + y^2 - 5, f2 = x y - 2: zero at (1, 2)."""
    x, y = bertini.Variable("x"), bertini.Variable("y")
    s = bertini.System()
    s.add_variable_group(bertini.VariableGroup([x, y]))
    s.add_functions([x**2 + y**2 - 5, x * y - 2])
    return s


def around_one_two():
    return interval.box(np.array([complex_mp(1), complex_mp(2)]), "1e-3")


def assert_clean_type_error(call, *mentions):
    """A TypeError written for a person: it names what was expected, and shows no C++."""
    with pytest.raises(TypeError) as caught:
        call()
    message = str(caught.value)
    assert "C++ signature" not in message and "bertini::" not in message, message
    for word in mentions:
        assert word in message, message


# ---- construction ----

def test_python_ints_of_any_size_are_exact():
    big = 10**40 + 7
    for value in (big, -big, 2**63, -2**63 - 1, 2**64, 10**5000 + 7):     # the last is past CPython's digit limit
        x = R(value)
        assert x.is_exact()
        assert x.contains(rational_mp(value))
        assert not x.contains(rational_mp(value + 1))
        assert C(value).real.contains(rational_mp(value))
    assert C(big, -big).imag.contains(rational_mp(-big))


def test_a_gaussian_integer_from_two_ints():
    z = C(3, -4)
    assert z.is_exact() and z.real == 3 and z.imag == -4


def test_a_complex_box_from_one_decimal_string():
    z = C("0.1")
    assert z.real.contains(q(1, 10)) and z.imag == 0
    assert C("0.1", 60).precision == 60


@pytest.mark.parametrize("text", ["nonsense", "", "1.2.3", "0x10", "one"])
def test_a_string_that_is_not_a_number_is_a_value_error(text):
    with pytest.raises(ValueError, match="not a decimal number"):
        R(text)
    with pytest.raises(ValueError, match="not a decimal number"):
        C(text, "0")


def test_special_strings_and_floats_are_not_finite_and_do_not_crash():
    for text in ("nan", "inf", "-inf"):
        assert not R(text).is_finite()
    for value in (float("nan"), float("inf"), float("-inf")):
        assert not R(value).is_finite()
        assert not C(value).is_finite()
    assert not C(complex(float("nan"), 1.0)).is_finite()


def test_the_extremes_of_double_are_exact_points():
    for value in (5e-324, 1.7976931348623157e308, -2.2250738585072014e-308):
        assert R(value).is_exact()
        assert float(R(value).mid) == value


def test_a_ball_string_is_read_as_a_ball():
    x = R("[1.5 +/- 0.25]")
    assert x.contains(q(5, 4)) and x.contains(q(7, 4)) and not x.contains(q(2))


def test_a_huge_exponent_is_a_number_not_an_overflow():
    x = R("1e999999999999")
    assert x.is_finite() and not x.is_exact()


def test_reversed_bounds_are_refused_and_equal_bounds_are_a_point():
    with pytest.raises(ValueError, match="lower bound"):
        R(real_mp("2"), real_mp("1"))
    assert R(real_mp("1.5"), real_mp("1.5")).is_exact()
    with pytest.raises(ValueError, match="lower bound"):
        R(real_mp("nan"), real_mp("1"))


def test_precision_arguments_at_the_edges():
    assert R("0.1", 0).precision == bertini.default_precision()     # 0 asks for the default
    coarse = R("0.1", 1)
    assert coarse.contains(q(1, 10)) and coarse.rad > real_mp("1e-5")
    assert R("0.1", 5000).rad < real_mp("1e-4990")
    with pytest.raises(OverflowError):
        R("0.1", -1)


@pytest.mark.parametrize("make", [
    lambda: R(None), lambda: R([1, 2]), lambda: R(1.5, 2.5), lambda: R("0.1", "0.2"), lambda: R(1 + 0j),
    lambda: R(C(1)), lambda: R(1, 2, 3), lambda: C(None), lambda: C(1.5, 2.5), lambda: C(R(1), 2),
    lambda: C(complex_mp("1", "2"), 5), lambda: C("0.1", 0.5), lambda: C(object()),
])
def test_a_constructor_refuses_in_a_sentence(make):
    assert_clean_type_error(make, "takes", "it was given")


# ---- arithmetic at the edges ----

def test_division_by_zero_is_not_finite_and_does_not_raise():
    assert not (R(3) / R(0)).is_finite()
    assert not (R(0) / R(0)).is_finite()
    assert not (C(3) / C(0)).is_finite()
    assert not (R(3) / 0).is_finite()
    assert not (3 / R(0)).is_finite()


def test_powers_at_the_edges():
    assert R(2) ** 0 == 1
    assert R(real_mp("-1"), real_mp("1")) ** 0 == 1          # even around zero
    assert (R(2) ** -2).contains(q(1, 4))
    assert not (R(real_mp("-1"), real_mp("1")) ** -1).is_finite()
    assert (R(q(1, 3)) ** 5).contains(q(1, 243))
    assert (C(0, 1) ** 2) == -1
    with pytest.raises(OverflowError):
        R(2) ** (10**30)


@pytest.mark.parametrize("attempt", [
    lambda: 2 ** R(2), lambda: R(2) ** R(2), lambda: R(2) ** 0.5, lambda: 2.5 ** R(2), lambda: R(2) ** C(1),
])
def test_a_power_with_anything_but_an_int_exponent_is_a_type_error_not_a_recursion(attempt):
    with pytest.raises(TypeError):
        attempt()


@pytest.mark.parametrize("attempt", [
    lambda: 2 % R(3), lambda: R(3) % 2, lambda: 7 // R(2), lambda: R(7) // 2, lambda: divmod(R(7), 2),
    lambda: divmod(7, R(2)), lambda: R(1) << 2, lambda: 1 << R(2), lambda: R(1) & R(1), lambda: 1 | R(1),
    lambda: ~R(1), lambda: R(1) @ R(1), lambda: round(R(1)), lambda: R(2) + None, lambda: R(2) + "3",
    lambda: R(2) + 1.5, lambda: 1.5 * R(2), lambda: R(2) + real_mp("1"), lambda: R(2) - 2.0, lambda: C(2) / 0.5,
    lambda: R(2) + (1 + 0j),
])
def test_operations_an_interval_does_not_have_raise_type_error(attempt):
    with pytest.raises(TypeError):
        attempt()


def test_an_integer_too_big_for_an_operand_is_an_overflow_error_not_a_wrong_answer():
    with pytest.raises(OverflowError):
        R(2) + 10**30
    with pytest.raises(OverflowError):
        10**30 * R(2)
    # the way through: make it an interval
    assert (R(2) + R(10**30)).contains(rational_mp(str(10**30 + 2)))


def test_augmented_assignment_rebinds_and_leaves_other_names_alone():
    a = R(3)
    b = a
    a += R(1)
    a *= 2
    a -= q(1, 2)
    a /= R(3)
    assert a.contains(q(5, 2))
    assert b == 3                       # b still names the 3


def test_numpy_integers_combine_exactly():
    assert R(2) + np.int64(3) == 5
    assert np.int64(3) * R(2) == 6
    assert np.int32(-4) - R(1) == -5


# ---- comparing ----

def test_equality_across_the_exact_types_is_certain_equality():
    assert R(3) == C(3) and C(3) == R(3)
    assert not (R(3) != C(3)) and not (C(3) != R(3))
    assert R(3) == real_mp("3") and C(3) == complex_mp("3", "0") and C(3) == real_mp("3")
    assert R(3) != real_mp("3.5") and C(3) != complex_mp("3", "1")
    assert R(3) != C(3, 1)
    assert R("0.1") != C("0.1")         # neither is a point


@pytest.mark.parametrize("attempt", [
    lambda: R(3) == 3.0, lambda: R(3) != 3.0, lambda: C(3) == 3.0, lambda: C(3) == (3 + 0j), lambda: R(3) == np.float64(3.0),
])
def test_equality_with_a_float_is_refused(attempt):
    with pytest.raises(TypeError, match="not compared with a float"):
        attempt()


def test_equality_with_something_that_is_not_a_number_is_false():
    assert not (R(3) == None)           # noqa: E711
    assert not (R(3) == "3")
    assert R(3) != None                 # noqa: E711
    assert R(3) in [R(3)] and R(3) in [3] and R(4) not in [R(3), None, "x"]


def test_an_interval_is_not_hashable():
    for value in (R(3), C(3)):
        with pytest.raises(TypeError, match="unhashable"):
            hash(value)
        with pytest.raises(TypeError):
            {value}
        with pytest.raises(TypeError):
            {value: 1}


def test_the_truth_value_of_an_interval_is_refused():
    for value in (R(0), R(3), R(real_mp("-1"), real_mp("1")), C(0)):
        with pytest.raises(TypeError, match="ambiguous"):
            bool(value)
        with pytest.raises(TypeError, match="ambiguous"):
            not value
    with pytest.raises(TypeError, match="ambiguous"):
        if R(3):
            pass


def test_builtins_that_need_an_ordering_refuse():
    for attempt in (lambda: sorted([R(2), R(1)]), lambda: max(R(1), R(2)), lambda: min([R(1), R(2)])):
        with pytest.raises(TypeError, match="no ordering"):
            attempt()
    assert sum([R(1), R(2), R(q(1, 2))]).contains(q(7, 2))     # sum needs only +


# ---- queries with the wrong thing ----

@pytest.mark.parametrize("attempt", [
    lambda: R(3).contains(None), lambda: R(3).contains("3"), lambda: R(3).contains(3.0), lambda: R(3).contains(C(3)),
    lambda: R(3).overlaps(3), lambda: R(3).overlaps(C(3)), lambda: R(3).contains_interior("x"), lambda: R(3).identical(3),
    lambda: C(3).contains(3 + 0j), lambda: C(3).overlaps(R(3)), lambda: C(3).contains_interior(3.5),
    lambda: interval.sqrt(3), lambda: interval.exp(real_mp("2")), lambda: interval.abs(-3), lambda: interval.log("x"),
    lambda: interval.mid(3), lambda: interval.rad(real_mp("1")), lambda: interval.is_finite(3), lambda: interval.mid(np.array([1.5])),
    lambda: interval.overlaps(3, R(3)), lambda: interval.contains(np.array([1, 2]), 1),
])
def test_a_query_refuses_in_a_sentence(attempt):
    assert_clean_type_error(attempt)


def test_a_point_strictly_inside_is_in_the_interior_and_one_on_the_edge_is_not():
    # An interval made from bounds is a ball that contains them, and may reach a hair past them,
    # so "the edge" is the ball's own lower and upper, not the 1 and the 2 it was made from.
    x = one_to_two()
    assert x.contains_interior(real_mp("1.5"))
    assert x.contains(x.lower) and not x.contains_interior(x.lower)
    assert x.contains(x.upper) and not x.contains_interior(x.upper)
    assert not x.contains_interior(real_mp("2.5")) and not x.contains(real_mp("2.5"))
    assert x.lower <= real_mp("1") and x.upper >= real_mp("2")

    z = C(x, x)
    assert z.contains_interior(complex_mp("1.5", "1.25"))
    on_the_top_edge = complex_mp(real_mp("1.5"), x.upper)
    assert z.contains(on_the_top_edge) and not z.contains_interior(on_the_top_edge)
    assert not z.contains_interior(R(real_mp("1.25"), real_mp("1.75")))     # the real axis is outside: imag is [1, 2]
    assert interval.contains_interior(np.array([z, z]), complex_mp("1.5", "1.25")).all()


def test_an_interval_that_is_not_finite_contains_everything_and_equals_nothing():
    everything = R(1) / R(real_mp("-1"), real_mp("1"))
    assert everything.contains(q(10**9)) and everything.contains(R(5))
    assert not (everything == everything)
    assert everything.identical(everything)
    assert everything.overlaps(R(3))
    assert not R(3).contains(everything)
    assert "nan" in str(everything) or "inf" in str(everything)


# ---- precision ----

def test_setting_the_precision_at_the_edges():
    x = R("0.1")
    before = x.mid
    x.precision = 0                          # the default precision, whatever it is when used
    assert x.precision == bertini.default_precision()
    bertini.default_precision(45)
    assert x.precision == 45
    assert x.mid == before
    with pytest.raises(OverflowError):
        x.precision = -5
    x.precision = 3000
    assert (x * x).precision == 3000 and (x * x).contains(q(1, 100))


def test_a_fresh_numpy_slot_follows_the_default_precision_of_the_moment():
    a = np.zeros(2, dtype=C)
    bertini.default_precision(70)
    assert a[0].precision == 70
    assert two_variable_system().eval(a)[0].precision == 70


# ---- numpy: getting values in ----

def test_what_an_interval_array_accepts_in_a_slot():
    a = np.zeros(4, dtype=R)
    a[0] = 3
    a[1] = np.int64(-7)
    a[2] = real_mp("0.5")
    a[3] = R("0.1")
    assert a[0] == 3 and a[1] == -7 and a[2] == real_mp("0.5") and a[3].contains(q(1, 10))
    a[:] = 9
    assert all(e == 9 for e in a)
    a.fill(R(7))
    assert all(e == 7 for e in a)

    z = np.zeros(2, dtype=C)
    z[0] = R("0.1")                          # a real interval widens to a box
    z[1] = complex_mp("1", "2")
    assert z[0].real.contains(q(1, 10)) and z[0].imag == 0 and z[1] == complex_mp("1", "2")


@pytest.mark.parametrize("value", [0.5, np.float64(0.5), np.float32(0.5), "0.5", None, 1 + 2j, np.complex128(1 + 2j), [1, 2]])
def test_an_interval_array_refuses_a_float_or_a_stranger_in_a_slot(value):
    a = np.array([R(3), R(4)])
    with pytest.raises((TypeError, ValueError)):
        a[0] = value
    assert a[0] == 3 and a[1] == 4           # and is unchanged


@pytest.mark.parametrize("make, bad", [
    (lambda: np.array([real_mp("3"), real_mp("4")]), "oops"),
    (lambda: np.array([real_mp("3"), real_mp("4")]), None),
    (lambda: np.array([real_mp("3"), real_mp("4")]), [1, 2, 3]),      # three values for two slots
    (lambda: np.array([complex_mp("3", "1"), complex_mp("4", "1")]), None),
    (lambda: np.array([R(3), R(4)]), 10**30),
    (lambda: np.array([C(3, 1), C(4, 1)]), 0.5),
])
def test_a_refused_assignment_leaves_the_slot_as_it_was_for_every_multiprecision_dtype(make, bad):
    """The guard that zeroes a slot before an assignment (ADR-0006) must put the old value back
    when the assignment is refused; it used to leave an exact zero behind the exception."""
    a = make()
    first, second = a[0], a[1]
    with pytest.raises((TypeError, ValueError, OverflowError)):
        a[0] = bad
    assert a[0] == first and a[1] == second
    with pytest.raises((TypeError, ValueError, OverflowError)):
        a[:] = bad
    assert a[0] == first and a[1] == second


def test_a_complex_interval_does_not_go_into_a_real_slot():
    a = np.array([R(3), R(4)])
    with pytest.raises(TypeError):
        a[0] = C(1, 1)
    assert a[0] == 3


def test_an_integer_too_big_for_a_slot_is_refused_not_wrapped():
    a = np.array([R(3)])
    with pytest.raises(OverflowError):
        a[0] = 10**30
    assert a[0] == 3
    a[0] = R(10**30)                         # the way through
    assert a[0].contains(rational_mp(str(10**30)))


def test_floats_do_not_become_intervals_by_any_numpy_route():
    floats = np.array([0.5, 0.25])
    for target in (R, C):
        assert not np.can_cast(floats.dtype, np.dtype(target), casting="unsafe")
        with pytest.raises(TypeError):
            floats.astype(target)
        with pytest.raises(TypeError):
            np.array(floats, dtype=target)
    with pytest.raises(TypeError):
        floats + np.array([R(1), R(2)])
    with pytest.raises(TypeError):
        np.array([0.5 + 1j]).astype(C)
    # the way through says what it does
    explicit = np.array([R(v) for v in floats])
    assert explicit[0] == real_mp("0.5")


def test_what_numpy_infers_from_a_mixed_list():
    assert np.array([R(1), 2, 3]).dtype == np.dtype(R)
    assert np.array([R(1), C(2)]).dtype == np.dtype(C)
    assert np.array([R(1), real_mp("2")]).dtype == np.dtype(R)
    assert np.array([R(1), 2.5]).dtype == object          # a float is not absorbed


def test_constructors_of_arrays():
    assert np.full(3, R("0.1"))[2].contains(q(1, 10))
    assert all(e == 1 for e in np.ones(3, dtype=R))
    assert np.eye(2, dtype=C)[1, 1] == 1 and np.eye(2, dtype=C)[0, 1] == 0
    assert [e == k for k, e in enumerate(np.arange(5, dtype=R))] == [True] * 5
    assert np.zeros_like(heap_array())[0] == 0
    assert np.empty((0,), dtype=R).shape == (0,)


# ---- numpy: copies that are made byte for byte ----

def test_copies_numpy_makes_byte_for_byte_do_not_share_a_fate():
    """At 120 digits a slot holds a pointer.  concatenate, repeat, tile, take, where, roll, fancy
    indexing and resize copy slots as bytes, so two slots then point at the same digits; writing
    one must not change, or free, the other."""
    H = heap_array()
    third, seventh, two_fifths = q(1, 3), q(1, 7), q(2, 5)

    c = np.concatenate([H, H])
    c[0] = R(9)
    c[1] = c[1] * c[1]
    assert c[3].contains(third) and c[4].contains(seventh) and H[0].contains(third) and H[1].contains(seventh)

    c = np.repeat(H, 3)
    c += c
    assert c[1].contains(q(2, 3)) and c[2].contains(q(2, 3)) and H[0].contains(third)

    c = np.tile(H, 2)
    c *= c
    assert c[4].contains(q(1, 49)) and H[1].contains(seventh)

    c = H[[0, 0, 2]]
    c[0] = R(1)
    assert c[1].contains(third) and H[0].contains(third)

    c = np.roll(H, 1)
    c -= c
    assert c[0].contains(q(0)) and H[2].contains(two_fifths)

    c = np.where(np.array([True, False, True]), H, H + H)
    c[0] = -c[0]
    assert c[1].contains(q(2, 7)) and H[0].contains(third)

    c = np.take(H, [2, 1])
    d = np.resize(H, 7)
    d[6] = R(0)
    d[3] = d[3] + d[3]
    assert d[0].contains(third) and H[0].contains(third) and c[0].contains(two_fifths)

    c = np.stack([H, H]).T.copy()
    c[0, 0] = R(5)
    assert c[0, 1].contains(third) and H[0].contains(third)


def test_in_place_ufuncs_whose_output_is_an_input():
    H = heap_array()
    c = H.copy()
    np.add(c, c, out=c)
    np.multiply(c, c, out=c)
    np.negative(c, out=c)
    np.subtract(c, H, out=c)
    assert c[0].contains(q(-7, 9)) and H[0].contains(q(1, 3))
    np.divide(c, c, out=c)
    assert c[0].contains(q(1))


def test_many_allocations_and_copies_do_not_corrupt_the_heap():
    H = heap_array()
    for _ in range(2000):
        c = np.concatenate([H, H[::-1]])
        c += c
        c = c[::2] * c[1::2]
        del c
    assert H[0].contains(q(1, 3)) and H[1].contains(q(1, 7)) and H[2].contains(q(2, 5))


# ---- numpy: strides, shapes, empties ----

def test_matmul_over_strided_and_transposed_views():
    H = heap_array()
    M = np.stack([H, H + H, H * H])                       # rows: h, 2h, h^2
    # column 0 of M is (h0, 2 h0, h0^2), so (M.T @ H)[0] = h0 h0 + 2 h0 h1 + h0^2 h2
    assert (M.T @ H)[0].contains(q(1, 9) + q(2, 21) + q(2, 45))
    # M[::2] is rows 0 and 2; reversed columns against reversed H is the same dot product
    straight = M[::2] @ H
    reversed_both = M[::2, ::-1] @ H[::-1]
    for a, b in zip(straight, reversed_both):
        assert a.overlaps(b)
    assert straight[0].contains(q(1, 9) + q(1, 49) + q(4, 25))
    every_other = H[::2] @ H[::2]
    assert every_other.contains(q(1, 9) + q(4, 25))
    assert (M.T.copy() @ H)[1].overlaps((M.T @ H)[1])


def test_empty_and_zero_sized_arrays():
    empty = np.empty((0,), dtype=R)
    assert (empty + empty).shape == (0,)
    assert (np.zeros((2, 0), dtype=R) @ np.zeros((0, 3), dtype=R)).shape == (2, 3)
    assert interval.rad(empty).shape == (0,) and interval.mid(empty).shape == (0,)
    assert interval.box([], "1e-3").shape == (0,)
    assert interval.is_finite(empty).shape == (0,)


def test_reductions_and_products_enclose():
    H = heap_array()
    assert np.mean(H).contains(q(92, 315))
    assert np.cumprod(H)[2].contains(q(2, 105))
    assert np.outer(H, H)[0, 1].contains(q(1, 21))
    assert np.inner(H, H).contains(q(1, 9) + q(1, 49) + q(4, 25))
    assert np.vdot(H, H).contains(q(1, 9) + q(1, 49) + q(4, 25))
    assert (H ** 2)[1].contains(q(1, 49))
    assert (H * q(1, 3))[0].contains(q(1, 9))
    assert (H + real_mp("1"))[0].contains(q(4, 3))


def test_what_numpy_has_no_interval_meaning_for_raises_and_does_not_crash():
    H = heap_array()
    for attempt in (lambda: np.sort(H), lambda: np.unique(H), lambda: np.argmax(H), lambda: np.any(H),
                    lambda: np.sqrt(H), lambda: np.exp(H), lambda: H ** H, lambda: np.isnan(H), lambda: H.round(),
                    lambda: H.clip(0, 1), lambda: np.linalg.det(np.eye(2, dtype=R)), lambda: np.linalg.solve(np.eye(2, dtype=R), H[:2]),
                    lambda: np.einsum("i,i->", H, H), lambda: H.astype(float), lambda: np.array(H, dtype=complex),
                    lambda: H + 1.5, lambda: H == 0.1):
        with pytest.raises(TypeError):
            attempt()


def test_nonzero_counts_what_is_not_certainly_zero():
    a = np.array([R(0), R(real_mp("-1"), real_mp("1")), R(3)])
    assert list(np.nonzero(a)[0]) == [1, 2]
    assert np.count_nonzero(a) == 2


def test_printing_never_fails():
    H = heap_array()
    odd = np.array([R(1) / R(0), R("nan"), R("inf"), R(real_mp("-1"), real_mp("1")), R(0)])
    for thing in (H, odd, odd.reshape(5, 1), np.array([C(1) / C(0)]), np.empty((0,), dtype=C)):
        assert isinstance(repr(thing), str) and isinstance(str(thing), str)
    assert "nan" in repr(odd)


def test_array_round_trips():
    H = heap_array()
    odd = np.array([R(1) / R(0), R("0.1")])
    for a in (H, odd):
        for clone in (pickle.loads(pickle.dumps(a)), copy.deepcopy(a), np.array(a.tolist()), a.astype(object).astype(a.dtype)):
            assert clone.dtype == a.dtype
            assert all(c.identical(e) for c, e in zip(clone, a))


def test_np_save_does_not_carry_intervals_and_pickle_does():
    """np.save writes a user dtype's slots as raw bytes -- handles to digits, not the digits --
    so what np.load gives back is not an array of intervals.  It must at least not crash, and the
    pickle route must work, because that is the one to use."""
    H = heap_array()
    buffer = io.BytesIO()
    np.save(buffer, H, allow_pickle=True)
    buffer.seek(0)
    loaded = np.load(buffer, allow_pickle=True)
    assert loaded.dtype != H.dtype                      # raw bytes came back, not intervals

    through_pickle = io.BytesIO()
    pickle.dump(H, through_pickle)
    through_pickle.seek(0)
    back = pickle.load(through_pickle)
    assert back.dtype == H.dtype and all(c.identical(e) for c, e in zip(back, H))


# ---- the box helper ----

@pytest.mark.parametrize("radius", [float("nan"), float("inf"), "nan", "inf", real_mp("inf")])
def test_box_refuses_a_radius_that_is_not_finite(radius):
    with pytest.raises(ValueError, match="finite"):
        interval.box(complex_mp(1), radius)


@pytest.mark.parametrize("radius", [True, None, [1e-3], R(1), 1j])
def test_box_refuses_a_radius_that_is_not_a_real_number(radius):
    with pytest.raises(TypeError):
        interval.box(complex_mp(1), radius)


def test_box_at_the_edges():
    assert interval.box(complex_mp(1), 0).is_exact()                     # radius zero: the point
    tiny = interval.box(complex_mp(1), "1e-400")
    assert not tiny.is_exact() and tiny.contains(complex_mp(1))
    huge = interval.box(complex_mp(1), "1e400")
    assert huge.is_finite() and huge.contains(complex_mp("1e399", "-1e399"))
    assert interval.box(np.zeros((2, 3)), "1e-3").shape == (2, 3)
    assert interval.box(np.array([1, 2]), "1e-3")[1].contains(complex_mp(2))
    wider = interval.box(around_one_two(), "1e-3")                       # a box around a box
    assert interval.contains_interior(wider, around_one_two()).all()
    for bad in (None, "1.5", object()):
        with pytest.raises(TypeError):
            interval.box(bad, "1e-3")


def test_helpers_refuse_mismatched_shapes():
    B = around_one_two()
    with pytest.raises(ValueError, match="shapes differ"):
        interval.contains(B, np.zeros(3, dtype=C))
    with pytest.raises(ValueError, match="shapes differ"):
        interval.overlaps(B, np.concatenate([B, B]))


# ---- systems ----

def test_evaluating_with_nothing_set_raises_instead_of_crashing():
    sys = two_variable_system()
    with pytest.raises(RuntimeError, match="no point has been set"):
        sys.eval()
    with pytest.raises(RuntimeError, match="no point has been set"):
        sys.eval_jacobian()
    sys.eval(around_one_two())               # a box is set; the point types still have none
    with pytest.raises(RuntimeError, match="no point has been set"):
        sys.eval()


@pytest.mark.parametrize("shape_it", [lambda B: B[:1], lambda B: np.concatenate([B, B]), lambda B: np.empty(0, dtype=C)])
def test_a_box_of_the_wrong_length_is_refused(shape_it):
    sys = two_variable_system()
    wrong = shape_it(around_one_two())
    with pytest.raises(RuntimeError, match="number of"):
        sys.eval(wrong)
    with pytest.raises(RuntimeError, match="number of"):
        sys.eval_jacobian(wrong)


def test_every_way_of_writing_the_same_box_gives_the_same_enclosure():
    sys = two_variable_system()
    B = around_one_two()
    expected = sys.eval(B)
    expected_jacobian = sys.eval_jacobian(B)
    for same in ([B[0], B[1]], (B[0], B[1]), B.astype(object), B[::-1][::-1], np.stack([B, B])[0], B.reshape(2, 1),
                 B.reshape(1, 2), B.copy()):
        assert all(a.identical(b) for a, b in zip(sys.eval(same), expected))
        J = sys.eval_jacobian(same)
        assert all(J[i, j].identical(expected_jacobian[i, j]) for i in range(2) for j in range(2))


def test_a_point_written_as_a_row_or_a_column_is_a_point_for_every_number_type():
    sys = two_variable_system()
    for point in (np.array([1 + 0j, 2 + 0j]), np.array([complex_mp(1), complex_mp(2)]), around_one_two()):
        expected = sys.eval(point)
        for shaped in (point.reshape(1, 2), point.reshape(2, 1)):
            got = sys.eval(shaped)
            assert got.shape == (2,) and got.dtype == expected.dtype
            assert all(abs(complex(interval.mid(g) if isinstance(g, C) else g)
                           - complex(interval.mid(e) if isinstance(e, C) else e)) < 1e-12 for g, e in zip(got, expected))
            assert sys.eval_jacobian(shaped).shape == (2, 2)
    with pytest.raises(Exception):
        sys.eval(np.zeros((2, 2), dtype=complex))        # a real matrix is still not a point


def test_a_real_interval_array_is_a_box_on_the_real_axis():
    sys = two_variable_system()
    reals = np.array([R(real_mp("0.9"), real_mp("1.1")), R(real_mp("1.9"), real_mp("2.1"))])
    F = sys.eval(reals)
    J = sys.eval_jacobian(reals)
    assert F.dtype == np.dtype(C) and interval.contains(F, complex_mp(0)).all()
    assert all(f.imag == 0 for f in F)       # real in, exactly real out
    assert J[0, 0].contains(complex_mp(2)) and J[0, 0].imag == 0
    assert all(a.identical(b) for a, b in zip(sys.eval([reals[0], reals[1]]), F))


def test_exact_points_among_the_boxes_are_fine_and_floats_are_refused():
    sys = two_variable_system()
    B = around_one_two()
    F = sys.eval([B[0], 2])                  # y is exactly 2
    assert F.dtype == np.dtype(C) and interval.contains(F, complex_mp(0)).all()
    assert sys.eval([B[0], complex_mp(2)])[0].identical(F[0])
    for mixed in ([B[0], 2.0], [B[0], 2 + 0j], [2.5, B[1]]):
        with pytest.raises(TypeError, match="not a float"):
            sys.eval(mixed)
        with pytest.raises(TypeError, match="not a float"):
            sys.eval_jacobian(mixed)
    assert_clean_type_error(lambda: sys.eval([B[0], None]))


def test_time_given_or_missing_wrongly_says_so():
    sys = two_variable_system()
    B = around_one_two()
    with pytest.raises(RuntimeError, match="no path variable"):
        sys.eval(B, C(0))

    x, y, t = bertini.Variable("x"), bertini.Variable("y"), bertini.Variable("t")
    h = bertini.System()
    h.add_variable_group(bertini.VariableGroup([x, y]))
    h.add_functions([x * t + y * (1 - t)])
    h.add_path_variable(t)
    with pytest.raises(RuntimeError, match="path variable IS defined"):
        h.eval(B)
    whole_path = C(R(real_mp("0"), real_mp("1")))             # every t from 0 to 1 at once
    H = h.eval(B, whole_path)
    assert H[0].contains(complex_mp(1)) and H[0].contains(complex_mp(2)) and H[0].contains(complex_mp("1.5"))
    dH = h.eval_time_derivative(B, whole_path)
    assert dH[0].contains(complex_mp(-1))                     # x - y at (1, 2)
    assert h.eval_time_derivative([B[0], B[1]], whole_path)[0].identical(dH[0])


def test_boxes_that_are_not_finite_or_enormous_evaluate_without_raising():
    sys = two_variable_system()
    B = around_one_two()
    assert not interval.is_finite(sys.eval(B / (B - B))).any()
    enormous = sys.eval(interval.box(np.array([complex_mp(1), complex_mp(2)]), "1e400"))
    assert interval.is_finite(enormous).all() and interval.contains(enormous, complex_mp(0)).all()
    far = sys.eval(interval.box(np.array([complex_mp("1e300"), complex_mp("1e300")]), 1))
    assert interval.is_finite(far).all() and not interval.contains(far, complex_mp(0)).any()


def test_mixed_precisions_in_one_box_still_enclose():
    sys = two_variable_system()
    low = around_one_two()
    bertini.default_precision(60)
    high = around_one_two()
    for mixed in (np.array([low[0], high[1]]), np.array([high[0], low[1]])):
        F = sys.eval(mixed)
        assert interval.is_finite(F).all() and interval.contains(F, complex_mp(0)).all()
        assert interval.contains(sys.eval_jacobian(mixed)[0, 1], complex_mp(4))


@pytest.mark.parametrize("precision", [16, 17, 30, 300, 2000], indirect=True)
def test_a_point_box_is_exact_at_every_precision(precision):
    sys = two_variable_system()
    F = sys.eval(interval.box(np.array([complex_mp(1), complex_mp(2)]), 0))
    assert all(f == 0 for f in F) and all(f.precision == precision for f in F)


def test_constant_functions_zero_powers_and_negative_powers():
    x, y = bertini.Variable("x"), bertini.Variable("y")
    s = bertini.System()
    s.add_variable_group(bertini.VariableGroup([x, y]))
    s.add_functions([x * 0 + 7, x**0, x**-2, (x * y)**3])
    B = around_one_two()
    F = s.eval(B)
    assert F[0] == 7 and F[1] == 1
    assert F[2].contains(complex_mp(1)) and F[3].contains(complex_mp(8))
    J = s.eval_jacobian(B)
    assert J[0, 0] == 0 and J[0, 1] == 0 and J[1, 0] == 0 and J[2, 1] == 0
    around_zero = interval.box(np.zeros(2, dtype=complex), 1)
    G = s.eval(around_zero)
    assert G[1] == 1 and not G[2].is_finite() and G[3].is_finite()


def test_a_branch_cut_gives_a_wide_or_unbounded_answer_never_a_narrow_wrong_one():
    x = bertini.Variable("x")
    s = bertini.System()
    s.add_variable_group(bertini.VariableGroup([x]))
    s.add_functions([bertini.sqrt(x), bertini.log(x)])
    across = interval.box([complex_mp(-2)], "0.25")
    F = s.eval(across)
    bertini.default_precision(60)
    above = s.eval(np.array([complex_mp("-2", "0.1")]))        # sqrt near +1.414 i, log near +3.09 i
    below = s.eval(np.array([complex_mp("-2", "-0.1")]))       # and their mirror images
    for k in range(2):
        assert not F[k].is_finite() or (F[k].contains(above[k]) and F[k].contains(below[k]))


def test_copies_pickles_and_reloaded_randomizations_evaluate_identically():
    x, y = bertini.Variable("x"), bertini.Variable("y")
    over = bertini.System()
    over.add_variable_group(bertini.VariableGroup([x, y]))
    over.add_functions([x**2 + y**2 - 5, x * y - 2, x - y + 1])
    bertini.random.set_random_seed(3)
    squared = bertini.randomize(over)
    B = around_one_two()
    expected = squared.eval(B)
    expected_jacobian = squared.eval_jacobian(B)
    assert interval.is_finite(expected).all() and interval.contains(expected, complex_mp(0)).all()

    for twin in (pickle.loads(pickle.dumps(squared)), copy.deepcopy(squared), bertini.system.clone(squared)):
        assert all(a.identical(b) for a, b in zip(twin.eval(B), expected))
        J = twin.eval_jacobian(B)
        assert all(J[i, j].identical(expected_jacobian[i, j]) for i in range(2) for j in range(2))

    squared.homogenize()
    three = interval.box(np.ones(3, dtype=complex), "1e-3")
    assert interval.is_finite(squared.eval(three)).all() and interval.is_finite(squared.eval_jacobian(three)).all()


def test_alternating_number_types_on_one_system_never_mixes_them_up():
    sys = two_variable_system()
    B = around_one_two()
    other = interval.box(np.array([complex_mp(-3), complex_mp(4)]), "1e-3")
    point_mp = np.array([complex_mp(1), complex_mp(2)])
    point_dbl = np.array([-3 + 0j, 4 + 0j])
    for _ in range(50):
        assert interval.contains(sys.eval(B), complex_mp(0)).all()
        assert all(v == 0 for v in sys.eval(point_mp))
        assert not interval.contains(sys.eval(other), complex_mp(0)).any()
        assert sys.eval(point_dbl)[0] == 20 and sys.eval(point_dbl)[1] == -14
        assert interval.contains(sys.eval_jacobian(B)[0, 1], complex_mp(4))
        assert sys.eval_jacobian(point_dbl)[0, 0] == -6
