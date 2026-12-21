# This file is part of Bertini 2.
#
# python/test/interval/interval_numpy_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/interval/interval_numpy_test.py is distributed in the hope that it will be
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

"""The interval types as numpy dtypes (bertiniteam/b2#412).

An array of intervals is a plain numpy array.  These tests cover what numpy does with one --
construction, casts, the ufuncs registered for the dtypes, reductions, copies -- and that none of
it crashes on memory numpy has allocated but nobody has written (ADR-0006), at a precision whose
midpoints live on the heap.
"""

import copy
import pickle

import numpy as np
import pytest

import bertini
from bertini import complex_mp, real_mp, rational_mp
from bertini.interval import real_iv_mp, complex_iv_mp
from bertini import interval


def q(numerator, denominator=1):
    return rational_mp(numerator, denominator)


def tenths(*numerators):
    """A real interval array enclosing n/10 for each n."""
    return np.array([real_iv_mp(str(n / 10)) for n in numerators])


def test_an_array_of_intervals_has_the_interval_dtype():
    a = np.array([real_iv_mp("0.1"), real_iv_mp("0.7")])
    z = np.array([complex_iv_mp("0.1", "0.7")])
    assert a.dtype == np.dtype(real_iv_mp)
    assert z.dtype == np.dtype(complex_iv_mp)
    assert isinstance(a[0], real_iv_mp) and isinstance(z[0], complex_iv_mp)


def test_an_element_taken_out_is_a_copy():
    a = np.array([real_iv_mp("0.1"), real_iv_mp("0.7")])
    element = a[0]
    element.precision = 90
    assert a[0].precision == bertini.default_precision()
    del a
    assert element.contains(q(1, 10))       # still alive after the array is gone


@pytest.mark.parametrize("dtype", [real_iv_mp, complex_iv_mp])
@pytest.mark.parametrize("make", [np.zeros, np.empty])
def test_fresh_arrays_are_exact_zeros_and_usable(dtype, make):
    a = make(4, dtype=dtype)
    assert all(e.is_exact() and e.contains(q(0)) for e in a)
    total = a + a
    product = a * a
    assert all(e.contains(q(0)) for e in total) and all(e.contains(q(0)) for e in product)
    assert np.sum(a).contains(q(0))
    assert (a @ a).contains(q(0))
    assert np.dot(a, a).contains(q(0))
    assert np.isfinite(a).all()


def test_arithmetic_ufuncs_enclose():
    a, b = tenths(1, 2, 3), tenths(7, 5, 4)
    for result, expected in [(a + b, [q(8, 10), q(7, 10), q(7, 10)]),
                             (a - b, [q(-6, 10), q(-3, 10), q(-1, 10)]),
                             (a * b, [q(7, 100), q(10, 100), q(12, 100)]),
                             (a / b, [q(1, 7), q(2, 5), q(3, 4)]),
                             (-a, [q(-1, 10), q(-2, 10), q(-3, 10)]),
                             (np.square(a), [q(1, 100), q(4, 100), q(9, 100)])]:
        assert result.dtype == np.dtype(real_iv_mp)
        assert all(r.contains(e) for r, e in zip(result, expected))


def test_matmul_and_dot_enclose():
    A = np.array([[real_iv_mp("0.1"), real_iv_mp("0.2")],
                  [real_iv_mp("0.3"), real_iv_mp("0.4")]])
    v = np.array([real_iv_mp("0.5"), real_iv_mp("0.7")])
    Av = A @ v                                   # [19/100, 43/100]
    assert Av[0].contains(q(19, 100)) and Av[1].contains(q(43, 100))
    assert np.dot(v, v).contains(q(74, 100))
    AA = A @ A                                   # [[7, 10], [15, 22]] / 100
    assert AA[1, 0].contains(q(15, 100)) and AA[1, 1].contains(q(22, 100))


def test_reductions_enclose_at_a_precision_whose_midpoints_are_on_the_heap():
    bertini.default_precision(120)
    a = np.array([real_iv_mp(rational_mp(1, 3)), real_iv_mp(rational_mp(1, 7)), real_iv_mp(rational_mp(2, 5))])
    assert a[0].precision == 120
    assert np.sum(a).contains(q(92, 105))
    assert np.prod(a).contains(q(2, 105))
    cumulative = np.cumsum(a)
    assert cumulative[1].contains(q(10, 21)) and cumulative[2].contains(q(92, 105))
    # the inputs are untouched (numpy seeds a reduction by copying element 0's bytes)
    assert a[0].contains(q(1, 3)) and a[1].contains(q(1, 7)) and a[2].contains(q(2, 5))
    assert np.sum(a).contains(q(92, 105))


def test_complex_ufuncs():
    z = np.array([complex_iv_mp("0.3", "0.4"), complex_iv_mp("0.1", "-0.7")])
    magnitude = np.abs(z)
    assert magnitude.dtype == np.dtype(real_iv_mp)
    assert magnitude[0].contains(q(1, 2))
    conjugate = np.conjugate(z)
    assert conjugate[1].imag.contains(q(7, 10))
    assert (z * conjugate)[0].real.contains(q(25, 100))


def test_isfinite_marks_the_unbounded_entries():
    a = np.array([real_iv_mp(3), real_iv_mp(3)]) / np.array([real_iv_mp(real_mp("-1"), real_mp("1")), real_iv_mp(2)])
    assert list(np.isfinite(a)) == [False, True]
    assert list(interval.is_finite(a)) == [False, True]


def test_equal_is_certain_equality_entry_by_entry():
    a = np.array([real_iv_mp(3), real_iv_mp(real_mp("1"), real_mp("2"))])
    assert list(a == a) == [True, False]
    assert list(a != a) == [False, True]


def test_there_are_no_ordering_ufuncs():
    a = np.array([real_iv_mp(1), real_iv_mp(2)])
    with pytest.raises(TypeError):
        a < a
    with pytest.raises(TypeError):
        np.maximum(a, a)
    with pytest.raises(TypeError):
        np.sort(a)


# ---- casts ----

def test_integers_and_multiprecision_points_cast_exactly_and_safely():
    ints = np.array([3, 5, 7])
    a = ints + tenths(1, 2, 3)                           # promotes the integers
    assert a.dtype == np.dtype(real_iv_mp) and a[2].contains(q(73, 10))

    points = np.array([complex_mp("1.5", "-0.25"), complex_mp("0.3", "0.4")])
    boxes = points.astype(complex_iv_mp)
    assert all(b.is_exact() for b in boxes)
    assert boxes[0].contains(points[0]) and boxes[1].contains(points[1])
    assert boxes[1].imag.contains(points[1].imag)        # the imaginary part came along

    reals = np.array([real_mp("0.3"), real_mp("0.7")])
    assert reals.astype(real_iv_mp)[0].is_exact()
    assert reals.astype(complex_iv_mp)[1].contains(complex_mp("0.7", "0"))
    assert np.can_cast(np.dtype(complex_mp), np.dtype(complex_iv_mp))
    assert np.can_cast(np.dtype(real_iv_mp), np.dtype(complex_iv_mp))


def test_a_real_interval_array_combines_with_a_complex_one():
    r = tenths(5, 5)
    z = np.array([complex_iv_mp("0.1", "0.7"), complex_iv_mp("0.3", "-0.2")])
    product = r * z
    assert product.dtype == np.dtype(complex_iv_mp)
    assert product[0].real.contains(q(1, 20)) and product[1].imag.contains(q(-1, 10))


def test_floats_cast_only_when_asked():
    floats = np.array([0.5, 0.25])
    assert not np.can_cast(floats.dtype, np.dtype(real_iv_mp))
    explicit = floats.astype(real_iv_mp)
    assert explicit[0].is_exact() and explicit[0].contains(q(1, 2))
    with pytest.raises(TypeError):
        floats + tenths(1, 2)
    assert np.array([0.5 + 0.25j]).astype(complex_iv_mp)[0].contains(complex_mp("0.5", "0.25"))


def test_an_interval_array_does_not_cast_to_numbers():
    a = tenths(1, 2)
    for target in (float, complex, int, np.dtype(real_mp), np.dtype(complex_mp)):
        with pytest.raises(TypeError):
            a.astype(target)


# ---- the module's array helpers ----

def test_box_mid_rad_and_containment_over_arrays():
    centers = np.array([complex_mp("1.5", "-0.25"), complex_mp("0.3", "0.4")])
    boxes = interval.box(centers, "1e-3")
    assert boxes.dtype == np.dtype(complex_iv_mp) and boxes.shape == (2,)
    assert list(interval.contains(boxes, centers)) == [True, True]
    assert list(interval.contains(boxes, complex_mp("1.5", "-0.25"))) == [True, False]

    middles = interval.mid(boxes)
    assert middles.dtype == np.dtype(complex_mp)
    assert abs(complex(middles[0]) - (1.5 - 0.25j)) < 1e-12

    radii = interval.rad(boxes)
    assert radii.dtype == np.dtype(real_mp)
    assert all(real_mp("1e-3") <= r <= real_mp("1.001e-3") for r in radii)

    tighter = interval.box(centers, "1e-4")
    assert interval.contains_interior(boxes, tighter).all()
    assert interval.overlaps(boxes, tighter).all()
    assert not interval.contains_interior(tighter, boxes).any()


def test_box_takes_lists_floats_and_plain_numbers():
    boxes = interval.box([1.5 - 0.25j, 2, real_mp("0.3")], 1e-3)
    assert boxes.dtype == np.dtype(complex_iv_mp)
    assert boxes[0].contains(complex_mp("1.5", "-0.25"))
    assert boxes[1].contains(complex_mp("2", "0")) and boxes[2].contains(complex_mp("0.3", "0"))
    one = interval.box(complex_mp("1.5", "-0.25"), real_mp("1e-3"))
    assert isinstance(one, complex_iv_mp)


def test_box_refuses_a_negative_radius_and_a_non_number():
    with pytest.raises(ValueError):
        interval.box(complex_mp("1", "0"), "-1e-3")
    with pytest.raises(TypeError):
        interval.box(complex_mp("1", "0"), [1e-3])
    with pytest.raises(TypeError):
        interval.box("1.5", "1e-3")


# ---- copies of arrays ----

def test_array_copies_and_pickles_are_exact():
    bertini.default_precision(120)
    a = np.array([complex_iv_mp("0.1", "0.7"), complex_iv_mp("0.3", "-0.2")])
    for clone in (a.copy(), copy.deepcopy(a), pickle.loads(pickle.dumps(a)), a[::-1][::-1]):
        assert clone.dtype == a.dtype
        assert all(c.identical(e) for c, e in zip(clone, a))


def test_byteswap_of_an_array_is_harmless():
    a = tenths(1, 2, 3)
    swapped = a.byteswap()
    assert all(s.identical(e) for s, e in zip(swapped, a))
