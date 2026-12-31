# This file is part of Bertini 2.
#
# python/test/interval/interval_system_eval_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/interval/interval_system_eval_test.py is distributed in the hope that it will be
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

"""Evaluating a System over a box of intervals, from Python (bertiniteam/b2#412).

The values and the Jacobian over a box contain the values and the Jacobian at every point of it.
For a polynomial system the truth is computed exactly, with ``fractions.Fraction`` real and
imaginary parts, at rational points of the box including its corners.  Mirrors the C++ suites in
core/test/intervals/interval_evaluation_test.cpp.
"""

from fractions import Fraction
from itertools import product

import numpy as np
import pytest

import bertini
from bertini import System, VariableGroup, complex_mp, real_mp, rational_mp
from bertini.symbolics import Rational, Variable
from bertini.interval import real_iv_mp, complex_iv_mp
from bertini import interval


class Gaussian:
    """A complex number with exact rational parts."""

    def __init__(self, re, im=0):
        self.re, self.im = Fraction(re), Fraction(im)

    def __add__(self, other):
        other = _gaussian(other)
        return Gaussian(self.re + other.re, self.im + other.im)

    def __sub__(self, other):
        other = _gaussian(other)
        return Gaussian(self.re - other.re, self.im - other.im)

    def __mul__(self, other):
        other = _gaussian(other)
        return Gaussian(self.re * other.re - self.im * other.im, self.re * other.im + self.im * other.re)

    __radd__ = __add__
    __rmul__ = __mul__


def _gaussian(value):
    return value if isinstance(value, Gaussian) else Gaussian(value)


def encloses(box, truth):
    # through text: the two-integer constructor takes machine integers, and these do not fit
    return (box.real.contains(rational_mp(f"{truth.re.numerator}/{truth.re.denominator}"))
            and box.imag.contains(rational_mp(f"{truth.im.numerator}/{truth.im.denominator}")))


# boxes with dyadic bounds, 1/32 across: x near 5/4 + 3/8 i, y near -7/8 + 9/4 i
X_BOUNDS = (Fraction(79, 64), Fraction(81, 64), Fraction(23, 64), Fraction(25, 64))
Y_BOUNDS = (Fraction(-57, 64), Fraction(-55, 64), Fraction(143, 64), Fraction(145, 64))


def dyadic_box(bounds):
    re_lo, re_hi, im_lo, im_hi = (real_mp(str(float(b))) for b in bounds)     # dyadic: the decimal is exact
    return complex_iv_mp(real_iv_mp(re_lo, re_hi), real_iv_mp(im_lo, im_hi))


def points_across(bounds, steps=3):
    re_lo, re_hi, im_lo, im_hi = bounds
    for a, b in product(range(steps + 1), repeat=2):
        yield Gaussian(re_lo + (re_hi - re_lo) * Fraction(a, steps), im_lo + (im_hi - im_lo) * Fraction(b, steps))


def the_box():
    return np.array([dyadic_box(X_BOUNDS), dyadic_box(Y_BOUNDS)])


def polynomial_system():
    """f1 = x^2 y - 3 y + 7/5,  f2 = x y^3 + 2 x - 1/3."""
    x, y = Variable("x"), Variable("y")
    s = System()
    vg = VariableGroup()
    vg.append(x)
    vg.append(y)
    s.add_variable_group(vg)
    s.add_functions([x**2 * y - 3 * y + Rational('7/5'),
                     x * y**3 + 2 * x - Rational('1/3')])
    return s


def values(x, y):
    return [x * x * y - 3 * y + Fraction(7, 5),
            x * y * y * y + 2 * x - Fraction(1, 3)]


def jacobian(x, y):
    return [[2 * x * y, x * x - 3],
            [y * y * y + 2, 3 * x * y * y]]


def check_enclosure(F, J):
    assert F.dtype == np.dtype(complex_iv_mp) and F.shape == (2,)
    assert J.dtype == np.dtype(complex_iv_mp) and J.shape == (2, 2)
    assert interval.is_finite(F).all() and interval.is_finite(J).all()
    assert all(r < real_mp("2") for r in interval.rad(F))
    for x in points_across(X_BOUNDS):
        for y in points_across(Y_BOUNDS):
            f, df = values(x, y), jacobian(x, y)
            for i in range(2):
                assert encloses(F[i], f[i])
                for j in range(2):
                    assert encloses(J[i, j], df[i][j])


def test_values_and_jacobian_over_a_box_enclose_every_point_of_it():
    sys = polynomial_system()
    box = the_box()
    check_enclosure(sys.eval(box), sys.eval_jacobian(box))


def test_a_list_of_boxes_is_accepted():
    sys = polynomial_system()
    box = the_box()
    F = sys.eval([box[0], box[1]])
    assert all(a.identical(b) for a, b in zip(F, sys.eval(box)))


def test_a_list_mixing_a_box_and_a_point_evaluates_over_intervals():
    sys = polynomial_system()
    y_point = complex_mp("-0.875", "2.25")
    F = sys.eval([dyadic_box(X_BOUNDS), y_point])
    assert F.dtype == np.dtype(complex_iv_mp)
    y = Gaussian(Fraction(-7, 8), Fraction(9, 4))
    for x in points_across(X_BOUNDS):
        f = values(x, y)
        assert encloses(F[0], f[0]) and encloses(F[1], f[1])


def test_the_point_types_still_reach_their_own_overloads():
    sys = polynomial_system()
    as_double = sys.eval(np.array([1.25 + 0.375j, -0.875 + 2.25j]))
    assert as_double.dtype == np.dtype(complex)
    as_mp = sys.eval(np.array([complex_mp("1.25", "0.375"), complex_mp("-0.875", "2.25")]))
    assert as_mp.dtype == np.dtype(complex_mp)
    F = sys.eval(the_box())
    assert all(interval.contains(F, as_mp))
    assert sys.eval_jacobian(np.array([1.25 + 0.375j, -0.875 + 2.25j])).dtype == np.dtype(complex)


def test_a_box_that_is_a_point_gives_a_narrow_enclosure():
    sys = polynomial_system()
    point = np.array([complex_mp("1.25", "0.375"), complex_mp("-0.875", "2.25")])
    F = sys.eval(point.astype(complex_iv_mp))
    x, y = Gaussian(Fraction(5, 4), Fraction(3, 8)), Gaussian(Fraction(-7, 8), Fraction(9, 4))
    f = values(x, y)
    assert encloses(F[0], f[0]) and encloses(F[1], f[1])
    assert all(r < real_mp("1e-25") for r in interval.rad(F))


@pytest.mark.parametrize("precision", [30, 60, 120], indirect=True)
def test_evaluation_happens_at_the_precision_of_the_box(precision):
    sys = polynomial_system()
    point = np.array([complex_mp("1.25", "0.375"), complex_mp("-0.875", "2.25")])
    F = sys.eval(point.astype(complex_iv_mp))
    assert all(f.precision == precision for f in F)
    assert all(r < real_mp(f"1e-{precision - 5}") for r in interval.rad(F))


def test_a_randomized_system_evaluates_over_a_box():
    x, y = Variable("x"), Variable("y")
    over = System()
    vg = VariableGroup()
    vg.append(x)
    vg.append(y)
    over.add_variable_group(vg)
    over.add_functions([x**2 + y**2 - 6, 3 * x - 2 * y, 2 * x * y - 5])
    bertini.random.set_random_seed(41)
    squared = bertini.randomize(over)
    assert squared.num_functions() == 2

    box = the_box()
    G = squared.eval(box)
    DG = squared.eval_jacobian(box)
    assert G.dtype == np.dtype(complex_iv_mp) and DG.shape == (2, 2)
    assert interval.is_finite(G).all() and interval.is_finite(DG).all()

    # at a point strictly inside the box, to far more digits than the box works at
    bertini.default_precision(90)
    inside = np.array([complex_mp("1.25", "0.375"), complex_mp("-0.875", "2.25")])
    assert interval.contains(G, squared.eval(inside)).all()
    assert interval.contains(DG, squared.eval_jacobian(inside)).all()


def test_a_patched_system_encloses():
    sys = polynomial_system()
    sys.homogenize()
    sys.auto_patch()
    n = sys.num_variables()
    assert sys.num_functions() == n == 3
    box = interval.box(np.array([complex_mp("1.25", "0.375")] * n), "1e-3")
    F = sys.eval(box)
    DF = sys.eval_jacobian(box)
    assert F.dtype == np.dtype(complex_iv_mp) and F.shape == (3,) and DF.shape == (3, 3)
    assert interval.is_finite(F).all() and interval.is_finite(DF).all()

    # at points strictly inside the box, to far more digits than the box works at
    bertini.default_precision(90)
    for inside in (np.array([complex_mp("1.25", "0.375")] * n),
                   np.array([complex_mp("1.2505", "0.3745"), complex_mp("1.2495", "0.3755"), complex_mp("1.2509", "0.3759")])):
        assert interval.contains(F, sys.eval(inside)).all()
        at_point = sys.eval_jacobian(inside)
        assert interval.contains(DF[:n - 1], at_point[:n - 1]).all()
        # The patch's row of the Jacobian is its coefficients exactly as stored, each a single
        # point; the 90-digit evaluation holds them rounded to 90 digits.
        for exact, rounded in zip(DF[n - 1], at_point[n - 1]):
            assert exact.is_exact()
            assert abs(interval.mid(exact) - rounded) < real_mp("1e-80")
    bertini.default_precision(30)


def test_a_quotient_by_a_box_containing_zero_comes_back_not_finite():
    x = Variable("x")
    s = System()
    vg = VariableGroup()
    vg.append(x)
    s.add_variable_group(vg)
    s.add_functions([3 / x])
    around_zero = interval.box([complex_mp("0.0625", "-0.125")], "0.5")
    assert not interval.is_finite(s.eval(around_zero)).any()
