# This file is part of Bertini 2.
#
# python/test/interval/certify_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/interval/certify_test.py is distributed in the hope that it will be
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

"""``bertini.certify``, ``certify_same_root`` and ``distinct_certified_roots`` (bertiniteam/b2#412).

``certify`` refines a point, chooses a box and applies the Krawczyk test, raising the precision
when it has to.  The test's own theorem is covered in C++ and in interval_krawczyk_test.py; here
the questions are whether the box it chooses certifies what should certify, whether it ever
claims what is false, and what a caller gets back.
"""

import numpy as np
import pytest

import bertini
from bertini import System, VariableGroup, complex_mp, real_mp, rational_mp
from bertini import Certificate, SameRootCertificate, certify, certify_same_root, distinct_certified_roots
from bertini.symbolics import Rational, Variable
from bertini.interval import KrawczykVerdict, complex_iv_mp
from bertini import interval


def system_in(names, make_functions):
    variables = [Variable(name) for name in names]
    s = System()
    s.add_variable_group(VariableGroup(variables))
    s.add_functions(make_functions(*variables))
    return s


def square_minus_three():
    return system_in('x', lambda x: [x**2 - 3])


def circle_and_hyperbola():
    """Roots (1,2), (2,1), (-1,-2), (-2,-1), all regular and real."""
    return system_in('xy', lambda x, y: [x**2 + y**2 - 5, x * y - 2])


def holds(z, re, im=0):
    return bool(z.real.contains(re) and z.imag.contains(im))


def enclosed(function, integer):
    """function(integer) enclosed to 200 digits, as a real interval: what an interval holds if it holds this."""
    argument = interval.real_iv_mp(integer)
    argument.precision = 200
    return function(argument)


def exp_minus_three():
    """A system the double intervals cannot evaluate, so certify works in multiple precision: root log(3)."""
    return system_in('x', lambda x: [bertini.symbolics.exp(x) - 3])


def holds_log_three(z):
    """Whether a complex interval certainly holds log(3)."""
    return bool(z.real.contains(enclosed(interval.log, 3)) and z.imag.contains(0))


def holds_sqrt_three(z, sign=1):
    """Whether a complex interval certainly holds sign * sqrt(3)."""
    root = enclosed(interval.sqrt, 3)
    return bool(z.real.contains(root if sign > 0 else -root) and z.imag.contains(0))


# ---- one point ----

def test_a_rough_float_is_enough_to_certify_a_root():
    certificate = certify(square_minus_three(), [1.7])
    assert isinstance(certificate, Certificate)
    assert certificate.is_certified is True
    assert certificate.verdict == KrawczykVerdict.UniqueRoot
    assert holds_sqrt_three(certificate.box[0])
    assert holds_sqrt_three(certificate.enclosure[0])
    assert interval.contains(certificate.box, certificate.enclosure).all()


def test_what_a_certificate_carries():
    certificate = certify(square_minus_three(), [1.7])
    assert isinstance(certificate.is_certified, bool)
    assert isinstance(certificate.is_certified_real, bool) and isinstance(certificate.is_certified_not_real, bool)
    assert certificate.box.dtype == np.dtype(complex_iv_mp) and certificate.box.shape == (1,)
    assert certificate.enclosure.dtype == np.dtype(complex_iv_mp) and certificate.enclosure.shape == (1,)
    assert certificate.point.dtype == np.dtype(complex_mp) and certificate.point.shape == (1,)
    assert certificate.precision == 16                                  # reached in double precision
    assert certificate.contraction_bound < 1
    assert interval.contains(certificate.box, certificate.point).all()
    assert repr(certificate) == "Certificate(is_certified=True, is_certified_real=True, is_certified_not_real=False, precision=16)"


def test_the_enclosure_pins_the_root_far_more_tightly_than_the_point_was_given():
    certificate = certify(square_minus_three(), [1.7])
    assert certificate.enclosure[0].real.rad < real_mp("1e-13")
    certificate = certify(exp_minus_three(), [1.1])
    digits = bertini.default_precision()
    assert certificate.enclosure[0].real.rad < real_mp("1e-%d" % (digits - 6))


# ---- double precision first ----

def test_a_root_of_a_polynomial_system_is_certified_in_double():
    certificate = certify(circle_and_hyperbola(), [2.01, 0.99])
    assert certificate.is_certified and certificate.precision == 16
    assert holds(certificate.enclosure[0], 2) and holds(certificate.enclosure[1], 1)
    assert certificate.is_certified_real and not certificate.is_certified_not_real
    # the certificate is the same object as one from multiple precision: boxes of complex_iv_mp
    assert certificate.box.dtype == np.dtype(complex_iv_mp) and certificate.enclosure.dtype == np.dtype(complex_iv_mp)
    assert interval.contains(certificate.box, certificate.enclosure).all()


def test_a_root_off_the_real_axis_is_certified_not_real_in_double():
    certificate = certify(system_in('x', lambda x: [x**2 + 1]), [0.01 + 1.02j])
    assert certificate.is_certified and certificate.precision == 16
    assert certificate.is_certified_not_real and not certificate.is_certified_real
    assert holds(certificate.enclosure[0], 0, 1)


def test_rational_systems_and_integer_powers_are_certified_in_double():
    # x = 2 y^2 from the second; then 56 y^6 + y - 3 = 0, which has a root near y = 0.592
    s = system_in('xy', lambda x, y: [x**3 / (y - 3) + Rational('1/7'), x * y**(-2) - 2])
    certificate = certify(s, [0.70, 0.59])
    assert certificate.is_certified and certificate.precision == 16
    assert certificate.is_certified_real


def test_what_double_cannot_do_is_done_in_multiple_precision():
    # a function the double intervals lack
    certificate = certify(exp_minus_three(), [1.1])
    assert certificate.is_certified and certificate.precision == bertini.default_precision()
    assert holds_log_three(certificate.enclosure[0])
    # roots closer together than a double resolves
    s = system_in('x', lambda x: [x**2 - 2 * x + 1 - Rational('1/1000000000000000000000000000000')])
    assert certify(s, [1 + 1.1e-15]).precision > 16
    # a coordinate no double holds: the root 10^-400 underflows to zero in double
    tiny = system_in('x', lambda x: [x * Rational('1' + '0' * 400) - 1])
    certificate = certify(tiny, [complex_mp("1e-400", "0")])
    assert certificate.is_certified and certificate.precision >= bertini.default_precision()
    assert certificate.enclosure[0].real.contains(rational_mp('1/1' + '0' * 400))


def test_a_root_beyond_the_range_of_a_double_is_certified():
    # 10^400 overflows a double: the box around it is sized by measuring it in multiple precision
    huge = system_in('x', lambda x: [x - Rational('1' + '0' * 400)])
    certificate = certify(huge, [complex_mp("1e400", "0")])
    assert certificate.is_certified and certificate.precision >= bertini.default_precision()
    assert certificate.enclosure[0].real.contains(rational_mp('1' + '0' * 400))


def test_a_root_beyond_the_range_of_a_double_is_certified_off_the_real_line_too():
    huge = system_in('x', lambda x: [x - Rational('3' + '0' * 400) - bertini.I * Rational('4' + '0' * 400)])
    certificate = certify(huge, [complex_mp("3e400", "4e400")])
    assert certificate.is_certified and certificate.is_certified_not_real
    assert certificate.enclosure[0].real.contains(rational_mp('3' + '0' * 400))
    assert certificate.enclosure[0].imag.contains(rational_mp('4' + '0' * 400))


def test_a_large_root_a_double_holds_is_certified_in_double():
    # Newton's step is relative to the size of the point; the box is scaled back to the point's size
    large = system_in('x', lambda x: [x - Rational('1' + '0' * 300)])
    certificate = certify(large, [1e300])
    assert certificate.is_certified and certificate.precision == bertini.DOUBLE_PRECISION_DIGITS
    assert certificate.enclosure[0].real.contains(rational_mp('1' + '0' * 300))


@pytest.mark.parametrize("size_exponent", [-400, -20, 0, 20, 300, 400, 5000])
def test_the_box_around_a_point_is_sized_relative_to_the_point(size_exponent):
    from bertini._certify import _box_radius_exponent
    point = [complex_mp("1e%d" % size_exponent, "0")]
    exponent = _box_radius_exponent(point, 1e-25, 30)
    # the same rule as for a point of size 1, moved by the size of the point when it is larger
    assert exponent == _box_radius_exponent([complex_mp("1", "0")], 1e-25, 30) + max(0, size_exponent)


def test_the_box_around_a_point_ignores_a_coordinate_that_is_not_finite():
    from bertini._certify import _box_radius_exponent
    nan = complex_mp("nan", "0")
    assert _box_radius_exponent([nan, complex_mp("1e50", "0")], 1e-25, 30) == _box_radius_exponent([complex_mp("1e50", "0")], 1e-25, 30)
    assert _box_radius_exponent([complex_mp("0", "0")], 1e-25, 30) == _box_radius_exponent([complex_mp("1", "0")], 1e-25, 30)


def test_a_certificate_in_double_and_one_in_multiple_precision_compare():
    in_double = certify(square_minus_three(), [1.7])
    # the same roots, through a factor the double intervals cannot evaluate
    in_mp = certify(system_in('x', lambda x: [(x**2 - 3) * bertini.symbolics.exp(x)]), [1.7])
    assert in_double.precision == 16 and in_mp.precision > 16
    assert holds_sqrt_three(in_double.enclosure[0]) and holds_sqrt_three(in_mp.enclosure[0])
    assert interval.overlaps(in_double.enclosure, in_mp.enclosure).all()


def test_certifying_in_double_leaves_the_default_precision_alone():
    before = bertini.default_precision()
    certify(circle_and_hyperbola(), [2.01, 0.99])
    assert bertini.default_precision() == before
    assert complex_mp("1.5", "0").precision == before


@pytest.mark.parametrize("start", [
    [1.7], (1.7,), np.array([1.7]), [complex_mp("1.7", "0")], [real_mp("1.7")], [1.7 + 0.01j],
    np.array([complex_mp("1.7", "0.01")]), [2], [np.float32(1.75)],
], ids=["list", "tuple", "float array", "complex_mp", "real_mp", "complex", "complex_mp array", "int", "numpy float"])
def test_a_point_in_every_shape_a_caller_writes(start):
    certificate = certify(square_minus_three(), start)
    assert certificate.is_certified and certificate.is_certified_real
    assert holds_sqrt_three(certificate.enclosure[0])


def test_the_method_on_the_system_is_the_function():
    s = square_minus_three()
    from_method = s.certify([1.7])
    from_function = certify(s, [1.7])
    assert from_method.is_certified and from_function.is_certified
    assert from_method.box[0].identical(from_function.box[0])
    assert from_method.enclosure[0].identical(from_function.enclosure[0])
    assert s.certify([1.7], max_precision=200).is_certified


def test_both_roots_and_they_are_proved_distinct():
    s = square_minus_three()
    plus, minus = certify(s, [1.7]), certify(s, [-1.7])
    assert plus.is_certified and minus.is_certified
    assert holds_sqrt_three(minus.enclosure[0], sign=-1)
    assert plus.is_certified_distinct_from(minus) and minus.is_certified_distinct_from(plus)
    assert not plus.is_certified_same_root_as(minus)


def test_a_poor_start_certifies_the_root_newton_reaches():
    certificate = certify(square_minus_three(), [40.0])
    assert certificate.is_certified
    assert holds_sqrt_three(certificate.enclosure[0])
    assert abs(complex(certificate.point[0]) - 3 ** 0.5) < 1e-12        # the point reported is the refined one


def test_two_variables():
    s = circle_and_hyperbola()
    certificate = certify(s, [1.03, 1.96])
    assert certificate.is_certified and certificate.is_certified_real
    assert holds(certificate.enclosure[0], 1) and holds(certificate.enclosure[1], 2)


def test_a_system_with_complex_coefficients():
    # (x - (1 + 2i)) (x - (3 - i))
    s = system_in('x', lambda x: [x**2 - complex_mp("4", "1") * x + complex_mp("5", "5")])
    certificate_a, certificate_b = certify(s, [1.1 + 1.9j]), certify(s, [2.9 - 1.1j])
    assert certificate_a.is_certified and certificate_b.is_certified
    assert holds(certificate_a.enclosure[0], 1, 2) and holds(certificate_b.enclosure[0], 3, -1)
    assert certificate_a.is_certified_not_real and certificate_b.is_certified_not_real
    assert certificate_a.is_certified_distinct_from(certificate_b)


def test_a_transcendental_system():
    s = system_in('x', lambda x: [bertini.symbolics.exp(x) - 2])
    certificate = certify(s, [0.7])
    assert certificate.is_certified and certificate.is_certified_real
    assert certificate.enclosure[0].real.contains(enclosed(interval.log, 2))


# ---- real, and not real ----

def test_the_roots_of_x_squared_plus_one_are_proved_not_real():
    s = system_in('x', lambda x: [x**2 + 1])
    up, down = certify(s, [0.1 + 0.9j]), certify(s, [-0.1 - 1.1j])
    for certificate, sign in ((up, 1), (down, -1)):
        assert certificate.is_certified
        assert certificate.is_certified_not_real is True and certificate.is_certified_real is False
        assert holds(certificate.enclosure[0], 0, sign)


def test_a_real_root_is_certified_real_from_a_start_off_the_real_axis():
    certificate = certify(square_minus_three(), [1.7 + 0.2j])
    assert certificate.is_certified
    assert certificate.is_certified_real is True and certificate.is_certified_not_real is False


def test_a_root_a_hair_off_the_real_axis_is_certified_not_real():
    # (x - (2 + 1e-12 i)) (x - (2 - 1e-12 i)) = x^2 - 4x + 4 + 1e-24: two roots 2e-12 apart, neither real
    s = system_in('x', lambda x: [x**2 - 4 * x + 4 + Rational('1/1000000000000000000000000')])
    certificate = certify(s, [2 + 1.2e-12j])
    assert certificate.is_certified
    assert certificate.is_certified_not_real and not certificate.is_certified_real
    other = certify(s, [2 - 0.9e-12j])
    assert other.is_certified and other.is_certified_not_real
    assert certificate.is_certified_distinct_from(other)


def test_real_and_not_real_are_never_both_claimed_and_neither_without_a_certificate():
    not_certified = certify(system_in('x', lambda x: [x**2]), [1e-3])
    assert not not_certified.is_certified
    assert not_certified.is_certified_real is False and not_certified.is_certified_not_real is False
    for start in ([1.7], [-1.7 + 0.3j], [40.0]):
        certificate = certify(square_minus_three(), start)
        assert not (certificate.is_certified_real and certificate.is_certified_not_real)


def test_a_real_root_of_a_system_that_is_not_real_is_not_claimed_real():
    # (x - 2)(x - i) has the real root 2, and the proof of realness here needs a real system:
    # nothing false is claimed, the realness is just not proved
    s = system_in('x', lambda x: [x**2 - complex_mp("2", "1") * x + complex_mp("0", "2")])
    certificate = certify(s, [2.01])
    assert certificate.is_certified
    assert holds(certificate.enclosure[0], 2)
    assert certificate.is_certified_not_real is False
    assert certificate.is_certified_real is False


# ---- what is not certified ----

def test_a_double_root_is_never_certified():
    for start in ([1e-3], [1e-9 + 1e-9j], [0.3]):
        certificate = certify(system_in('x', lambda x: [x**2]), start)
        assert certificate.is_certified is False
        assert certificate.verdict != KrawczykVerdict.UniqueRoot
        assert certificate.precision == 4 * bertini.default_precision()      # it tried, up to the limit


def test_a_point_that_leads_to_no_root_is_not_certified():
    # exp(x) has no root; Newton runs off to the left
    certificate = certify(system_in('x', lambda x: [bertini.symbolics.exp(x)]), [1.0])
    assert certificate.is_certified is False


def test_an_ill_conditioned_root_makes_it_raise_the_precision():
    # roots 1 +- 1e-15; at the default precision the rounding swamps any box that separates them
    s = system_in('x', lambda x: [x**2 - 2 * x + 1 - Rational('1/1000000000000000000000000000000')])
    before = bertini.default_precision()
    upper, lower = certify(s, [1 + 1.1e-15]), certify(s, [1 - 0.9e-15])
    assert upper.is_certified and lower.is_certified
    assert upper.precision > before
    assert upper.is_certified_distinct_from(lower)
    assert upper.is_certified_real and lower.is_certified_real
    assert bertini.default_precision() == before


def test_max_precision_limits_the_attempts():
    s = system_in('x', lambda x: [x**2 - 2 * x + 1 - Rational('1/1000000000000000000000000000000')])
    before = bertini.default_precision()
    held_back = certify(s, [1 + 1.1e-15], max_precision=before)
    assert held_back.is_certified is False
    assert held_back.precision == before
    assert certify(s, [1 + 1.1e-15], max_precision=8 * before).is_certified
    with pytest.raises(ValueError, match="below the precision the point already has"):
        certify(s, [1 + 1.1e-15], max_precision=before - 5)


@pytest.mark.parametrize("precision", [30, 50, 80], indirect=True)
def test_in_multiple_precision_it_works_at_the_precision_in_force(precision):
    certificate = certify(exp_minus_three(), [1.1])
    assert certificate.is_certified and certificate.precision == precision
    assert certificate.enclosure[0].real.rad < real_mp("1e-%d" % (precision - 6))
    assert bertini.default_precision() == precision


def test_in_multiple_precision_a_point_given_at_a_higher_precision_is_certified_at_that_precision():
    start = interval.mid(interval.at_precision(interval.box([complex_mp("1.1", "0")], "0"), 70))
    assert start[0].precision >= 70
    certificate = certify(exp_minus_three(), start)
    assert certificate.is_certified and certificate.precision >= 70
    assert certificate.enclosure[0].real.rad < real_mp("1e-60")


def test_a_point_given_at_a_higher_precision_is_still_certified_in_double_when_double_decides():
    start = interval.mid(interval.at_precision(interval.box([complex_mp("1.7", "0")], "0"), 70))
    certificate = certify(square_minus_three(), start)
    assert certificate.is_certified and certificate.precision == 16
    assert holds_sqrt_three(certificate.enclosure[0])


# ---- initial_precision: where to start ----

@pytest.mark.parametrize("digits", [17, 30, 70])
def test_initial_precision_above_a_doubles_skips_double_and_starts_there(digits):
    certificate = certify(square_minus_three(), [1.7], initial_precision=digits)
    assert certificate.is_certified and certificate.precision == digits
    assert certificate.enclosure[0].real.rad < real_mp("1e-%d" % (digits - 6))
    assert holds_sqrt_three(certificate.enclosure[0])


@pytest.mark.parametrize("digits", [1, 8, 16])
def test_initial_precision_of_a_double_or_less_starts_in_double(digits):
    certificate = certify(square_minus_three(), [1.7], initial_precision=digits)
    assert certificate.is_certified and certificate.precision == 16


# ---- DOUBLE_PRECISION_DIGITS: the precision of a double, a constant ----

def test_the_precision_of_a_double_is_a_constant_of_sixteen_digits():
    assert bertini.DOUBLE_PRECISION_DIGITS == 16
    assert type(bertini.DOUBLE_PRECISION_DIGITS) is int
    assert not callable(bertini.DOUBLE_PRECISION_DIGITS)
    assert bertini.multiprec.DOUBLE_PRECISION_DIGITS == bertini.DOUBLE_PRECISION_DIGITS
    assert "DOUBLE_PRECISION_DIGITS" in bertini.__all__


def test_reading_the_precision_of_a_double_switches_nothing():
    before = bertini.default_precision()
    _ = bertini.DOUBLE_PRECISION_DIGITS
    assert bertini.default_precision() == before


def test_a_certificate_reached_in_double_reports_the_precision_of_a_double():
    assert certify(square_minus_three(), [1.7]).precision == bertini.DOUBLE_PRECISION_DIGITS


def test_initial_precision_of_exactly_a_doubles_starts_in_double_and_one_more_does_not():
    at = certify(square_minus_three(), [1.7], initial_precision=bertini.DOUBLE_PRECISION_DIGITS)
    above = certify(square_minus_three(), [1.7], initial_precision=bertini.DOUBLE_PRECISION_DIGITS + 1)
    assert at.is_certified and at.precision == bertini.DOUBLE_PRECISION_DIGITS
    assert above.is_certified and above.precision == bertini.DOUBLE_PRECISION_DIGITS + 1


def test_initial_precision_is_followed_whatever_the_precision_of_the_point():
    start = interval.mid(interval.at_precision(interval.box([complex_mp("1.7", "0")], "0"), 70))
    certificate = certify(square_minus_three(), start, initial_precision=30)
    assert certificate.is_certified and certificate.precision == 30
    certificate = certify(square_minus_three(), start, initial_precision=70)
    assert certificate.is_certified and certificate.precision == 70
    assert certificate.enclosure[0].real.rad < real_mp("1e-60")


def test_from_initial_precision_the_precision_is_doubled_as_needed():
    # roots 1 +- 1e-15 need more than 20 digits
    s = system_in('x', lambda x: [x**2 - 2 * x + 1 - Rational('1/1000000000000000000000000000000')])
    certificate = certify(s, [1 + 1.1e-15], initial_precision=20)
    assert certificate.is_certified and certificate.precision > 20
    assert certificate.precision % 20 == 0


def test_initial_precision_and_max_precision_are_checked():
    s = square_minus_three()
    with pytest.raises(ValueError, match="below initial_precision"):
        certify(s, [1.7], initial_precision=50, max_precision=40)
    assert certify(s, [1.7], initial_precision=50, max_precision=50).precision == 50
    with pytest.raises(ValueError, match="at least 1"):
        certify(s, [1.7], initial_precision=0)
    with pytest.raises(ValueError, match="at least 1"):
        certify(s, [1.7], max_precision=-3)
    for not_digits in ["30", 30.0, True, None.__class__]:
        with pytest.raises(TypeError, match="number of digits"):
            certify(s, [1.7], initial_precision=not_digits)
    assert certify(s, [1.7], initial_precision=np.int64(25)).precision == 25


def test_initial_precision_reaches_certify_same_root_and_the_method_on_the_system():
    s = circle_and_hyperbola()
    result = certify_same_root(s, [2.01, 0.99], [1.99, 1.01], initial_precision=40)
    assert result.is_certified_same
    assert result.certificate_a.precision == 40 and result.certificate_b.precision == 40
    assert s.certify([2.01, 0.99], initial_precision=40).precision == 40
    assert [c.precision for c in certify(s, [[2.01, 0.99], [1.01, 2.0]], initial_precision=33)] == [33, 33]


def test_the_default_precision_is_as_it_was_after_a_refusal():
    before = bertini.default_precision()
    tall = system_in('x', lambda x: [x**2 - 3, x**3 - 3 * x])
    with pytest.raises(RuntimeError):
        certify(tall, [1.7])
    assert bertini.default_precision() == before
    assert complex_mp("1.5", "0").precision == before


# ---- several points ----

def test_a_list_of_points_gives_a_list_of_certificates_in_order():
    s = circle_and_hyperbola()
    starts = [[1.01, 2.0], [2.0, 1.02], [-1.0, -2.01], [-2.1, -1.0]]
    certificates = certify(s, starts)
    assert isinstance(certificates, list) and len(certificates) == 4
    roots = [(1, 2), (2, 1), (-1, -2), (-2, -1)]
    for certificate, root in zip(certificates, roots):
        assert certificate.is_certified and certificate.is_certified_real
        assert holds(certificate.enclosure[0], root[0]) and holds(certificate.enclosure[1], root[1])
    as_array = certify(s, np.array(starts))
    assert [c.is_certified for c in as_array] == [True] * 4
    assert s.certify(starts)[2].is_certified


def test_every_solution_of_a_solve_certifies_and_the_count_is_proved():
    s = circle_and_hyperbola()
    bertini.random.set_random_seed(1)
    solver = bertini.ZeroDimSolver(s)
    result = solver.solve()
    certificates = certify(s, result.paths.endpoints)
    assert len(certificates) == 4
    assert all(c.is_certified and c.is_certified_real for c in certificates)
    assert len(distinct_certified_roots(certificates)) == 4      # with Bezout's bound of 4: exactly four roots


def test_distinct_certified_roots_counts_each_root_once():
    s = circle_and_hyperbola()
    certificates = certify(s, [[1.01, 2.0], [2.0, 1.02], [0.99, 2.01], [-1.0, -2.0], [-2.1, -1.0], [1.0, 2.0]])
    assert all(c.is_certified for c in certificates)
    distinct = distinct_certified_roots(certificates)
    assert len(distinct) == 4
    assert distinct[0] is certificates[0]                         # the first of each root is the one kept
    for a in range(4):
        for b in range(a + 1, 4):
            assert distinct[a].is_certified_distinct_from(distinct[b])


def test_distinct_certified_roots_leaves_out_what_is_not_certified():
    s = system_in('x', lambda x: [x**2 * (x - 3)])                # a double root at 0, a simple one at 3
    certificates = certify(s, [[1e-3], [3.1], [2.9]])
    assert [c.is_certified for c in certificates] == [False, True, True]
    distinct = distinct_certified_roots(certificates)
    assert len(distinct) == 1
    assert distinct[0] is certificates[1]             # the certified one, not the one that came first
    assert distinct_certified_roots([]) == []


# ---- the same root, or not ----

def test_two_points_that_lead_to_one_root_are_proved_the_same():
    result = certify_same_root(square_minus_three(), [1.7320508], [1.73205081])
    assert isinstance(result, SameRootCertificate)
    assert (result.is_certified_same, result.is_certified_distinct, result.is_undecided) == (True, False, False)
    assert result.certificate_a.is_certified_same_root_as(result.certificate_b) and result.certificate_b.is_certified_same_root_as(result.certificate_a)
    assert repr(result) == "SameRootCertificate(is_certified_same=True, is_certified_distinct=False, is_undecided=False)"


def test_two_points_that_lead_to_two_roots_are_proved_distinct():
    result = certify_same_root(square_minus_three(), [1.7320508], [-1.7320508])
    assert (result.is_certified_same, result.is_certified_distinct, result.is_undecided) == (False, True, False)


def test_two_points_closer_than_any_tolerance_would_separate_are_still_told_apart():
    # the roots 1 +- 1e-15: 2e-15 apart
    s = system_in('x', lambda x: [x**2 - 2 * x + 1 - Rational('1/1000000000000000000000000000000')])
    apart = certify_same_root(s, [1 + 1.1e-15], [1 - 0.9e-15])
    assert apart.is_certified_distinct and not apart.is_certified_same
    together = certify_same_root(s, [1 + 1.1e-15], [1 + 0.9e-15])
    assert together.is_certified_same and not together.is_certified_distinct


def test_points_far_apart_that_lead_to_the_same_root_are_the_same():
    result = certify_same_root(square_minus_three(), [1.2], [9.0])
    assert result.is_certified_same


def test_nothing_is_decided_about_a_point_that_does_not_certify():
    s = system_in('x', lambda x: [x**2 * (x - 3)])
    result = certify_same_root(s, [1e-3], [3.1])
    assert (result.is_certified_same, result.is_certified_distinct, result.is_undecided) == (False, False, True)
    assert not result.certificate_a.is_certified and result.certificate_b.is_certified


def uncertified_copy(certificate):
    """The same boxes with the proof taken away: what a failed attempt on them would have returned."""
    return Certificate(False, False, False, certificate.box, certificate.enclosure, certificate.point,
                       certificate.precision, KrawczykVerdict.Undecided, certificate.contraction_bound)


def test_a_certificate_that_is_not_certified_proves_nothing_about_sameness():
    s = square_minus_three()
    plus, minus = certify(s, [1.7]), certify(s, [-1.7])
    unproved = uncertified_copy(plus)
    # the boxes are those of the same root, and of a different root: without a proof, neither counts
    assert not unproved.is_certified_same_root_as(plus) and not plus.is_certified_same_root_as(unproved)
    assert not unproved.is_certified_distinct_from(minus) and not minus.is_certified_distinct_from(unproved)
    assert not unproved.is_certified_same_root_as(unproved)
    assert distinct_certified_roots([unproved, minus]) == [minus]
    assert distinct_certified_roots([unproved, uncertified_copy(minus)]) == []


def test_the_size_of_the_box_follows_the_last_newton_step():
    # the rule, at 40 digits for a point no larger than one: the step times 10^(40/4), not past its
    # square root, and never below the roundoff times 10^(40/4)
    from bertini._certify import _box_radius_exponent
    unit = [complex_mp("0.75", "0")]
    assert _box_radius_exponent(unit, 1e-33, 40) == -23          # the step, enlarged by ten digits
    assert _box_radius_exponent(unit, 1e-12, 40) == -6           # held at the square root of the step
    assert _box_radius_exponent(unit, 1e-2, 40) == -1
    assert _box_radius_exponent(unit, 0.0, 40) == -30            # no step at all: the roundoff, enlarged
    assert _box_radius_exponent(unit, 1e-60, 40) == -30          # a step below the roundoff: the same
    assert _box_radius_exponent(unit, float("nan"), 40) == -30
    assert _box_radius_exponent(unit, float("inf"), 40) == -30
    assert _box_radius_exponent([complex_mp("1.25e6", "0")], 0.0, 40) == -23      # roundoff at the size of the point
    assert _box_radius_exponent([complex_mp("1.25e-6", "0")], 0.0, 40) == -30     # and never below that of one


def test_exactly_one_of_same_distinct_undecided():
    s = circle_and_hyperbola()
    starts = [[1.01, 2.0], [2.0, 1.02], [0.99, 2.01], [-1.0, -2.0]]
    for a in starts:
        for b in starts:
            result = certify_same_root(s, a, b)
            assert [result.is_certified_same, result.is_certified_distinct, result.is_undecided].count(True) == 1
    assert certify_same_root(s, starts[0], starts[2]).is_certified_same
    assert certify_same_root(s, starts[0], starts[1]).is_certified_distinct


def test_certificates_at_different_precisions_compare():
    s = exp_minus_three()
    low = certify(s, [1.1])
    high = certify(s, interval.mid(interval.at_precision(interval.box([complex_mp("1.1", "0")], "0"), 70)))
    assert high.precision > low.precision
    assert low.is_certified_same_root_as(high) and high.is_certified_same_root_as(low)
    assert not low.is_certified_distinct_from(high)


# ---- refusals ----

def test_a_system_the_test_does_not_apply_to_is_refused_in_the_tests_words():
    with pytest.raises(RuntimeError, match="requires a SQUARE system"):
        certify(system_in('x', lambda x: [x**2 - 3, x**3 - 3 * x]), [1.7])
    x, t = Variable('x'), Variable('t')
    homotopy = System()
    homotopy.add_variable_group(VariableGroup([x]))
    homotopy.add_path_variable(t)
    homotopy.add_function(x**2 - 3 * t)
    with pytest.raises(RuntimeError, match="path variable"):
        certify(homotopy, [1.7])


# ---- functions with branch cuts, and patched systems ----

def test_a_root_of_a_system_with_a_logarithm_certifies():
    certificate = certify(system_in('x', lambda x: [bertini.symbolics.log(x) - 1]), [2.7])
    assert certificate.is_certified and not certificate.is_undecided_due_to_branch_cut
    assert certificate.is_certified_real
    e = real_mp("2.71828182845904523536028747135266249775724709369995")
    assert certificate.enclosure[0].real.lower <= e <= certificate.enclosure[0].real.upper


def test_a_root_on_a_branch_cut_is_not_certified_and_the_certificate_says_why():
    # (x + 1) sqrt(x) has a regular root at -1, where sqrt(x) = i: on the cut of the square root
    on_the_cut = system_in('x', lambda x: [(x + 1) * bertini.symbolics.sqrt(x)])
    certificate = certify(on_the_cut, [-1.0001 + 0.0001j])
    assert not certificate.is_certified
    assert certificate.is_undecided_due_to_branch_cut
    assert not certificate.is_certified_real and not certificate.is_certified_not_real
    # the same function's value at a root off the cut: (x - 1) sqrt(x) at 1
    off_the_cut = system_in('x', lambda x: [(x - 1) * bertini.symbolics.sqrt(x)])
    certificate = certify(off_the_cut, [1.0001 + 0.0001j])
    assert certificate.is_certified and not certificate.is_undecided_due_to_branch_cut


def test_a_certificate_of_a_polynomial_root_is_never_undecided_due_to_a_branch_cut():
    assert certify(square_minus_three(), [1.7]).is_undecided_due_to_branch_cut is False


def test_a_homogenized_and_patched_system_certifies_in_its_homogeneous_coordinates():
    patched = square_minus_three()
    patched.homogenize()
    patched.auto_patch()
    certificate = certify(patched, [complex(0.6, 0.1), complex(0.9, -0.2)])
    assert certificate.is_certified
    a, b = certificate.enclosure
    zero = a * a - 3 * b * b if (a * a - 3 * b * b).real.contains(0) else b * b - 3 * a * a
    assert zero.real.contains(0) and zero.imag.contains(0)      # x^2 = 3 h^2, whichever coordinate is h


def test_a_point_with_the_wrong_number_of_coordinates_is_refused():
    with pytest.raises(RuntimeError, match="coordinates"):
        certify(circle_and_hyperbola(), [1.0])
    with pytest.raises(RuntimeError, match="coordinates"):
        certify(square_minus_three(), [1.0, 2.0])


@pytest.mark.parametrize("not_a_system", ["x^2 - 3", None, [1.7]], ids=["str", "None", "the point"])
def test_the_system_comes_first(not_a_system):
    with pytest.raises(TypeError, match="certify takes a bertini.System first and the point second"):
        certify(not_a_system, square_minus_three())


def test_an_entry_that_is_not_a_number_is_refused():
    with pytest.raises(TypeError, match="the point holds"):
        certify(square_minus_three(), ["1.7"])
    with pytest.raises(TypeError, match="not a bool"):
        certify(square_minus_three(), [True])
    with pytest.raises(TypeError, match="the point holds"):
        certify(square_minus_three(), [rational_mp("7/4")])


def test_comparing_a_certificate_with_a_point_says_what_to_call_instead():
    certificate = certify(square_minus_three(), [1.7])
    for not_a_certificate in ([1.7], np.array([1.7]), 1.7, None, certificate.box):
        with pytest.raises(TypeError, match="compares two certificates.*use bertini.certify_same_root"):
            certificate.is_certified_same_root_as(not_a_certificate)
        with pytest.raises(TypeError, match="compares two certificates.*use bertini.certify_same_root"):
            certificate.is_certified_distinct_from(not_a_certificate)


def test_certify_same_root_names_its_points_and_its_certificates():
    s = square_minus_three()
    result = certify_same_root(s, point_a=[1.7320508], point_b=[-1.7320508])
    assert result.is_certified_distinct
    assert holds_sqrt_three(result.certificate_a.enclosure[0])
    assert holds_sqrt_three(result.certificate_b.enclosure[0], sign=-1)
    assert not hasattr(result, "first") and not hasattr(result, "second")


def test_certify_same_root_takes_two_single_points():
    s = circle_and_hyperbola()
    with pytest.raises(TypeError, match="compares two points"):
        certify_same_root(s, [[1.0, 2.0], [2.0, 1.0]], [1.0, 2.0])


# ---- a singular point, through its deflated system ----

def test_a_singular_point_certifies_on_its_deflated_system():
    def functions(x, y, z):
        f, fx, fy, fz = x**2 + y**2 - z**2, 2 * x, 2 * y, -2 * z
        return [1 * f + 2 * fx + 3 * fy + 5 * fz,
                7 * f + 11 * fx + 13 * fy + 17 * fz,
                19 * f + 23 * fx + 29 * fy + 31 * fz]
    certificate = certify(system_in('xyz', functions), [1e-3, -2e-3, 5e-4])
    assert certificate.is_certified and certificate.is_certified_real
    assert all(holds(z, 0) for z in certificate.enclosure)
