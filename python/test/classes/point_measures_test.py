# This file is part of Bertini 2.
#
# python/test/classes/point_measures_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/point_measures_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/classes/point_measures_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""norm_inf, relative_distance and is_distinct_up_to: points compared as the solve compares them (#670)."""

import timeit

import numpy as np
import pytest

import bertini
from bertini.multiprec import complex_mp, real_mp


def _mp_point(values):
    return np.array([complex_mp(str(v.real), str(v.imag)) for v in values])


def _python_relative_distance(p, q):
    """The computation the core call replaces, in Python over the values as doubles."""
    p = np.array([complex(v) for v in p])
    q = np.array([complex(v) for v in q])
    return np.max(np.abs(p - q)) / max(1.0, np.max(np.abs(p)), np.max(np.abs(q)))


@pytest.mark.parametrize("seed", range(5))
@pytest.mark.parametrize("size", [1, 3, 8])
def test_relative_distance_is_the_python_computation_it_replaces(seed, size):
    rng = np.random.default_rng(seed)
    scale = 10.0 ** rng.integers(-3, 6)
    p = scale * (rng.normal(size=size) + 1j * rng.normal(size=size))
    q = p + 1e-6 * scale * (rng.normal(size=size) + 1j * rng.normal(size=size))
    expected = _python_relative_distance(p, q)

    assert bertini.relative_distance(_mp_point(p), _mp_point(q)) == pytest.approx(expected, rel=1e-9)
    assert bertini.relative_distance(p, q) == pytest.approx(expected, rel=1e-9)
    assert bertini.norm_inf(_mp_point(p)) == pytest.approx(np.max(np.abs(p)), rel=1e-12)
    assert bertini.norm_inf(p) == pytest.approx(np.max(np.abs(p)), rel=1e-15)


def test_each_number_type_and_a_list():
    assert bertini.norm_inf([3 + 4j, 1]) == 5.0
    assert bertini.norm_inf(np.array([-2.0, 1.5])) == 2.0
    assert bertini.norm_inf(np.array([real_mp(-7), real_mp(2)])) == 7.0
    assert bertini.norm_inf(np.array([complex_mp(3, 4)])) == 5.0
    assert bertini.norm_inf([]) == 0.0

    assert bertini.relative_distance([0.25, -0.5], [0.25, 0.0]) == 0.5           # size below 1: absolute
    assert bertini.relative_distance(np.array([real_mp(-7), real_mp(2)]),
                                     np.array([real_mp(-7), real_mp(3)])) == 1 / 7


def test_points_of_two_number_types_are_compared_in_the_wider():
    exact = np.array([complex_mp(1), complex_mp(2)])
    assert bertini.relative_distance(exact, [1.0, 2.0]) == 0.0
    assert bertini.relative_distance([1.0, 2.5], exact) == 0.5 / 2.5
    assert bertini.relative_distance(np.array([real_mp(1)]), [1j]) == pytest.approx(2 ** 0.5)
    assert not bertini.is_distinct_up_to(exact, np.array([1.0, 2.0]), 1e-12)


def test_a_tolerance_is_relative_to_the_size_of_the_points():
    """1e8 and 1e8 + 1 agree to 8 digits; 1e-3 and 2e-3 differ by 1e-3 against size 1.  The tolerance
    was absolute before #670, which called the first pair distinct at 1e-6."""
    assert not bertini.is_distinct_up_to([1e8], [1e8 + 1], 1e-6)
    assert bertini.is_distinct_up_to([1e8], [1e8 + 1], 1e-9)
    assert bertini.is_distinct_up_to([1e-3], [2e-3], 1e-6)
    assert not bertini.is_distinct_up_to([1e-3], [2e-3], 1e-2)
    assert bertini.relative_distance([1e8], [1e8 + 1]) == bertini.relative_distance([1e8 + 1], [1e8])


def test_a_distance_is_taken_at_the_points_precision_not_the_default():
    """1e-45 apart, one point held to 60 digits and the other exact; at the default precision the
    difference would round away."""
    bertini.default_precision(60)
    near = np.array([complex_mp("1.000000000000000000000000000000000000000000001")])
    bertini.default_precision(20)
    one = np.array([complex_mp(1)])
    assert bertini.relative_distance(near, one) == pytest.approx(1e-45, rel=1e-6)
    assert bertini.relative_distance(one, near) == pytest.approx(1e-45, rel=1e-6)
    assert bertini.is_distinct_up_to(near, one, 1e-50)


def test_points_of_different_lengths():
    with pytest.raises(bertini.InvalidArgument, match="a point of 2 coordinates and one of 1"):
        bertini.relative_distance([1, 2], [1])
    assert bertini.is_distinct_up_to([1, 2], [1], 1e-6)


def test_solution_at_point_finds_a_large_solution_by_the_relative_measure():
    """A solution of size 300, looked up 1e-13 away relatively (3e-11 absolutely) with tolerance 1e-12:
    found, since the lookup measures as the solve clusters, relative to the size of the point; the
    absolute measure it had before #670 found nothing."""
    x = bertini.Variable("x")
    s = bertini.System()
    s.add_variable_group(bertini.VariableGroup([x]))
    s.add_function((x - 300) * (x - 2))
    result = bertini.ZeroDimSolver(s).solve()
    big = [p for p in result.solutions if abs(complex(p[0])) > 10][0]
    nudged = np.array([big[0] * complex_mp("1.0000000000001")])        # 1e-13 relative, 3e-11 absolute
    assert bertini.relative_distance(nudged, big) == pytest.approx(1e-13, rel=1e-3)
    assert result.solution_at_point(nudged, tolerance=1e-12).index == result.solution_at_point(big).index == big.index


def test_the_core_call_costs_less_than_the_python_it_replaces():
    """The issue measured 36 us for the distance in Python and 10 us with numpy's loops over the mp
    dtype, at 3 variables and 60 digits; the core call should cost a few (1.6 us against numpy's 4.4 on
    an M3 Max).  A shared runner's timings are noisy, so the two are timed in alternating rounds of
    many calls each -- a busy stretch slows both alike -- and each keeps its best round; only their
    order is asserted."""
    bertini.default_precision(60)
    rng = np.random.default_rng(1)
    p = _mp_point(rng.normal(size=3) + 1j * rng.normal(size=3))
    q = _mp_point(rng.normal(size=3) + 1j * rng.normal(size=3))

    def in_numpy():
        a, b = p.astype(complex), q.astype(complex)
        return np.max(np.abs(a - b)) / max(1.0, np.max(np.abs(a)), np.max(np.abs(b)))

    def in_core():
        return bertini.relative_distance(p, q)

    calls, rounds = 5000, 9
    core = numpy = float('inf')
    for _ in range(rounds):
        core = min(core, timeit.timeit(in_core, number=calls) / calls)
        numpy = min(numpy, timeit.timeit(in_numpy, number=calls) / calls)
    assert core < numpy, "relative_distance %.2f us, numpy %.2f us" % (core * 1e6, numpy * 1e6)
