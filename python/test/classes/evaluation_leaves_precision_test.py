# This file is part of Bertini 2.
#
# python/test/classes/evaluation_leaves_precision_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/evaluation_leaves_precision_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/classes/evaluation_leaves_precision_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""An evaluation leaves the precision of its caller alone (bertiniteam/b2#572).

A system evaluates at the precision of the point it is handed.  Afterwards the default precision
is what it was, and so is the precision new numbers are made at, whether or not the evaluation
was the system's first.
"""

import numpy as np
import pytest

import bertini


def _fresh_system():
    x = bertini.Variable('x')
    system = bertini.System()
    system.add_variable_group(bertini.VariableGroup([x]))
    system.add_function(x**2 - 3)
    return system


def _point_at(digits):
    """A one-coordinate point at ``digits``, made without leaving the default precision changed."""
    before = bertini.default_precision()
    bertini.default_precision(digits)
    point = np.array([bertini.complex_mp("1.732", "0")])
    bertini.default_precision(before)
    assert point[0].precision == digits
    return point


def _in_force():
    """The default precision, and the precision a new number is made at."""
    return bertini.default_precision(), bertini.complex_mp("1.5", "0").precision


@pytest.mark.parametrize("point_digits", [16, 20, 70, 200])
def test_function_values_at_another_precision(point_digits):
    assert _in_force() == (30, 30)
    system = _fresh_system()
    values = system.eval(_point_at(point_digits))        # the system's first use
    assert _in_force() == (30, 30)
    assert values[0].precision == point_digits
    system.eval(_point_at(point_digits))                 # and a later one
    assert _in_force() == (30, 30)


@pytest.mark.parametrize("point_digits", [20, 70])
def test_jacobian_at_another_precision(point_digits):
    system = _fresh_system()
    jacobian = system.eval_jacobian(_point_at(point_digits))
    assert _in_force() == (30, 30)
    assert jacobian[0, 0].precision == point_digits


def test_the_sequence_that_used_to_move_the_default():
    """An evaluation at a higher precision, then the first use of a second system."""
    first = _fresh_system()
    first.eval(_point_at(70))
    assert _in_force() == (30, 30)

    second = _fresh_system()                             # never evaluated
    values = second.eval(np.array([bertini.complex_mp("1.732", "0")]))
    assert _in_force() == (30, 30)
    assert values[0].precision == 30


def test_evaluation_over_a_box_at_another_precision():
    system = _fresh_system()
    box = bertini.interval.box(_point_at(70), bertini.real_mp("1e-20"))
    values = system.eval(box)
    jacobian = system.eval_jacobian(box)
    assert _in_force() == (30, 30)
    assert bertini.interval.precision(values[0]) == 70
    assert bertini.interval.precision(jacobian[0, 0]) == 70


def test_newton_refinement_at_another_precision():
    system = _fresh_system()
    point, code, achieved, iterations = bertini.newton_refine(system, _point_at(70), tolerance=1e-60)
    assert _in_force() == (30, 30)
    assert code == bertini.SuccessCode.Success
    assert point[0].precision == 70
    bertini.default_precision(70)
    assert abs(point[0] * point[0] - 3) < bertini.real_mp("1e-66")        # worked at 70 digits throughout
    bertini.default_precision(30)


def test_a_krawczyk_test_and_a_certificate_at_another_precision():
    system = _fresh_system()
    box = bertini.interval.box(_point_at(70), bertini.real_mp("1e-2"))
    bertini.interval.krawczyk(system, box)
    assert _in_force() == (30, 30)
    certificate = bertini.certify(_fresh_system(), _point_at(70))
    assert _in_force() == (30, 30)
    assert certificate.is_certified


def test_a_homogenized_and_patched_system():
    x, y = bertini.Variable('x'), bertini.Variable('y')
    system = bertini.System()
    system.add_variable_group(bertini.VariableGroup([x, y]))
    system.add_function(x**2 + y**2 - 4)
    system.add_function(x * y - 1)
    system.homogenize()
    system.auto_patch()
    before = bertini.default_precision()
    bertini.default_precision(70)
    point = np.array([bertini.complex_mp("1", "0"), bertini.complex_mp("0.5", "0.25"), bertini.complex_mp("2", "-1")])
    bertini.default_precision(before)
    system.eval(point)
    system.eval_jacobian(point)
    assert _in_force() == (30, 30)


def test_what_an_evaluation_returns_does_not_depend_on_the_precision_in_force():
    """The same system at the same 70-digit point, under three precisions in force."""
    point = _point_at(70)
    results = []
    for in_force in (20, 30, 150):
        bertini.default_precision(in_force)
        system = _fresh_system()
        results.append((system.eval(point)[0], system.eval_jacobian(point)[0, 0]))
    bertini.default_precision(30)
    for value, derivative in results[1:]:
        assert value == results[0][0] and value.precision == 70
        assert derivative == results[0][1] and derivative.precision == 70
