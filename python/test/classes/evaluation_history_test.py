# This file is part of Bertini 2.
#
# python/test/classes/evaluation_history_test.py is free software: you can redistribute it and/or
# modify it under the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later version.
#
# Bertini 2 is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without
# even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# General Public License for more details.
#
#  Copyright(C) Bertini2 Development Team

"""What a system computes does not depend on what it computed before (#673).

A patch and a block of linear forms (a slice) hold their coefficients at full precision and a copy
rounded to the working precision.  The copy used to keep the full-precision digits until the first
change of precision, and a lower precision was reached by rounding it again, so refining several
points one after another against ONE system gave other last digits than refining each against a
system of its own, and a clone evaluated differently from a deep copy.  Every comparison here is
exact: the same value and the same precision.
"""

import copy

import numpy as np

import bertini as pb
import bertini.random
from bertini.multiprec import complex_mp


def _identical(a, b):
    a, b = np.asarray(a).ravel(), np.asarray(b).ravel()
    return len(a) == len(b) and all(u == v and u.precision == v.precision for u, v in zip(a, b))


def _sliced_projective_circle():
    """The circle cut by a line with full-precision coefficients, homogenized and patched."""
    bertini.random.set_random_seed(673)
    x, y = pb.Variable('x'), pb.Variable('y')
    s = pb.System()
    s.add_variable_group(pb.VariableGroup([x, y]))
    s.add_function(x * x + y * y - 1)
    old = pb.default_precision()
    pb.default_precision(200)
    third, seventh = complex_mp(1) / 3, complex_mp(1) / 7
    s.add_linear_forms_block(2, np.array([[1 + third, seventh - 1, third * seventh]], dtype=complex_mp))
    pb.default_precision(old)
    s.homogenize()
    s.auto_patch()
    return s


def _starts(system):
    """Points near the two solutions, each at the precision it is refined at (as a projective point on the patch)."""
    a, b, c = 4 / 3, 1 / 7 - 1, 1 / 21
    # the line a x + b y + c = 0 meets the circle where (a^2 + b^2) y^2 + 2 b c y + c^2 - a^2 = 0
    roots = np.roots([a * a + b * b, 2 * b * c, c * c - a * a])
    for digits, y in [(30, roots[0]), (50, roots[1]), (24, roots[0]), (50, roots[0]), (30, roots[1]), (27, roots[1])]:
        x = -(b * y + c) / a
        pb.default_precision(digits)
        point = np.array([complex_mp(1), complex_mp(repr(float(x.real))), complex_mp(repr(float(y.real)))])
        yield digits, system.rescale_point_to_fit_patch(point)


def test_refining_against_one_system_gives_what_a_system_of_its_own_gives():
    """The issue's report: several endpoints refined one after another against one system."""
    shared = _sliced_projective_circle()
    pristine = _sliced_projective_circle()
    for digits, start in _starts(shared):
        on_shared = pb.newton_refine(shared, start, tolerance=1e-20)
        on_deep_copy = pb.newton_refine(copy.deepcopy(pristine), start, tolerance=1e-20)
        on_clone = pb.newton_refine(pristine.clone(), start, tolerance=1e-20)
        assert on_shared.precision == digits
        assert _identical(on_shared.point, on_deep_copy.point), digits
        assert _identical(on_shared.point, on_clone.point), digits


def test_a_clone_evaluates_as_a_deep_copy_and_as_the_original():
    """The issue's title: a clone and a deep copy are the same system, whatever the original did before."""
    original = _sliced_projective_circle()
    for digits, point in _starts(original):
        reference = (original.eval(point), original.eval_jacobian(point))
        for other in (original.clone(), copy.deepcopy(original), _sliced_projective_circle()):
            assert _identical(other.eval(point), reference[0]), digits
            assert _identical(other.eval_jacobian(point), reference[1]), digits
