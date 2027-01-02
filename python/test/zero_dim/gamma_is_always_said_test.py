# This file is part of Bertini 2.
#
# python/test/zero_dim/gamma_is_always_said_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/zero_dim/gamma_is_always_said_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/zero_dim/gamma_is_always_said_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""A straight-line homotopy is built with a gamma that was said, and is projective only when it
can be: what each choice gives, and what is refused."""

from fractions import Fraction

import numpy as np
import pytest

import bertini
from bertini import nag_algorithm


@pytest.fixture
def ends():
    """A target and a start over the same two variables, both polynomial."""
    x, y = bertini.variables(['x', 'y'])
    target = bertini.System().add_variable_group([x, y]).add_function(x**2 + y**2 - 4).add_function(x*y - 1)
    start = bertini.System().add_variable_group([x, y]).add_function(x**2 - 1).add_function(y**2 - 1)
    return target, start


POINT = np.array([complex(0.71, -0.33), complex(-1.27, 0.58)])


def test_leaving_gamma_out_raises_and_says_what_to_choose(ends):
    target, start = ends
    with pytest.raises(TypeError, match="needs a gamma, and has no default.*gamma='random'.*gamma='none'"):
        nag_algorithm.straight_line_homotopy(target, start)
    with pytest.raises(TypeError, match="needs a gamma"):
        nag_algorithm.straight_line_homotopy(target, start, gamma=None)      # Python's None is not 'none'
    with pytest.raises(ValueError, match="say 'none', 'random', or pass a number"):
        nag_algorithm.straight_line_homotopy(target, start, gamma='None')


def test_none_is_the_straight_segment_and_the_number_one_is_none(ends):
    target, start = ends
    none = nag_algorithm.straight_line_homotopy(target, start, gamma='none', projectivize=False)
    one = nag_algorithm.straight_line_homotopy(target, start, gamma=1, projectivize=False)
    assert none.gamma == 'none' and one.gamma == 'none'
    assert one.homotopy.content_digest() == none.homotopy.content_digest()
    half = 0.5
    expected = half*np.asarray(target.eval(POINT)) + half*np.asarray(start.eval(POINT))
    assert np.allclose(none.homotopy.eval(POINT, half), expected, rtol=0, atol=1e-14)


def test_random_draws_a_gamma_of_modulus_one_and_says_which(ends):
    target, start = ends
    drawn = nag_algorithm.straight_line_homotopy(target, start, gamma='random', projectivize=False)
    gamma = complex(drawn.gamma.eval())
    assert abs(abs(gamma) - 1) < 1e-14
    # the number it reports is the number in the homotopy: at t = 1 the homotopy is gamma times the start
    assert np.allclose(drawn.homotopy.eval(POINT, 1.0), gamma*np.asarray(start.eval(POINT)), rtol=0, atol=1e-13)
    # and building with that number gives the same homotopy again
    again = nag_algorithm.straight_line_homotopy(target, start, gamma=drawn.gamma, projectivize=False)
    assert again.homotopy.content_digest() == drawn.homotopy.content_digest()
    another = nag_algorithm.straight_line_homotopy(target, start, gamma='random', projectivize=False)
    assert another.homotopy.content_digest() != drawn.homotopy.content_digest()


def test_a_number_pins_gamma(ends):
    target, start = ends
    exact = bertini.to_symbolic(Fraction(3, 5)) + bertini.I*bertini.to_symbolic(Fraction(4, 5))   # numbers alone
    pinned = nag_algorithm.straight_line_homotopy(target, start, gamma=exact, projectivize=False)
    assert abs(complex(pinned.gamma.eval()) - complex(0.6, 0.8)) < 1e-15
    assert np.allclose(pinned.homotopy.eval(POINT, 1.0), complex(0.6, 0.8)*np.asarray(start.eval(POINT)),
                       rtol=0, atol=1e-13)
    as_a_multiprecision_number = nag_algorithm.straight_line_homotopy(
        target, start, gamma=bertini.multiprec.complex_mp('0.6', '0.8'), projectivize=False)
    assert np.allclose(as_a_multiprecision_number.homotopy.eval(POINT, 0.3), pinned.homotopy.eval(POINT, 0.3),
                       rtol=0, atol=1e-13)


def test_a_gamma_that_is_not_a_number_is_refused(ends):
    target, start = ends
    with pytest.raises(TypeError):
        nag_algorithm.straight_line_homotopy(target, start, gamma=0.5)             # a float, as everywhere
    with pytest.raises(bertini.InvalidArgument, match="gamma is zero"):
        nag_algorithm.straight_line_homotopy(target, start, gamma=0)


def test_the_gamma_choice_prints_as_what_it_is():
    Gamma = bertini.system.Gamma
    assert repr(Gamma.none()) == '<gamma: none>'
    assert repr(Gamma.random()) == '<gamma: random>'
    assert repr(Gamma.value(bertini.to_symbolic(Fraction(3, 5)))) == '<gamma: 3/5>'
    assert Gamma.value(bertini.to_symbolic(1)).is_none()


def test_projectivize_raises_when_it_cannot_be_done_and_false_builds_over_the_coordinates_given():
    x, y = bertini.variables(['x', 'y'])
    target = bertini.System().add_variable_group([x, y]).add_function(bertini.exp(x) + y).add_function(x*y - 1)
    start = bertini.System().add_variable_group([x, y]).add_function(x - 1).add_function(y - 1)
    with pytest.raises(ValueError, match="cannot be projectivized: a system in it is not polynomial.*projectivize=False"):
        nag_algorithm.straight_line_homotopy(target, start, gamma='random')
    as_given = nag_algorithm.straight_line_homotopy(target, start, gamma='random', projectivize=False)
    assert as_given.homotopy.num_variables() == 2


def test_projectivize_is_the_default_and_leaves_the_callers_systems_alone(ends):
    target, start = ends
    built = nag_algorithm.straight_line_homotopy(target, start, gamma='random')
    assert built.homotopy.is_homogeneous() and built.homotopy.num_variables() == 3
    assert not target.is_homogeneous() and not start.is_homogeneous()


# ---- what a result says about the gamma ----

START_POINTS = [np.array([1+0j, 1+0j]), np.array([1+0j, -1+0j]), np.array([-1+0j, 1+0j]), np.array([-1+0j, -1+0j])]


def test_a_result_says_the_gamma_of_a_straight_line_homotopy_passed_as_it_was_built(ends):
    target, start = ends
    random = nag_algorithm.straight_line_homotopy(target, start, gamma='random', projectivize=False)
    result = nag_algorithm.HomotopySolver(random).solve(START_POINTS)
    assert str(result.gamma) == str(random.gamma)       # the number that was drawn

    straight = nag_algorithm.straight_line_homotopy(target, start, gamma='none', projectivize=False)
    assert nag_algorithm.HomotopySolver(straight).solve(START_POINTS).gamma == 'none'


def test_a_result_refuses_to_say_the_gamma_of_a_homotopy_built_as_a_system(ends):
    target, start = ends
    built = nag_algorithm.straight_line_homotopy(target, start, gamma='random', projectivize=False)
    result = nag_algorithm.HomotopySolver(built.homotopy, target=target).solve(START_POINTS)   # the system alone
    with pytest.raises(bertini.InvalidOperation, match="a system you built, so the solve cannot say its gamma"):
        result.gamma
