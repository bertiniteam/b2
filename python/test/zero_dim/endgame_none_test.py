# This file is part of Bertini 2.
#
# python/test/zero_dim/endgame_none_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later version.
#
# python/test/zero_dim/endgame_none_test.py is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# python/test/zero_dim/endgame_none_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The endgame that is off, endgame='none' (ADR-0123); a step budget that cannot reach, refused
when a solve starts; and an endpoint at infinity, which has no user coordinates.

That the endgame off tracks each path the same on any number of threads, and what it computes, is
pinned in C++ (endgame_none.cpp, threaded_solve.cpp).  Here: the Python surface."""

from fractions import Fraction

import numpy as np
import pytest

import bertini


@pytest.fixture
def roots():
    """x^2 - s, whose solutions are the two square roots of s; and its solutions at s = 4."""
    x, s = bertini.variables(['x', 's'])
    family = bertini.System().add_variable_group([x]).add_parameter(s).add_function(x**2 - s)
    generic = bertini.solve(family.specialize({s: Fraction(4)}), seed=1)
    return family, s, generic


def _two_nonsingular_roots():
    x, y = bertini.variables(['x', 'y'])
    return bertini.System().add_variable_group([x, y]).add_function(x**2 - 2).add_function(y**2 - 3)


def test_a_sweep_with_the_endgame_off_finds_every_root(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'), endgame='none')
    assert solver.get_config('zero_dim').endgame == 'none'
    for value in (9, 16, 25):
        here = solver.solve(generic, target_parameters={s: value})
        found = sorted(complex(np.asarray(point, dtype=complex)[0]).real for point in here.solutions)
        assert np.allclose(found, [-value ** 0.5, value ** 0.5], rtol=0, atol=1e-10)
        for path in here.paths:
            assert path.metadata.endgame.cycle_number is None      # nothing estimates one with the endgame off


@pytest.mark.parametrize('mptype', ['double', 'adaptive', 'multiple'])
def test_a_zero_dim_solve_with_the_endgame_off(mptype):
    bertini.random.set_random_seed(20261230)
    result = bertini.ZeroDimSolver(_two_nonsingular_roots(), endgame='none', mptype=mptype).solve(show_progress=False)
    assert len(result.solutions) == 4


def test_the_endgame_can_be_turned_off_for_one_solve(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    here = solver.solve(generic, target_parameters={s: 9}, settings={'zero_dim': {'endgame': 'none'}})
    assert all(path.metadata.endgame.cycle_number is None for path in here.paths)
    assert solver.get_config('zero_dim').endgame == 'powerseries'     # for that solve only


def test_pythons_none_is_not_the_endgame_off(roots):
    family, s, generic = roots
    with pytest.raises(TypeError, match="'none'"):
        bertini.ZeroDimSolver(_two_nonsingular_roots(), endgame=None)
    with pytest.raises(TypeError, match="'none'"):
        bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'), endgame=None)
    config = bertini.nag_algorithm.ZeroDimConfig()
    with pytest.raises(TypeError):
        config.endgame = None


def test_the_endgame_offs_observers_come_with_the_setting():
    solver = bertini.ZeroDimSolver(_two_nonsingular_roots(), endgame='none')
    module = bertini.endgame.observers.amp_none
    assert solver.observer_types.endgame.GoryDetailLogger is module.GoryDetailLogger
    assert solver.event_types.endgame.Converged is module.Converged
    assert bertini._pybertini.endgame.AMPNoEndgame._observers_module is module
    assert 'AMPNoEndgame' in bertini.endgame.__all__


def test_the_classic_text_says_endgamenum_0():
    text = bertini.ZeroDimSolver(_two_nonsingular_roots(), endgame='none').to_classic_config()
    assert 'endgamenum: 0;' in text


def test_a_step_budget_that_cannot_reach_the_boundary_is_refused():
    solver = bertini.ZeroDimSolver(_two_nonsingular_roots())
    solver.set_settings({'stepping': {'max_num_steps': 8, 'max_step_size': Fraction(1, 10)}})
    with pytest.raises(ValueError, match='at least 9 steps'):
        solver.solve(show_progress=False)


def test_an_endpoint_at_infinity_is_none_and_its_projective_point_is_kept():
    # {x*y - 1, x - 1}: Bezout number 2, one affine solution; at security level 1 the Cauchy
    # endgame computes the other path's endpoint, a point at infinity.
    x, y = bertini.variables(['x', 'y'])
    system = bertini.System().add_variable_group([x, y]).add_function(x*y - 1).add_function(x - 1)
    bertini.random.set_random_seed(20261230)
    solver = bertini.ZeroDimSolver(system, endgame='cauchy', mptype='double')
    solver.set_settings({'security': {'level': 1}})
    result = solver.solve(show_progress=False)
    infinite = list(result.paths.infinite)
    assert len(infinite) == 1
    assert infinite[0].endpoint is None
    assert infinite[0].endpoint_in_internal_coordinates is not None
    assert result.paths.infinite.endpoints == [None]
