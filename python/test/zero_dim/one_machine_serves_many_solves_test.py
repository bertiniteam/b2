# This file is part of Bertini 2.
#
# python/test/zero_dim/one_machine_serves_many_solves_test.py is free software: you can redistribute
# it and/or modify it under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option) any later version.
#
# python/test/zero_dim/one_machine_serves_many_solves_test.py is distributed in the hope that it
# will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# python/test/zero_dim/one_machine_serves_many_solves_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""One HomotopySolver serves many solves: a family's parameter homotopy is compiled once, and each
solve gives its start and the values at its target."""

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


def real_parts(result):
    return sorted(complex(np.asarray(point, dtype=complex)[0]).real for point in result.solutions)


def test_one_solver_moves_a_result_to_each_target_of_a_sweep(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    for value in (9, 16, 25):
        here = solver.solve(generic, target_parameters={s: value})
        assert np.allclose(real_parts(here), [-value ** 0.5, value ** 0.5], rtol=0, atol=1e-10)
        assert str(here.parameters[s]) == str(value)
        assert str(here.start_parameters[s]) == '4'


def test_a_result_says_what_moved_its_gamma_and_where_each_path_started(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    here = solver.solve(generic, target_parameters={s: 9})
    assert str(here.moved_parameters) == 'moving: s'
    assert here.gamma == 'none'
    assert len(here.start_system_digest) == 64
    for path in here.paths:
        assert path.start.run_id == generic.run_id
        assert generic.solutions[path.start].index == path.start.index
    assert repr(here.paths[1].start) == f'<solution 1 of run {generic.run_id}>'


def test_a_view_of_a_result_starts_only_its_solutions_and_keeps_their_indices(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    one = generic.solutions[1:]
    here = solver.solve(one, target_parameters={s: 9})
    assert here.num_paths == 1
    assert here.paths[0].start.index == 1
    assert generic.solutions[here.paths[0].start] is generic.solutions[1]


def test_a_result_of_a_member_knows_its_values_and_giving_them_too_is_refused(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    with pytest.raises(TypeError, match="knows the values it was solved at.*leave start_parameters out"):
        solver.solve(generic, start_parameters={s: 4}, target_parameters={s: 9})


def test_points_given_bare_need_their_values(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    points = [np.array([2 + 0j]), np.array([-2 + 0j])]
    with pytest.raises(TypeError, match="given bare, so the solve needs the values"):
        solver.solve(points, target_parameters={s: 9})
    here = solver.solve(points, start_parameters={s: 4}, target_parameters={s: 9})
    assert np.allclose(real_parts(here), [-3, 3], rtol=0, atol=1e-10)
    assert repr(here.paths[0].start) == '<point 0 of the points given>'
    with pytest.raises(KeyError, match="given bare"):
        generic.solutions[here.paths[0].start]


def test_a_start_names_a_solution_of_its_own_run_only(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    here = solver.solve(generic, target_parameters={s: 9})
    there = solver.solve(here, target_parameters={s: 16})
    with pytest.raises(KeyError, match="solution of run"):
        generic.solutions[there.paths[0].start]
    assert here.solutions[there.paths[0].start].index == there.paths[0].start.index


def test_a_parameter_homotopy_solve_needs_its_target(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    with pytest.raises(TypeError, match="says the values at its target"):
        solver.solve(generic)


def test_settings_given_to_a_solve_are_for_that_solve_only(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    before = solver.get_config('tolerances').newton_before_endgame
    solver.solve(generic, target_parameters={s: 9}, settings={'tolerances': {'newton_before_endgame': '1e-7'}})
    assert solver.get_config('tolerances').newton_before_endgame == before
    with pytest.raises(KeyError, match="no config 'tolerance'"):
        solver.solve(generic, target_parameters={s: 9}, settings={'tolerance': {'newton_before_endgame': '1e-7'}})


def test_start_points_given_where_the_solver_is_made_are_refused(roots):
    family, s, generic = roots
    with pytest.raises(TypeError, match="each solve is given its start points"):
        bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'), generic.solutions)


def test_a_solve_takes_no_bare_settings():
    x = bertini.Variable('x')
    system = bertini.System().add_variable_group([x]).add_function(x**2 - 1)
    with pytest.raises(TypeError):
        bertini.nag_algorithm.ZeroDimSolver(system).solve(final_tolerance=1e-13)


def test_each_solve_draws_a_random_gamma_from_the_next_seed_of_the_chain(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))

    def two_gammas():
        first = solver.solve(generic, target_parameters={s: 9})
        second = solver.solve(generic, target_parameters={s: 9})
        return str(first.gamma), str(second.gamma), first

    bertini.random.set_random_seed(7)
    first, second, result = two_gammas()
    bertini.random.set_random_seed(7)
    again_first, again_second, _ = two_gammas()
    assert first != second                                  # a new gamma for each solve
    assert (first, second) == (again_first, again_second)   # and the same ones from the same seed
    assert np.allclose(real_parts(result), [-3, 3], rtol=0, atol=1e-10)
