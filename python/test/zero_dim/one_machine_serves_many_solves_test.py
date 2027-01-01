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


@pytest.fixture
def circle_meets_hyperbola():
    """x^2 + y^2 - s and x*y - 1: four solutions for a generic s; and its solutions at s = 5/2."""
    x, y, s = bertini.variables(['x', 'y', 's'])
    family = (bertini.System().add_variable_group([x, y]).add_parameter(s)
              .add_function(x**2 + y**2 - s).add_function(x*y - 1))
    generic = bertini.solve(family.specialize({s: Fraction(5, 2)}), seed=3)
    return family, s, generic


def as_points(result):
    return [np.asarray(point, dtype=complex) for point in result.solutions]


def test_a_sweep_finds_what_a_solve_of_each_member_from_scratch_finds(circle_meets_hyperbola):
    family, s, generic = circle_meets_hyperbola
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
    for value in (Fraction(3), Fraction(7, 2), Fraction(9)):
        swept = as_points(solver.solve(generic, target_parameters={s: value}))
        from_scratch = as_points(bertini.solve(family.specialize({s: value}), seed=11))
        assert len(swept) == len(from_scratch) == 4
        for point in from_scratch:
            assert min(np.max(np.abs(point - other)) for other in swept) < 1e-9


@pytest.mark.parametrize("num_threads", [2, 4, 8])
def test_a_solve_is_the_same_bit_for_bit_on_any_number_of_threads(circle_meets_hyperbola, num_threads):
    family, s, generic = circle_meets_hyperbola

    def endpoints_on(threads):
        bertini.random.set_random_seed(17)     # before the homotopy, whose patch is drawn when it is built
        solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
        result = solver.solve(generic, target_parameters={s: 9}, settings={'zero_dim': {'num_threads': threads}})
        return [path.endpoint for path in result.paths]

    on_one = endpoints_on(1)
    for alone, together in zip(on_one, endpoints_on(num_threads)):
        assert (np.asarray(alone) == np.asarray(together)).all()


def test_a_recorded_sweep_run_again_is_recalled(circle_meets_hyperbola, tmp_path):
    family, s, generic = circle_meets_hyperbola
    directory = str(tmp_path / 'records')

    def sweep():
        bertini.random.set_random_seed(23)
        solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
        solver.record_to(directory)
        return [solver.solve(generic, target_parameters={s: value}) for value in (3, 9)]

    first = sweep()
    again = sweep()
    assert [result.run_id for result in again] == [result.run_id for result in first]
    assert all(result.num_paths_recalled == 0 for result in first)
    assert all(result.num_paths_recalled == result.num_paths for result in again)


def test_a_recorded_parameter_homotopy_run_is_tracked_again_from_its_records(circle_meets_hyperbola, tmp_path):
    family, s, generic = circle_meets_hyperbola
    directory = str(tmp_path / 'records')
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
    solver.record_to(directory)
    result = solver.solve(generic, target_parameters={s: 9})
    again = bertini.records.retrack(result.run_id, directory=directory)
    for computed, tracked_again in zip(result.paths, again.paths):
        assert (np.asarray(computed.endpoint) == np.asarray(tracked_again.endpoint)).all()
        assert computed.metadata == tracked_again.metadata
    # the parameter homotopy is made again from its definition, so the result says its start and gamma
    assert str(again.start_parameters[s]) == str(result.start_parameters[s])
    assert str(again.gamma) == str(result.gamma)


def test_a_recorded_sweep_files_one_parameter_homotopy_and_no_system(circle_meets_hyperbola, tmp_path):
    family, s, generic = circle_meets_hyperbola
    directory = tmp_path / 'records'
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
    solver.record_to(str(directory))
    for value in (3, 5, 7, 9):
        solver.solve(generic, target_parameters={s: value})
    assert len(list((directory / 'definitions' / 'parameter_homotopies').rglob('*.json'))) == 1
    assert not (directory / 'definitions' / 'systems').exists() or \
        not list((directory / 'definitions' / 'systems').rglob('*.json'))
    assert len(list((directory / 'runs').rglob('*.jsonl'))) == 8


def test_a_solve_from_recorded_endpoints_needs_no_start_values(circle_meets_hyperbola, tmp_path):
    family, s, generic = circle_meets_hyperbola
    directory = str(tmp_path / 'records')
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
    solver.record_to(directory)
    result = solver.solve(generic, target_parameters={s: 9})
    endpoints = bertini.recorded_endpoints(result.run_id, directory=directory)
    assert all(str(e.parameters[s]) == '9' for e in endpoints)
    onwards = solver.solve(endpoints, target_parameters={s: 16})
    assert str(onwards.start_parameters[s]) == '9'
    assert onwards.num_paths == len(endpoints)


def test_a_chain_of_solves_is_walked_back_through_the_records(roots, tmp_path):
    family, s, _ = roots
    directory = str(tmp_path / 'records')
    generic = bertini.solve(family.specialize({s: Fraction(4)}), seed=1, directory=directory)
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    solver.record_to(directory)
    here = solver.solve(generic, target_parameters={s: 9})
    there = solver.solve(here, target_parameters={s: 16})
    hops = bertini.provenance(there.solutions[0], directory=directory)
    runs_walked = [hop['run'] for hop in hops if 'run' in hop]
    assert runs_walked == [there.run_id, here.run_id, generic.run_id]
    assert hops[-1]['kind'] == 'start_label'      # the start system bertini.solve built


def test_the_same_solve_asked_twice_draws_one_gamma_and_another_master_seed_another(roots):
    family, s, generic = roots
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))

    bertini.random.set_random_seed(7)
    first = solver.solve(generic, target_parameters={s: 9})
    second = solver.solve(generic, target_parameters={s: 9})
    bertini.random.set_random_seed(8)
    under_another_seed = solver.solve(generic, target_parameters={s: 9})
    assert str(first.gamma) == str(second.gamma)                 # the same ask, the same run
    assert first.run_id == second.run_id
    assert str(first.gamma) != str(under_another_seed.gamma)     # another master seed, another run
    assert np.allclose(real_parts(first), [-3, 3], rtol=0, atol=1e-10)


@pytest.mark.parametrize("endgame", ['cauchy', 'powerseries'])
def test_a_slice_that_moves_is_finished_by_either_endgame(endgame):
    """The Cauchy endgame goes around its circles with the path variable substituted, and a slice
    that moves takes the substitution like the rest of the homotopy (#694)."""
    x, y = bertini.variables(['x', 'y'])
    y_is_zero = bertini.Slice.from_coefficients([[0, 1, 0]], [x, y])
    x_is_zero = bertini.Slice.from_coefficients([[1, 0, 0]], [x, y])
    family = bertini.System().add_variable_group([x, y]).add_function(x**2 + y**2 - 1).add(y_is_zero, name='L')
    L = family.slices.L
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'), endgame=endgame)
    on_the_line_y_is_zero = [np.array([1 + 0j, 0j]), np.array([-1 + 0j, 0j])]
    here = solver.solve(on_the_line_y_is_zero, start_parameters={L: y_is_zero}, target_parameters={L: x_is_zero})
    assert here.num_paths == 2
    points = sorted((np.asarray(s, dtype=complex) for s in here.solutions), key=lambda p: p[1].real)
    assert len(points) == 2
    assert np.allclose(np.array(points), [[0, -1], [0, 1]], rtol=0, atol=1e-10)
