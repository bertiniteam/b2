# This file is part of Bertini 2.
#
# python/test/records/recorded_solutions_test.py is free software: you can redistribute it and/or
# modify it under the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later version.
#
# python/test/records/recorded_solutions_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# python/test/records/recorded_solutions_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""A recorded run's solutions and its paths' endpoints, read from its files:
``bertini.recorded_solutions(run)`` gives the solutions as the run's answers say them, and
``bertini.recorded_endpoints(run)`` the endpoint of each path, never grouped."""

import json

import numpy as np
import pytest

import bertini


def _circle_line():
    x, y = bertini.variables(['x', 'y'])
    return bertini.System().add_variable_group([x, y]).add_function(x**2 + y**2 - 1).add_function(x - y)


def _double_root():
    """(x - 1)^2 and y - x: two paths end at the one solution (1, 1), a double root."""
    x, y = bertini.variables(['x', 'y'])
    return bertini.System().add_variable_group([x, y]).add_function((x - 1)**2).add_function(y - x)


def _roots():
    """x^2 - s and y - x - b, whose solutions are (r, r + b) for the two square roots r of s."""
    x, y, s, b = bertini.variables(['x', 'y', 's', 'b'])
    family = (bertini.System().add_variable_group([x, y]).add_parameter(s).add_parameter(b)
              .add_function(x**2 - s).add_function(y - x - b))
    return family, s, b


def _start_points():
    return [np.array([2 + 0j, 2 + 0j]), np.array([-2 + 0j, -2 + 0j])]


def _are_the_results_own(recorded, solutions, is_of_a_family):
    """Whether solutions read from the records are a result's solutions: their count, points,
    indices, provenance, the keys of their representative paths and, for a family's parameter
    homotopy, the values of their members."""
    assert len(recorded) == len(solutions)
    for read, solution in zip(recorded, solutions):
        assert read.index == solution.index
        assert read.provenance == solution.provenance
        assert list(read) == list(solution)
        assert read._recorded_key == solution.paths[0].random_stream_key
        assert read.parameters == (solution.parameters if is_of_a_family else None)
    return True


def test_a_plain_runs_recorded_solutions_are_the_results_own(tmp_path):
    result = bertini.solve(_circle_line(), seed=42, directory=str(tmp_path), mptype='double', show_progress=False)
    assert _are_the_results_own(bertini.recorded_solutions(result.run_id, directory=str(tmp_path)), result.solutions,
                                is_of_a_family=False)


def test_a_parameter_homotopy_runs_recorded_solutions_are_the_results_own(tmp_path):
    family, s, b = _roots()
    bertini.random.set_random_seed(33)
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'), mptype='double')
    solver.record_to(str(tmp_path))
    result = solver.solve(_start_points() * 2, start_parameters={s: 4, b: 0},
                          target_parameters=[{s: 9}, {s: 9}, {s: 16}, {s: 16}], show_progress=False)
    recorded = bertini.recorded_solutions(result.run_id, directory=str(tmp_path))
    assert _are_the_results_own(recorded, result.solutions, is_of_a_family=True)
    assert [str(solution.parameters[s]) for solution in recorded] == ['9', '9', '16', '16']


def test_a_run_with_no_answers_has_no_recorded_solutions(tmp_path):
    result = bertini.solve(_circle_line(), seed=42, directory=str(tmp_path), mptype='double', show_progress=False)
    # the run's file as a kill before the answers leaves it
    run_file = bertini.records._run_file(tmp_path, result.run_id)
    lines = [line for line in run_file.read_text().splitlines()
             if json.loads(line)['kind'] not in ('answers', 'target')]
    run_file.write_text('\n'.join(lines) + '\n')
    with pytest.raises(ValueError, match=f"run {result.run_id} has no answers.*recorded_endpoints"):
        bertini.recorded_solutions(result.run_id, directory=str(tmp_path))
    assert len(bertini.recorded_endpoints(result.run_id, directory=str(tmp_path))) == 2


def test_recorded_endpoints_are_one_for_each_path_never_grouped(tmp_path):
    result = bertini.solve(_double_root(), seed=42, directory=str(tmp_path), mptype='double', show_progress=False)
    solutions = bertini.recorded_solutions(result.run_id, directory=str(tmp_path))
    endpoints = bertini.recorded_endpoints(result.run_id, directory=str(tmp_path))
    successful = [path for path in result.paths if path.metadata.endgame.success_code == bertini.SuccessCode.Success]
    assert len(solutions) == len(result.solutions) == 1
    assert len(endpoints) == len(successful) == 2
    assert [endpoint.provenance['index'] for endpoint in endpoints] == [path.index for path in successful]
    assert all(endpoint.index is None for endpoint in endpoints)


def test_a_recorded_endpoint_keeps_the_random_stream_key_of_its_path(tmp_path):
    family, s, b = _roots()
    bertini.random.set_random_seed(35)
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'), mptype='double')
    solver.record_to(str(tmp_path))
    first = solver.solve(_start_points(), start_parameters={s: 4, b: 0}, target_parameters={s: 9},
                         show_progress=False)
    endpoints = bertini.recorded_endpoints(first.run_id, directory=str(tmp_path))
    assert [endpoint.provenance['index'] for endpoint in endpoints] == [0, 1]

    # a solve from some of a run's endpoints gives those paths the keys, and so the bits, that the
    # solve from all of them gives
    from_all = solver.solve(endpoints, target_parameters={s: 16}, show_progress=False)
    from_the_second = solver.solve(endpoints[1:], target_parameters={s: 16}, show_progress=False)
    assert [path.random_stream_key for path in from_all.paths] == [0, 1]
    assert [path.random_stream_key for path in from_the_second.paths] == [1]
    assert list(from_the_second.paths[0].endpoint) == list(from_all.paths[1].endpoint)
    assert from_the_second.paths[0].metadata.pre_endgame == from_all.paths[1].metadata.pre_endgame
    assert from_the_second.paths[0].metadata.endgame == from_all.paths[1].metadata.endgame

    # and the key is read from the run's path table when the run's paths were given keys
    kept = bertini.recorded_endpoints(from_the_second.run_id, directory=str(tmp_path))
    onwards = solver.solve(kept, target_parameters={s: 25}, show_progress=False)
    assert [path.random_stream_key for path in onwards.paths] == [1]


def test_a_solve_from_recorded_solutions_recalls_the_solve_from_the_results_solutions(tmp_path):
    family, s, b = _roots()
    bertini.random.set_random_seed(34)
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'), mptype='double')
    solver.record_to(str(tmp_path))
    first = solver.solve(_start_points(), start_parameters={s: 4, b: 0}, target_parameters={s: 9},
                         show_progress=False)
    onwards = solver.solve(first, target_parameters={s: 16}, show_progress=False)
    again = solver.solve(bertini.recorded_solutions(first.run_id, directory=str(tmp_path)),
                         target_parameters={s: 16}, show_progress=False)
    assert again.run_id == onwards.run_id
    assert again.num_paths_recalled == again.num_paths
