# This file is part of Bertini 2.
#
# python/test/zero_dim/values_per_path_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later version.
#
# python/test/zero_dim/values_per_path_test.py is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# python/test/zero_dim/values_per_path_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""A solve of a family's parameter homotopy in which each path has its own start and target values
(``solve(points, start_parameters=[...], target_parameters=[...])``).

That each path is, to the last bit, the path of a solve of its own start and target, on any number
of threads, is pinned in C++ (values_per_path.cpp).  Here: the Python surface."""

from fractions import Fraction

import numpy as np
import pytest

import bertini


@pytest.fixture
def roots():
    """x^2 - s and y - x - b, whose solutions are (r, r + b) for the two square roots r of s; and
    its solutions at s = 4, b = 0."""
    x, y, s, b = bertini.variables(['x', 'y', 's', 'b'])
    family = (bertini.System().add_variable_group([x, y]).add_parameter(s).add_parameter(b)
              .add_function(x**2 - s).add_function(y - x - b))
    generic = bertini.solve(family.specialize({s: Fraction(4), b: Fraction(0)}), seed=1)
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    return solver, s, b, generic


def _point(x, y):
    return np.array([x + 0j, y + 0j])


def _is_near(endpoint, x, y):
    return np.allclose(np.asarray(endpoint, dtype=complex), [x, y], rtol=0, atol=1e-9)


# path 0 from (2, 2) at s = 4, b = 0 to s = 9: ends at (3, 3)
# path 1 from (-3, -2) at s = 9, b = 1 to s = 16: ends at (-4, -3)
# path 2 from (5, 7) at s = 25, b = 2 to s = 36 and b = 5: ends at (6, 11)
def _three_paths(s, b):
    points = [_point(2, 2), _point(-3, -2), _point(5, 7)]
    start = [{s: 4, b: 0}, {s: 9, b: 1}, {s: 25, b: 2}]
    target = [{s: 9}, {s: 16}, {s: 36, b: 5}]
    return points, start, target


def test_each_path_goes_from_its_own_start_to_its_own_target(roots):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    result = solver.solve(points, start_parameters=start, target_parameters=target)
    assert result.num_paths == 3
    assert _is_near(result.paths[0].endpoint, 3, 3)
    assert _is_near(result.paths[1].endpoint, -4, -3)
    assert _is_near(result.paths[2].endpoint, 6, 11)
    assert len(result.solutions) == 3


def test_a_path_and_a_solution_say_their_own_values(roots):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    result = solver.solve(points, start_parameters=start, target_parameters=target)
    second = result.paths[1]
    assert str(second.start_parameters[s]) == '9'
    assert str(second.parameters[s]) == '16'
    assert str(second.parameters[b]) == '1'      # held: the target did not name it
    assert str(result.paths[2].parameters[b]) == '5'
    assert str(second.solution.parameters[s]) == '16'
    assert str(result.solutions[0].parameters[s]) == '9'


def test_the_result_says_one_thing_for_all_only_where_the_paths_agree(roots):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    result = solver.solve(points, start_parameters=start, target_parameters=target)
    assert not result.has_one_target
    assert not result.has_one_start
    with pytest.raises(bertini.InvalidOperation, match="ended on different targets"):
        result.parameters
    with pytest.raises(bertini.InvalidOperation, match="ended on different targets"):
        result.target_system
    with pytest.raises(bertini.InvalidOperation, match="different start values"):
        result.start_parameters
    with pytest.raises(bertini.InvalidOperation):
        result.moved_parameters
    with pytest.raises(bertini.InvalidOperation):
        result.adaptive_precision_bounds
    assert result.gamma == 'none'
    assert len(result.run_id) == 16
    # the usual readings of a result do not need one target
    assert 'path' in str(result.report)
    assert np.asarray(result.solutions).shape == (3, 2)
    assert _is_near(result.paths[1].tracks.endgame.endpoint, -4, -3)
    assert result.paths[1].tracks.pre_endgame.endpoint is not None


def test_a_dict_beside_a_list_is_the_same_for_every_path(roots):
    solver, s, b, _ = roots
    points = [_point(2, 2), _point(-2, -2)]
    result = solver.solve(points, start_parameters={s: 4, b: 0}, target_parameters=[{s: 9}, {s: 16}])
    assert _is_near(result.paths[0].endpoint, 3, 3)
    assert _is_near(result.paths[1].endpoint, -4, -4)
    assert result.has_one_start and not result.has_one_target
    assert str(result.start_parameters[s]) == '4'

    to_one = solver.solve([_point(2, 2), _point(-3, -2)], start_parameters=[{s: 4, b: 0}, {s: 9, b: 1}],
                          target_parameters={s: 16, b: 0})
    assert to_one.has_one_target and not to_one.has_one_start
    assert str(to_one.parameters[s]) == '16'
    assert _is_near(to_one.paths[0].endpoint, 4, 4)
    assert _is_near(to_one.paths[1].endpoint, -4, -4)


def test_a_result_gives_the_start_values_of_every_path_and_each_goes_to_its_own_target(roots):
    solver, s, b, generic = roots
    result = solver.solve(generic, target_parameters=[{s: 9}, {s: 16}])
    assert result.num_paths == 2
    for path, root in zip(result.paths, (3, 4)):
        assert str(path.start_parameters[s]) == '4'
        assert abs(abs(complex(np.asarray(path.endpoint, dtype=complex)[0])) - root) < 1e-9
        assert path.start.run_id == generic.run_id
    with pytest.raises(TypeError, match="knows the values it was solved at"):
        solver.solve(generic, start_parameters=[{s: 4, b: 0}, {s: 4, b: 0}], target_parameters=[{s: 9}, {s: 16}])


def test_endpoints_of_one_target_are_one_solution_and_two_targets_are_never_mixed(roots):
    solver, s, b, _ = roots
    # paths 0 and 1 to the double root (0, 0) of s = 0, b = 0; paths 2 and 3, from different
    # members, to (3, 3) on the target s = 9, b = 0, which one names in part and the other whole
    points = [_point(2, 2), _point(-2, -2), _point(2, 2), _point(5, 3)]
    start = [{s: 4, b: 0}, {s: 4, b: 0}, {s: 4, b: 0}, {s: 25, b: -2}]
    target = [{s: 0}, {s: 0}, {s: 9}, {s: 9, b: 0}]
    result = solver.solve(points, start_parameters=start, target_parameters=target,
                          settings={'zero_dim': {'endgame': 'cauchy'}})
    assert len(result.solutions) == 2
    assert result.paths[0].solution.index == result.paths[1].solution.index
    assert result.paths[0].solution.multiplicity == 2
    assert result.paths[2].solution.index == result.paths[3].solution.index
    assert not result.has_one_target


def test_values_that_do_not_fit_are_refused_before_any_path_is_tracked(roots):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    with pytest.raises(ValueError, match="3 start points and 2 target values"):
        solver.solve(points, start_parameters=start, target_parameters=target[:2])
    with pytest.raises(ValueError, match="3 start points and 1 start values"):
        solver.solve(points, start_parameters=start[:1], target_parameters=target)
    with pytest.raises(TypeError, match="says the values at its target"):
        solver.solve(points, start_parameters=start)
    with pytest.raises(TypeError, match="given bare"):
        solver.solve(points, target_parameters=target)
    stands_still = [target[0], {s: 9}, target[2]]
    with pytest.raises(ValueError, match="path 1.*nothing moves"):
        solver.solve(points, start_parameters=start, target_parameters=stands_still)
    # and after the refusals the solver solves
    result = solver.solve(points, start_parameters=start, target_parameters=target)
    assert _is_near(result.paths[2].endpoint, 6, 11)


def test_it_takes_settings_and_settings_per_path(roots):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    as_the_solver_says = solver.solve(points, start_parameters=start, target_parameters=target)
    with_cauchy_on_one = solver.solve(points, start_parameters=start, target_parameters=target,
                                      settings_per_path=[({'zero_dim': {'endgame': 'cauchy'}}, [1])])
    assert as_the_solver_says.paths[0].metadata == with_cauchy_on_one.paths[0].metadata
    assert as_the_solver_says.paths[1].metadata.endgame != with_cauchy_on_one.paths[1].metadata.endgame
    assert _is_near(with_cauchy_on_one.paths[1].endpoint, -4, -3)


def _endpoints(result):
    """Every path's endpoint in the solver's coordinates, digit for digit."""
    return [[str(c) for c in path.endpoint_internal_coordinates] for path in result.paths]


def test_it_is_recorded_and_asked_again_it_recalls_every_path(roots, tmp_path):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    solver.record_to(str(tmp_path))
    result = solver.solve(points, start_parameters=start, target_parameters=target)
    assert result.directory is not None
    again = solver.solve(points, start_parameters=start, target_parameters=target)
    assert again.run_id == result.run_id
    assert result.num_paths_recalled == 0 and again.num_paths_recalled == 3
    assert _endpoints(again) == _endpoints(result)
    assert [p.metadata for p in again.paths] == [p.metadata for p in result.paths]


def test_recording_changes_neither_its_bits_nor_its_run_id(roots, tmp_path):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    off = solver.solve(points, start_parameters=start, target_parameters=target)
    solver.record_to(str(tmp_path))
    on = solver.solve(points, start_parameters=start, target_parameters=target)
    assert off.directory is None and on.directory is not None
    assert on.run_id == off.run_id
    assert _endpoints(on) == _endpoints(off)


def test_its_runs_file_is_read_with_json_alone(roots, tmp_path):
    import json
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    solver.record_to(str(tmp_path))
    result = solver.solve(points, start_parameters=start, target_parameters=target)
    run_file = tmp_path / 'runs' / result.run_id[:2] / (result.run_id + '.jsonl')
    lines = [json.loads(line) for line in run_file.read_text().splitlines()]
    sets = [line['values']['symbols'] for line in lines if line['kind'] == 'parameter_values']
    homotopies = [line for line in lines if line['kind'] == 'homotopy']
    assert len(homotopies) == 3
    # each path's values, by name, are what it was given: a target names what moves, and what it
    # does not name is held at its start value
    for path, homotopy in enumerate(homotopies):
        at_the_start = sets[homotopy['start_values']]
        at_the_target = sets[homotopy['target_values']]
        assert {name: Fraction(value[0]) for name, value in at_the_start.items()} == \
            {str(p): Fraction(v) for p, v in start[path].items()}
        expected = {str(p): Fraction(v) for p, v in start[path].items()}
        expected.update({str(p): Fraction(v) for p, v in target[path].items()})
        assert {name: Fraction(value[0]) for name, value in at_the_target.items()} == expected


def test_retrack_tracks_it_again_to_the_same_bits(roots, tmp_path):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    solver.record_to(str(tmp_path))
    result = solver.solve(points, start_parameters=start, target_parameters=target)
    again = bertini.records.retrack(result)
    assert again.directory is None
    assert _endpoints(again) == _endpoints(result)
    assert [p.metadata for p in again.paths] == [p.metadata for p in result.paths]
    assert str(again.paths[1].start_parameters[s]) == '9'
    assert again.gamma == result.gamma


def test_a_solve_from_its_recorded_endpoints_needs_no_start_values(roots, tmp_path):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    solver.record_to(str(tmp_path))
    result = solver.solve(points, start_parameters=start, target_parameters=target)
    endpoints = bertini.recorded_endpoints(result.run_id, directory=str(tmp_path))
    assert [str(e.parameters[s]) for e in endpoints] == ['9', '16', '36']
    onwards = solver.solve(endpoints, target_parameters={s: 49})
    assert [str(p.start_parameters[s]) for p in onwards.paths] == ['9', '16', '36']
    assert _is_near(onwards.paths[0].endpoint, 7, 7)
    assert _is_near(onwards.paths[2].endpoint, 7, 12)


def test_it_does_not_run_on_a_group_of_processes(roots):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    with pytest.raises(TypeError, match="runs on threads"):
        solver.solve(points, start_parameters=start, target_parameters=target, communicator=object())


def test_a_result_with_more_than_one_target_is_not_a_start(roots):
    solver, s, b, _ = roots
    points, start, target = _three_paths(s, b)
    result = solver.solve(points, start_parameters=start, target_parameters=target)
    with pytest.raises(bertini.InvalidOperation, match="ended on different targets"):
        solver.solve(result, target_parameters={s: 49})
    # its solutions with their own values are: one way, a list for each
    again = solver.solve([np.asarray(sol) for sol in result.solutions],
                         start_parameters=[sol.parameters for sol in result.solutions],
                         target_parameters={s: 49, b: 0})
    assert again.has_one_target
    assert sorted(round(abs(complex(np.asarray(p.endpoint, dtype=complex)[0]))) for p in again.paths) == [7, 7, 7]


def test_postprocessing_again_keeps_the_targets_apart():
    """Two members that share a solution: x^2 - s and y - x - b*(x - 3) have (3, 3) at s = 9 for every b."""
    x, y, s, b = bertini.variables(['x', 'y', 's', 'b'])
    family = (bertini.System().add_variable_group([x, y]).add_parameter(s).add_parameter(b)
              .add_function(x**2 - s).add_function(y - x - b*(x - 3)))
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    result = solver.solve([_point(2, 1), _point(2, 1)], start_parameters={s: 4, b: 1},
                          target_parameters=[{s: 9, b: 2}, {s: 9, b: 5}])
    assert _is_near(result.paths[0].endpoint, 3, 3) and _is_near(result.paths[1].endpoint, 3, 3)
    assert len(result.solutions) == 2
    again = bertini.postprocess_endgame(result, {'post_processing': {'same_point_tolerance_multiplier': 1e6}})
    assert len(again.solutions) == 2
    assert str(again.solutions[1].parameters[b]) == '5'
