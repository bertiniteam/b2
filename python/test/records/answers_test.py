# This file is part of Bertini 2.
#
# python/test/records/answers_test.py is free software: you can redistribute it and/or
# modify it under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option) any later
# version.
#
# Bertini 2 is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY.
# See the GNU General Public License for more details.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license, as well as COPYING.

"""The answers of a recorded solve, the third part of its record: read with Python's json alone, and
every kind of line and field the run's two files have described in the directory's LINES.json; a
run's start points named in an earlier run's answers; recorded_solves; a chain recalled in another
order.  That a recall reads the answers, and that a recalled result equals the computed one in every
field, is pinned in C++ (parameter_homotopy_records.cpp, zero_dim_records.cpp)."""

import json
from pathlib import Path

import numpy as np
import pytest

import bertini


def _roots():
    """x^2 - s and y - x - b, whose solutions are (r, r + b) for the two square roots r of s."""
    x, y, s, b = bertini.variables(['x', 'y', 's', 'b'])
    family = (bertini.System().add_variable_group([x, y]).add_parameter(s).add_parameter(b)
              .add_function(x**2 - s).add_function(y - x - b))
    return family, s, b


def _solver(family, num_threads=None):
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'), mptype='double')
    if num_threads is not None:
        config = solver.get_config(bertini.nag_algorithm.ZeroDimConfig)
        config.num_threads = num_threads
        solver.set_config(config)
    return solver


def _start_points():
    return [np.array([2 + 0j, 2 + 0j]), np.array([-2 + 0j, -2 + 0j])]


@pytest.fixture
def recorded_sweep(tmp_path):
    """A solve of three targets from the two solutions at s = 4, b = 0, recorded: the run's file, and
    for each target's value of s, as the records write it, the points of its solutions as the result
    has them."""
    bertini.random.set_random_seed(31)
    family, s, b = _roots()
    solver = _solver(family)
    solver.record_to(str(tmp_path))
    targets = [9, 16, 25]
    result = solver.solve(_start_points() * 3, start_parameters={s: 4, b: 0},
                          target_parameters=[{s: t} for t in targets for _ in range(2)])
    expected = {}
    for solution in result.solutions:
        target = targets[solution.paths[0].index // 2]
        expected.setdefault(str(target), []).append([complex(c) for c in np.asarray(solution)])
    run_file = tmp_path / 'runs' / result.run_id[:2] / (result.run_id + '.jsonl')
    return run_file, expected


def test_a_runs_file_is_read_with_json_alone(recorded_sweep):
    run_file, expected = recorded_sweep
    # nothing of bertini from here on: the file and the standard library
    lines = [json.loads(line) for line in Path(run_file).read_text().splitlines()]
    header = lines[0]
    assert 'lines' not in header and header['lines_described_in'] == 'LINES.json'
    values = {line['place']: line['values'] for line in lines if line['kind'] == 'parameter_values'}
    last = max(k for k, line in enumerate(lines) if line['kind'] == 'answers')
    answers = lines[last]
    targets = [line for line in lines[last + 1:] if line['kind'] == 'target']
    assert len(targets) == answers['num_targets'] == 3
    assert answers['is_complete'] and answers['num_solutions'] == 6
    found = {}
    for target in targets:
        s_real, s_imaginary = values[target['parameter_values']]['symbols']['s']
        assert s_imaginary == '0'
        found[s_real] = [[complex(float(c[0]), float(c[1])) for c in solution['point']]
                         for solution in target['solutions']]
    assert found == expected                # to the last digit


def test_the_description_of_the_lines_says_every_kind_and_field_a_runs_files_have(recorded_sweep, tmp_path):
    run_file, _ = recorded_sweep
    # a solve of a system with no parameters, into the same directory, for the fields only it has
    x, y = bertini.variables(['x', 'y'])
    plain = bertini.System().add_variable_group([x, y]).add_function(x**2 + y**2 - 1).add_function(x - y)
    plain_result = bertini.solve(plain, directory=str(tmp_path), mptype='double', show_progress=False)
    plain_run_file = tmp_path / 'runs' / plain_result.run_id[:2] / (plain_result.run_id + '.jsonl')
    # and a refinement of a point near one of its solutions, whose one row has fields of its own
    refined = bertini.newton_refine(plain, [0.7, 0.7], tolerance=1e-25, directory=str(tmp_path))
    refinement_run_file = tmp_path / 'runs' / refined.run_id[:2] / (refined.run_id + '.jsonl')

    # nothing of bertini from here on: the files and the standard library
    description = json.loads((tmp_path / 'LINES.json').read_text())
    assert description['schema'] == 'b2rec/2'
    row_described_in = {'path': 'paths_file_row', 'refine': 'refinement_row'}
    for one_run_file in (Path(run_file), plain_run_file, refinement_run_file):
        lines = [json.loads(line) for line in one_run_file.read_text().splitlines()]
        assert lines[0]['lines_described_in'] == 'LINES.json'
        paths_file = one_run_file.with_name(one_run_file.name.replace('.jsonl', '.paths.jsonl'))
        paths_lines = [json.loads(line) for line in paths_file.read_text().splitlines()]
        for line in lines + paths_lines[:1]:
            described = description[line['kind']]['fields']
            for field in line:
                assert field == 'kind' or field in described, (line['kind'], field)
        described = description[row_described_in[paths_lines[0]['rows']]]['fields']
        for field in paths_lines[0]['fields']:
            stage = field.split('.')[0]
            assert field in described or stage + '.*' in described, field


def test_a_solve_from_a_recorded_runs_solutions_files_no_start_points(tmp_path):
    bertini.random.set_random_seed(32)
    family, s, b = _roots()
    solver = _solver(family)
    solver.record_to(str(tmp_path))
    first = solver.solve(_start_points(), start_parameters={s: 4, b: 0}, target_parameters={s: 9})
    second = solver.solve(first, target_parameters=[{s: 16}, {s: 25}])
    assert len(list((tmp_path / 'definitions' / 'start_points').rglob('*.json'))) == 1   # the first run's

    run_file = tmp_path / 'runs' / second.run_id[:2] / (second.run_id + '.jsonl')
    table = next(json.loads(line) for line in run_file.read_text().splitlines() if '"kind":"path_table"' in line)
    assert 'start_points' not in table
    # the doubles of the first run were given as multiprecision numbers, at the default precision
    assert table['start_points_came_from'] == {'kind': 'solutions_of_a_run', 'run': first.run_id,
                                               'digits': bertini.default_precision()}

    again = bertini.records.retrack(second.run_id, directory=str(tmp_path))
    assert again.num_paths == second.num_paths
    for path, path_again in zip(second.paths, again.paths):
        assert np.array_equal(np.asarray(path.endpoint), np.asarray(path_again.endpoint))
        assert path.metadata.pre_endgame.num_successful_steps == path_again.metadata.pre_endgame.num_successful_steps
        assert path.metadata.endgame.num_successful_steps == path_again.metadata.endgame.num_successful_steps

    # the provenance of a point of the second run walks through the first run's answers
    trail = bertini.provenance(second.solutions[0], directory=str(tmp_path))
    assert [hop['run'] for hop in trail if 'run' in hop] == [second.run_id, first.run_id]


def test_a_solve_of_many_targets_from_one_start_point_files_one_point(tmp_path):
    bertini.random.set_random_seed(33)
    family, s, b = _roots()
    solver = _solver(family)
    solver.record_to(str(tmp_path))
    point = _start_points()[0]
    solver.solve([point] * 6, start_parameters={s: 4, b: 0}, target_parameters=[{s: 9 + t} for t in range(6)])
    (filed,) = (tmp_path / 'definitions' / 'start_points').rglob('*.json')
    assert len(json.loads(filed.read_text())['points']) == 1


class _StopAfterPaths(bertini.nag_algorithm.observers.CustomObserver):
    """Asks the solve to stop once one path has completed."""

    def __init__(self):
        super().__init__()
        self.fired = False

    def Observe(self, event):
        if isinstance(event, bertini.nag_algorithm.observers.PathComplete) and not self.fired:
            self.fired = True
            bertini.request_stop()


def test_recorded_solves_finds_the_solves_of_one_family_and_says_which_are_complete(tmp_path):
    pytest.importorskip('pandas')
    bertini.random.set_random_seed(34)
    family, s, b = _roots()
    x, y, c = bertini.variables(['x', 'y', 'c'])
    other = (bertini.System().add_variable_group([x, y]).add_parameter(c)
             .add_function(x**2 - c).add_function(y - 2*x))

    solver = _solver(family)
    solver.record_to(str(tmp_path))
    done = [solver.solve(_start_points(), start_parameters={s: 4, b: 0}, target_parameters={s: t}) for t in (9, 16)]

    stopping = _solver(family, num_threads=1)
    stopping.record_to(str(tmp_path))
    stopping.add_observer(_StopAfterPaths())
    stopped = stopping.solve(_start_points() * 3, start_parameters={s: 4, b: 0},
                             target_parameters=[{s: 36}, {s: 36}, {s: 49}, {s: 49}, {s: 64}, {s: 64}])
    assert stopped.was_stopped_early

    other_solver = _solver(other)
    other_solver.record_to(str(tmp_path))
    other_solver.solve([np.array([1 + 0j, 2 + 0j]), np.array([-1 + 0j, -2 + 0j])],
                       start_parameters={c: 1}, target_parameters={c: 4})

    everything = bertini.recorded_solves(directory=str(tmp_path))
    assert len(everything) == 4
    of_the_family = bertini.recorded_solves(directory=str(tmp_path), family=family)
    assert set(of_the_family['run']) == {r.run_id for r in done} | {stopped.run_id}
    is_complete = dict(zip(of_the_family['run'], of_the_family['is_complete']))
    assert all(is_complete[r.run_id] for r in done)
    assert not is_complete[stopped.run_id]
    assert len(bertini.recorded_solves(directory=str(tmp_path), family=other)) == 1


def test_a_chain_asked_again_in_another_order_is_recalled(tmp_path):
    family, s, b = _roots()

    def first_link(solver):
        return solver.solve(_start_points(), start_parameters={s: 4, b: 0}, target_parameters={s: 9})

    bertini.random.set_random_seed(35)
    solver = _solver(family)
    solver.record_to(str(tmp_path))
    chain = [first_link(solver)]
    for target in (16, 25):
        chain.append(solver.solve(chain[-1], target_parameters={s: target}))

    # the same master seed, the last link first, each from the recorded solutions of the one before
    bertini.random.set_random_seed(35)
    solver = _solver(family)
    solver.record_to(str(tmp_path))
    asked_again = [solver.solve(bertini.recorded_solutions(chain[1].run_id, directory=str(tmp_path)),
                                target_parameters={s: 25}),
                   solver.solve(bertini.recorded_solutions(chain[0].run_id, directory=str(tmp_path)),
                                target_parameters={s: 16}),
                   first_link(solver)]
    for again, original in zip(asked_again, reversed(chain)):
        assert again.run_id == original.run_id
        assert again.num_paths_recalled == again.num_paths
