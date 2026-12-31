# This file is part of Bertini 2.
#
# python/test/zero_dim/results_leave_the_solver_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/zero_dim/results_leave_the_solver_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/zero_dim/results_leave_the_solver_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""A solve returns a ZeroDimResult, and the solver keeps none of it.

The result owns what the solve found: it works after the solver is gone, and a second solve on the
same solver makes a second result.  What a solve that did not return had found is the solver's
``partial_result``.  The result has two collections, ``result.solutions`` and ``result.paths``, and an
index always means one thing: a solution's place in ``result.solutions``, a path's start point.  A view
of either holds the same objects, fewer of them, and never renumbers.
"""

import gc
import signal
import weakref

import numpy as np
import pytest

import bertini as pb
from bertini import ZeroDimSolver
from bertini.nag_algorithm import HomotopySolver

Code = pb.SuccessCode

# what a solver gave when it held the results of its solves
_SOLVER_ACCESSORS = ('all_solutions', 'solutions', 'finite_solutions', 'real_solutions', 'nonsingular_solutions',
                     'singular_solutions', 'infinite_solutions', 'nonsolutions', 'path_metadata', 'metadata_for',
                     'endgame_boundary_solutions', 'endgame_boundary_metadata', 'report', 'num_paths_recalled',
                     'was_stopped_early', 'num_paths_never_started', 'records_run_id', 'to_dataframe',
                     'paths', 'result')

# second spellings a result does not have
_REMOVED_FROM_THE_RESULT = ('all_solutions', 'finite_solutions', 'real_solutions', 'nonsingular_solutions',
                            'singular_solutions', 'infinite_solutions', 'nonsolutions', 'path_metadata',
                            'endgame_boundary_solutions', 'endgame_boundary_metadata', 'records_run_id',
                            'num_recalled', 'answer', 'from_solver', 'solver')


def _a_double_root_and_paths_to_infinity():
    """A double root at (1, 1), a simple one at (-2, -1/2), and three paths to infinity."""
    pb.random.set_random_seed(7)
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([(x - 1) ** 2 * (x + 2), x * y - 1])
    return ZeroDimSolver(system, mptype='double')


def _an_overdetermined_system():
    """Three equations in two variables, with the solutions (1, 1) and (-1, -1); squared up, it has nonsolutions."""
    pb.random.set_random_seed(11)
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([x * x + y * y - 2, x - y, x * y - 1])
    return ZeroDimSolver(system, mptype='double')


def _circle_system():
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([x ** 2 + y ** 2 - 1, (x - 1) ** 2 + y ** 2 - 1])
    return system


def _two_circles():
    return ZeroDimSolver(_circle_system(), mptype='double')


def _nine_paths():
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([x ** 3 - x, y ** 3 - y])
    solver = ZeroDimSolver(system)
    cfg = solver.get_config(pb.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = 1
    solver.set_config(cfg)
    return solver


@pytest.fixture(autouse=True)
def _no_ambient_records(monkeypatch):
    monkeypatch.setenv('BERTINI_RECORDS_DIR', 'none')    # or a second solve would recall the first


class _DoesAtPath(pb.nag_algorithm.observers.CustomObserver):
    """Does something once the n-th path has completed."""

    def __init__(self, n, what):
        super().__init__()
        self.n, self.what, self.completed, self.done = n, what, 0, False

    def Observe(self, event):
        if isinstance(event, pb.nag_algorithm.observers.PathComplete):
            self.completed += 1
            if self.completed >= self.n and not self.done:
                self.done = True
                self.what()


class _Raises(pb.nag_algorithm.observers.CustomObserver):
    def __init__(self, error, path):
        super().__init__()
        self.error, self.path = error, path

    def Observe(self, event):
        if type(event).__name__ == 'PathStarted' and event.path_index() == self.path:
            raise self.error


# --- the result outlives the solver, and is the solve's alone ---------------------------------

def test_a_result_works_after_its_solver_is_gone():
    solver = _two_circles()
    result = solver.solve(show_progress=False)
    expected = np.array(result.solutions)
    watch = weakref.ref(solver)

    del solver
    gc.collect()

    assert watch() is None                              # nothing in the result keeps the solver alive
    assert isinstance(result, pb.ZeroDimResult)
    assert len(result.solutions) == 2
    assert len(result.paths) == result.num_paths == 4
    assert np.array_equal(np.array(result.solutions), expected)
    assert len(result.paths.metadata) == 4
    assert result.report.num_finite_solutions == 2
    assert result.target_system.num_variables() == 3            # two variables and the homogenizing one
    assert result.paths[0].metadata.path_index == 0
    assert result.solutions[1].paths[0].solution.index == 1


def test_a_path_keeps_its_result_and_not_its_solver_alive():
    solver = _two_circles()
    path = solver.solve(show_progress=False).solutions[0].paths[0]
    watch = weakref.ref(solver)

    del solver
    gc.collect()

    assert watch() is None
    assert path.metadata.path_index == path.index
    assert path.endpoint.shape == (2,)
    assert path.solution.index == 0


def test_a_solution_keeps_its_result_alive():
    solver = _two_circles()
    solution = solver.solve(show_progress=False).solutions[0]
    del solver
    gc.collect()
    assert solution.index == 0
    assert [path.index for path in solution.paths] == [solution.paths[0].index]


def test_two_solves_on_one_solver_give_two_independent_results():
    solver = _nine_paths()
    first = solver.solve(show_progress=False)
    assert len(first.solutions) == 9
    first_endpoints = [np.array(p) for p in first.paths.endpoints]

    solver.set_paths_to_track([4])                      # the second solve tracks one path
    second = solver.solve(show_progress=False)

    assert second is not first
    assert second.paths[4].metadata.endgame.success_code == Code.Success
    assert all(path.metadata.pre_endgame.success_code == Code.NotSelected for path in second.paths if path.index != 4)
    assert len(second.solutions) == 1
    # the first is what it was
    assert len(first.solutions) == 9
    assert all(np.array_equal(np.array(p), q) for p, q in zip(first.paths.endpoints, first_endpoints))
    assert all(m.endgame.success_code == Code.Success for m in first.paths.metadata)


def test_the_solver_has_no_result_accessors():
    solver = _two_circles()
    solver.solve(show_progress=False)
    for name in _SOLVER_ACCESSORS:
        assert not hasattr(solver, name), name


def test_the_solver_has_no_result_accessors_whichever_solver_it_is():
    solver = _two_circles()
    holder = _a_homotopy_solver()
    for candidate in (solver, holder):
        for name in _SOLVER_ACCESSORS:
            assert not hasattr(candidate, name), name
        assert candidate.partial_result is None


def test_a_solver_says_what_it_is_and_nothing_about_solutions():
    solver = _two_circles()
    before = repr(solver)
    solver.solve(show_progress=False)
    assert repr(solver) == before
    assert 'solution' not in before and 'solved' not in before
    assert 'ZeroDimSolver' in before and 'double' in before and 'powerseries' in before


def test_paths_a_solve_was_told_not_to_track_are_not_selected_rather_than_never_started():
    solver = _nine_paths()
    solver.set_paths_to_track([4])
    result = solver.solve(show_progress=False)

    codes = [m.pre_endgame.success_code for m in result.paths.metadata]
    assert codes[4] == Code.Success
    assert all(code == Code.NotSelected for place, code in enumerate(codes) if place != 4)
    assert result.num_paths_never_started == 0
    assert not result.was_stopped_early
    assert len(result.paths.failed) == 0                # a path not selected did not fail

    report = result.report
    assert report.num_paths_not_selected == 8
    assert report.num_paths_tracked == 1
    assert report.num_finite_endpoints + report.num_infinite + report.num_failed == report.num_paths_tracked

    solver.set_paths_to_track([])                       # no restriction: every path is tracked
    everything = solver.solve(show_progress=False)
    assert all(m.pre_endgame.success_code == Code.Success for m in everything.paths.metadata)
    assert everything.report.num_paths_not_selected == 0


# --- a solve that did not return ----------------------------------------------------------------

def test_partial_result_is_none_until_a_solve_does_not_return():
    solver = _nine_paths()
    assert solver.partial_result is None
    result = solver.solve(show_progress=False)
    assert result.num_paths == 9
    assert solver.partial_result is None


def test_a_stop_asked_for_returns_a_result_that_says_so_and_leaves_no_partial_result():
    solver = _nine_paths()
    solver.add_observer(_DoesAtPath(3, pb.request_stop))
    result = solver.solve(show_progress=False)

    assert result.was_stopped_early
    assert result.num_paths_never_started > 0
    assert solver.partial_result is None


def test_an_error_during_a_solve_leaves_what_finished_as_the_partial_result():
    solver = _nine_paths()
    trouble = _Raises(ValueError('stop here'), path=4)
    solver.add_observer(trouble)
    with pytest.raises(ValueError, match='stop here'):
        solver.solve(show_progress=False)

    partial = solver.partial_result
    assert isinstance(partial, pb.ZeroDimResult)
    assert partial.was_stopped_early
    assert all(path.metadata.endgame.success_code == Code.Success for path in partial.paths[:4])
    assert len(partial.solutions) >= 4

    # the next solve begins by dropping it; the partial result is its own
    solver.remove_observer(trouble)
    result = solver.solve(show_progress=False)
    assert solver.partial_result is None
    assert len(result.solutions) == 9 and partial.was_stopped_early


def test_ctrl_c_during_a_solve_leaves_what_it_had_as_the_partial_result():
    solver = _nine_paths()
    solver.add_observer(_DoesAtPath(3, lambda: signal.raise_signal(signal.SIGINT)))
    with pytest.raises(KeyboardInterrupt):
        solver.solve(show_progress=False)

    partial = solver.partial_result
    assert isinstance(partial, pb.ZeroDimResult)
    assert partial.was_stopped_early
    assert len(partial.paths.metadata) == 9

    solver.solve(show_progress=False)
    assert solver.partial_result is None


def _a_homotopy_solver():
    x, t = pb.Variable('x'), pb.Variable('t')
    target = pb.System()
    target.add_variable_group([x])
    target.add_function(x ** 2 - 1)
    homotopy = pb.System()
    homotopy.add_variable_group([x])
    homotopy.add_path_variable(t)
    homotopy.add_function((x ** 2 - 1) * (1 - t) + (x ** 2 - 4) * t)
    return HomotopySolver(homotopy, target=target)


def test_a_homotopy_solver_has_a_partial_result_too():
    solver = _a_homotopy_solver()
    assert solver.partial_result is None
    solver.add_observer(_Raises(KeyError('from the observer'), path=1))
    with pytest.raises(KeyError):
        solver.solve([[2], [-2]], show_progress=False)
    assert isinstance(solver.partial_result, pb.ZeroDimResult)
    assert solver.partial_result.num_paths == 2


# --- one type, two collections -------------------------------------------------------------------

def test_every_way_to_solve_returns_a_zero_dim_result(tmp_path):
    solver = _a_double_root_and_paths_to_infinity()
    assert type(solver.solve(show_progress=False)) is pb.ZeroDimResult
    assert pb.ZeroDimResult is pb.records.ZeroDimResult

    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([(x - 1) ** 2 * (x + 2), x * y - 1])
    assert type(pb.solve(system, seed=3, show_progress=False)) is pb.ZeroDimResult
    recorded = pb.solve(system, seed=3, directory=str(tmp_path / 'records'), show_progress=False)
    assert type(recorded) is pb.ZeroDimResult and recorded.run_id
    assert type(pb.records.retrack(recorded, paths=[0])) is pb.ZeroDimResult


def test_a_result_is_read_through_its_solutions_and_its_paths():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    assert len(result.solutions) == 2
    assert [s.index for s in result.solutions] == [0, 1]
    assert result.solutions[-1] is result.solutions[1]
    assert result.solutions is result.solutions                 # one collection, asked for twice
    # the result itself has no length, no entries and no iteration: what is read is said
    with pytest.raises(TypeError, match='has no len'):
        len(result)
    with pytest.raises(TypeError, match='not iterable'):
        list(result)
    with pytest.raises(TypeError, match=r'result\.solutions\[0\] is a solution'):
        result[0]


def test_every_index_means_one_thing():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)

    assert [s.index for s in result.solutions] == list(range(len(result.solutions)))
    assert [path.index for path in result.paths] == list(range(result.num_paths))

    solution_views = [result.solutions.real, result.solutions.singular, result.solutions.nonsingular,
                      result.solutions.real.singular, result.solutions[1:]]
    for view in solution_views:
        for solution in view:
            assert solution is result.solutions[solution.index]
    path_views = [result.paths.infinite, result.paths.failed, result.paths.nonsolutions, result.paths[2:5],
                  result.solutions[1].paths]
    for view in path_views:
        for path in view:
            assert path == result.paths[path.index]
            assert path.metadata.path_index == path.index


def test_a_view_never_renumbers():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)

    singular = result.solutions.singular
    assert len(singular) == 1
    assert singular[0].index == 1 and singular[0] is result.solutions[1]

    infinite = result.paths.infinite
    assert len(infinite) == 3
    assert [path.index for path in infinite] != list(range(3))  # entry 0 of the view is not path 0's place
    assert [infinite[k].index for k in range(3)] == [path.index for path in infinite]
    assert infinite[-1] == infinite[2]

    assert [path.index for path in result.paths[3:]] == [3, 4, 5]


def test_views_of_solutions_combine_and_views_of_paths_do_not_overlap():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    solutions = result.solutions

    assert [s.index for s in solutions.real.singular] == [s.index for s in solutions if s.is_real and s.is_singular]
    assert len(solutions.singular) + len(solutions.nonsingular) == len(solutions)
    assert len(solutions.singular.nonsingular) == 0
    assert len(solutions.real) + len(solutions.nonreal) == len(solutions)
    assert len(solutions.real.nonreal) == 0
    assert [s.index for s in solutions.nonreal] == [s.index for s in solutions if not s.is_real]

    paths = result.paths
    assert len(paths.infinite.failed) == 0 and len(paths.infinite.nonsolutions) == 0
    assert [p.index for p in paths.infinite.infinite] == [p.index for p in paths.infinite]


def test_a_path_and_the_solution_it_ended_at_agree_with_each_other_and_with_the_multiplicity():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)

    assert [path.index for path in result.paths if path.solution is None] == \
        [path.index for path in result.paths.infinite]

    for path in result.paths:
        solution = path.solution
        if solution is None:
            continue
        assert np.array_equal(solution, result.solutions[solution.index])
        assert solution.index == result.solutions[solution.index].index
        assert path in solution.paths

    for solution in result.solutions:
        paths = solution.paths
        assert len(paths) == solution.multiplicity
        assert paths[0].metadata.solution.is_solution_representative  # the representative first
        assert [p.index for p in paths[1:]] == sorted(p.index for p in paths[1:])
        assert all(p.solution.index == solution.index for p in paths)
        assert all(p == result.paths[p.index] for p in paths)
    assert sorted(s.multiplicity for s in result.solutions) == [1, 2]
    assert sum(len(s.paths) for s in result.solutions) == 3


def test_an_endpoint_is_not_the_solution_it_ended_at():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    double_root = result.solutions.singular[0]
    representative, other = double_root.paths

    # the solution's coordinates are its representative's endpoint ...
    assert np.array_equal(np.asarray(double_root), np.asarray(representative.endpoint))
    # ... and the other path's endpoint is near it but its own
    assert not np.array_equal(np.asarray(representative.endpoint), np.asarray(other.endpoint))
    assert np.allclose(np.asarray(other.endpoint), np.asarray(double_root), atol=1e-6)
    assert other.solution.index == representative.solution.index == double_root.index
    assert type(other.endpoint) is pb.Point and not hasattr(other.endpoint, 'index')


def test_a_point_that_is_not_one_of_the_solutions_has_no_place():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    solution = result.solutions[0]

    derived = 2 * solution
    assert derived.index is None and derived.paths is None and derived.multiplicity is None
    free = pb.Solution(np.array([1.0, 1.0]))
    assert free.index is None and free.paths is None
    assert free.is_real is None and free.is_singular is None
    assert solution.index == 0 and solution.paths                  # while the solution itself still does


def test_a_solutions_provenance_names_its_representative_path(tmp_path):
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([(x - 1) ** 2 * (x + 2), x * y - 1])
    result = pb.solve(system, seed=3, directory=str(tmp_path / 'records'), show_progress=False)

    for solution in result.solutions:
        assert solution.provenance == {'run': result.run_id, 'index': solution.paths[0].index}
        assert solution.paths[0].solution.provenance == solution.provenance
    for path in result.paths:
        if path.endpoint is not None:
            assert path.endpoint.provenance == {'run': result.run_id, 'index': path.index}


# --- the views of the paths count what the report counts ----------------------------------------

def _check_the_path_views_agree_with_the_report(result):
    report = result.report
    assert len(result.paths.infinite) == report.num_infinite
    assert len(result.paths.failed) == report.num_failed
    assert len(result.paths.nonsolutions) == report.num_nonsolutions

    # every path is in exactly one of: ended at a solution, nonsolution, infinite, failed, not selected
    ended_at_a_solution = [p.index for p in result.paths if p.solution is not None]
    not_selected = [p.index for p in result.paths if p.metadata.endgame.success_code == Code.NotSelected]
    kinds = [ended_at_a_solution, [p.index for p in result.paths.nonsolutions],
             [p.index for p in result.paths.infinite], [p.index for p in result.paths.failed], not_selected]
    everything = [i for kind in kinds for i in kind]
    assert sorted(everything) == list(range(result.num_paths))
    assert len(ended_at_a_solution) == report.num_finite_endpoints
    assert len(not_selected) == report.num_paths_not_selected


def test_the_path_views_agree_with_the_report_on_paths_to_infinity():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    assert len(result.paths.infinite) == 3
    _check_the_path_views_agree_with_the_report(result)


def test_the_path_views_agree_with_the_report_on_nonsolutions():
    result = _an_overdetermined_system().solve(show_progress=False)
    assert len(result.solutions) == 2
    assert len(result.paths.nonsolutions) > 0
    assert all(path.metadata.solution.is_nonsolution and path.solution is None for path in result.paths.nonsolutions)
    _check_the_path_views_agree_with_the_report(result)


def test_the_path_views_agree_with_the_report_on_failed_paths():
    solver = _nine_paths()
    solver.add_observer(_DoesAtPath(3, pb.request_stop))
    result = solver.solve(show_progress=False)
    assert len(result.paths.failed) > 0
    _check_the_path_views_agree_with_the_report(result)


def test_the_path_views_agree_with_the_report_when_some_paths_were_not_selected():
    solver = _a_double_root_and_paths_to_infinity()
    solver.set_paths_to_track([0, 2, 3])
    result = solver.solve(show_progress=False)
    _check_the_path_views_agree_with_the_report(result)

    assert [p.index for p in result.paths.not_selected] == [1, 4, 5]
    assert len(result.paths.not_selected) == result.report.num_paths_not_selected
    assert repr(result.paths.not_selected) == '<3 not selected paths: indices 1, 4, 5>'
    assert len(ZeroDimSolver(_circle_system()).solve(show_progress=False).paths.not_selected) == 0


def test_every_path_is_in_exactly_one_view_or_ended_at_a_solution():
    solver = _a_double_root_and_paths_to_infinity()
    solver.set_paths_to_track([0, 2, 3])
    paths = solver.solve(show_progress=False).paths

    ended_at_a_solution = [p.index for p in paths if p.solution is not None]
    in_a_view = [p.index for view in (paths.infinite, paths.failed, paths.nonsolutions, paths.not_selected) for p in view]
    assert sorted(ended_at_a_solution + in_a_view) == list(range(len(paths)))


# --- points, columns and arrays ---------------------------------------------------------------------

def test_numpy_array_of_the_solutions_has_one_row_for_each():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    rows = np.array(result.solutions)
    assert rows.shape == (2, 2) and rows.dtype == np.dtype(complex)
    assert all(np.array_equal(rows[k], np.asarray(result.solutions[k])) for k in range(2))
    assert np.array(result.solutions.singular).shape == (1, 2)
    assert np.array(result.solutions.singular.nonsingular).shape == (0, 2)

    mp_result = ZeroDimSolver(_circle_system()).solve(show_progress=False)       # adaptive precision
    mp_rows = np.array(mp_result.solutions)
    assert mp_rows.shape == (2, 2) and mp_rows.dtype == np.dtype(pb.complex_mp)
    assert np.array(mp_result.solutions.singular).dtype == np.dtype(pb.complex_mp)


def _two_groups():
    """x in one variable group and y in another: x^2 = 1 and y^2 = 4, four solutions."""
    x, y = pb.variables(['x', 'y'])
    group_of_x, group_of_y = pb.VariableGroup([x]), pb.VariableGroup([y])
    system = pb.System()
    system.add_variable_group(group_of_x)
    system.add_variable_group(group_of_y)
    system.add_functions([x * x - 1, y * y - 4])
    return ZeroDimSolver(system, mptype='double'), group_of_x, group_of_y


def test_a_points_group_is_what_the_system_gives_as_that_groups_coordinates():
    solver, group_of_x, group_of_y = _two_groups()
    result = solver.solve(show_progress=False)
    assert len(result.solutions) == 4

    for solution in result.solutions:
        point = np.asarray(solution)
        assert np.array_equal(solution.group(0), result.target_system.coordinates_of(point, 0))
        assert np.array_equal(solution.group(group_of_y), result.target_system.coordinates_of(point, 1))
        assert np.array_equal(solution.group(0), point[:1]) and np.array_equal(solution.group(1), point[1:])
    for path in result.paths:
        assert np.array_equal(path.endpoint.group(group_of_x), np.asarray(path.endpoint)[:1])

    with pytest.raises(ValueError, match='coordinates_of'):
        pb.Point(np.array([1.0, 2.0])).group(0)
    with pytest.raises(ValueError, match='coordinates_of'):
        (2 * result.solutions[0]).group(0)


def test_the_whole_columns_of_the_paths():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)

    endpoints = result.paths.endpoints
    assert len(endpoints) == result.num_paths
    for path, endpoint in zip(result.paths, endpoints):
        if path.endpoint is None:
            assert endpoint is None
        else:
            assert isinstance(endpoint, pb.Point) and np.array_equal(endpoint, path.endpoint)
    assert all(endpoint is None for endpoint in result.paths.infinite.endpoints)

    assert [m.path_index for m in result.paths.metadata] == list(range(result.num_paths))
    double_root = result.solutions.singular[0]
    assert [m.path_index for m in double_root.paths.metadata] == [p.index for p in double_root.paths]
    assert len(double_root.paths.endpoints) == 2


def test_a_path_has_its_endpoint_in_both_coordinates_and_its_two_tracks():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    for path in result.paths:
        internal = path.endpoint_in_internal_coordinates
        if path.endpoint is None:
            assert internal is None
            assert path.tracks.endgame.endpoint is None
            continue
        assert len(internal) == 3                       # two variables and the homogenizing one
        assert np.allclose(result.target_system.dehomogenize_point(internal), np.asarray(path.endpoint))
        # Both tracks give their endpoint in both coordinates, as the path does.  The track to the
        # endgame boundary ended there; the endgame's track ended where the path did.
        pre_endgame, endgame = path.tracks.pre_endgame, path.tracks.endgame
        boundary = result._result.endgame_boundary_points()[path.index]
        assert np.array_equal(np.asarray(pre_endgame.endpoint_in_internal_coordinates), np.asarray(boundary))
        assert isinstance(pre_endgame.endpoint, pb.Point) and len(pre_endgame.endpoint) == 2
        assert np.allclose(np.asarray(pre_endgame.endpoint), result.target_system.dehomogenize_point(boundary))
        assert isinstance(endgame.endpoint, pb.Point)
        assert np.array_equal(np.asarray(endgame.endpoint), np.asarray(path.endpoint))
        assert np.array_equal(np.asarray(endgame.endpoint_in_internal_coordinates), np.asarray(internal))
        assert path.tracks.pre_endgame.metadata.success_code == path.metadata.pre_endgame.success_code
        assert path.tracks.endgame.metadata.success_code == path.metadata.endgame.success_code
        assert path.tracks.pre_endgame.index == path.tracks.endgame.index == path.index
    assert all(path.was_tracked for path in result.paths)
    assert not hasattr(result.paths[0], 'endgame_boundary')    # the point is the pre-endgame track's endpoint


def test_paths_are_equal_when_they_are_the_same_path_of_the_same_result():
    solver = _a_double_root_and_paths_to_infinity()
    first, second = solver.solve(show_progress=False), solver.solve(show_progress=False)
    assert first.paths[2] == first.paths[2] and hash(first.paths[2]) == hash(first.paths[2])
    assert first.paths[2] != first.paths[3]
    assert first.paths[2] != second.paths[2]
    assert len({path for path in first.paths} | {path for path in first.paths}) == first.num_paths


# --- facts and methods ------------------------------------------------------------------------------

def test_the_facts_about_the_solve_are_attributes():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    assert result.num_paths == 6 and type(result.num_paths) is int
    assert result.num_paths_recalled == 0 and type(result.num_paths_recalled) is int
    assert result.num_paths_never_started == 0 and type(result.num_paths_never_started) is int
    assert result.was_stopped_early is False
    assert len(result.run_id) == 16 and result.directory is None
    assert result.report.num_paths_tracked == 6
    assert result.midpath_check.passed
    assert result.target_system.num_variables() == 3
    assert 0 < result.default_point_match_tolerance <= result.same_point_tolerance


def test_metadata_for_and_to_dataframe_are_the_methods():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    double_root = result.solutions.singular[0]
    assert result.metadata_for(double_root).solution.multiplicity == 2
    assert len(result.metadata_for(double_root, coincident=True)) == 2
    assert result.metadata_for(double_root, tol=0.0).path_index == double_root.paths[0].index
    internal = double_root.paths[0].endpoint_in_internal_coordinates
    assert result.metadata_for(internal, user_coords=False).path_index == double_root.paths[0].index
    with pytest.raises(Exception, match='no solution matches'):
        result.metadata_for(np.array([5.0 + 0j, 5.0 + 0j]))

    pandas = pytest.importorskip('pandas')
    frame = result.to_dataframe()
    assert isinstance(frame, pandas.DataFrame) and len(frame) == 2
    assert len(result.to_dataframe(merge_multiplicities=False)) == 3
    assert len(result.to_dataframe(omit_infinite=False, merge_multiplicities=False)) == 6


def test_the_removed_names_are_gone():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    for name in _REMOVED_FROM_THE_RESULT:
        assert not hasattr(result, name), name
    assert not callable(result.solutions)
    for name in ('num_paths', 'num_paths_recalled', 'num_paths_never_started', 'was_stopped_early', 'run_id',
                 'report', 'midpath_check', 'default_point_match_tolerance', 'same_point_tolerance'):
        assert not callable(getattr(result, name)), name
    assert not hasattr(pb, 'SolveResult') and not hasattr(pb.records, 'SolveResult')
    assert not hasattr(pb.records, '_SolutionList')
    assert not any(hasattr(result.paths, name) for name in ('at_infinity', 'finite'))


def test_an_entry_past_the_last_is_an_index_error_that_says_what_to_do():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    with pytest.raises(IndexError, match='there are 2 solutions, entries 0 to 1'):
        result.solutions[2]
    with pytest.raises(TypeError, match=r"result\.solutions\[5\] is a solution, and result\.paths\[5\] is a path"):
        result[5]
    with pytest.raises(TypeError, match='not iterable'):
        iter(result)
    with pytest.raises(TypeError, match='has no len'):
        len(result)
    with pytest.raises(IndexError, match=r'there are 6 paths, entries 0 to 5'):
        result.paths[6]
    with pytest.raises(IndexError, match=r'this view, which holds 1 singular solution, entry 0.*result\.solutions\[index\]'):
        result.solutions.singular[1]
    with pytest.raises(IndexError, match=r'3 infinite paths.*result\.paths\[index\]'):
        result.paths.infinite[3]
    with pytest.raises(IndexError, match=r'there is no entry 0 in this view, which holds 0 failed paths\.'):
        result.paths.failed[0]
    with pytest.raises(IndexError, match=r'there is no entry 3 in this view.*result\.paths\[index\]'):
        result.paths[:3][3]
    with pytest.raises(TypeError, match='an integer or a slice'):
        result.solutions['first']


def test_what_a_result_and_its_parts_print():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    assert repr(result) == 'ZeroDimResult(2 solutions)'
    assert repr(result.solutions) == '<2 solutions>'
    assert repr(result.solutions.singular) == '<1 singular solution: index 1>'
    assert repr(result.solutions.real) == '<2 real solutions>'
    assert repr(result.paths) == '<6 paths>'
    infinite = [path.index for path in result.paths.infinite]
    assert repr(result.paths.infinite) == '<3 infinite paths: indices {}>'.format(', '.join(map(str, infinite)))
    assert repr(result.paths.failed) == '<0 failed paths>'
    double_root = result.solutions.singular[0]
    assert repr(double_root.paths) == '<2 paths ending at solution 1: indices {}, {}>'.format(
        *[path.index for path in double_root.paths])
    assert repr(result.paths[infinite[0]]) == '<path {}: ended at infinity>'.format(infinite[0])
    assert repr(double_root.paths[1]) == '<path {}: ended at solution 1>'.format(double_root.paths[1].index)


# --- the completion event -----------------------------------------------------------------------

def test_the_completion_event_gives_a_result_that_is_still_readable_after_the_solve_returned():
    solver = _a_double_root_and_paths_to_infinity()
    heard = []

    class Completes(pb.nag_algorithm.observers.CustomObserver):
        def Observe(self, event):
            if isinstance(event, pb.nag_algorithm.observers.AlgorithmComplete):
                heard.append((event.result(), type(event.solver()) is type(solver)))

    solver.add_observer(Completes())
    returned = solver.solve(show_progress=False)
    del solver
    gc.collect()

    (kept, solver_was_given), = heard
    assert solver_was_given
    assert type(kept) is pb.ZeroDimResult and kept is not returned
    assert kept.num_paths == returned.num_paths == 6
    assert np.array_equal(np.array(kept.solutions), np.array(returned.solutions))
    assert [path.index for path in kept.paths.infinite] == [path.index for path in returned.paths.infinite]
    assert kept.solutions[1].paths[1].solution.index == 1


def test_the_completion_event_of_a_solve_that_ends_on_an_error_has_no_result():
    solver = _nine_paths()
    results = []

    class Completes(pb.nag_algorithm.observers.CustomObserver):
        def Observe(self, event):
            if isinstance(event, pb.nag_algorithm.observers.AlgorithmComplete):
                results.append(event.result())

    solver.add_observer(Completes())
    solver.add_observer(_Raises(ValueError('stop'), path=2))
    with pytest.raises(ValueError):
        solver.solve(show_progress=False)
    assert results == [None]


def test_the_reports_solution_counts_are_counts_of_distinct_solutions():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    report = result.report

    assert report.num_finite_endpoints == 3                 # the double root has two paths
    assert report.num_finite_solutions == len(result.solutions) == 2
    assert report.num_real == len(result.solutions.real)
    assert report.num_singular == len(result.solutions.singular) == 1
    assert len(result.solutions.nonsingular) == report.num_finite_solutions - report.num_singular
    assert 'singular solutions  1' in str(report)
