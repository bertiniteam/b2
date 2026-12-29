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

"""A solve returns its result, and the solver keeps none of it.

``solve`` returns a ``SolveResult`` that owns what the solve computed: it works after the solver is
gone, and a second solve on the same solver makes a second result.  The solver has no result
accessors.  What a solve that did not return had computed is the solver's ``partial_result``.  A
path knows the solution it ended at, and a solution the paths that ended there.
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
_ACCESSORS = ('all_solutions', 'solutions', 'finite_solutions', 'real_solutions', 'nonsingular_solutions',
              'singular_solutions', 'infinite_solutions', 'nonsolutions', 'path_metadata', 'metadata_for',
              'endgame_boundary_solutions', 'endgame_boundary_metadata', 'report', 'num_paths_recalled',
              'was_stopped_early', 'num_paths_never_started', 'records_run_id', 'to_dataframe',
              'paths', 'result')


def _a_double_root_and_paths_to_infinity():
    """A double root at (1, 1), a simple one at (-2, -1/2), and three paths to infinity."""
    pb.random.set_random_seed(7)
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([(x - 1) ** 2 * (x + 2), x * y - 1])
    return ZeroDimSolver(system, mptype='double')


def _two_circles():
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([x ** 2 + y ** 2 - 1, (x - 1) ** 2 + y ** 2 - 1])
    return ZeroDimSolver(system, mptype='double')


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


# --- the result outlives the solver, and is the solve's alone ---------------------------------

def test_a_result_works_after_its_solver_is_gone():
    solver = _two_circles()
    result = solver.solve(show_progress=False)
    expected = [np.array(p) for p in result.finite_solutions()]
    watch = weakref.ref(solver)

    del solver
    gc.collect()

    assert watch() is None                              # nothing in the result keeps the solver alive
    assert isinstance(result, pb.SolveResult)
    assert len(result) == 2 and len(result.solutions) == 2
    assert len(result.all_solutions()) == result.num_paths() == 4
    assert all(np.allclose(np.array(p), q) for p, q in zip(result.finite_solutions(), expected))
    assert len(result.path_metadata()) == 4
    assert result.report().num_finite_solutions == 2
    assert result.target_system().num_variables() == 3          # two variables and the homogenizing one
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
    assert len(first) == 9
    first_points = [np.array(p) for p in first.all_solutions()]

    solver.set_paths_to_track([4])                      # the second solve tracks one path
    second = solver.solve(show_progress=False)

    assert second is not first
    assert second.path_metadata()[4].endgame_success_code == Code.Success
    assert all(m.pre_endgame_success_code == Code.NotSelected for k, m in enumerate(second.path_metadata()) if k != 4)
    assert len(second) == 1
    # the first is what it was
    assert len(first) == 9
    assert all(np.array_equal(np.array(p), q) for p, q in zip(first.all_solutions(), first_points))
    assert all(m.endgame_success_code == Code.Success for m in first.path_metadata())


def test_the_solver_has_no_result_accessors():
    solver = _two_circles()
    solver.solve(show_progress=False)
    for name in _ACCESSORS:
        assert not hasattr(solver, name), name
    assert not hasattr(pb.SolveResult, 'from_solver')
    assert not hasattr(pb.SolveResult, 'solver') and not hasattr(solver.solve(show_progress=False), '_solver')


def test_the_solver_has_no_result_accessors_whichever_solver_it_is():
    solver = _two_circles()
    holder = _a_homotopy_solver()
    for candidate in (solver, holder):
        for name in _ACCESSORS:
            assert not hasattr(candidate, name), name
        assert candidate.partial_result is None


def test_a_solver_says_what_it_is_and_nothing_about_solutions():
    solver = _two_circles()
    before = repr(solver)
    solver.solve(show_progress=False)
    assert repr(solver) == before
    assert 'solution' not in before and 'solved' not in before
    assert 'ZeroDimSolver' in before and 'double' in before and 'power-series' in before


def test_the_result_has_every_accessor_the_solver_had():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    assert len(result.solutions) == 2 == len(result.finite_solutions())
    assert len(result.solutions(real=False)) == 0       # called, solutions chooses by category
    assert len(result.solutions(infinite=True)) == len(result.finite_solutions()) + len(result.infinite_solutions())
    assert len(result.real_solutions()) == 2
    assert len(result.singular_solutions()) == 1 and len(result.nonsingular_solutions()) == 1
    assert len(result.finite_solutions(merge_multiplicities=False)) == 3
    assert len(result.infinite_solutions()) == 3 and result.nonsolutions() == []
    assert len(result.all_solutions()) == len(result.path_metadata()) == len(result.paths) == 6
    assert len(result.all_solutions(user_coords=False)[result.solutions[0].paths[0].index]) == 3
    assert result.metadata_for(result.finite_solutions()[0]).multiplicity in (1, 2)
    assert len(result.metadata_for(result.finite_solutions()[0], coincident=True)) >= 1
    assert result.default_point_match_tolerance() > 0 and result.same_point_tolerance() > 0
    assert result.endgame_boundary_metadata().passed
    assert len(result.endgame_boundary_solutions()) == 6
    assert result.num_paths() == 6 and result.num_paths_recalled() == 0 == result.num_recalled
    assert not result.was_stopped_early() and result.num_paths_never_started() == 0
    assert result.records_run_id() == result.run_id == ''
    assert result.answer.finite[0] is result[0] is result.solutions[0]


def test_paths_a_solve_was_told_not_to_track_are_not_selected_rather_than_never_started():
    solver = _nine_paths()
    solver.set_paths_to_track([4])
    result = solver.solve(show_progress=False)

    codes = [m.pre_endgame_success_code for m in result.path_metadata()]
    assert codes[4] == Code.Success
    assert all(code == Code.NotSelected for place, code in enumerate(codes) if place != 4)
    assert result.num_paths_never_started() == 0
    assert not result.was_stopped_early()

    report = result.report()
    assert report.num_paths_not_selected == 8
    assert report.num_paths_tracked == 1
    assert report.num_finite_endpoints + report.num_diverged + report.num_failed == report.num_paths_tracked

    solver.set_paths_to_track([])                       # no restriction: every path is tracked
    everything = solver.solve(show_progress=False)
    assert all(m.pre_endgame_success_code == Code.Success for m in everything.path_metadata())
    assert everything.report().num_paths_not_selected == 0


# --- a solve that did not return ----------------------------------------------------------------

class _Raises(pb.nag_algorithm.observers.CustomObserver):
    def __init__(self, error, path):
        super().__init__()
        self.error, self.path = error, path

    def Observe(self, event):
        if type(event).__name__ == 'PathStarted' and event.path_index() == self.path:
            raise self.error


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


def test_partial_result_is_none_until_a_solve_does_not_return():
    solver = _nine_paths()
    assert solver.partial_result is None
    result = solver.solve(show_progress=False)
    assert result.num_paths() == 9
    assert solver.partial_result is None


def test_a_stop_asked_for_returns_a_result_that_says_so_and_leaves_no_partial_result():
    solver = _nine_paths()
    solver.add_observer(_DoesAtPath(3, pb.request_stop))
    result = solver.solve(show_progress=False)

    assert result.was_stopped_early()
    assert result.num_paths_never_started() > 0
    assert solver.partial_result is None


def test_an_error_during_a_solve_leaves_what_finished_as_the_partial_result():
    solver = _nine_paths()
    trouble = _Raises(ValueError('stop here'), path=4)
    solver.add_observer(trouble)
    with pytest.raises(ValueError, match='stop here'):
        solver.solve(show_progress=False)

    partial = solver.partial_result
    assert isinstance(partial, pb.SolveResult)
    assert partial.was_stopped_early()
    assert all(m.endgame_success_code == Code.Success for m in list(partial.path_metadata())[:4])
    assert len(partial.finite_solutions()) >= 4

    # the next solve begins by dropping it; the partial result is its own
    solver.remove_observer(trouble)
    result = solver.solve(show_progress=False)
    assert solver.partial_result is None
    assert len(result) == 9 and partial.was_stopped_early()


def test_ctrl_c_during_a_solve_leaves_what_it_had_as_the_partial_result():
    solver = _nine_paths()
    solver.add_observer(_DoesAtPath(3, lambda: signal.raise_signal(signal.SIGINT)))
    with pytest.raises(KeyboardInterrupt):
        solver.solve(show_progress=False)

    partial = solver.partial_result
    assert isinstance(partial, pb.SolveResult)
    assert partial.was_stopped_early()
    assert len(partial.path_metadata()) == 9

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
    return HomotopySolver(homotopy, [[2], [-2]], target)


def test_a_homotopy_solver_has_a_partial_result_too():
    solver = _a_homotopy_solver()
    assert solver.partial_result is None
    solver.add_observer(_Raises(KeyError('from the observer'), path=1))
    with pytest.raises(KeyError):
        solver.solve(show_progress=False)
    assert isinstance(solver.partial_result, pb.SolveResult)
    assert solver.partial_result.num_paths() == 2


# --- the paths and the solutions know each other -----------------------------------------------

def test_a_path_knows_its_index_and_a_solution_its_place():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)

    assert [path.index for path in result.paths] == list(range(6))
    assert [solution.index for solution in result.solutions] == [0, 1]
    assert [solution.index for solution in result.answer.finite] == [0, 1]


def test_paths_and_solutions_agree_with_each_other_and_with_the_multiplicities():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    metadata = result.path_metadata()

    ended_at_infinity = [path for path in result.paths if path.solution is None]
    assert len(ended_at_infinity) == 3
    assert all(not metadata[path.index].is_finite for path in ended_at_infinity)

    for path in result.paths:
        solution = path.solution
        if solution is None:
            continue
        # the solution is the entry of result.solutions it ended at, and it names the path back
        assert np.array_equal(solution, result.solutions[solution.index])
        assert path.index in [p.index for p in solution.paths]
        assert np.allclose(np.array(solution), np.array(path.endpoint), atol=1e-6)

    for solution in result.solutions:
        paths = solution.paths
        multiplicity = metadata[paths[0].index].multiplicity
        assert len(paths) == multiplicity
        assert metadata[paths[0].index].multiplicity_representative       # the representative first
        assert [p.index for p in paths[1:]] == sorted(p.index for p in paths[1:])
        assert all(p.solution.index == solution.index for p in paths)
    assert sorted(len(solution.paths) for solution in result.solutions) == [1, 2]
    assert sum(len(solution.paths) for solution in result.solutions) == 3


def test_a_point_that_is_not_one_of_the_solutions_has_no_place():
    result = _a_double_root_and_paths_to_infinity().solve(show_progress=False)
    solution = result.solutions[0]

    derived = 2 * solution
    assert derived.index is None and derived.paths is None
    assert pb.Solution(np.array([1.0, 1.0])).index is None
    assert pb.Solution(np.array([1.0, 1.0])).paths is None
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


# --- the completion event ----------------------------------------------------------------------

def test_the_completion_event_carries_the_concrete_result():
    solver = _a_double_root_and_paths_to_infinity()
    heard = []

    class Completes(pb.nag_algorithm.observers.CustomObserver):
        def Observe(self, event):
            if isinstance(event, pb.nag_algorithm.observers.AlgorithmComplete):
                result = event.result()
                heard.append((type(result).__name__, result.num_paths(), len(result.finite_solutions()),
                              type(event.solver()) is type(solver)))

    solver.add_observer(Completes())
    returned = solver.solve(show_progress=False)

    assert heard == [('_ZeroDimResultDoublePrecision', 6, 2, True)]
    assert len(returned) == 2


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
