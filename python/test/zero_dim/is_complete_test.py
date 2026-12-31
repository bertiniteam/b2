# This file is part of Bertini 2.
#
# python/test/zero_dim/is_complete_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later version.
#
# python/test/zero_dim/is_complete_test.py is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# python/test/zero_dim/is_complete_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""``result.is_complete``: whether every path of a solve was run and none failed, and no crossing
was left unresolved.

The definition, unresolved crossings included, is pinned in C++ (zero_dim.cpp,
is_complete_counts_failed_and_not_selected_paths_and_unresolved_crossings).  Here: a solve of each
kind, read through Python, where the result and its report always say the same."""

import bertini


def _two_solutions_and_two_paths_to_infinity():
    """{(x - 1)(x + 2), x y - 1}: four paths, two to the solutions (1, 1) and (-2, -1/2) and two to
    infinity."""
    x, y = bertini.variables(['x', 'y'])
    return bertini.System().add_variable_group([x, y]).add_function((x - 1) * (x + 2)).add_function(x * y - 1)


def _is_complete(result):
    """What the result says, after checking that its report says the same."""
    assert result.report.is_complete == result.is_complete
    return result.is_complete


class _StopAfterPaths(bertini.nag_algorithm.observers.CustomObserver):
    """Ask the solve to stop once ``n`` paths have completed."""

    def __init__(self, n):
        super().__init__()
        self.n = n
        self.completed = 0

    def Observe(self, event):
        if isinstance(event, bertini.nag_algorithm.observers.PathComplete):
            self.completed += 1
            if self.completed == self.n:
                bertini.request_stop()


def test_a_solve_whose_paths_went_to_infinity_or_to_solutions_is_complete():
    bertini.random.set_random_seed(20261231)
    result = bertini.ZeroDimSolver(_two_solutions_and_two_paths_to_infinity(), mptype='double').solve(show_progress=False)
    assert len(result.solutions) == 2
    assert len(result.paths.infinite) == 2
    assert _is_complete(result)


def test_a_solve_with_a_failed_path_is_not_complete():
    """With the endgame off, a path to a singular endpoint fails (ADR-0125)."""
    x, y = bertini.variables(['x', 'y'])
    double_root = bertini.System().add_variable_group([x, y]).add_function((x - 1)**2).add_function(y - 3)
    bertini.random.set_random_seed(20261231)
    result = bertini.ZeroDimSolver(double_root, endgame='none', mptype='double').solve(show_progress=False)
    assert len(result.paths.failed) > 0
    assert not _is_complete(result)


def test_a_solve_told_to_track_only_some_paths_is_not_complete():
    bertini.random.set_random_seed(20261231)
    solver = bertini.ZeroDimSolver(_two_solutions_and_two_paths_to_infinity(), mptype='double')
    solver.set_paths_to_track([2])
    result = solver.solve(show_progress=False)
    # nothing failed: the paths it was not told to track are what make it incomplete
    assert len(result.paths.failed) == 0
    assert len(result.paths.not_selected) == 3
    assert not _is_complete(result)


def test_a_stopped_solve_is_not_complete():
    x, y, z = bertini.variables(['x', 'y', 'z'])
    many_paths = (bertini.System().add_variable_group([x, y, z])
                  .add_function(x**4 + y**4 + z**4 + x*y*z - 1)
                  .add_function(x**4 - 2*y**4 + z**3 + x*y - 3)
                  .add_function(x**3*z + y**4 - z**4 + x + 2*y - 5))
    bertini.random.set_random_seed(20261231)
    solver = bertini.ZeroDimSolver(many_paths, mptype='double')
    solver.add_observer(_StopAfterPaths(2))
    result = solver.solve(show_progress=False)
    assert result.was_stopped_early
    assert not _is_complete(result)
