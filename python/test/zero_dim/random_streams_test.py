# This file is part of Bertini 2.
#
# python/test/zero_dim/random_streams_test.py is free software: you can redistribute it and/or
# modify it under the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later version.
#
# python/test/zero_dim/random_streams_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# python/test/zero_dim/random_streams_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""A random stream is named by what it is for (ADR-0130): a solve's seed comes from the master seed,
what is asked and how many times it was asked, and a path's streams from that seed and the path's
key, which a start point taken from a result carries."""

from fractions import Fraction

import numpy as np
import pytest

import bertini


@pytest.fixture
def circle_meets_hyperbola():
    """x^2 + y^2 - s and x*y - 1: four solutions for a generic s."""
    x, y, s = bertini.variables(['x', 'y', 's'])
    family = (bertini.System().add_variable_group([x, y]).add_parameter(s)
              .add_function(x**2 + y**2 - s).add_function(x*y - 1))
    return family, s


def endpoints(result):
    return [np.asarray(path.endpoint_internal_coordinates) for path in result.paths]


def same_paths(one, other, pairs):
    """Whether path i of one is path j of other, to the last bit, for each (i, j)."""
    ends_one, ends_other = endpoints(one), endpoints(other)
    return all((ends_one[i] == ends_other[j]).all()
               and one.paths[i].metadata.endgame.cycle_number == other.paths[j].metadata.endgame.cycle_number
               for i, j in pairs)


def test_the_same_script_with_recording_on_and_off_gives_the_same_bits_and_run_ids(circle_meets_hyperbola, tmp_path):
    family, s = circle_meets_hyperbola

    def script(directory):
        bertini.random.set_random_seed(101)
        generic = bertini.solve(family.specialize({s: Fraction(5, 2)}), directory=directory, show_progress=False)
        solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
        if directory is not None:
            solver.record_to(directory)
        here = solver.solve(generic, target_parameters={s: 9}, show_progress=False)
        return generic, here

    off = script(None)
    on = script(str(tmp_path / 'records'))
    assert off[1].directory is None and on[1].directory is not None
    for computed_off, computed_on in zip(off, on):
        assert computed_on.run_id == computed_off.run_id
        assert same_paths(computed_off, computed_on, [(k, k) for k in range(computed_off.num_paths)])


def test_a_solve_from_some_of_a_results_solutions_gives_their_paths_the_same_bits(circle_meets_hyperbola):
    family, s = circle_meets_hyperbola
    generic = bertini.solve(family.specialize({s: Fraction(5, 2)}), seed=3, show_progress=False)
    assert len(generic.solutions) == 4
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))

    bertini.random.set_random_seed(103)
    from_all = solver.solve(generic, target_parameters={s: 9}, show_progress=False)
    bertini.random.set_random_seed(103)
    from_some = solver.solve([generic.solutions[3], generic.solutions[1]], target_parameters={s: 9}, show_progress=False)

    assert str(from_all.gamma) == str(from_some.gamma)
    assert same_paths(from_all, from_some, [(3, 0), (1, 1)])
    assert from_some.paths[0].start.index == 3
    assert from_some.paths[0].random_stream_key == generic.solutions[3].paths[0].random_stream_key


def test_a_path_keeps_the_key_of_its_start_point(circle_meets_hyperbola):
    family, s = circle_meets_hyperbola
    generic = bertini.solve(family.specialize({s: Fraction(5, 2)}), seed=3, show_progress=False)
    assert [path.random_stream_key for path in generic.paths] == list(range(generic.num_paths))
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    here = solver.solve(generic.solutions[2:], target_parameters={s: 9}, show_progress=False)
    assert ([path.random_stream_key for path in here.paths]
            == [solution.paths[0].random_stream_key for solution in generic.solutions[2:]])


def test_two_systems_solved_in_either_order_each_get_the_same_result():
    x, y = bertini.variables(['x', 'y'])
    one = bertini.System().add_variable_group([x, y]).add_function(x**2 + y**2 - 1).add_function(x - y)
    other = bertini.System().add_variable_group([x, y]).add_function(x**2 - y**2 - 4).add_function(x*y - 1)

    bertini.random.set_random_seed(107)
    one_first = bertini.solve(one, show_progress=False)
    other_second = bertini.solve(other, show_progress=False)
    bertini.random.set_random_seed(107)
    other_first = bertini.solve(other, show_progress=False)
    one_second = bertini.solve(one, show_progress=False)

    assert one_first.run_id == one_second.run_id
    assert other_first.run_id == other_second.run_id
    assert same_paths(one_first, one_second, [(k, k) for k in range(one_first.num_paths)])
    assert same_paths(other_first, other_second, [(k, k) for k in range(other_first.num_paths)])


def test_the_same_system_solved_twice_under_one_master_seed_is_the_same_run():
    x, y = bertini.variables(['x', 'y'])
    system = bertini.System().add_variable_group([x, y]).add_function(x**2 + y**2 - 1).add_function(x - y)
    bertini.random.set_random_seed(109)
    first = bertini.solve(system, show_progress=False)
    second = bertini.solve(system, show_progress=False)
    assert first.run_id == second.run_id
    assert same_paths(first, second, [(k, k) for k in range(first.num_paths)])

    bertini.random.set_random_seed(110)
    assert bertini.solve(system, show_progress=False).run_id != first.run_id


def test_a_solve_given_a_seed_leaves_the_master_seed_and_the_state_as_they_were():
    x, y = bertini.variables(['x', 'y'])
    system = bertini.System().add_variable_group([x, y]).add_function(x**2 + y**2 - 1).add_function(x - y)
    bertini.random.set_random_seed(113)
    before = bertini.random.get_random_state()
    bertini.solve(system, seed=5, show_progress=False)
    assert bertini.random.get_random_seed() == 113
    assert bertini.random.get_random_state() == before
