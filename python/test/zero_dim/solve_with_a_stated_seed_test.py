# This file is part of Bertini 2.
#
# python/test/zero_dim/solve_with_a_stated_seed_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option) any later version.
#
# python/test/zero_dim/solve_with_a_stated_seed_test.py is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# python/test/zero_dim/solve_with_a_stated_seed_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""A solver's solve with a stated seed, ``solver.solve(seed=k)``: it runs under exactly that seed and
derives none, as ``bertini.solve(system, seed=k)`` does, and leaves the master seed and the random
state as they were.  Solves asked different things under one stated seed draw the same: one start
system, one gamma and one patch for a ZeroDimSolver, one random gamma for a HomotopySolver.  That a
solve with a stated seed on a group of processes gives the bits of the serial one is in
python/test/parallel/test_mpi_zerodim.py."""

import json
from fractions import Fraction

import numpy as np

import bertini

SEED = 977


def _two_conics():
    """{x^2 + 3xy - 2y - 7, y^2 + xy - 4x - 11}: four paths, each to a nonsingular finite root."""
    x, y = bertini.variables(['x', 'y'])
    return (bertini.System().add_variable_group([x, y])
            .add_function(x**2 + 3*x*y - 2*y - 7).add_function(y**2 + x*y - 4*x - 11))


def _roots():
    """x^2 - s: the family, its parameter, and the solutions of its member at s = 4."""
    x, s = bertini.variables(['x', 's'])
    family = bertini.System().add_variable_group([x]).add_parameter(s).add_function(x**2 - s)
    generic = bertini.solve(family.specialize({s: Fraction(4)}), seed=1, show_progress=False)
    return family, s, generic


def _same_point(one, other):
    """Whether two points are the same to the last bit."""
    one, other = np.asarray(one), np.asarray(other)
    return one.shape == other.shape and bool((one == other).all())


SMALL_STEPS_IN_THE_ENDGAME = {'during_endgame': {'stepping': {'initial_step_size': '1/200', 'max_step_size': '1/200'}}}


def test_solves_with_other_settings_under_one_stated_seed_have_one_homotopy():
    bertini.random.set_random_seed(20270101)
    solver = bertini.ZeroDimSolver(_two_conics())
    plain = solver.solve(show_progress=False, seed=SEED)
    with_small_steps = solver.solve(show_progress=False, seed=SEED, settings=SMALL_STEPS_IN_THE_ENDGAME)
    assert with_small_steps.run_id != plain.run_id
    assert with_small_steps.start_system_digest == plain.start_system_digest
    assert with_small_steps.gamma == plain.gamma
    # the endgame's settings do not reach the track to the endgame boundary
    for before, after in zip(plain.paths, with_small_steps.paths):
        assert after.metadata.pre_endgame == before.metadata.pre_endgame
        assert _same_point(after.tracks.pre_endgame.endpoint_internal_coordinates,
                           before.tracks.pre_endgame.endpoint_internal_coordinates)

    # without a stated seed each solve derives its own, and builds its own start system
    derived = solver.solve(show_progress=False)
    derived_with_small_steps = solver.solve(show_progress=False, settings=SMALL_STEPS_IN_THE_ENDGAME)
    assert derived.start_system_digest != derived_with_small_steps.start_system_digest


def test_the_same_solve_with_a_stated_seed_is_the_same_run(tmp_path):
    bertini.random.set_random_seed(20270101)
    solver = bertini.ZeroDimSolver(_two_conics())
    first = solver.solve(show_progress=False, seed=SEED)
    bertini.random.set_random_seed(5)            # the master seed does not matter when the seed is stated
    again = solver.solve(show_progress=False, seed=SEED)
    assert again.run_id == first.run_id
    for one, other in zip(first.paths, again.paths):
        assert _same_point(one.endpoint_internal_coordinates, other.endpoint_internal_coordinates)

    recording = bertini.ZeroDimSolver(_two_conics())
    recording.record_to(str(tmp_path))
    recorded = recording.solve(show_progress=False, seed=SEED)
    assert recorded.run_id == first.run_id
    run_file = bertini.records._run_file(tmp_path, recorded.run_id)
    header = json.loads(run_file.read_text().splitlines()[0])
    assert header['ask']['seed'] == SEED


def test_the_master_seed_and_the_random_state_are_as_they_were_after_a_solve_with_a_stated_seed():
    bertini.random.set_random_seed(5)
    bertini.random.random_real()
    master, state = bertini.random.get_random_seed(), bertini.random.get_random_state()
    bertini.ZeroDimSolver(_two_conics()).solve(show_progress=False, seed=SEED)
    assert bertini.random.get_random_seed() == master
    assert bertini.random.get_random_state() == state

    family, s, generic = _roots()
    # the parameter homotopy draws its patch when it is made; the solve draws nothing from the thread
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
    master, state = bertini.random.get_random_seed(), bertini.random.get_random_state()
    solver.solve(generic, target_parameters={s: 9}, show_progress=False, seed=SEED)
    assert bertini.random.get_random_seed() == master
    assert bertini.random.get_random_state() == state


def test_bertini_solve_with_a_seed_is_a_solvers_solve_with_that_seed():
    system = _two_conics()
    bertini.random.set_random_seed(20270101)
    by_the_function = bertini.solve(system, seed=SEED, show_progress=False)
    by_the_solver = bertini.ZeroDimSolver(system).solve(show_progress=False, seed=SEED)
    assert by_the_solver.run_id == by_the_function.run_id
    for one, other in zip(by_the_function.paths, by_the_solver.paths):
        assert _same_point(one.endpoint_internal_coordinates, other.endpoint_internal_coordinates)


def test_a_parameter_homotopys_solves_to_two_targets_under_one_stated_seed_have_one_random_gamma():
    family, s, generic = _roots()
    bertini.random.set_random_seed(20270101)
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
    to_nine = solver.solve(generic, target_parameters={s: 9}, show_progress=False, seed=SEED)
    to_sixteen = solver.solve(generic, target_parameters={s: 16}, show_progress=False, seed=SEED)
    assert to_nine.run_id != to_sixteen.run_id
    assert to_nine.gamma == to_sixteen.gamma
    # each derives its own seed when none is stated, and draws its own gamma
    assert solver.solve(generic, target_parameters={s: 9}, show_progress=False).gamma != \
        solver.solve(generic, target_parameters={s: 16}, show_progress=False).gamma


def test_every_form_of_a_homotopy_solvers_solve_takes_a_seed():
    family, s, generic = _roots()
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
    from_a_result = solver.solve(generic, target_parameters={s: 9}, show_progress=False, seed=SEED)
    points = [np.array([2 + 0j]), np.array([-2 + 0j])]
    from_points = solver.solve(points, start_parameters={s: 4}, target_parameters={s: 9}, show_progress=False,
                               seed=SEED)
    with_values_for_each_path = solver.solve(points, start_parameters={s: 4}, target_parameters=[{s: 9}, {s: 16}],
                                             show_progress=False, seed=SEED)
    assert from_a_result.gamma == from_points.gamma == with_values_for_each_path.gamma
    assert len(with_values_for_each_path.solutions) == 2
