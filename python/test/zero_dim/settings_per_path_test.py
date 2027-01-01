# This file is part of Bertini 2.
#
# python/test/zero_dim/settings_per_path_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later version.
#
# python/test/zero_dim/settings_per_path_test.py is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# python/test/zero_dim/settings_per_path_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The settings a path runs with: what replaces the tracker's settings at the endgame boundary
(``during_endgame``), and the settings some paths of one solve are given in place of the solver's
(``solve(settings_per_path=...)``).

That a path given settings is that path to the last bit, on any number of threads and on a group
of processes, is pinned in C++ (settings_per_path.cpp, process_groups.cpp).  Here: the Python
surface."""

import copy
import pickle
from fractions import Fraction

import numpy as np
import pytest

import bertini
from bertini.tracking import Predictor


def _two_conics():
    """{x^2 + 3xy - 2y - 7, y^2 + xy - 4x - 11}: four paths, each to a nonsingular finite root."""
    x, y = bertini.variables(['x', 'y'])
    return (bertini.System().add_variable_group([x, y])
            .add_function(x**2 + 3*x*y - 2*y - 7).add_function(y**2 + x*y - 4*x - 11))


# The tests compare solves that are asked different things, which would derive seeds of their own,
# and a ZeroDimSolver builds its homotopy from its solve's seed: each compared solve states this
# seed, so they have one homotopy, and a path the settings do not reach is the same path.
SEED = 20261231


@pytest.fixture
def solver():
    """A solver of the two conics."""
    bertini.random.set_random_seed(20261231)
    return bertini.ZeroDimSolver(_two_conics())


def _same_point(one, other):
    """Whether two points are the same to the last bit."""
    one, other = np.asarray(one), np.asarray(other)
    return one.shape == other.shape and bool((one == other).all())


def _same_track_to_the_boundary(one, other):
    """Whether two paths have the same track to the endgame boundary: equal metadata of that stage,
    and the same point there to the last bit."""
    return (one.metadata.pre_endgame == other.metadata.pre_endgame
            and _same_point(one.tracks.pre_endgame.endpoint_internal_coordinates,
                            other.tracks.pre_endgame.endpoint_internal_coordinates))


def _same_path(one, other):
    """Whether two paths are the same path: equal metadata at every stage, and the same endpoint to
    the last bit."""
    return (one.metadata == other.metadata
            and _same_track_to_the_boundary(one, other)
            and _same_point(one.endpoint_internal_coordinates, other.endpoint_internal_coordinates))


def _is(value, exact):
    """Whether an exact setting, which reads as a multiprecision number, is this fraction."""
    return abs(float(value) - float(exact)) < 1e-15


# ---- during_endgame --------------------------------------------------------------------------

def test_during_endgame_is_a_config_of_the_solver_with_nothing_given(solver):
    assert 'during_endgame' in solver.config_names()
    during_endgame = solver.get_config('during_endgame')
    assert during_endgame.stepping is None
    assert during_endgame.newton is None
    assert during_endgame.predictor is None
    assert during_endgame == solver.get_settings()['during_endgame']


def test_fields_given_for_the_endgame_change_a_copy_of_the_solvers_own_config(solver):
    solver.set_settings({'newton': {'min_num_newton_iterations': 2, 'max_num_newton_iterations': 4}})
    solver.set_settings({'during_endgame': {'newton': {'max_num_newton_iterations': 5},
                                            'stepping': {'max_step_size': '1/200'},
                                            'predictor': Predictor.Euler}})
    during_endgame = solver.get_config('during_endgame')
    assert during_endgame.newton.max_num_newton_iterations == 5
    assert during_endgame.newton.min_num_newton_iterations == 2          # the solver's own, as it was
    assert _is(during_endgame.stepping.max_step_size, Fraction(1, 200))
    assert during_endgame.stepping.max_num_steps == solver.get_config('stepping').max_num_steps
    assert during_endgame.predictor == Predictor.Euler
    assert solver.get_config('newton').max_num_newton_iterations == 4     # the solver's own is untouched

    # a second dict changes the config already given, and None takes a member back
    solver.set_settings({'during_endgame': {'newton': {'min_num_newton_iterations': 3}, 'predictor': None}})
    during_endgame = solver.get_config('during_endgame')
    assert (during_endgame.newton.min_num_newton_iterations, during_endgame.newton.max_num_newton_iterations) == (3, 5)
    assert during_endgame.predictor is None


def test_a_predictor_set_by_name_alone_is_the_trackers(solver):
    solver.set(predictor=Predictor.RKCashKarp45)
    assert solver.get_config('tracker').predictor == Predictor.RKCashKarp45
    assert solver.get_config('during_endgame').predictor is None
    assert 'stepping' not in solver.get_settings(as_dict=True)      # the flat view has no member of during_endgame
    assert solver.get_settings(as_dict=True)['predictor'] == Predictor.RKCashKarp45


def test_a_member_takes_its_config_or_none(solver):
    during_endgame = solver.get_config('during_endgame')
    with pytest.raises(TypeError, match='stepping takes a SteppingConfig, or None'):
        during_endgame.stepping = 3
    with pytest.raises(TypeError, match='predictor takes a Predictor, or None'):
        during_endgame.predictor = 'Euler'


def test_during_endgame_copies_and_pickles(solver):
    solver.set_settings({'during_endgame': {'stepping': {'max_step_size': '1/200'}, 'predictor': Predictor.Euler}})
    during_endgame = solver.get_config('during_endgame')
    assert copy.deepcopy(during_endgame) == during_endgame
    assert pickle.loads(pickle.dumps(during_endgame)) == during_endgame
    assert _is(pickle.loads(pickle.dumps(during_endgame)).stepping.max_step_size, Fraction(1, 200))


def test_stepping_for_the_endgame_takes_effect_at_the_boundary_and_not_before(solver):
    as_before = solver.solve(show_progress=False, seed=SEED)
    digest_before = solver.settings_digest()

    solver.set_settings({'during_endgame': {'stepping': {'initial_step_size': '1/200', 'max_step_size': '1/200'}}})
    assert solver.settings_digest() != digest_before
    with_small_steps = solver.solve(show_progress=False, seed=SEED)
    assert with_small_steps.run_id != as_before.run_id
    for before, after in zip(as_before.paths, with_small_steps.paths):
        assert _same_track_to_the_boundary(after, before)
        assert after.metadata.endgame.num_successful_steps > before.metadata.endgame.num_successful_steps

    # for one solve only
    solver.set_settings({'during_endgame': {'stepping': None}})
    assert solver.settings_digest() == digest_before
    once = solver.solve(show_progress=False, seed=SEED,
                        settings={'during_endgame': {'stepping': {'max_step_size': '1/200'}}})
    assert solver.get_config('during_endgame').stepping is None
    assert once.run_id != as_before.run_id
    assert all(_same_path(a, b) for a, b in zip(as_before.paths, solver.solve(show_progress=False, seed=SEED).paths))


# ---- settings_per_path -----------------------------------------------------------------------

def test_paths_given_settings_run_with_them_and_the_others_do_not(solver):
    as_before = solver.solve(show_progress=False, seed=SEED)
    result = solver.solve(show_progress=False, seed=SEED, settings_per_path=[
        ({'stepping': {'initial_step_size': '1/200', 'max_step_size': '1/200'}}, [0, 3]),
        ({'tracker': {'max_path_wall_clock_duration': 1e-9}}, [2])])

    assert result.run_id != as_before.run_id
    assert _same_path(result.paths[1], as_before.paths[1])
    for index in (0, 3):
        assert result.paths[index].metadata.pre_endgame.num_successful_steps >= 180
        assert np.allclose(np.asarray(result.paths[index].endpoint, dtype=complex),
                           np.asarray(as_before.paths[index].endpoint, dtype=complex), rtol=0, atol=1e-8)
    cut = result.paths[2].metadata.pre_endgame
    assert cut.success_code == bertini.SuccessCode.WallClockLimitReached
    assert cut.wall_clock_limit_seconds == 1e-9
    assert result.paths[1].metadata.pre_endgame.wall_clock_limit_seconds == 0

    # they were that solve's only
    assert _is(solver.get_config('stepping').max_step_size, Fraction(1, 10))
    assert all(_same_path(a, b) for a, b in zip(as_before.paths, solver.solve(show_progress=False, seed=SEED).paths))


def test_which_paths_may_be_a_function_of_the_index(solver):
    all_cauchy = solver.solve(show_progress=False, seed=SEED, settings={'zero_dim': {'endgame': 'cauchy'}})
    all_power_series = solver.solve(show_progress=False, seed=SEED)
    mixed = solver.solve(show_progress=False, seed=SEED,
                         settings_per_path=[({'zero_dim': {'endgame': 'cauchy'}}, lambda index: index % 2 == 1)])
    for index in (0, 2):
        assert _same_path(mixed.paths[index], all_power_series.paths[index])
    for index in (1, 3):
        assert _same_path(mixed.paths[index], all_cauchy.paths[index])
    assert solver.get_config('zero_dim').endgame == 'powerseries'


def test_a_path_may_be_given_the_endgame_off_and_settings_for_its_endgame(solver):
    # what a power-series endgame passed through is heard by an observer
    solver.observe_paths(solver.observer_types.SampleSequenceCollector, name='samples', paths=[0, 2])
    result = solver.solve(show_progress=False, seed=SEED, settings_per_path=[
        ({'zero_dim': {'endgame': 'none'}}, [1]),
        ({'endgame': {'num_sample_points': 5}, 'during_endgame': {'predictor': Predictor.Euler}}, [2])])
    assert result.paths[1].metadata.endgame.cycle_number is None
    assert result.paths[0].metadata.endgame.cycle_number is not None

    def samples_beyond_approximations(path):
        """The endgame approximates from a window of samples: it computes window - 1 more samples
        than it makes approximations."""
        return path.observers.samples.num_samples() - len(path.observers.samples.approximations())

    assert samples_beyond_approximations(result.paths[2]) == samples_beyond_approximations(result.paths[0]) + 2
    assert len(result.solutions) == 4


def test_a_step_budget_that_cannot_reach_is_refused_for_the_path_it_was_given_to(solver):
    # The path's dict changes one field of the stepping config as it is for this solve, whose
    # steps are a fiftieth: 40 of them cover 4/5, and the endgame boundary is 9/10 away.
    with pytest.raises(ValueError, match='for path 1, the step settings cannot reach'):
        solver.solve(show_progress=False,
                     settings={'stepping': {'initial_step_size': '1/50', 'max_step_size': '1/50'}},
                     settings_per_path=[({'stepping': {'max_num_steps': 40}}, [1])])
    # the solve's own settings were taken back, though the solve was refused
    assert _is(solver.get_config('stepping').max_step_size, Fraction(1, 10))


def test_settings_per_path_that_do_not_fit_are_refused(solver):
    newton = {'newton': {'max_num_newton_iterations': 3}}
    with pytest.raises(IndexError, match='there is no path 4'):
        solver.solve(show_progress=False, settings_per_path=[(newton, [1, 4])])
    with pytest.raises(ValueError, match='two entries give path 1 its `newton`'):
        solver.solve(show_progress=False, settings_per_path=[(newton, [0, 1]), (newton, [1, 2])])
    with pytest.raises(KeyError, match="'post_processing' is not a config some paths can be given"):
        solver.solve(show_progress=False, settings_per_path=[({'post_processing': {'real_threshold': 1e-6}}, [0])])
    with pytest.raises(KeyError, match="Did you mean one of 'tolerances'"):
        solver.solve(show_progress=False, settings_per_path=[({'tolerance': {'newton_before_endgame': 1e-6}}, [0])])
    with pytest.raises(ValueError, match="only the endgame can be given to some paths"):
        solver.solve(show_progress=False, settings_per_path=[({'zero_dim': {'num_threads': 2}}, [0])])
    with pytest.raises(TypeError, match='a list of pairs'):
        solver.solve(show_progress=False, settings_per_path=[newton])
    with pytest.raises(TypeError, match='a list of path indices, or a function'):
        solver.solve(show_progress=False, settings_per_path=[(newton, 2)])
    with pytest.raises(AttributeError, match="no config field 'max_newton'"):
        solver.solve(show_progress=False, settings_per_path=[({'newton': {'max_newton': 3}}, [0])])


def test_a_bad_config_name_in_settings_leaves_the_solver_as_it_was(solver):
    before = solver.get_settings()
    with pytest.raises(KeyError):
        solver.solve(show_progress=False, settings={'endgame': {'final_tolerance': '1e-9'}, 'tolerance': {}})
    assert solver.get_settings() == before


def test_a_sweep_gives_its_paths_settings(tmp_path):
    x, s = bertini.variables(['x', 's'])
    family = bertini.System().add_variable_group([x]).add_parameter(s).add_function(x**2 - s)
    generic = bertini.solve(family.specialize({s: Fraction(4)}), seed=1)
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    plain = solver.solve(generic, target_parameters={s: 9}, show_progress=False)
    here = solver.solve(generic, target_parameters={s: 9}, show_progress=False,
                        settings_per_path=[({'stepping': {'initial_step_size': '1/200', 'max_step_size': '1/200'}},
                                            lambda index: index == 1)])
    assert _same_path(here.paths[0], plain.paths[0])
    assert here.paths[1].metadata.pre_endgame.num_successful_steps >= 180
    assert len(here.solutions) == 2


def test_a_recorded_run_with_settings_for_some_paths_is_tracked_again_with_them(tmp_path):
    directory = str(tmp_path / 'records')
    bertini.random.set_random_seed(20261231)
    solver = bertini.ZeroDimSolver(_two_conics())
    solver.record_to(directory)
    settings_per_path = [
        ({'stepping': {'initial_step_size': '1/200', 'max_step_size': '1/200'},
          'tolerances': {'newton_before_endgame': '1e-7'}}, [0]),
        ({'zero_dim': {'endgame': 'cauchy'}, 'tracker': {'predictor': Predictor.RKCashKarp45},
          'during_endgame': {'newton': {'max_num_newton_iterations': 3}, 'predictor': Predictor.RKF45}}, [1, 3])]
    result = solver.solve(show_progress=False,
                          settings={'during_endgame': {'stepping': {'max_step_size': '1/20'}}},
                          settings_per_path=settings_per_path)
    assert result.num_paths_recalled == 0

    # asked again, it is recalled; without the settings it is another run
    again = solver.solve(show_progress=False,
                         settings={'during_endgame': {'stepping': {'max_step_size': '1/20'}}},
                         settings_per_path=settings_per_path)
    assert again.run_id == result.run_id
    assert again.num_paths_recalled == 4
    assert solver.solve(show_progress=False).run_id != result.run_id

    tracked_again = bertini.records.retrack(result.run_id, directory=directory)
    for computed, retracked in zip(result.paths, tracked_again.paths):
        assert _same_path(computed, retracked)
    assert tracked_again.paths[0].metadata.pre_endgame.num_successful_steps >= 180
