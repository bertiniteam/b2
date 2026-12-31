"""Finding a result's solutions again under other thresholds: ``bertini.postprocess_endgame``.

It postprocesses the endpoints of the endgames again -- finite or not, real or not, which of them
are one solution, the multiplicity, singular or not -- and gives a new result, leaving the one it
was given as it was.  No path is tracked again.  The thresholds start from the result's own, the
ones its solutions were found with (``result.post_processing``), and the settings change them as a
solver's settings change its configs.
"""

import numpy as np
import pytest

import bertini as pb


def _two_close_roots(mptype, settings=None):
    """Roots at x = 3/2 and x = 751/500, each with y = 3x: two distinct solutions 1/500 apart, near
    enough that a coarse enough tolerance takes them for one."""
    pb.random.set_random_seed(20261231)
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([(x - pb.to_symbolic('3/2')) * (x - pb.to_symbolic('751/500')), y - 3 * x])
    solver = pb.ZeroDimSolver(system, mptype=mptype)
    if settings is not None:
        solver.set_settings(settings)
    return solver, solver.solve(show_progress=False)


def _thresholds(config):
    """A PostProcessingConfig's four thresholds, to compare."""
    return (config.real_threshold, config.endpoint_finite_threshold,
            config.same_point_tolerance_multiplier, config.condition_number_threshold)


def _what_was_found(result):
    """Everything postprocessing decides, and the paths' metadata as exact text."""
    return ([np.asarray(s).tolist() for s in result.solutions],
            [(s.multiplicity, s.is_real, s.is_singular) for s in result.solutions],
            [repr(p) for p in result.paths],
            [m.to_json() for m in result.paths.metadata],
            result.same_point_tolerance)


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_with_the_solves_own_thresholds_the_solutions_are_the_same(mptype):
    solver, result = _two_close_roots(mptype)
    thresholds = solver.get_settings()['post_processing']
    again = pb.postprocess_endgame(result, {'post_processing': thresholds})
    assert isinstance(again, pb.ZeroDimResult) and again is not result
    assert len(again.solutions) == 2
    assert _what_was_found(again) == _what_was_found(result)


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_a_much_larger_same_point_tolerance_merges_solutions(mptype):
    _, result = _two_close_roots(mptype)
    assert [s.multiplicity for s in result.solutions] == [1, 1]
    # a same-point tolerance of 1, relative to the size of the points, where they are 1/500 apart
    multiplier = 1 / result.default_point_match_tolerance
    merged = pb.postprocess_endgame(result, {'post_processing': {'same_point_tolerance_multiplier': multiplier}})
    assert len(merged.solutions) == 1
    solution = merged.solutions[0]
    assert solution.multiplicity == 2 and solution.is_singular        # a multiple solution is singular
    assert [p.index for p in solution.paths] == [0, 1]
    assert [m.solution.is_solution_representative for m in merged.paths.metadata] == [True, False]
    assert merged.same_point_tolerance == pytest.approx(1.0)


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_a_condition_number_threshold_below_a_solutions_condition_number_makes_it_singular(mptype):
    _, result = _two_close_roots(mptype)
    assert not any(s.is_singular for s in result.solutions)
    condition_numbers = [float(p.metadata.endgame.condition_number_internal_coords) for p in result.paths]
    threshold = min(condition_numbers) / 2
    stricter = pb.postprocess_endgame(result, {'post_processing': {'condition_number_threshold': threshold}})
    assert len(stricter.solutions) == 2
    assert all(s.is_singular and s.multiplicity == 1 for s in stricter.solutions)


def test_the_result_given_is_unchanged():
    _, result = _two_close_roots('double')
    before = _what_was_found(result)
    pb.postprocess_endgame(result, {'post_processing': {'same_point_tolerance_multiplier': 1e11}})
    pb.postprocess_endgame(result, {'post_processing': {'condition_number_threshold': 2}})
    pb.postprocess_endgame(result, {'post_processing': {'endpoint_finite_threshold': 1}})
    assert _what_was_found(result) == before


def test_the_thresholds_may_be_given_as_a_config():
    _, result = _two_close_roots('double')
    config = pb.nag_algorithm.PostProcessingConfig()
    config.condition_number_threshold = 2
    stricter = pb.postprocess_endgame(result, {'post_processing': config})
    assert all(s.is_singular for s in stricter.solutions)


def test_a_result_says_the_thresholds_its_solutions_were_found_with():
    solver, result = _two_close_roots('double', {'post_processing': {'condition_number_threshold': 12345}})
    assert isinstance(result.post_processing, pb.nag_algorithm.PostProcessingConfig)
    assert _thresholds(result.post_processing) == _thresholds(solver.get_settings()['post_processing'])
    assert result.post_processing.condition_number_threshold == 12345

    # each read is a copy: changing it changes nothing in the result
    copy = result.post_processing
    copy.condition_number_threshold = 1
    assert result.post_processing.condition_number_threshold == 12345


def test_changing_one_threshold_keeps_the_others_as_the_solve_had_them():
    solver, result = _two_close_roots('double', {'post_processing': {'condition_number_threshold': 12345}})
    multiplier = 1 / result.default_point_match_tolerance
    merged = pb.postprocess_endgame(result, {'post_processing': {'same_point_tolerance_multiplier': multiplier}})

    expected = solver.get_settings()['post_processing']
    expected.same_point_tolerance_multiplier = multiplier
    assert _thresholds(merged.post_processing) == _thresholds(expected)
    assert merged.post_processing.condition_number_threshold == 12345      # the solve's, not the default
    assert result.post_processing.same_point_tolerance_multiplier != multiplier


def test_a_whole_config_replaces_the_results_thresholds():
    _, result = _two_close_roots('double', {'post_processing': {'condition_number_threshold': 12345}})
    config = pb.nag_algorithm.PostProcessingConfig()
    replaced = pb.postprocess_endgame(result, {'post_processing': config})
    assert _thresholds(replaced.post_processing) == _thresholds(config)


@pytest.mark.parametrize('settings', [None, {}])
def test_with_no_thresholds_given_the_results_own_are_used(settings):
    _, result = _two_close_roots('double', {'post_processing': {'condition_number_threshold': 12345}})
    again = pb.postprocess_endgame(result, settings)
    assert _thresholds(again.post_processing) == _thresholds(result.post_processing)
    assert _what_was_found(again) == _what_was_found(result)


def test_an_endpoint_judged_infinite_has_no_point_in_the_users_coordinates():
    _, result = _two_close_roots('double')
    # Read the endpoints first: a result makes them once and keeps them, and the copy postprocessing
    # makes kept them too, so the endpoints now at infinity were still listed.
    assert all(endpoint is not None for endpoint in result.paths.endpoints)

    # the roots are of size 9/2, so a finite threshold of 1 puts both at infinity
    at_infinity = pb.postprocess_endgame(result, {'post_processing': {'endpoint_finite_threshold': 1}})
    assert len(at_infinity.paths.infinite) == at_infinity.num_paths == 2
    assert at_infinity.paths.endpoints == [None, None]
    assert all(path.endpoint is None for path in at_infinity.paths)
    assert len(at_infinity.solutions) == 0


@pytest.mark.parametrize('settings, says', [
    ({'endgame': {'final_tolerance': '1e-12'}}, "'endgame'"),
    ({'post_processing': {'condition_number_threshold': 2}, 'tolerances': {}}, "'tolerances'"),
    (pb.nag_algorithm.PostProcessingConfig(), 'dict of configs'),
    ({'post_processing': 3}, 'PostProcessingConfig or a dict'),
])
def test_settings_other_than_the_post_processing_config_are_refused(settings, says):
    _, result = _two_close_roots('double')
    with pytest.raises(TypeError, match=says):
        pb.postprocess_endgame(result, settings)


def test_a_field_the_config_does_not_have_is_refused():
    _, result = _two_close_roots('double')
    with pytest.raises(AttributeError, match='condition_number_threshold'):
        pb.postprocess_endgame(result, {'post_processing': {'condition_number_treshold': 2}})
