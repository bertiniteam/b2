"""Solution-metadata classification and the PostProcessing config knobs that drive it.

Mirrors the C++ tests in ``core/test/nag_algorithms/zero_dim.cpp`` at the Python layer: the
per-solution flags (``is_finite`` / ``is_real`` / ``is_singular`` / ``multiplicity``) follow
Bertini 1's rules, and the ``PostProcessingConfig`` settings actually drive them -- which is the
regression that motivated the work (the flags used to never be computed, and the thresholds were
never applied).
"""

from fractions import Fraction

import numpy as np
import pytest

import bertini as pb
from bertini import ZeroDimSolver

OK = int(pb.SuccessCode.Success)


def _one_var_solver(build_function):
    """A solver for the single-variable-group system { build_function(x) }."""
    x = pb.Variable('x')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x]))
    sys.add_function(build_function(x))
    return ZeroDimSolver(sys, endgame='cauchy', mptype='double', startsystem='binomial')


def _tally(result):
    succ = [m for m in result.paths.metadata if int(m.endgame.success_code) == OK]
    return {
        'success': len(succ),
        'finite': sum(1 for m in succ if m.solution.is_finite),
        'real': sum(1 for m in succ if m.solution.is_real),
        'singular': sum(1 for m in succ if m.solution.is_singular),
    }


def test_finite_real_nonsingular():
    solver = _one_var_solver(lambda x: x * x - 1)        # roots +/- 1
    result = solver.solve()
    assert _tally(result) == {'success': 2, 'finite': 2, 'real': 2, 'singular': 0}
    assert all(m.solution.multiplicity == 1 for m in result.paths.metadata
               if int(m.endgame.success_code) == OK)


@pytest.mark.parametrize("R", ['1', '1e4', '1e6', '1e7'])
def test_a_large_real_root_is_real(R):
    """#637: realness is judged relative to the size of the point, as its accuracy is.  The real
    roots of {x^2 - R^2, y - 2x} come back with imaginary parts near 6.6e-16 of their size, and an
    absolute threshold of 1e-8 called them complex from R = 1e7 on."""
    pb.random.set_random_seed(1)
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x * x - pb.to_symbolic(R) ** 2)
    sys.add_function(y - 2 * x)
    solver = ZeroDimSolver(sys)
    solver.update(max_norm='1e14', path_truncation_threshold='1e14',
                  endpoint_finite_threshold='1e12')     # keep roots this large
    result = solver.solve()
    assert _tally(result) == {'success': 2, 'finite': 2, 'real': 2, 'singular': 0}
    assert all(pb.is_real(s) for s in result.solutions)


@pytest.mark.parametrize("mptype", ['double', 'adaptive'])
def test_the_points_at_the_endgame_boundary_can_be_read(mptype):
    """The point at the boundary was bound by reference, which nothing converts: reading it raised
    TypeError.  It is where each path's track to the boundary ended, and that track's metadata is
    the path's."""
    x = pb.Variable('x')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x]))
    sys.add_function(x * x - 1)
    solver = ZeroDimSolver(sys, mptype=mptype)
    result = solver.solve()
    tracks = [p.tracks.pre_endgame for p in result.paths]
    assert len(tracks) == 2
    for path, track in zip(result.paths, tracks):
        assert track.index == path.index
        assert track.metadata.success_code == pb.SuccessCode.Success
        assert track.metadata.success_code == path.metadata.pre_endgame.success_code
        point = track.endpoint_in_internal_coordinates
        assert len(point) == 2                          # internal coordinates: x and the homogenizing one
        assert all(np.isfinite(complex(c)) for c in point)
        assert np.array_equal(np.asarray(point), np.asarray(result._result.endgame_boundary_points()[path.index]))
        assert isinstance(track.endpoint, pb.Point)
        assert len(track.endpoint) == 1                 # the user's coordinates: x alone
        in_doubles = np.array([complex(c) for c in point])
        assert np.allclose([complex(c) for c in track.endpoint], result.target_system.dehomogenize_point(in_doubles))
        # the endgame's track ends where the path does
        assert path.tracks.endgame.metadata.success_code == path.metadata.endgame.success_code
        assert np.array_equal(np.asarray(path.tracks.endgame.endpoint), np.asarray(path.endpoint))


def test_an_abandoned_path_says_where_it_got_to():
    """A path that did not succeed carries the stamp: the last point, the matching time, the
    step tally, the precision.  Every path here is made to run out of steps partway: three steps of
    at most 1/2 could cover the 9/10 to the boundary, so the solve is not refused (ADR-0123), but
    steps begin at 1/10 and grow only after five successes in a row."""
    solver = _one_var_solver(lambda x: x * x - 1)
    solver.update(max_num_steps=3, max_step_size=Fraction(1, 2))
    result = solver.solve()

    metas = result.paths.metadata
    assert len(metas) == 2
    for m in metas:
        assert m.pre_endgame.success_code == pb.SuccessCode.MaxNumStepsTaken
        assert m.num_successful_steps + m.num_failed_steps == 3
        assert m.pre_endgame.num_successful_steps + m.pre_endgame.num_failed_steps == 3
        assert len(m.pre_endgame.latest_path_point) > 0        # a point, in the solver's internal coordinates
        assert 0.1 < abs(m.pre_endgame.latest_time_used) <= 1.0  # short of the boundary, off the start
        # the path's latest time and point are those of the track that gave it up
        assert m.latest_time_used == m.pre_endgame.latest_time_used
        assert np.array_equal(np.asarray(m.latest_path_point), np.asarray(m.pre_endgame.latest_path_point))
        assert m.max_precision_used == 16               # a double solve: its one precision, not 0
        assert m.pre_endgame.max_precision_used == 16


def test_a_successful_path_has_no_latest_path_point_but_a_step_tally():
    solver = _one_var_solver(lambda x: x * x - 1)
    result = solver.solve()
    for m in result.paths.metadata:
        assert int(m.endgame.success_code) == OK
        assert len(m.pre_endgame.latest_path_point) == 0      # its endpoint is the solution itself
        assert len(m.endgame.latest_path_point) == 0
        assert m.num_successful_steps > 0
        assert abs(m.endgame.latest_time_used) < 0.1    # the endgame's latest time, near the target
        # once the track to the endgame boundary succeeded, the path's latest time and point are the endgame's
        assert m.latest_time_used == m.endgame.latest_time_used
        assert len(m.latest_path_point) == 0


def test_finite_complex_not_real():
    solver = _one_var_solver(lambda x: x * x + 1)        # roots +/- i
    result = solver.solve()
    c = _tally(result)
    assert c['success'] == 2 and c['finite'] == 2 and c['real'] == 0 and c['singular'] == 0


def test_singular_double_root():
    solver = _one_var_solver(lambda x: x * x)            # double root at 0
    result = solver.solve()
    succ = [m for m in result.paths.metadata if int(m.endgame.success_code) == OK]
    assert len(succ) >= 1
    assert all(m.solution.is_finite for m in succ)
    assert all(m.solution.is_singular for m in succ)             # multiple and/or ill-conditioned


def test_singular_values_are_the_spectrum_behind_condition_number():
    """The endpoint Jacobian's singular values are published raw, largest first: the functions' own,
    one per function, at the endpoint scaled to unit length (b2#645).  condition_number_internal_coords is made from
    them as the conjugate patch at the endpoint would, max(s_1, 1) / min(s_n, 1).  A clean solve
    flags no path as an unresolved crossing."""
    solver = _one_var_solver(lambda x: x * x - 1)        # two simple roots
    result = solver.solve()
    seen = 0
    for m in result.paths.metadata:
        if int(m.endgame.success_code) != OK:
            continue
        seen += 1
        sv = np.asarray(m.endgame.singular_values_internal_coords, dtype=float)
        assert sv.shape == (1,)                          # one function
        assert sv[0] > 0
        assert m.endgame.condition_number_internal_coords == pytest.approx(max(sv[0], 1) / min(sv[0], 1), rel=1e-9)
        # in your coordinates the Jacobian is 2x, one by one: its singular value is |2x| = 2, and
        # the ratio of one singular value to itself is 1 (it cannot see collapse; the values can)
        assert np.asarray(m.endgame.singular_values_user_coords, dtype=float) == pytest.approx([2.0], rel=1e-9)
        assert m.endgame.condition_number_user_coords == pytest.approx(1.0, rel=1e-9)
        assert not m.midpath.crossing_unresolved
    assert seen == 2

    double = _one_var_solver(lambda x: (x - 1) * (x - 1))   # a double root: the singular value collapses
    double_result = double.solve()
    collapsed = [m for m in double_result.paths.metadata
                 if int(m.endgame.success_code) == OK and m.endgame.singular_values_internal_coords[0] < 1e-3]
    assert collapsed


def test_endpoint_finite_threshold_is_applied():
    solver = _one_var_solver(lambda x: x * x - 1)        # roots +/- 1, infinity norm 1
    pp = solver.get_config(pb.nag_algorithm.PostProcessingConfig)
    pp.endpoint_finite_threshold = 0.5                   # 1 > 0.5 -> at infinity
    solver.set_config(pp)
    result = solver.solve()
    c = _tally(result)
    assert c['success'] == 2 and c['finite'] == 0        # reclassified infinite by the lowered cutoff
    # at infinity the user's coordinates, and so their condition number, do not exist (b2#653)
    assert all(np.isnan(m.endgame.condition_number_user_coords) for m in result.paths.metadata)
    assert all(len(m.endgame.singular_values_user_coords) == 0 for m in result.paths.metadata)


def test_condition_number_threshold_is_applied():
    solver = _one_var_solver(lambda x: x * x - 1)        # simple, well-conditioned roots
    pp = solver.get_config(pb.nag_algorithm.PostProcessingConfig)
    pp.condition_number_threshold = 1e-3                 # any condition number exceeds this
    solver.set_config(pp)
    result = solver.solve()
    c = _tally(result)
    assert c['success'] == 2 and c['singular'] == 2     # reclassified singular by the lowered threshold


def test_postprocessing_config_roundtrip():
    solver = _one_var_solver(lambda x: x * x - 1)
    pp = solver.get_config(pb.nag_algorithm.PostProcessingConfig)
    pp.endpoint_finite_threshold = 12345.0
    pp.same_point_tolerance_multiplier = 7.0
    pp.condition_number_threshold = 99.0
    pp.real_threshold = 1e-3
    solver.set_config(pp)
    back = solver.get_config(pb.nag_algorithm.PostProcessingConfig)
    assert back.endpoint_finite_threshold == 12345.0
    assert back.same_point_tolerance_multiplier == 7.0
    assert back.condition_number_threshold == 99.0
    assert back.real_threshold == 1e-3


def test_postprocessing_config_defaults_match_bertini1():
    pp = pb.nag_algorithm.PostProcessingConfig()
    assert pp.endpoint_finite_threshold == pytest.approx(1e5)
    assert pp.same_point_tolerance_multiplier == pytest.approx(10.0)
    assert pp.condition_number_threshold == pytest.approx(1e8)
    assert pp.real_threshold == pytest.approx(1e-8)


# ---- metadata_for round-trip: a solver result fed straight back must resolve -----------------

def test_point_match_tolerance_is_tighter_than_same_point_tolerance():
    """The default match tolerance is final_tolerance; same_point_tolerance is that times the
    multiplier.  Matching against representatives at the tighter scale is what makes the round-trip
    unambiguous (representatives are at least same_point_tolerance apart)."""
    solver = _one_var_solver(lambda x: x * x - 1)
    result = solver.solve()
    pp = solver.get_config(pb.nag_algorithm.PostProcessingConfig)
    assert result.same_point_tolerance == pytest.approx(
        result.default_point_match_tolerance * pp.same_point_tolerance_multiplier)
    assert result.default_point_match_tolerance < result.same_point_tolerance


def test_metadata_for_roundtrip_resolves_every_solution_to_its_representative():
    """Feed every solution the solver returns back into metadata_for: each must resolve (never
    'ambiguous') to a multiplicity representative -- at the default tolerance AND at one far tighter
    than the clustering tolerance.  This is the contract that a result taken from the solver and
    fed straight back Just Works."""
    solver = _one_var_solver(lambda x: x * x - 1)        # simple roots +/- 1
    result = solver.solve()
    for r in result.solutions.real:                      # representatives
        m = result.metadata_for(r)                       # default tol
        assert m.solution.is_solution_representative
        m_tight = result.metadata_for(r, tol=1e-13)     # far tighter than same_point_tolerance
        assert m_tight.solution.is_solution_representative


def test_metadata_for_multiple_root_no_spurious_ambiguity():
    """A multiple (singular) root fed back must NOT raise 'more than one distinct solution cluster'
    -- the regression.  It resolves to the representative (carrying the multiplicity), and
    coincident=True returns every copy in the cluster."""
    solver = _one_var_solver(lambda x: x * x)            # double root at 0, multiplicity 2
    result = solver.solve()
    reps = result.solutions.real
    assert len(reps) >= 1
    r0 = reps[0]
    m = result.metadata_for(r0, tol=1e-13)               # tight tol, the notebook's mistake
    assert m.solution.is_solution_representative
    assert m.solution.multiplicity == 2
    assert len(result.metadata_for(r0, coincident=True)) == 2  # the whole cluster


def test_metadata_for_representatives_only_false_escape_hatch():
    """representatives_only=False matches against every endpoint (incl. non-representative copies) --
    a debugging view; it still resolves and carries the cluster's multiplicity."""
    solver = _one_var_solver(lambda x: x * x)            # double root at 0
    result = solver.solve()
    r0 = result.solutions.real[0]
    m = result.metadata_for(r0, tol=1e-13, representatives_only=False)
    assert m.solution.multiplicity == 2


@pytest.mark.parametrize('endgame', ['powerseries', 'cauchy'])
@pytest.mark.parametrize('mptype', ['adaptive', 'double', 'multiple'])
def test_every_path_carries_the_endgames_last_samples(endgame, mptype):
    """b2#504: under any number of threads, the same samples, approaching the endpoint."""
    import numpy as np
    x, y = pb.Variable('x'), pb.Variable('y')
    s = pb.System()
    s.add_variable_group([x, y])
    s.add_function(x**2 - 1)
    s.add_function(y**2 - x - 3)

    def solve(threads):
        pb.random.set_random_seed(11)
        solver = pb.ZeroDimSolver(s, endgame=endgame, mptype=mptype, num_threads=threads)
        return solver.solve(show_progress=False)

    serial_result, threaded_result = solve(1), solve(3)
    ends = [p.endpoint_in_internal_coordinates for p in serial_result.paths]
    for m, other, end in zip(serial_result.paths.metadata, threaded_result.paths.metadata, ends):
        times = [abs(complex(t)) for t in m.endgame.sample_times]
        assert len(times) == len(m.endgame.samples) >= 2
        assert times == sorted(times, reverse=True) and times[-1] > 0
        away = [max(abs(complex(a) - complex(b)) for a, b in zip(p, end)) for p in m.endgame.samples]
        assert away[-1] < away[0]
        assert all((np.asarray(a) == np.asarray(b)).all()
                   for a, b in zip(m.endgame.samples, other.endgame.samples))
        assert m.endgame.sample_times == other.endgame.sample_times
        assert type(m).from_json(m.to_json()).endgame.sample_times == m.endgame.sample_times
