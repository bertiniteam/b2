import pytest

import bertini as pb
from bertini import ZeroDimSolver
from bertini.endgame import EndgameConfig
from bertini.nag_algorithm import TolerancesConfig


@pytest.fixture
def circle_intersection_solver():
    """x^2 + y^2 - 1 = 0 and x + y = 0: two solutions (±1/√2, ∓1/√2)."""
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_function(x**2 + y**2 - 1)
    sys.add_function(x + y)
    sys.add_variable_group(pb.VariableGroup([x, y]))
    return ZeroDimSolver(sys, endgame='cauchy', mptype='adaptive', startsystem='binomial')


@pytest.fixture
def solver(circle_intersection_solver):
    """Alias kept for backward-compatibility with the original test."""
    return circle_intersection_solver


def test_can_solve_multiple_times(solver):
    """Multiple solver.solve() calls must not crash.

    Regression: calling solve() twice triggered an MPFR precision assertion
    in patch rescaling.  Mirrors zero_dim C++ can_run_griewank_osborn (basic
    run test).
    """
    solver.solve()
    solver.solve()
    solver.solve()


def test_solution_count(circle_intersection_solver):
    """The circle-intersection system has exactly 2 solutions.

    Mirrors zero_dim/can_run_griewank_osborn — checks the result, not just
    that the solver runs.
    """
    result = circle_intersection_solver.solve()
    solns = result.paths.endpoints
    assert len(solns) == 2


def test_solve_returns_a_result_and_reprs_are_informative(circle_intersection_solver):
    from bertini.records import ZeroDimResult
    solver = circle_intersection_solver

    # the solver's repr says what the solver is, not the useless default object line
    r = repr(solver)
    assert 'object at 0x' not in r
    assert 'ZeroDimSolver' in r and 'cauchy' in r and 'adaptive' in r   # kind is spelled out

    # solve() returns a ZeroDimResult; its repr carries the tally, and the solver's repr is as it was
    result = solver.solve()
    assert isinstance(result, ZeroDimResult)
    assert repr(solver) == r
    r = repr(result)
    assert 'object at 0x' not in r
    assert '2 solutions' in r
    assert result.num_paths == 2


def test_repr_counts_distinct_solutions_for_a_multiple_root():
    # {u^2, v^2}: one solution (0,0) of multiplicity 4 -- repr shows 1 finite (singular), 4 paths
    u, v = pb.Variable('u'), pb.Variable('v')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([u, v]))
    sys.add_function(u * u)
    sys.add_function(v * v)
    solver = ZeroDimSolver(sys)
    result = solver.solve()
    assert repr(result) == 'ZeroDimResult(1 solution)'     # distinct, singular pluralization
    assert result.report.num_singular == 1
    assert result.num_paths == 4
    assert len(result.solutions) == 1                # matches the repr


def test_settings_accepted_in_constructor(circle_intersection_solver):
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x ** 2 + y ** 2 - 1)
    sys.add_function(x + y)
    solver = ZeroDimSolver(sys, final_tolerance=1e-13)     # one-line make+set
    assert float(solver.get_config(EndgameConfig).final_tolerance) == 1e-13
    result = solver.solve()
    assert len(result.paths.endpoints) == 2                # still solves correctly


def test_settings_accepted_in_solve(circle_intersection_solver):
    solver = circle_intersection_solver
    before = solver.get_config(EndgameConfig).final_tolerance
    result = solver.solve(settings={'endgame': {'final_tolerance': '1e-12'}})    # for this solve only
    assert solver.get_config(EndgameConfig).final_tolerance == before
    from bertini.records import ZeroDimResult
    assert isinstance(result, ZeroDimResult)


def test_settings_dict_accepted_in_constructor_and_solve(circle_intersection_solver):
    x, y = pb.Variable('x'), pb.Variable('y')

    def sq():
        s = pb.System()
        s.add_variable_group(pb.VariableGroup([x, y]))
        s.add_function(x ** 2 + y ** 2 - 1)
        s.add_function(x + y)
        return s

    # settings= dict in the constructor
    solver = ZeroDimSolver(sq(), settings={'final_tolerance': 1e-13})
    assert float(solver.get_config(EndgameConfig).final_tolerance) == 1e-13

    # settings= dict in solve(), one config for each group of settings, for that solve only
    s2 = ZeroDimSolver(sq())
    before = s2.get_config(EndgameConfig).final_tolerance
    s2.solve(settings={'endgame': {'final_tolerance': '1e-12'}, 'tolerances': {'newton_before_endgame': '1e-4'}})
    assert s2.get_config(EndgameConfig).final_tolerance == before


def test_bad_setting_name_is_a_clear_error(circle_intersection_solver):
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x ** 2 + y ** 2 - 1)
    sys.add_function(x + y)
    with pytest.raises(Exception) as ei:
        ZeroDimSolver(sys, not_a_real_setting=5)
    assert 'not_a_real_setting' in str(ei.value)           # names the offending field


def test_custom_tolerances(circle_intersection_solver):
    """Changing tolerances before solving should still yield correct solutions.

    Mirrors zero_dim/can_run_change_some_settings.
    """
    solver = circle_intersection_solver
    tols = solver.get_config(TolerancesConfig)
    tols.newton_before_endgame = 1e-4
    tols.newton_during_endgame = 1e-4
    solver.set_config(tols)

    result = solver.solve()
    solns = result.paths.endpoints
    assert len(solns) == 2


def test_power_series_endgame_variant():
    """ZeroDimSolver solves a simple system.

    Mirrors zero_dim/can_run_griewank_osborn (PowerSeriesEndgame variant).
    """
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_function(x**2 + y**2 - 1)
    sys.add_function(x + y)
    sys.add_variable_group(pb.VariableGroup([x, y]))

    solver = ZeroDimSolver(sys, endgame='powerseries', mptype='adaptive', startsystem='binomial')
    result = solver.solve()
    solns = result.paths.endpoints
    assert len(solns) == 2


# --- coordinate representations of solutions ---
# a path's endpoint is in USER coordinates (the variables you wrote);
# endpoint_in_internal_coordinates is the solver's internal representation:
# homogenized, lying on the target system's patch.
# see ADR-0013.

import numpy as np
from bertini import multiprec as mp

INV_SQRT2 = 1 / np.sqrt(2)
KNOWN_SOLUTIONS = (
    np.array([complex(INV_SQRT2), complex(-INV_SQRT2)]),
    np.array([complex(-INV_SQRT2), complex(INV_SQRT2)]),
)


def _as_complex(pt):
    return np.array([complex(pt[i]) for i in range(len(pt))])


def _distance_to_known(pt):
    return min(np.linalg.norm(_as_complex(pt) - k) for k in KNOWN_SOLUTIONS)


@pytest.fixture
def solved():
    """the circle/line system, its variables, and the result of solving it."""
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_function(x**2 + y**2 - 1)
    sys.add_function(x + y)
    sys.add_variable_group(pb.VariableGroup([x, y]))
    solver = ZeroDimSolver(sys, endgame='cauchy', mptype='adaptive', startsystem='binomial')
    return sys, solver.solve()


def test_solutions_are_in_user_coordinates_by_default(solved):
    _, result = solved
    sols = result.paths.endpoints
    assert len(sols) == 2
    for s in sols:
        assert len(s) == 2  # the user's variables, not [h, x, y]
        assert _distance_to_known(s) < 1e-8


def test_solutions_internal_coords_are_explicit_optout(solved):
    _, result = solved
    internal = [p.endpoint_in_internal_coordinates for p in result.paths]
    assert len(internal) == 2
    ts = result.target_system
    user = result.paths.endpoints
    for i in range(2):
        assert len(internal[i]) == 3  # [hom_var, x, y]
        dehomed = ts.dehomogenize_point(internal[i])
        # compare in mpfr (a float64 round-trip puts an ~1e-16 ulp floor on
        # the difference; x86_64 CI caught this).  the AMP solver may emit
        # precision-16 values, so the identity holds at the value's own
        # working precision -- hence 1e-12, not the ambient 30 digits.
        for j in range(2):
            assert mp.abs(dehomed[j] - user[i][j]) < mp.real_mp('1e-12')


def test_homogenize_point_reenters_internal_coordinates(solved):
    """the lift: user coords -> homogenized, on the target system's patch."""
    _, result = solved
    ts = result.target_system
    user = result.paths.endpoints
    internal = [p.endpoint_in_internal_coordinates for p in result.paths]
    for i in range(2):
        lifted = ts.homogenize_point(user[i])
        assert len(lifted) == 3
        # projectively the same point, on the same patch -> numerically equal
        assert np.linalg.norm(_as_complex(lifted) - _as_complex(internal[i])) < 1e-8
        # already on the patch: rescaling is the identity -- compare in mpfr
        # at the value's own working precision (see note in the previous test)
        rescaled = ts.rescale_point_to_fit_patch(lifted)
        for j in range(3):
            assert mp.abs(rescaled[j] - lifted[j]) < mp.real_mp('1e-12')


def test_variable_orderings_label_the_representations(solved):
    sys, result = solved
    user_names = [v.name for v in sys.variable_ordering()]
    assert user_names == ['x', 'y']

    internal_names = [v.name for v in result.target_system.variable_ordering()]
    assert len(internal_names) == 3
    assert internal_names[1:] == ['x', 'y']  # leading entry is the homogenizing variable
