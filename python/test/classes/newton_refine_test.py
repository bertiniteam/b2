"""Interface tests for ``bertini.newton_refine`` -- the standalone sharpening
primitive.  Correctness (the isosingular-hierarchy specimens) is gated in C++
(``core/test/nag_algorithms/newton_refine.cpp``); these check the Python surface:
argument handling, return shape, Gauss-Newton on overdetermined systems (#544),
and the refusal of underdetermined ones."""

import numpy as np
import pytest

import bertini
from bertini.multiprec import complex_mp as C


def _cone_deflated_randomized():
    """The double cone's deflated, hand-randomized (small primes) sharpening system."""
    x, y, z = bertini.variables(list('xyz'))
    S = bertini.System()
    S.add_variable_group([x, y, z])
    f = x**2 + y**2 - z**2
    fx, fy, fz = 2 * x, 2 * y, -2 * z
    S.add_functions([1 * f + 2 * fx + 3 * fy + 5 * fz,
                     7 * f + 11 * fx + 13 * fy + 17 * fz,
                     19 * f + 23 * fx + 29 * fy + 31 * fz])
    return S


@pytest.mark.parametrize("precision", [60], indirect=True)
def test_refines_cone_singularity_on_deflated_system(precision):
    S = _cone_deflated_randomized()
    start = [C('1e-6'), C('-2e-6'), C('5e-7')]
    pt, code, achieved, its = bertini.newton_refine(
        S, start, tolerance=1e-45, max_iterations=50)
    assert str(code) == 'Success'
    assert achieved <= 1e-45
    assert its <= 10                       # quadratic, not limping
    assert isinstance(pt, np.ndarray) and pt.shape == (3,)
    assert max(abs(complex(c)) for c in pt) < 1e-40   # ON the singularity


def test_an_underdetermined_system_is_refused():
    x, y = bertini.variables(['x', 'y'])
    S = bertini.System()
    S.add_variable_group([x, y])
    S.add_functions([x**2 + y**2 - 1])
    with pytest.raises(RuntimeError, match='at least as many functions'):
        bertini.newton_refine(S, [C('0.5'), C('0.5')], tolerance=1e-20, max_iterations=10)


def _cone_deflated():
    """The double cone's singular origin, deflated by its gradient: 4 functions, 3 variables."""
    x, y, z = bertini.variables(list('xyz'))
    S = bertini.System()
    S.add_variable_group([x, y, z])
    S.add_functions([x**2 + y**2 - z**2, 2 * x, 2 * y, -2 * z])
    return S


@pytest.mark.parametrize("precision", [60], indirect=True)
def test_an_overdetermined_deflated_system_is_refined_as_it_is(precision):
    """b2#544: Gauss-Newton, with no random matrix squaring the system first."""
    r = bertini.newton_refine(_cone_deflated(), [C('1e-3'), C('-2e-3'), C('5e-4')], tolerance=1e-45)
    assert str(r.code) == 'Success' and r.least_squares
    assert max(abs(complex(c)) for c in r.point) < 1e-45
    assert 'Gauss-Newton' in repr(r)


@pytest.mark.parametrize("precision", [60], indirect=True)
def test_linear_convergence_says_deflate(precision):
    x = bertini.variables(['x'])[0]
    S = bertini.System()
    S.add_variable_group([x])
    S.add_functions([x**2, x**3])
    r = bertini.newton_refine(S, [C('0.01')], tolerance=1e-45, max_iterations=20)
    assert str(r.code) == 'FailedToConverge'
    ratios = [b / a for a, b in zip(r.step_norms[4:], r.step_norms[5:])]
    assert all(abs(q - 0.5) < 0.01 for q in ratios)


def test_dependent_columns_stop_with_a_matrix_solve_failure():
    x, y = bertini.variables(['x', 'y'])
    S = bertini.System()
    S.add_variable_group([x, y])
    S.add_functions([x + y - 1, 2 * x + 2 * y - 2, (x + y - 1)**2])
    r = bertini.newton_refine(S, [C('0.3'), C('0.4')], tolerance=1e-20, max_iterations=10)
    assert str(r.code) == 'MatrixSolveFailure'


def test_without_a_root_the_residual_says_so():
    x, y = bertini.variables(['x', 'y'])
    S = bertini.System()
    S.add_variable_group([x, y])
    S.add_functions([x - 1, x - 2, y])
    r = bertini.newton_refine(S, [C('0.3'), C('0.7')], tolerance=1e-25)
    assert str(r.code) == 'Success'
    assert abs(complex(r.point[0]) - 1.5) < 1e-25
    assert r.function_residual == pytest.approx(0.5)


def test_the_default_precision_at_the_call_does_not_round_the_coefficients():
    """b2#490: a 70-digit refinement under a 16-digit default converged to the root of the
    coefficients rounded to 16 digits, 1e-17 from the root of the system as written.

    The coefficients are made at 100 digits: a decimal-string coefficient is a binary float
    rounded once, at the precision current when it is made (see ``bertini.coefficient``), and
    that is not what this test is about."""
    bertini.default_precision(100)
    x, y = bertini.variables(['x', 'y'])
    a, b, c, d = (bertini.coefficient(v) for v in ('0.37', '0.91', '1.3', '0.71'))
    S = bertini.System()
    S.add_variable_group([x, y])
    S.add_functions([a * x**2 + b * y**2 - c, y - d * x])
    R = bertini.multiprec.real_mp
    bertini.default_precision(300)
    xr = (R('1.3') / (R('0.37') + R('0.91') * R('0.71')**2)) ** R('0.5')
    root = [C(xr), C(R('0.71') * xr)]
    start = [C(str(complex(root[0]).real + 3e-14)), C(str(complex(root[1]).real - 2e-14))]
    start = bertini.precision(np.array(start), 70)
    bertini.default_precision(16)
    r = bertini.newton_refine(S, start, tolerance=1e-60, max_iterations=8)
    assert str(r.code) == 'Success' and r.precision == 70
    bertini.default_precision(300)
    error = max(float(abs(p - q)) for p, q in zip(r.point, root))
    assert error < 1e-65


@pytest.mark.parametrize("precision", [60], indirect=True)
def test_plain_double_root_reports_failure_honestly(precision):
    x = bertini.variables(['x'])[0]
    S = bertini.System()
    S.add_variable_group([x])
    S.add_functions([x**2])
    pt, code, achieved, its = bertini.newton_refine(
        S, [C('1e-6')], tolerance=1e-40, max_iterations=25)
    assert str(code) == 'FailedToConverge'
    assert achieved > 1e-40                # linear halving cannot get there


def _circle_meets_diagonal():
    x, y = bertini.variables(['x', 'y'])
    S = bertini.System()
    S.add_variable_group([x, y])
    S.add_functions([x**2 + y**2 - 2, x - y])        # (1, 1)
    return S


@pytest.mark.parametrize("precision", [60], indirect=True)
def test_the_result_says_how_it_converged(precision):
    r = bertini.newton_refine(_circle_meets_diagonal(), [C('1.01'), C('0.98')], tolerance=1e-50)
    assert isinstance(r, bertini.NewtonRefineResult)
    assert r.iterations == len(r.step_norms) and r.precision == 60
    assert r.function_residual < 1e-55
    # quadratic: each step is about the square of the one before
    pairs = [(a, b) for a, b in zip(r.step_norms, r.step_norms[1:]) if b > 1e-50]
    assert len(pairs) >= 3 and all(b < 10 * a**2 for a, b in pairs)
    assert tuple(r)[2:] == (r.achieved, r.iterations)


def test_a_last_step_of_zero_is_not_infinite_accuracy():
    r = bertini.newton_refine(_circle_meets_diagonal(), [C(1), C(1)], tolerance=1e-20)
    assert r.step_norms == [0.0]
    assert r.achieved == pytest.approx(1e-30)        # the default test precision is 30 digits


def test_the_tolerance_is_relative_to_a_large_point():
    # at 1e10, 20 digits is an error near 1e-10
    x = bertini.variables(['x'])[0]
    S = bertini.System(); S.add_variable_group([x]); S.add_function(x**2 - bertini.coefficient(10)**20)
    r = bertini.newton_refine(S, [C('10000000001')], tolerance=1e-12)
    assert str(r.code) == 'Success'
    assert r.step_norms[0] == pytest.approx(1e-10, rel=1e-3)


@pytest.mark.parametrize('name, start', [
    ('DoublePrecisionTracker', np.array([1.4 + 0j])),
    ('DoublePrecisionTracker', [1.4]),
    ('AMPTracker', np.array([1.4 + 0j])),
    ('AMPTracker', [C('1.4')]),
    ('MultiplePrecisionTracker', [1.4]),
    ('MultiplePrecisionTracker', np.array([C('1.4')], dtype=np.dtype(C)))])
def test_a_tracker_refines_a_point(name, start):
    """b2#511: every call raised ArgumentError, whatever it was given."""
    import bertini.tracking as tracking
    x, t = bertini.variables(['x', 't'])
    H = bertini.System()
    H.add_function(t * (x**2 - 1) + (1 - t) * (x**2 - 2))
    H.add_path_variable(t)
    H.add_variable_group([x])
    tracker = getattr(tracking, name)(H)
    tracker.setup(tracking.Predictor.RK4, 1e-6, 1e5, tracking.SteppingConfig(), tracking.NewtonConfig())

    r = tracker.refine(start, 0, tolerance=1e-11, max_iterations=20)
    assert str(r.code) == 'Success'
    assert abs(complex(r.point[0]) - 2**0.5) < 1e-14
    assert abs(complex(tracker.refine([1.001], 1, max_iterations=20).point[0]) - 1) < 1e-11
    # the tracker's own limits are the defaults
    assert tracker.refine(start, 0).iterations <= tracker.get_newton().max_num_newton_iterations
    same = bertini.newton_refine(H, start, tolerance=1e-11, max_iterations=20, time=0)
    assert same.iterations == r.iterations
