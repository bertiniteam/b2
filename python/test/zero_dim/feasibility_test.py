"""ZeroDimSolver feasibility + square-up behaviors through the Python interface.

The correctness gate is the C++ suite (test/nag_algorithms/zero_dim.cpp); this pins the
Python-facing contract: an over-determined system is squared up and its extraneous solutions
filtered out, and an under-determined system raises a helpful error.
"""

import pytest

import bertini as pb
from bertini import ZeroDimSolver


def _xy():
    return pb.Variable('x'), pb.Variable('y')


def test_square_system_is_not_randomized():
    x, y = _xy()
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x * x + y * y - 1)
    sys.add_function(x - y)
    solver = ZeroDimSolver(sys, mptype='adaptive')
    assert solver.was_randomized() is False
    result = solver.solve()
    assert len(result.solutions) == 2


def test_overdetermined_system_is_squared_and_filtered():
    x, y = _xy()
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x * x + y * y - 2)   # three equations, two variables
    sys.add_function(x - y)
    sys.add_function(x * y - 1)
    # genuine common solutions: (1, 1) and (-1, -1)

    solver = ZeroDimSolver(sys, mptype='adaptive')
    assert solver.was_randomized() is True
    result = solver.solve()

    # the randomized (square) system has MORE endpoints than genuine solutions ...
    n_all = len(result.paths.endpoints)
    assert n_all > 2
    # ... but result.solutions holds only the two that satisfy the ORIGINAL system.
    assert len(result.solutions) == 2
    # how many of the squaring's extra roots stay finite (nonsolutions) vs. diverge is RNG-dependent,
    # so assert the ROBUST partition rather than an exact nonsolution count: every endpoint is a genuine
    # finite solution, a finite nonsolution, or not finite (at infinity, or a failed path).
    not_finite = sum(1 for m in result.paths.metadata if not m.solution.is_finite)
    assert len(result.solutions) + len(result.paths.nonsolutions) + not_finite == n_all
    # the nonsolutions' endpoints together with the solutions are everything except the not-finite endpoints
    with_nonsolutions = list(result.solutions) + result.paths.nonsolutions.endpoints
    assert len(with_nonsolutions) == len(result.solutions) + len(result.paths.nonsolutions)
    # nonsolution endpoints are flagged is_nonsolution but remain geometrically finite
    md = result.paths.metadata
    assert all(m.solution.is_finite for m in md if m.solution.is_nonsolution)
    assert sum(1 for m in md if m.solution.is_nonsolution) == len(result.paths.nonsolutions)


def test_solutions_filter_by_realness():
    # circle meeting the line x = y: two REAL solutions
    x, y = _xy()
    real_sys = pb.System()
    real_sys.add_variable_group(pb.VariableGroup([x, y]))
    real_sys.add_function(x * x + y * y - 1)
    real_sys.add_function(x - y)
    rl = ZeroDimSolver(real_sys, mptype='adaptive')
    rl_result = rl.solve()
    assert len(rl_result.solutions) == 2                  # both
    assert len(rl_result.solutions.real) == 2             # real only
    assert len([s for s in rl_result.solutions if not s.is_real]) == 0     # complex only

    # circle meeting the hyperbola xy = 1: four COMPLEX (non-real) solutions
    x, y = _xy()
    cx_sys = pb.System()
    cx_sys.add_variable_group(pb.VariableGroup([x, y]))
    cx_sys.add_function(x * x + y * y - 1)
    cx_sys.add_function(x * y - 1)
    cx = ZeroDimSolver(cx_sys, mptype='adaptive')
    cx_result = cx.solve()
    assert len(cx_result.solutions) == 4                  # all four
    assert len(cx_result.solutions.real) == 0             # none are real
    assert len([s for s in cx_result.solutions if not s.is_real]) == 4     # all complex


def test_underdetermined_system_raises_helpful_error():
    x, y = _xy()
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x * x + y * y - 1)   # one equation, two variables

    with pytest.raises(RuntimeError, match='under-determined'):
        ZeroDimSolver(sys, mptype='adaptive')


def test_bertini_solve_on_positive_dimensional_system_says_nid_not_yet():
    # bertini.solve routes the under-determined case to a clear positive-dimensional / NID message
    # (the other member of the result taxonomy) rather than the raw solver RuntimeError.
    x, y = _xy()
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x * x + y * y - 1)   # one equation, two variables -> a curve

    with pytest.raises(NotImplementedError) as ei:
        pb.solve(sys)
    msg = str(ei.value)
    assert 'positive-dimensional' in msg
    assert 'NID' in msg or 'irreducible decomposition' in msg
