"""A sample refinement that falls short never ends a path (ADR-0108's model; #605's branch).

In fixed precision no more digits are to be had, so the sample stays as Newton left it and the
convergence test, in the user's coordinates, judges the approximations made from it.  The power-series
endgame used to end the path with FailedToConverge instead, while the Cauchy endgame went on.  At a
final tolerance of 1e-14 in double, 227 of 4000 paths of x^2 + 1 over seeds 0 to 1999 ended so, and
214 of cyclic-5's 350 finite roots were lost over five seeds; now every one of them succeeds.
"""

import numpy as np
import pytest

import bertini as pb
from bertini import ZeroDimSolver


@pytest.mark.parametrize("endgame", ['powerseries', 'cauchy'])
def test_x_squared_plus_one_at_a_tolerance_double_can_barely_give(endgame):
    x = pb.Variable('x')
    system = pb.System()
    system.add_variable_group(pb.VariableGroup([x]))
    system.add_function(x * x + 1)

    for seed in range(50):          # about 6 in 100 paths failed here before, in the power series
        pb.random.set_random_seed(seed)
        solver = ZeroDimSolver(system, endgame=endgame, mptype='double', num_threads=1)
        solver.update(final_tolerance=1e-14)
        solver.solve()
        codes = [str(m.endgame_success_code) for m in solver.path_metadata()]
        assert codes == ['Success', 'Success'], (seed, codes)
        for p in solver.finite_solutions():
            root = complex(np.asarray(p, dtype=complex).ravel()[0])
            assert min(abs(root - 1j), abs(root + 1j)) < 1e-13, (seed, root)
