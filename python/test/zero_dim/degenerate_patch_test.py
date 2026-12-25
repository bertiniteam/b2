"""Paths whose patch is nearly degenerate at the root converge in double precision (b2#605).

The random patch fixes the scale of a homogenized point.  When the patch's hyperplane passes
close to a root, the point's internal coordinates are many times larger than the user's (about
40 times on the seeds below), and the internal coordinates of the path have a pole close to
t = 0, inside the endgame.  Newton's noise in double then lies along the projective ray, about
1e-13 in the internal coordinates, and refining the samples to 1e-13 absolute there failed: the
power-series endgame lost one root of x^2 + 1 on 0.3% of seeds.  The refinement tolerance is now
converted from the user's coordinates in both directions.

The seeds are those that failed, among seeds 0 to 9,999: a passing seed would test nothing.
"""

import numpy as np
import pytest

import bertini as pb
from bertini import ZeroDimSolver


FAILED_BEFORE_605 = [136, 1034, 2113, 2314, 2398, 2402, 2538, 2847, 2895, 3369, 3700, 3836, 3889,
                     3940, 4635, 4771, 4851, 6000, 6435, 6572, 6805, 8480, 9128, 9157, 9249]


@pytest.mark.parametrize("endgame", ['powerseries', 'cauchy'])
def test_both_roots_of_x_squared_plus_one_in_double(endgame):
    x = pb.Variable('x')
    system = pb.System()
    system.add_variable_group(pb.VariableGroup([x]))
    system.add_function(x * x + 1)

    for seed in FAILED_BEFORE_605:
        pb.random.set_random_seed(seed)
        solver = ZeroDimSolver(system, endgame=endgame, mptype='double', num_threads=1)
        solver.solve()

        codes = [str(m.endgame_success_code) for m in solver.path_metadata()]
        assert codes == ['Success', 'Success'], (seed, codes)

        roots = sorted((complex(np.asarray(p, dtype=complex).ravel()[0]) for p in solver.finite_solutions()),
                       key=lambda z: z.imag)
        assert len(roots) == 2, seed
        assert abs(roots[0] + 1j) < 1e-11 and abs(roots[1] - 1j) < 1e-11, (seed, roots)
