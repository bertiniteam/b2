"""Finding all the solutions -- Bertini 2 tutorial.

Computes every isolated complex solution of a system with no real solutions,
and shows the result's collections of solutions and paths.

Run:  python all_solutions.py
"""

import numpy as np
import bertini as bertini
from bertini import ZeroDimSolver


def build_system():
    """A system with no real solutions: the unit circle meeting the hyperbola xy = 1."""
    x, y = bertini.Variable('x'), bertini.Variable('y')

    sys = bertini.System()
    sys.add_function(x**2 + y**2 - 1)     # the unit circle
    sys.add_function(x*y - 1)             # the hyperbola xy = 1
    sys.add_variable_group(bertini.VariableGroup([x, y]))

    return sys


def solve_and_collect(sys):
    """Solve in adaptive precision and collect the finite solutions."""
    solver = ZeroDimSolver(sys, mptype='adaptive')
    result = solver.solve()

    solns = result.solutions               # the distinct finite solutions -- the actual points

    assert len(solns) == 4                 # all four complex solutions

    return result, solns


def check_all_complex(solns):
    """Every one of them is genuinely complex, and each really is a solution."""
    for s in solns:
        xv, yv = complex(s[0]), complex(s[1])
        assert abs(xv.imag) > 1e-6 or abs(yv.imag) > 1e-6   # none are real
        # and each really is a solution
        assert abs(xv*xv + yv*yv - 1) < 1e-8
        assert abs(xv*yv - 1) < 1e-8


def accessor_views(result):
    """result.paths is every path; the categories are views of it."""
    assert len(result.paths) == 4                    # one per tracked path
    assert len(result.solutions) == 4                # the distinct finite solutions
    assert len(result.paths.infinite) == 0           # the paths that ended at infinity


def main():
    sys = build_system()
    result, solns = solve_and_collect(sys)
    check_all_complex(solns)
    accessor_views(result)


if __name__ == '__main__':
    main()
