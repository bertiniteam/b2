"""Reading the result of a solve: its solutions, its paths, and how the two are linked.

The system has a double root and paths that end at infinity, so that every part of a result
has something in it.
"""
import numpy as np

import bertini


def solve_a_system_with_a_double_root():
    """Solve (x-1)^2 (x+2) = 0, xy = 1, and return the result."""
    bertini.random.set_random_seed(7)
    x, y = bertini.variables(['x', 'y'])
    system = bertini.System()
    system.add_variable_group([x, y])
    system.add_functions([(x - 1)**2 * (x + 2), x*y - 1])
    solver = bertini.ZeroDimSolver(system, mptype='double')
    return solver.solve(show_progress=False)


def main():
    result = solve_a_system_with_a_double_root()
    print(result)

    # --- the solutions: the distinct finite points
    print(result.solutions)
    for solution in result.solutions:
        print(solution.index, np.round(np.asarray(solution).real, 6),
              'multiplicity', solution.multiplicity, 'real' if solution.is_real else 'not real')
    print(result.solutions.singular)

    # --- the paths: one from each start point
    print(result.paths)
    for path in result.paths:
        print(path)
    print(result.paths.infinite)

    # --- a solution, and the paths that ended there
    double_root = result.solutions.singular[0]
    print(double_root.paths)
    first, second = double_root.paths.endpoints
    print('the two endpoints agree to', np.abs(first - second).max())

    # --- the solution a point is, found by the point
    solution = result.solution_at_point([1, 1], tolerance=1e-6)
    print(solution.index, solution.multiplicity, solution.paths)
    try:
        result.solution_at_point([3, 3])
    except bertini.InvalidArgument:
        print('no solution is at (3, 3)')

    # --- the report says the same thing in counts
    report = result.report
    print(report.num_finite_solutions, report.num_singular, report.num_infinite, report.num_failed)

    # --- as arrays
    print(np.array(result.solutions).shape)
    print(len(result.paths.endpoints), 'endpoints, of which',
          sum(endpoint is None for endpoint in result.paths.endpoints), 'are None')


if __name__ == '__main__':
    main()
