"""Precision models: double, multiple, adaptive -- Bertini 2 tutorial.

The three precision models differ in the interface: the types you get back
and how you set the precision.
Run:  python precision_models.py
"""

import numpy as np
import bertini


def build_system():
    """Build the polynomial system used throughout the tutorial."""
    x, y = bertini.Variable('x'), bertini.Variable('y')
    system = bertini.System()
    system.add_function(x*x + y*y - 1)
    system.add_function(x + y)
    system.add_variable_group(bertini.VariableGroup([x, y]))
    return system


def solver_types(system):
    """mptype selects the solver class (endgame + precision model)."""
    names = {mptype: type(bertini.ZeroDimSolver(system, mptype=mptype)).__name__
             for mptype in ('double', 'multiple', 'adaptive')}
    assert names['double']   == 'ZeroDimSolverDoublePrecision'
    assert names['multiple'] == 'ZeroDimSolverFixedMultiplePrecision'
    assert names['adaptive'] == 'ZeroDimSolverAdaptivePrecision'


def reading_solutions(system):
    """The model changes the type of the numbers; convert with complex()."""
    bertini.random.set_random_seed(2)

    result_double = bertini.ZeroDimSolver(system, mptype='double').solve()
    assert result_double.solutions[0].dtype == np.complex128

    result_adaptive = bertini.ZeroDimSolver(system, mptype='adaptive').solve()
    assert str(result_adaptive.solutions[0].dtype) == 'complex_mp'     # bertini.complex_mp

    # the same code reads either one:
    def to_python(solution):
        return np.array([complex(c) for c in solution])

    for result in (result_double, result_adaptive):
        pts = sorted(tuple(np.round(to_python(s).real, 4)) for s in result.solutions)
        assert pts == [(-0.7071, 0.7071), (0.7071, -0.7071)]


def setting_precision(system):
    """Fixed multiple works at one precision everywhere (the system needs nothing set: it evaluates
    at the precision of the points it is handed); adaptive manages its own."""
    bertini.default_precision(40)                  # 40 digits for this solve
    m = bertini.ZeroDimSolver(system, mptype='multiple')
    result = m.solve()
    assert len(result.solutions) == 2
    assert result.solutions[0][0].precision == 40 # the points carry the digits

    bertini.default_precision(30)                  # restore a modest default

    from bertini.tracking import AMPConfig
    amp = bertini.ZeroDimSolver(system, mptype='adaptive')
    assert amp.get_config(AMPConfig).maximum_precision == 300
    amp.update(maximum_precision=200)                   # tighten the ceiling
    assert amp.get_config(AMPConfig).maximum_precision == 200


def shared_config_surface(system):
    """Apart from precision-specific knobs, the configs are the same across models."""
    shared = {'tolerances', 'zero_dim', 'post_processing', 'auto_retrack'}
    for mptype in ('double', 'multiple', 'adaptive'):
        names = set(bertini.ZeroDimSolver(system, mptype=mptype).config_names())
        assert shared <= names


def adaptive_precision_bounds(system):
    """The five bounds of the adaptive-precision criteria: auto by default and worked out when each
    solve starts, or chosen; a homotopy that is not polynomial needs its two evaluation bounds chosen."""
    from bertini.tracking import AMPConfig
    solver = bertini.ZeroDimSolver(system)
    assert solver.get_config(AMPConfig).coefficient_bound == 'auto'
    bounds = solver.solve().adaptive_precision_bounds
    assert (bounds['degree_bound'], bounds['linear_solve_error_bound']) == (2.0, 9.0)

    solver.set(coefficient_bound=1000)
    bounds = solver.solve().adaptive_precision_bounds
    assert bounds['coefficient_bound'] == 1000.0
    assert bounds['jacobian_eval_error_bound'] == bounds['function_eval_error_bound'] == 2000.0

    assert bertini.ZeroDimSolver(system, mptype='double').solve().adaptive_precision_bounds is None

    u, v, a = bertini.variables(['u', 'v', 'a'])
    exponential = (bertini.System().add_variable_group([u, v]).add_parameter(a)
                   .add_function(bertini.exp(u) - a).add_function(v - u))
    evaluation_bounds = AMPConfig()
    evaluation_bounds.jacobian_eval_error_bound = 10
    evaluation_bounds.function_eval_error_bound = 10
    homotopy = bertini.parameter_homotopy(exponential, gamma='none', projectivize=False)
    solver = bertini.HomotopySolver(homotopy, amp_config=evaluation_bounds)
    start_point = np.array([bertini.multiprec.complex_mp('0'), bertini.multiprec.complex_mp('0')])
    result = solver.solve([start_point], start_parameters={a: 1}, target_parameters={a: 2})
    assert round(complex(result.solutions[0][0]).real, 6) == 0.693147     # log 2


def main():
    system = build_system()
    solver_types(system)
    reading_solutions(system)
    setting_precision(system)
    shared_config_surface(system)
    adaptive_precision_bounds(system)


if __name__ == '__main__':
    main()
