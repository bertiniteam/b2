"""The filtered views of a result's solutions: all / real / nonsingular / singular.

The filtering logic is pinned in C++ (zero_dim.cpp, filtered_solution_accessors).  Here we verify
the binding: the counts, that each kind is a subset of the finite set, and that they agree with
result.report.
"""

import bertini as pb
from bertini import ZeroDimSolver


def _one_var_result(build):
    x = pb.Variable('x')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x]))
    sys.add_function(build(x))
    s = ZeroDimSolver(sys, mptype='double')
    return s.solve()


def test_finite_real_nonsingular_roots():
    result = _one_var_result(lambda x: x * x - 1)          # roots +/-1: finite, real, nonsingular
    assert len(result.solutions) == 2
    assert len(result.solutions.real) == 2
    assert len(result.solutions.nonsingular) == 2
    assert len(result.solutions.singular) == 0


def test_complex_roots_are_finite_but_not_real():
    result = _one_var_result(lambda x: x * x + 1)          # roots +/-i: finite, not real
    assert len(result.solutions) == 2
    assert len(result.solutions.real) == 0
    assert len(result.solutions.nonsingular) == 2
    assert len(result.solutions.singular) == 0


def test_singular_double_root():
    result = _one_var_result(lambda x: x * x)              # double root at 0: singular, real
    finite = len(result.solutions)
    assert finite >= 1
    assert len(result.solutions.singular) == finite
    assert len(result.solutions.nonsingular) == 0
    assert len(result.solutions.real) == finite          # 0 is real


def test_subsets_partition_and_agree_with_report():
    result = _one_var_result(lambda x: x * x - 1)
    r = result.report
    # singular and nonsingular partition the finite set
    assert len(result.solutions.singular) + len(result.solutions.nonsingular) == len(result.solutions)
    # the views agree with the report's counts
    assert len(result.solutions) == r.num_finite_solutions
    assert len(result.solutions.real) == r.num_real
    assert len(result.solutions.singular) == r.num_singular


def test_user_vs_internal_coordinates():
    result = _one_var_result(lambda x: x * x - 1)
    # same count in either representation (the coordinates themselves generally differ)
    internal = [s.paths[0].endpoint_in_internal_coordinates for s in result.solutions]
    assert len(internal) == len(result.solutions)
