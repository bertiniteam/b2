"""Solution-surface UI: dedup by default (#299), metadata-by-point (#302), tolerance point
comparison (#304), and group projection of solutions (Cluster G)."""

import numpy as np
import pytest

import bertini as pb
from bertini import ZeroDimSolver


def _solve(functions, groups):
    sys = pb.System()
    for g in groups:
        sys.add_variable_group(g)
    sys.add_functions(functions)
    solver = ZeroDimSolver(sys)
    return sys, solver.solve()


@pytest.fixture
def double_root():
    # {x^2, y^2} -> the single solution (0,0) of multiplicity 4
    x, y = pb.variables(['x', 'y'])
    sys, result = _solve([x * x, y * y], [[x, y]])
    return sys, result


@pytest.fixture
def four_simple_roots():
    # x^2 - 1, y^2 - 1 -> four distinct simple roots (+-1, +-1)
    x, y = pb.variables(['x', 'y'])
    sys, result = _solve([x * x - 1, y * y - 1], [[x, y]])
    return sys, result


def test_the_corresponding_systems_user_variables_name_each_coordinate_of_an_endpoint():
    """Two affine groups of different sizes, homogenized by the solve: the target system's
    ordering has the two homogenizing variables, and the user ordering is the variables given."""
    x, y, mu = pb.variables(['x', 'y', 'mu'])
    sys, result = _solve([x * x - 1, y * y - 4, mu * x - 3], [[x, y], [mu]])
    names = [str(v) for v in result.corresponding_system.user_variable_ordering()]
    assert names == ['x', 'y', 'mu']
    assert len(result.corresponding_system.variable_ordering()) == 5
    for path in result.paths:
        if path.endpoint is not None:
            assert len(path.endpoint) == len(names)
    assert [str(v) for v in sys.user_variable_ordering()] == names


# --- #299: dedup multiplicities by default ---------------------------------------------------

def test_solutions_dedup_multiplicities_by_default(double_root):
    _, result = double_root
    assert len(result.solutions) == 1                                   # distinct solutions
    assert len([p.endpoint for p in result.paths if p.solution is not None]) == 4    # every endpoint
    assert len(result.solutions) == 1


def test_simple_roots_unaffected_by_merge(four_simple_roots):
    _, result = four_simple_roots
    assert len(result.solutions) == 4
    assert len([p.endpoint for p in result.paths if p.solution is not None]) == 4


# --- #302: solution_at_point(point) ----------------------------------------------------------

def test_solution_at_point_gives_the_solution_with_its_multiplicity(double_root):
    _, result = double_root
    pt = result.solutions[0]                                            # (0,0)
    solution = result.solution_at_point(pt, tolerance=1e-5)
    assert solution is result.solutions[0]
    assert solution.multiplicity == 4
    assert solution.paths[0].metadata.solution.is_solution_representative


def test_the_solution_at_a_point_has_every_path_that_ended_there(double_root):
    _, result = double_root
    pt = result.solutions[0]
    solution = result.solution_at_point(pt, tolerance=1e-5)
    assert len(solution.paths) == 4                                     # all coincident copies
    assert all(path.metadata.solution.multiplicity == 4 for path in solution.paths)


def test_solution_at_point_raises_when_no_solution_is_there(double_root):
    _, result = double_root
    far = np.array(result.solutions[0])
    for i in range(len(far)):
        far[i] = far[i] + 1000
    with pytest.raises(pb.InvalidArgument, match="no solution matches"):
        result.solution_at_point(far, tolerance=1e-5)
    with pytest.raises(pb.InvalidArgument, match="coordinates"):
        result.solution_at_point(np.array(list(far) + [far[0]]))


def test_solution_at_point_needs_no_tolerance_for_a_point_of_the_result(four_simple_roots):
    # with no tolerance given the solve's final tolerance is used, so solution_at_point(pt) finds
    # a point taken straight from the result's solutions (the motivating loop).
    _, result = four_simple_roots
    got = 0
    for r in result.solutions.real:
        assert result.solution_at_point(r) is r
        assert result.solution_at_point(r).multiplicity == 1
        got += 1
    assert got == 4


def test_default_point_match_tolerance_is_exposed_and_positive(four_simple_roots):
    _, result = four_simple_roots
    tol = result.default_point_match_tolerance
    assert isinstance(tol, float)                                      # NumErrorT -> Python float
    assert tol > 0
    # leaving the tolerance out is giving exactly this value
    r = result.solutions.real[0]
    assert result.solution_at_point(r) is result.solution_at_point(r, tolerance=tol)


def test_solution_at_point_refuses_a_tolerance_that_is_not_positive(four_simple_roots):
    _, result = four_simple_roots
    r = result.solutions.real[0]
    for not_positive in (0.0, -1.0):
        with pytest.raises(ValueError, match="positive"):
            result.solution_at_point(r, tolerance=not_positive)


@pytest.mark.parametrize('mptype', ['double', 'multiple', 'adaptive'])
def test_solution_at_point_takes_a_point_written_with_any_kind_of_number(mptype):
    # a result holds its points in one number type, and a caller's point is taken to it: a list, a tuple or an
    # array, of Python's numbers, numpy's or multiprecision ones
    x, y = pb.variables(['x', 'y'])
    system = pb.System().add_variable_group([x, y]).add_functions([x * x - 1, y * y - 4])
    result = ZeroDimSolver(system, mptype=mptype).solve(seed=20270101, show_progress=False)
    tolerance = 1e-8
    expected = result.solution_at_point(np.array([pb.complex_mp(1), pb.complex_mp(-2)]), tolerance=tolerance)
    assert [round(complex(c).real) for c in expected] == [1, -2]
    for point in ([1, -2], (1.0, -2.0), [1 + 0j, -2 + 0j], np.array([1, -2]), np.array([1.0, -2.0]),
                  np.array([1, -2], dtype=complex), [pb.real_mp(1), pb.complex_mp(-2)], [np.float64(1), np.int64(-2)]):
        assert result.solution_at_point(point, tolerance=tolerance) is expected


def test_solution_at_point_refuses_what_is_not_a_point_in_a_sentence(four_simple_roots):
    _, result = four_simple_roots
    with pytest.raises(TypeError, match="vector of coordinates"):
        result.solution_at_point(3)
    with pytest.raises(TypeError, match="vector of coordinates"):
        result.solution_at_point('1, 1')
    with pytest.raises(TypeError, match="coordinate 1 of the point is a str"):
        result.solution_at_point([1, 'one'])
    with pytest.raises(TypeError, match="coordinate 0 of the point is a bool"):
        result.solution_at_point([True, 1])
    with pytest.raises(pb.InvalidArgument, match="coordinates"):
        result.solution_at_point([])


def test_solution_at_point_with_no_tolerance_finds_a_multiple_solution(double_root):
    # (0,0) has multiplicity 4
    _, result = double_root
    assert len(result.solution_at_point(result.solutions[0]).paths) == 4


# --- #304: is_distinct_up_to on solution points ----------------------------------------------

def test_is_distinct_up_to_tells_solutions_apart(four_simple_roots):
    _, result = four_simple_roots
    sols = result.solutions
    assert pb.is_distinct_up_to(sols[0], sols[1], 1e-6)                 # different roots
    assert not pb.is_distinct_up_to(sols[0], sols[0], 1e-6)            # same point


# --- Cluster G: project solutions onto one variable group ------------------------------------

def test_group_projection_of_solutions():
    # two affine groups [x] and [y]; x^2-1, y^2-1 -> (+-1, +-1)
    x, y = pb.variables(['x', 'y'])
    sys, result = _solve([x * x - 1, y * y - 1], [[x], [y]])
    full = list(result.solutions)
    assert len(full) == 4 and all(len(p) == 2 for p in full)

    # by FIFO index
    g0 = [s.group(0) for s in result.solutions]
    assert all(len(p) == 1 for p in g0)                                # just the x coordinate

    # by VariableGroup object
    vg1 = sys.variable_groups()[1]
    g1 = [s.group(vg1) for s in result.solutions]
    assert all(len(p) == 1 for p in g1)

    # the x-coordinates (deduped over the group) are {+1, -1}
    xs = sorted({round(float(p[0].real)) for p in g0})
    assert xs == [-1, 1]


def test_group_projection_of_endpoints_is_none_for_paths_without_an_endpoint():
    # x^2 - 1, x*y - 1 over one group [x, y]: total degree 4, two finite roots (+-1, +-1) and
    # two paths to infinity.  result.paths.endpoints has one entry per path, None for a path
    # that reached no endpoint, and there is nothing of such a path to project onto a group.
    # (A second group -- x and y two-homogeneous -- would draw an mhom
    # start with only two paths and nothing at infinity.)
    x, y = pb.variables(['x', 'y'])
    sys, result = _solve([x * x - 1, x * y - 1], [[x, y]])
    full = result.paths.endpoints
    md = result.paths.metadata
    assert len(full) == 4
    assert sum(1 for m in md if m.endpoint.is_finite) == 2
    g0 = [None if e is None else e.group(0) for e in full]
    assert len(g0) == 4                                                # still one per path
    for p, q, m in zip(full, g0, md):
        if m.endpoint.is_finite:
            assert len(p) == 2 and len(q) == 2                         # the one group is everything
        else:
            assert p is None and q is None                             # no endpoint, nothing to project
    xs = sorted({round(float(q[0].real)) for q, m in zip(g0, md) if m.endpoint.is_finite})
    assert xs == [-1, 1]


def test_group_projection_in_to_dataframe():
    pd = pytest.importorskip('pandas')
    x, y = pb.variables(['x', 'y'])
    sys, result = _solve([x * x - 1, y * y - 1], [[x], [y]])
    df = result.to_dataframe(group=0)
    assert len(df) == 4
    assert all(len(sol) == 1 for sol in df.solution)                   # solution cell holds only group 0
