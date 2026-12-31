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


# --- #302: metadata_for(point) ---------------------------------------------------------------

def test_metadata_for_point_returns_representative(double_root):
    _, result = double_root
    pt = result.solutions[0]                                            # (0,0)
    md = result.metadata_for(pt, tol=1e-5)
    assert md.solution.multiplicity == 4                                         # a single record, learns m
    assert md.solution.is_solution_representative


def test_metadata_for_point_coincident_is_a_list(double_root):
    _, result = double_root
    pt = result.solutions[0]
    all_md = result.metadata_for(pt, tol=1e-5, coincident=True)
    assert isinstance(all_md, list)
    assert len(all_md) == 4                                             # all coincident copies


def test_metadata_for_missing_point_raises(double_root):
    _, result = double_root
    far = np.array(result.solutions[0])
    for i in range(len(far)):
        far[i] = far[i] + 1000
    with pytest.raises(RuntimeError):
        result.metadata_for(far, tol=1e-5)


def test_metadata_for_defaults_tol_to_the_results_same_point_tolerance(four_simple_roots):
    # omitting tol uses the result's own same-point tolerance, so metadata_for(pt) Just Works
    # on a point taken straight from the result's solutions (the motivating loop).
    _, result = four_simple_roots
    got = 0
    for r in result.solutions.real:
        md = result.metadata_for(r)                                    # no tol -> default
        assert md.solution.multiplicity == 1
        got += 1
    assert got == 4


def test_default_point_match_tolerance_is_exposed_and_positive(four_simple_roots):
    _, result = four_simple_roots
    tol = result.default_point_match_tolerance
    assert isinstance(tol, float)                                      # NumErrorT -> Python float
    assert tol > 0
    # omitting tol matches passing exactly this value
    r = result.solutions.real[0]
    a = result.metadata_for(r)
    b = result.metadata_for(r, tol=tol)
    assert a.solution.multiplicity == b.solution.multiplicity


def test_metadata_for_nonpositive_tol_is_treated_as_default(four_simple_roots):
    # the sentinel contract: tol <= 0 means "use the default", not "match nothing"
    _, result = four_simple_roots
    r = result.solutions.real[0]
    md = result.metadata_for(r, tol=0.0)
    assert md.solution.multiplicity == 1
    md = result.metadata_for(r, tol=-1.0)
    assert md.solution.multiplicity == 1


def test_metadata_for_default_tol_coincident_list(double_root):
    # default tol works for the coincident (list) form too -- (0,0) has multiplicity 4
    _, result = double_root
    all_md = result.metadata_for(result.solutions[0], coincident=True)
    assert isinstance(all_md, list)
    assert len(all_md) == 4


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
    assert sum(1 for m in md if m.solution.is_finite) == 2
    g0 = [None if e is None else e.group(0) for e in full]
    assert len(g0) == 4                                                # still one per path
    for p, q, m in zip(full, g0, md):
        if m.solution.is_finite:
            assert len(p) == 2 and len(q) == 2                         # the one group is everything
        else:
            assert p is None and q is None                             # no endpoint, nothing to project
    xs = sorted({round(float(q[0].real)) for q, m in zip(g0, md) if m.solution.is_finite})
    assert xs == [-1, 1]


def test_group_projection_in_to_dataframe():
    pd = pytest.importorskip('pandas')
    x, y = pb.variables(['x', 'y'])
    sys, result = _solve([x * x - 1, y * y - 1], [[x], [y]])
    df = result.to_dataframe(group=0)
    assert len(df) == 4
    assert all(len(sol) == 1 for sol in df.solution)                   # solution cell holds only group 0
