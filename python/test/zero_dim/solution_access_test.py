"""Reading a solve's result: its paths, its finite and infinite parts, and to_dataframe.

These are binding-layer / Python-sugar interface tests (the numerical correctness of the solve
itself is gated by the C++ suite).  The system {x*y - 1, x - 1} has Bezout number 2 but exactly
ONE affine solution (x=1, y=1); the second total-degree path necessarily diverges, so it gives a
reliable mix of one finite and one at-infinity endpoint to exercise the category accessors.
"""

import sys

import pytest

import bertini as pb
from bertini import ZeroDimSolver


@pytest.fixture
def two_circles_result():
    """x^2 + y^2 - 1 = 0 and x + y = 0: two finite solutions, none at infinity."""
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_function(x**2 + y**2 - 1)
    sys.add_function(x + y)
    sys.add_variable_group(pb.VariableGroup([x, y]))
    solver = ZeroDimSolver(sys)
    return solver.solve()


@pytest.fixture
def one_finite_one_infinite_result():
    """x*y - 1 = 0 and x - 1 = 0: Bezout 2, one finite solution (1,1), one path to infinity."""
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_function(x * y - 1)
    sys.add_function(x - 1)
    sys.add_variable_group(pb.VariableGroup([x, y]))
    solver = ZeroDimSolver(sys)
    return solver.solve()


# --- the paths of a result, and its finite and infinite parts ---

def test_the_paths_are_one_endpoint_per_path(two_circles_result):
    assert len(two_circles_result.paths.endpoints) == 2


def test_solutions_are_the_finite_solutions(two_circles_result):
    # result.solutions holds the finite genuine solutions (here all 2 are finite).
    assert len(two_circles_result.solutions) == 2


# --- paths.infinite: the at-infinity complement of the solutions ---

def test_infinite_paths_complement(one_finite_one_infinite_result):
    result = one_finite_one_infinite_result
    assert len(result.paths.endpoints) == 2
    assert len(result.solutions) == 1
    assert len(result.paths.infinite) == 1
    # no failed paths here, so finite + infinite partitions the whole list
    assert len(result.solutions) + len(result.paths.infinite) == len(result.paths)


def test_no_infinite_paths_when_all_finite(two_circles_result):
    assert len(two_circles_result.paths.infinite) == 0
    assert len(two_circles_result.solutions) == 2


# --- to_dataframe: the "database of solutions" ---

def test_to_dataframe_finite_only_by_default(one_finite_one_infinite_result):
    pd = pytest.importorskip("pandas")
    df = one_finite_one_infinite_result.to_dataframe()
    # omit_infinite defaults True: just the one genuine finite solution
    assert len(df) == 1
    assert bool(df['is_finite'].all())
    # the whole point lives in one 'solution' column -- coordinates are NOT exploded into x0,x1,...
    assert 'solution' in df.columns
    assert 'x0' not in df.columns and 'x1' not in df.columns
    assert len(df['solution'].iloc[0]) == 2          # a 2-vector for this 2-variable system
    for col in ('is_finite', 'is_real', 'is_singular', 'multiplicity', 'endgame_success_code'):
        assert col in df.columns


def test_to_dataframe_all_paths(one_finite_one_infinite_result):
    pd = pytest.importorskip("pandas")
    df = one_finite_one_infinite_result.to_dataframe(omit_infinite=False)
    assert len(df) == 2                       # every tracked path
    assert int(df['is_finite'].sum()) == 1    # one finite, one at infinity


def test_to_dataframe_filters_match_accessors(one_finite_one_infinite_result):
    pd = pytest.importorskip("pandas")
    result = one_finite_one_infinite_result
    df = result.to_dataframe(omit_infinite=False)
    assert len(df[df.is_finite]) == len(result.solutions)
    assert len(df[~df.is_finite]) == len(result.paths.infinite)


def test_to_dataframe_coords_match_points(two_circles_result):
    pd = pytest.importorskip("pandas")
    df = two_circles_result.to_dataframe()
    pts = two_circles_result.solutions
    assert len(df) == len(pts)
    # the solution column reproduces each finite solution's first coordinate
    key = lambda z: (z.real, z.imag)
    df_x0 = sorted((complex(v[0]) for v in df['solution']), key=key)
    pt_x0 = sorted((complex(p[0]) for p in pts), key=key)
    for a, b in zip(df_x0, pt_x0):
        assert a == pytest.approx(b)


@pytest.fixture
def four_root_result():
    """x^2 - 1 = 0 and y^2 - 1 = 0: four distinct finite roots (+/-1, +/-1)."""
    x, y = pb.Variable('x'), pb.Variable('y')
    sys_ = pb.System()
    sys_.add_function(x * x - 1)
    sys_.add_function(y * y - 1)
    sys_.add_variable_group(pb.VariableGroup([x, y]))
    solver = ZeroDimSolver(sys_)
    return solver.solve()


def test_to_dataframe_solutions_are_independent_per_row(four_root_result):
    """Regression: the solution column must hold each row's OWN point.

    to_dataframe stored the value returned by indexing the eigenpy solution vector, which is a
    view aliasing a reused internal buffer; the live references then collapsed so every row showed
    the same point.  Two rows never triggered it -- it needs several distinct solutions.  The four
    roots (+/-1, +/-1) have two distinct x-values and two distinct y-values, so an aliased frame
    would show only one.  Assert the DataFrame reproduces the result's solutions exactly.
    """
    pytest.importorskip("pandas")
    result = four_root_result
    df = result.to_dataframe()
    assert len(df) == 4

    key = lambda z: (round(z.real, 6), round(z.imag, 6))
    for coord in (0, 1):
        from_df  = sorted((complex(v[coord]) for v in df['solution']), key=key)
        from_pts = sorted((complex(p[coord]) for p in result.solutions), key=key)
        for a, b in zip(from_df, from_pts):
            assert a == pytest.approx(b)
    # the x-coordinates really are both +1 and -1 (not one value repeated)
    assert {round(complex(v[0]).real) for v in df['solution']} == {-1, 1}


def test_to_dataframe_has_system_reference_column(four_root_result):
    """Each row carries a reference to the system its solution satisfies (one shared object)."""
    pytest.importorskip("pandas")
    df = four_root_result.to_dataframe()
    assert 'system' in df.columns
    assert all(isinstance(s, pb.System) for s in df['system'])
    assert df['system'].map(id).nunique() == 1          # a single shared reference, not N copies


@pytest.fixture
def multiplicity_result():
    """x^2 = 0 and y^2 = 0: a single solution (0,0) of multiplicity four (four coincident paths)."""
    x, y = pb.Variable('x'), pb.Variable('y')
    sys_ = pb.System()
    sys_.add_function(x * x)
    sys_.add_function(y * y)
    sys_.add_variable_group(pb.VariableGroup([x, y]))
    solver = ZeroDimSolver(sys_)
    return solver.solve()


def test_to_dataframe_merges_multiplicities_by_default(multiplicity_result):
    """The m coincident copies of a multiplicity-m point collapse to one representative row."""
    pytest.importorskip("pandas")
    df = multiplicity_result.to_dataframe()
    assert len(df) == 1                          # one representative for the (0,0) cluster
    assert int(df['multiplicity'].iloc[0]) == 4  # but it still records the multiplicity
    assert bool(df['multiplicity_representative'].all())


def test_to_dataframe_can_keep_every_copy(multiplicity_result):
    """merge_multiplicities=False keeps all m endpoints, including the duplicates."""
    pytest.importorskip("pandas")
    df = multiplicity_result.to_dataframe(merge_multiplicities=False)
    assert len(df) == 4                                       # every coincident endpoint
    assert int(df['multiplicity_representative'].sum()) == 1  # still exactly one representative


def test_merge_is_a_noop_for_simple_roots(four_root_result):
    """With no multiplicities, merging changes nothing -- every root is its own representative."""
    pytest.importorskip("pandas")
    merged = four_root_result.to_dataframe()
    kept = four_root_result.to_dataframe(merge_multiplicities=False)
    assert len(merged) == len(kept) == 4


def test_to_dataframe_without_pandas_raises(two_circles_result, monkeypatch):
    """When pandas is absent, to_dataframe raises a helpful ImportError (not the point accessors)."""
    monkeypatch.setitem(sys.modules, 'pandas', None)   # makes `import pandas` raise ImportError
    with pytest.raises(ImportError, match="pandas"):
        two_circles_result.to_dataframe()
