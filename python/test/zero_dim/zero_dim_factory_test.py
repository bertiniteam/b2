"""The friendly ZeroDimSolver(...) factory selects the right bound solver class by string.

Instead of typing ZeroDimSolverAdaptivePrecision, you say ZeroDimSolver(system) (the defaults) or
ZeroDimSolver(system, endgame=..., mptype=..., startsystem=...).

The bound solver class names only the precision (e.g. ``ZeroDimSolverAdaptivePrecision``).  The start
system is chosen at construction and held polymorphically, and the endgame is a setting of the solver,
``zero_dim.endgame``, so neither is part of the class name: they are verified by behavior and by the
setting here.
"""

import pytest

import bertini as pb
from bertini import ZeroDimSolver
from bertini._pybertini import nag_algorithms as _n


def _system():
    # circle x^2 + y^2 - 1 meeting the line x = y -> two solutions (+/- 1/sqrt 2, +/- 1/sqrt 2).
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x * x + y * y - 1)
    sys.add_function(x - y)
    return sys


def test_defaults_are_powerseries_adaptive():
    # default endgame (power series, Bertini 1's default; ADR-0058) and precision
    solver = ZeroDimSolver(_system())
    assert isinstance(solver, _n.ZeroDimSolverAdaptivePrecision)
    assert solver.get_config('zero_dim').endgame == 'powerseries'


@pytest.mark.parametrize("kwargs, expected_class, expected_endgame", [
    (dict(),                                                   'ZeroDimSolverAdaptivePrecision',       'powerseries'),
    (dict(mptype='double'),                                   'ZeroDimSolverDoublePrecision',         'powerseries'),
    (dict(mptype='dbl'),                                      'ZeroDimSolverDoublePrecision',         'powerseries'),
    (dict(mptype='multiple'),                                 'ZeroDimSolverFixedMultiplePrecision',  'powerseries'),
    (dict(mptype='amp'),                                      'ZeroDimSolverAdaptivePrecision',       'powerseries'),
    (dict(mptype='adaptive'),                                 'ZeroDimSolverAdaptivePrecision',       'powerseries'),
    (dict(endgame='powerseries'),                             'ZeroDimSolverAdaptivePrecision',       'powerseries'),
    (dict(endgame='power_series'),                            'ZeroDimSolverAdaptivePrecision',       'powerseries'),
    (dict(endgame='pseg'),                                    'ZeroDimSolverAdaptivePrecision',       'powerseries'),
    # the start system does not change the type
    (dict(startsystem='mhom'),                                'ZeroDimSolverAdaptivePrecision',       'powerseries'),
    (dict(startsystem='binomial'),                            'ZeroDimSolverAdaptivePrecision',       'powerseries'),
    (dict(endgame='cauchy', mptype='amp', startsystem='mhom'),'ZeroDimSolverAdaptivePrecision',       'cauchy'),
    (dict(endgame='power_series', mptype='dbl', startsystem='linearproduct'),
                                                              'ZeroDimSolverDoublePrecision',         'powerseries'),
])
def test_factory_selects_expected_class_and_endgame(kwargs, expected_class, expected_endgame):
    solver = ZeroDimSolver(_system(), **kwargs)
    assert type(solver).__name__ == expected_class
    assert isinstance(solver, getattr(_n, expected_class))
    assert solver.get_config('zero_dim').endgame == expected_endgame


@pytest.mark.parametrize("bad", [
    dict(endgame='nope'),
    dict(mptype='quad'),
    dict(startsystem='bogus'),
    dict(startsystem='user'),   # user-homotopy is not built by ZeroDimSolver -> use HomotopySolver
])
def test_factory_rejects_unknown_selectors(bad):
    with pytest.raises(ValueError):
        ZeroDimSolver(_system(), **bad)


def test_factory_returns_a_real_solver():
    # the returned object is a genuine solver, not just a class lookup: solve end to end.
    solver = ZeroDimSolver(_system(), mptype='amp')
    result = solver.solve()
    assert len(result.paths) == 2


def test_precision_is_an_integer_number_of_digits():
    import bertini as b
    # precision= is a DIGIT COUNT, the solver's -- not the model selector, and not the session's
    b.default_precision(16)
    solver = ZeroDimSolver(_system(), mptype='multiple', precision=80)
    # the digit count took effect: the solver says it, and the solve runs at it
    assert solver.get_config('fixed_precision').precision == 80
    assert {m.max_precision_used for m in solver.solve().paths.metadata} == {80}
    assert b.default_precision() == 16                     # and the default precision is left alone (#119)
    assert isinstance(solver, _n.ZeroDimSolverFixedMultiplePrecision)   # mptype picked the class


def test_precision_as_a_string_is_the_deprecated_model_alias():
    import warnings
    # a STRING precision is the old model-selector alias: honored, but warns
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        solver = ZeroDimSolver(_system(), precision='amp')
    assert isinstance(solver, _n.ZeroDimSolverAdaptivePrecision)
    assert any(issubclass(x.category, DeprecationWarning) for x in w)


def test_user_startsystem_points_at_homotopy_solver():
    with pytest.raises(ValueError, match='HomotopySolver'):
        ZeroDimSolver(_system(), startsystem='user')


def _two_affine_group_system():
    # x*y - 1, x + y over groups {x}, {y}: a multihomogeneous system (total degree would throw).
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x]))
    sys.add_variable_group(pb.VariableGroup([y]))
    sys.add_function(x * y - 1)
    sys.add_function(x + y)
    return sys


def _projective_system():
    x0, x1 = pb.Variable('x0'), pb.Variable('x1')
    sys = pb.System()
    sys.add_hom_variable_group(pb.VariableGroup([x0, x1]))
    sys.add_function(x0 * x0 - x1 * x1)
    return sys


def test_startsystem_inferred_from_variable_groups():
    # default startsystem='infer' mirrors the C++ blackbox InferStartType: a single affine group is
    # total degree; two-or-more groups, or any projective group, is multihomogeneous.  Since the start
    # system is no longer in the solver type, we verify the inference BEHAVIORALLY: a multi-group /
    # projective system would THROW ("more than one affine variable group") if total degree were
    # (wrongly) inferred, so successfully constructing AND solving it proves MHom was chosen.
    single = ZeroDimSolver(_system())
    assert len(single.solve().solutions) == 2

    multi = ZeroDimSolver(_two_affine_group_system())     # total degree would throw here
    assert len(multi.solve().solutions) == 2       # x*y=1, x+y=0 -> (i,-i) and (-i,i)

    proj = ZeroDimSolver(_projective_system())            # projective group -> MHom
    assert len(proj.solve().paths) >= 1


def test_fixed_multiple_precision_solves():
    # Regression: a fixed-multiple zero-dim solve used to throw at the start of tracking --
    # "start point ... has differing precision from default (20!=16)" -- because the start points
    # (default precision) and the config-driven thread precision (double) disagreed.  The ambient
    # precision is now uniform (sourced from the multiprecision default), so a plain multiple-
    # precision solve completes.  See ZeroDimConfig::initial_precision.
    solver = ZeroDimSolver(_system(), mptype='multiple')
    assert len(solver.solve().solutions) == 2
