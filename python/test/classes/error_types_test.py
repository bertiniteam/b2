"""b2's exception types reach Python as classes of their own (bertiniteam/b2#591, ADR-0089)."""
import pickle

import numpy as np
import pytest

import bertini as pb
from bertini.nag_algorithm import WitnessSetMultiplePrecision

BUILTIN = {'InvalidArgument': ValueError, 'InvalidOperation': RuntimeError,
           'UnsuitableSystem': ValueError, 'ParseError': ValueError,
           'NotSupported': NotImplementedError, 'InternalError': RuntimeError,
           'NumericalError': ArithmeticError, 'IncompatibleObserver': TypeError}


def _system(*functions, groups=('xy',)):
    s = pb.System()
    for g in groups:
        s.add_variable_group(pb.variables(list(g)))
    s.add_functions(list(functions))
    return s


def _circle():
    x, y = pb.variables(['x', 'y'])
    return _system(x**2 + y**2 - 1)


def _wrong_size():
    _circle().eval(np.array([1 + 0j]))


def _patch_before_homogenizing():
    _circle().auto_patch()


def _under_determined():
    pb.ZeroDimSolver(_circle())


def _not_a_system():
    pb.System.from_canonical('not a system')


def _homogenize_a_block_with_two_groups():
    s = _system(groups=('x', 'y'))
    s.add_linear_forms_block(2, _row(3))
    s.homogenize()


def _tracker_observer_on_a_solver():
    x, y = pb.variables(['x', 'y'])
    solver = pb.ZeroDimSolver(_system(x**2 - 1, y**2 - 1))
    solver.add_observer(pb.tracking.observers.amp.CustomObserver())


RAISED_BY = {'InvalidArgument': _wrong_size, 'InvalidOperation': _patch_before_homogenizing,
             'UnsuitableSystem': _under_determined, 'ParseError': _not_a_system,
             'NotSupported': _homogenize_a_block_with_two_groups,
             'IncompatibleObserver': _tracker_observer_on_a_solver}
# InternalError and NumericalError have no such function: the first needs a bug, and a solve or a
# tracker turns the second into a success code.


@pytest.mark.parametrize('name', RAISED_BY)
def test_an_error_arrives_as_its_own_class(name):
    with pytest.raises(pb.Error) as caught:
        RAISED_BY[name]()
    assert type(caught.value) is getattr(pb, name)
    assert str(caught.value)


@pytest.mark.parametrize('name', BUILTIN)
def test_each_class_is_an_error_a_runtime_error_and_its_builtin(name):
    cls = getattr(pb, name)
    assert issubclass(cls, pb.Error)
    assert issubclass(cls, RuntimeError)     # what everything was, so existing handlers still work
    assert issubclass(cls, BUILTIN[name])
    assert cls.__module__ == 'bertini' and cls.__doc__


@pytest.mark.parametrize('name', ['Error', *BUILTIN])
def test_an_error_pickles(name):
    """So it crosses a multiprocessing pool as itself."""
    loaded = pickle.loads(pickle.dumps(getattr(pb, name)('a message')))
    assert type(loaded) is getattr(pb, name) and str(loaded) == 'a message'


def test_solve_refuses_an_under_determined_system_by_type():
    with pytest.raises(pb.NotSupported, match='positive-dimensional') as caught:
        pb.solve(_circle())
    assert isinstance(caught.value.__cause__, pb.UnsuitableSystem)


def test_solve_does_not_take_every_unsuitable_system_for_an_under_determined_one():
    x, y = pb.variables(['x', 'y'])
    with pytest.raises(pb.UnsuitableSystem, match='non-polynomial'):
        pb.solve(_system(pb.sin(x) - y, x - y))


@pytest.mark.parametrize('index', [1, 2, 1000])
def test_a_witness_point_past_the_last_is_an_index_error(index):
    """One past the end used to read memory that is not a point, and crash (#592)."""
    w = WitnessSetMultiplePrecision()
    with pytest.raises(IndexError):
        w.get_point(0)
    w.add_point(np.array([pb.complex_mp(1), pb.complex_mp(2)]))
    assert complex(w.get_point(0)[1]) == 2
    with pytest.raises(IndexError):
        w.get_point(index)


def _row(columns):
    return np.array([[pb.complex_mp(k + 1) for k in range(columns)]], dtype=pb.complex_mp)


def _add_linear_forms(s, columns):
    s.add_linear_forms_block(2, _row(columns))


def _add_products_of_linears(s, columns):
    s.add_products_of_linears_block(2, [_row(3), _row(columns)])


@pytest.mark.parametrize('add', [_add_linear_forms, _add_products_of_linears])
def test_a_block_of_the_wrong_width_is_refused(add):
    """It used to be accepted, and evaluated to a wrong value (#593)."""
    s = _system()
    add(s, 3)
    assert complex(s.eval(np.array([1 + 0j, 1 + 0j]))[-1]) == 6
    for columns in (1, 2, 4, 5):
        with pytest.raises(pb.InvalidArgument, match='%d columns.*needs 3' % columns):
            add(_system(), columns)


@pytest.mark.parametrize('num_vars', [1, 3, 50])
def test_a_block_for_another_number_of_variables_is_refused(num_vars):
    """It read past the end of the point, and gave a value all the same (#593)."""
    row = _row(num_vars + 1)
    for add in (lambda s: s.add_linear_forms_block(num_vars, row),
                lambda s: s.add_products_of_linears_block(num_vars, [row])):
        s = _system()
        add(s)
        with pytest.raises(pb.InvalidArgument, match='%d variables' % num_vars):
            s.eval(np.array([1 + 0j, 1 + 0j]))
        with pytest.raises(pb.InvalidArgument, match='%d variables' % num_vars):
            s.eval_jacobian(np.array([1 + 0j, 1 + 0j]))
