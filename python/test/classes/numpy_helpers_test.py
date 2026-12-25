"""Vectorized mp helpers (#298, #301): real/imag/abs/conj/round/sum/norm/is_real stay mp-native over
a scalar / list / numpy array, so values do not collapse to float64."""

import builtins

import numpy as np
import pytest

import bertini as pb
import bertini.multiprec as mp
from bertini.multiprec import real_mp, complex_mp


@pytest.fixture
def pt():
    return np.array([complex_mp("1.5"), complex_mp(2, 3)], dtype=object)


def test_real_imag_stay_real_mp(pt):
    re = pb.real(pt)
    im = pb.imag(pt)
    assert all(isinstance(v, real_mp) for v in re)
    assert all(isinstance(v, real_mp) for v in im)
    assert [str(v) for v in re] == ['1.5', '2']
    assert [str(v) for v in im] == ['0', '3']


def test_abs_is_real_mp_magnitude(pt):
    a = pb.abs(pt)
    assert all(isinstance(v, real_mp) for v in a)
    assert abs(float(a[1]) - (13 ** 0.5)) < 1e-12   # |2 + 3i| = sqrt(13)


def test_conj_negates_imaginary(pt):
    c = pb.conj(pt)
    assert complex(c[1]) == complex(2, -3)


def test_round_stays_mp(pt):
    r = pb.round(real_mp("2.34567"), 2)
    assert isinstance(r, real_mp)
    assert str(r) == '2.35'
    # complex rounds both parts
    rc = pb.round(complex_mp("1.23456", "7.89123"), 2)
    assert isinstance(rc, complex_mp)


def test_is_real_predicate(pt):
    assert pb.is_real(pt) is False                                    # has a 2+3i entry
    assert pb.is_real([complex_mp("1.0"), complex_mp("2.0")]) is True
    assert pb.is_real([complex_mp(0, 1e-20)], tol=1e-10) is True      # tiny imaginary within tol


@pytest.mark.parametrize("as_", ["mp array", "mp list", "complex list", "complex128 array"])
def test_is_real_is_relative_to_the_size_of_the_point(as_):
    # #637: a real root of size 2e7 carries imaginary parts of its relative accuracy times 2e7
    def point(*zs):
        if as_ == "mp array":
            return np.array([complex_mp(z.real, z.imag) for z in zs], dtype=np.dtype(complex_mp))
        if as_ == "mp list":
            return [complex_mp(z.real, z.imag) for z in zs]
        if as_ == "complex list":
            return list(zs)
        return np.array(zs, dtype=np.complex128)

    assert pb.is_real(point(complex(2e7, 1.3e-8), 1)) is True
    assert pb.is_real(point(complex(2e7, 1.0), 1)) is False           # 5e-8 of its size
    assert pb.is_real(point(complex(1, 1e-2), 2e7)) is True           # the size is the largest coordinate
    assert pb.is_real(point(complex(0.5, 5e-9), 0.1)) is True         # up to size 1, absolute
    assert pb.is_real(point(complex(0.5, 2e-8), 0.1)) is False
    assert pb.is_real(point(complex(2e7, 1.0), 1), tol=1e-7) is True  # tol is relative too


def test_is_real_agrees_with_the_systems_judgement():
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x * x - 1)
    sys.add_function(y - 2 * x)
    threshold = pb.nag_algorithm.PostProcessingConfig().real_threshold
    for imaginary in (1e-9, 1.3e-8, 1e-6, 1e-1, 1.0):
        p = np.array([complex(2e7, imaginary), complex(4e7, 0)])
        assert pb.is_real(p) == sys.is_real(p, threshold), imaginary


def test_sum_and_norm_stay_mp():
    s = pb.sum([real_mp(1), real_mp(2), real_mp(3)])
    assert isinstance(s, real_mp)
    assert float(s) == 6.0
    n = pb.norm([real_mp(3), real_mp(4)])
    assert isinstance(n, real_mp)
    assert abs(float(n) - 5.0) < 1e-40                                # full-precision 5, not float noise


def test_helpers_work_on_scalars_too():
    assert isinstance(pb.real(complex_mp(1, 2)), real_mp)
    assert isinstance(pb.abs(complex_mp(3, 4)), real_mp)
    assert abs(float(pb.abs(complex_mp(3, 4))) - 5.0) < 1e-12


def test_components_on_arrays():
    w = np.array([complex_mp(1, 2), complex_mp(3, 4)])
    assert [str(t) for t in pb.real(w)] == ['1', '3']
    assert [str(t) for t in pb.imag(w)] == ['2', '4']
    assert str(pb.abs(np.array([complex_mp(3, 4)]))[0]) == '5'
    assert pb.arg(w)[0] == mp.arg(w[0])
    assert complex(pb.conj(w)[1]) == complex(3, -4)


def test_arg_on_scalars_and_reals():
    assert pb.arg(complex_mp(0, 1)) == mp.arg(complex_mp(0, 1))
    # arg of a negative real is pi
    assert mp.abs(pb.arg(np.array([real_mp(-2)]))[0] - mp.arg(complex_mp(-2))) == 0
    # plain python numbers give floats
    assert pb.arg(1j) == pytest.approx(np.pi / 2)


def test_round_stays_decimal():
    assert str(pb.round(real_mp('2.34567'), 2)) == '2.35'


def test_builtin_fallback_on_plain_python():
    # the names that shadow builtins still behave sanely on plain python input
    assert pb.abs(-3) == 3
    assert pb.sum([1, 2, 3]) == 6
    assert pb.round(2.345, 1) == builtins.round(2.345, 1)
