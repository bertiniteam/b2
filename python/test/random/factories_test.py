"""The bounded-modulus draws of bertini.random (#294, renamed in #519), the exact rational draws,
and the ``vg @ coeffs`` projection sugar.

A real draw is a genuine ``real_mp`` (not a ``complex_mp`` with zero imaginary part), the draws are
seed-reproducible and continuous (so a real projection direction is generic), and ``vg @ coeffs``
builds the single linear-combination node.
"""

import numpy as np

import bertini as pb
from bertini import symbolics as sym
from bertini.multiprec import real_mp, complex_mp
from bertini.symbolics import AbstractNode, Complex


def test_a_real_draw_is_real_mp():
    r = pb.random.real_bounded_modulus()
    assert isinstance(r, real_mp)


def test_a_complex_draw_is_complex_mp():
    c = pb.random.complex_bounded_modulus()
    assert isinstance(c, complex_mp)


def test_vector_element_types():
    vr = pb.random.real_bounded_modulus(4)
    vc = pb.random.complex_bounded_modulus(4)
    assert len(vr) == 4 and len(vc) == 4
    assert all(isinstance(x, real_mp) for x in vr)
    assert all(isinstance(x, complex_mp) for x in vc)


def test_vectors_are_seed_reproducible_and_seed_sensitive():
    pb.random.seed(1234)
    a = [repr(x) for x in pb.random.real_bounded_modulus(5)]

    pb.random.seed(1234)
    b = [repr(x) for x in pb.random.real_bounded_modulus(5)]
    assert a == b                                  # same seed -> same vector

    pb.random.seed(4321)
    c = [repr(x) for x in pb.random.real_bounded_modulus(5)]
    assert a != c                                  # a different seed -> a different vector


def test_variablegroup_matmul_is_the_linear_combination():
    x, y, z = pb.Variable('x'), pb.Variable('y'), pb.Variable('z')
    vg = pb.VariableGroup([x, y, z])
    coeffs = pb.random.real_bounded_modulus(3)

    pi = vg @ coeffs                               # sum_i coeffs[i] * vg[i], a single node

    pt = [complex_mp(2), complex_mp(-3), complex_mp(5)]
    got = complex(pi.eval(x=pt[0], y=pt[1], z=pt[2]))
    want = complex(coeffs[0]) * 2 + complex(coeffs[1]) * (-3) + complex(coeffs[2]) * 5
    assert abs(got - want) < 1e-9, (got, want)


# --- symbolic (node) forms: random constants ready to drop into an expression ---

def test_random_real_symbolic_is_a_real_node():
    n = pb.random.real_bounded_modulus(symbolic=True)
    assert isinstance(n, AbstractNode)
    assert isinstance(n, Complex)                  # a real literal is a zero-imaginary Complex leaf
    assert n.value().imag == 0                      # ... and its imaginary part really is 0


def test_random_complex_symbolic_is_a_complex_node():
    n = pb.random.complex_bounded_modulus(symbolic=True)
    assert isinstance(n, AbstractNode)
    assert isinstance(n, Complex)


def test_symbolic_default_is_still_the_numeric_value():
    # symbolic defaults False -- the pre-existing value-returning behavior is unchanged
    assert isinstance(pb.random.real_bounded_modulus(), real_mp)
    assert isinstance(pb.random.complex_bounded_modulus(), complex_mp)
    assert isinstance(pb.random.real_bounded_modulus(symbolic=False), real_mp)


def test_a_symbolic_vector_is_an_array_of_nodes():
    v = pb.random.complex_bounded_modulus(4, symbolic=True)
    assert len(v) == 4
    assert all(isinstance(e, AbstractNode) for e in v)


def test_the_symbolics_namespace_has_no_random_draws():
    # every draw lives in bertini.random, and nowhere else (#519)
    assert not hasattr(sym, 'random_real') and not hasattr(sym, 'random_complex')
    assert not hasattr(sym.Rational, 'rand') and not hasattr(sym.Rational, 'rand_real')
    assert not hasattr(pb, 'random_matrix') and not hasattr(pb, 'random_vector')


def test_symbolic_node_evaluates_to_the_value_it_wraps():
    # the node is a genuine constant carrying the drawn value: it evaluates back to it
    pb.random.seed(99)
    n = pb.random.real_bounded_modulus(symbolic=True)
    drawn = n.value()                               # the stored complex_mp
    got = n.eval()                                  # a constant node needs no point
    assert abs(complex(got) - complex(drawn)) < 1e-12


def test_symbolic_node_drops_into_an_expression():
    x = pb.Variable('x')
    a = pb.random.real_bounded_modulus(symbolic=True)
    expr = a * x                                    # a random real coefficient times a variable
    # eval at x = 4 must equal (coefficient) * 4
    got = complex(expr.eval(x=complex_mp(4)))
    want = complex(a.value()) * 4
    assert abs(got - want) < 1e-12, (got, want)


def test_symbolic_precision_follows_default_precision():
    # a random float node is only as precise as its draw: the current default precision
    pb.default_precision(200)
    assert pb.random.real_bounded_modulus(symbolic=True).value().precision == 200
    assert pb.random.complex_bounded_modulus(symbolic=True).value().precision == 200


def test_symbolic_draws_are_seed_reproducible():
    pb.random.seed(2024)
    a = repr(pb.random.real_bounded_modulus(symbolic=True))
    pb.random.seed(2024)
    b = repr(pb.random.real_bounded_modulus(symbolic=True))
    assert a == b                                   # same seed -> same node
    pb.random.seed(2025)
    c = repr(pb.random.real_bounded_modulus(symbolic=True))
    assert a != c                                   # a different seed -> a different node


def test_a_rational_draw_is_exact():
    from fractions import Fraction
    from bertini.multiprec import rational_mp
    from bertini.symbolics import Rational
    pb.random.seed(31)
    q = pb.random.rational()
    assert isinstance(q, rational_mp)
    v = pb.random.rational((2, 3))
    assert v.shape == (2, 3) and all(isinstance(e, rational_mp) for e in v.ravel())
    node = pb.random.rational(symbolic=True)
    assert isinstance(node, Rational) and node.value_imag() == 0
    z = pb.random.complex_rational()
    assert isinstance(z, Rational) and z.value_imag() != 0
    assert pb.random.complex_rational(3).shape == (3,)


def test_the_digits_of_a_rational_set_its_size():
    from fractions import Fraction
    pb.random.seed(32)
    small = [Fraction(str(pb.random.rational(digits=3))) for _ in range(20)]
    large = [Fraction(str(pb.random.rational(digits=40))) for _ in range(20)]
    assert max(abs(f.numerator) for f in small) < 2 ** 11
    assert max(abs(f.denominator) for f in large) > 10 ** 30


def test_a_seed_reproduces_rationals():
    pb.random.seed(33)
    a = [str(pb.random.rational()) for _ in range(3)] + [repr(pb.random.complex_rational())]
    pb.random.seed(33)
    b = [str(pb.random.rational()) for _ in range(3)] + [repr(pb.random.complex_rational())]
    assert a == b


def test_a_complex_rational_as_a_number_is_not_implemented():
    import pytest
    with pytest.raises(NotImplementedError, match="no complex rational number type"):
        pb.random.complex_rational(symbolic=False)
