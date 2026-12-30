"""Bertini 1 classic text from Python: a system's (System.to_classic_input), and a whole file
(bertini.classic.input_file), whose settings come from a solver (#613).

Round-trip fidelity (emit -> re-parse -> same evaluations) is pinned in C++
(classic_parsing_test), and the settings' round trip in C++ too (classic_settings_test,
solver_header_and_parsed_configs).  Here we check the binding: the system body, the file around it,
and the refusal of the old keyword settings.
"""

import pytest

import bertini


def _circle_line():
    x, y = bertini.Variable('x'), bertini.Variable('y')
    sys = bertini.System()
    sys.add_variable_group(bertini.VariableGroup([x, y]))
    sys.add_function(x * x + y * y - 1)
    sys.add_function(x - y)
    return sys


def test_a_system_writes_itself_alone():
    text = _circle_line().to_classic_input()
    assert 'variable_group x, y;' in text
    assert 'function f0, f1;' in text
    assert 'f0 = ' in text and 'f1 = ' in text
    for not_a_system in ('CONFIG', 'INPUT', 'END;', 'tracktype', 'mptype', 'coefficientbound'):
        assert not_a_system not in text


def test_a_file_without_a_solver_has_only_the_systems_own_settings():
    text = bertini.classic.input_file(_circle_line())
    assert text.startswith('CONFIG\n')
    assert text.count('END;') == 2                 # one closes CONFIG, one closes INPUT
    config = text.split('END;')[0]
    assert 'coefficientbound:' in config and 'degreebound: 2;' in config
    assert 'mptype' not in config
    assert _circle_line().to_classic_input() in text


def test_the_old_keyword_settings_are_refused_with_the_way_on():
    with pytest.raises(TypeError, match=r"writes the system alone.*mptype, odepredictor.*bertini.classic.input_file"):
        _circle_line().to_classic_input(mptype=0, odepredictor=0)


def test_float_coefficients_print_full_precision():
    """A coefficient must round-trip EXACTLY through classic input: streaming at the
    ostream default (6 significant digits) silently truncated every printed system
    (found via a cellcap bundle whose crit-curve system was a 1e-6 impostor)."""
    import bertini
    bertini.default_precision(30)
    third = bertini.multiprec.real_mp(1) / bertini.multiprec.real_mp(3)
    x, = bertini.variables(['x'])
    s = bertini.System()
    s.add_variable_group([x])
    s.add_function(x - bertini.to_symbolic(third))
    txt = s.to_classic_input()
    assert '0.333333333333333333333333333' in txt, txt   # full digits, not 0.333333
    import numpy as np
    s2 = bertini.parse.system(txt)
    # the reparsed coefficient is the IDENTICAL binary value
    val = s2.eval(np.array([bertini.multiprec.complex_mp(third)]))
    assert float(abs(complex(np.asarray(val).ravel()[0]))) == 0.0

    # complex coefficients: both components at full precision through the pair form
    c = bertini.multiprec.complex_mp(third, -third)
    s3 = bertini.System()
    s3.add_variable_group([x])
    s3.add_function(x - bertini.to_symbolic(c))
    s4 = bertini.parse.system(s3.to_classic_input())
    val = s4.eval(np.array([c]))
    assert float(abs(complex(np.asarray(val).ravel()[0]))) == 0.0
