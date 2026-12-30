"""solver.to_classic_config() and bertini.classic.input_file(system, solver): a solver's own
settings as a Bertini 1 CONFIG section, written from the configs it holds (#613).

That every setting written reads back to its value is pinned in C++
(solver_header_and_parsed_configs, classic_settings_test).  Here we check that the solver, not a
list of numbers typed in somewhere, supplies the settings, and that the bertini2 command reads the
file a solver writes.
"""

import os
import subprocess

import pytest

import bertini as pb
from bertini import Predictor


def _circle_line():
    x, y = pb.Variable('x'), pb.Variable('y')
    sys = pb.System()
    sys.add_variable_group(pb.VariableGroup([x, y]))
    sys.add_function(x * x + y * y - 1)
    sys.add_function(x - y)
    return sys


def test_the_config_is_settings_alone():
    text = pb.ZeroDimSolver(_circle_line()).to_classic_config()
    assert 'tracktype: 0;' in text          # zero-dim solve
    for not_settings in ('CONFIG', 'INPUT', 'END;', 'variable_group', 'coefficientbound'):
        assert not_settings not in text


def test_a_whole_file_puts_the_solvers_settings_and_the_system_together():
    sys = _circle_line()
    solver = pb.ZeroDimSolver(sys)
    text = pb.classic.input_file(sys, solver)
    config, rest = text.split('END;', 1)
    assert config.startswith('CONFIG\n')
    assert solver.to_classic_config() in config
    assert 'coefficientbound:' in config and 'degreebound: 2;' in config
    assert sys.to_classic_input() in rest
    assert text.count('END;') == 2


def test_precision_mode_and_endgame_follow_the_solver():
    sys = _circle_line()
    assert 'mptype: 0;' in pb.ZeroDimSolver(sys, mptype='double').to_classic_config()
    multiple = pb.ZeroDimSolver(sys, mptype='multiple', precision=30).to_classic_config()
    assert 'mptype: 1;' in multiple
    assert '\nprecision: 100;' in multiple             # Bertini 1's precision is in bits: 30 digits
    assert '\nprecision:' not in pb.ZeroDimSolver(sys, mptype='double').to_classic_config()
    assert 'mptype: 2;' in pb.ZeroDimSolver(sys, mptype='adaptive').to_classic_config()
    assert 'endgamenum: 1;' in pb.ZeroDimSolver(sys, endgame='powerseries').to_classic_config()
    assert 'endgamenum: 2;' in pb.ZeroDimSolver(sys, endgame='cauchy').to_classic_config()


def test_settings_changed_on_the_solver_are_the_ones_written():
    """The discriminator: no list of defaults can know these, only the solver's configs."""
    solver = pb.ZeroDimSolver(_circle_line(), mptype='adaptive', endgame='cauchy')
    before = solver.to_classic_config()
    assert 'odepredictor: 5;' in before     # RKF45, the default
    assert 'tracktolbeforeeg: 1e-5;' in before

    solver.get_tracker().predictor(Predictor.HeunEuler)
    solver.update(newton_before_endgame='1e-7', max_step_size='0.075', final_tolerance='1e-13',
                  maximum_precision=500)
    text = solver.to_classic_config()
    assert 'odepredictor: 3;' in text       # Bertini 1's number for Heun-Euler
    assert 'tracktolbeforeeg: 1e-7;' in text
    assert 'maxstepsize: 0.075;' in text
    assert 'finaltol: 1e-13;' in text
    assert 'ampmaxprec: 500;' in text


def test_a_rational_with_no_finite_decimal_is_written_to_forty_digits_and_says_so():
    solver = pb.ZeroDimSolver(_circle_line())
    solver.update(max_step_size=pb.multiprec.rational_mp(1, 3))
    assert ('maxstepsize: 3.333333333333333333333333333333333333333e-1;  % 1/3 exactly'
            in solver.to_classic_config())


def test_the_retired_solver_method_says_what_replaced_it():
    sys = _circle_line()
    with pytest.raises(AttributeError, match=r"retired in bertini 5\.0.*bertini\.classic\.input_file\(system, solver\)"):
        pb.ZeroDimSolver(sys).to_classic_input(sys)


def test_the_bertini2_command_runs_the_file_a_solver_writes(tmp_path):
    from bertini._cli import _binary_path
    sys = _circle_line()
    solver = pb.ZeroDimSolver(sys, mptype='adaptive', endgame='cauchy')
    solver.update(max_step_size='0.05', maximum_precision=400)
    text = pb.classic.input_file(sys, solver).replace('CONFIG\n', 'CONFIG\nrandomseed: 7;\n', 1)
    (tmp_path / 'input').write_text(text)
    run = subprocess.run([_binary_path(), 'input'], cwd=tmp_path, capture_output=True, text=True,
                         env=dict(os.environ, BERTINI_NUM_THREADS='1'))
    assert run.returncode == 0, run.stderr
    assert (tmp_path / 'finite_solutions').exists()
