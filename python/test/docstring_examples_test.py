"""Docstring examples that no Sphinx page collects, run as doctests (#648).

An example nobody runs goes stale: ZeroDimSolver's said the default endgame was Cauchy for months,
behind a ``::`` that made it a literal block.  The Sphinx doctest build runs the examples of the
modules it documents; these are the ones it does not reach (to_symbolic lives in a private module),
or that matter enough to run on every platform's wheel too.
"""

import doctest

import pytest

import bertini
from bertini.nag_algorithm import ZeroDimSolver


@pytest.mark.parametrize("documented", [bertini.to_symbolic, ZeroDimSolver, bertini.ZeroDimResult,
                                        bertini.postprocess_endgame],
                         ids=lambda f: f.__name__)
def test_the_docstring_examples_run(documented):
    tests = doctest.DocTestFinder().find(documented)
    assert tests and sum(len(t.examples) for t in tests) > 0, "no examples found: hidden behind '::'?"
    runner = doctest.DocTestRunner(optionflags=doctest.ELLIPSIS)
    for test in tests:
        runner.run(test)
    assert runner.failures == 0
