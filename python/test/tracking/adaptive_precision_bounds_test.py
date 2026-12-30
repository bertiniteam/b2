# This file is part of Bertini 2.
#
# python/test/tracking/adaptive_precision_bounds_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option) any later version.
#
# python/test/tracking/adaptive_precision_bounds_test.py is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# python/test/tracking/adaptive_precision_bounds_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The bounds of the adaptive-precision criteria, from Python: each is a number you chose, or
'auto', which is worked out from the system when a solve starts; a result reports the ones used."""

import pickle

import pytest

import bertini
from bertini.tracking import AMPConfig

BOUNDS = ('coefficient_bound', 'degree_bound', 'linear_solve_error_bound',
          'jacobian_eval_error_bound', 'function_eval_error_bound')


def two_quadrics():
    x, y = bertini.variables(['x', 'y'])
    system = bertini.System()
    system.add_variable_group([x, y])
    system.add_function(x**2 + y**2 - 4)
    system.add_function(x*y - 1)
    return system


def test_every_bound_of_a_new_config_is_auto():
    config = AMPConfig()
    for name in BOUNDS:
        assert getattr(config, name) == 'auto'


def test_a_bound_takes_a_number_and_goes_back_to_auto():
    config = AMPConfig()
    config.coefficient_bound = 1000
    assert config.coefficient_bound == 1000.0
    config.coefficient_bound = 'auto'
    assert config.coefficient_bound == 'auto'


def test_a_bound_given_a_word_other_than_auto_is_refused():
    config = AMPConfig()
    with pytest.raises(TypeError, match="'auto'"):
        config.coefficient_bound = 'automatic'


def test_a_config_with_auto_bounds_survives_pickling():
    config = AMPConfig()
    config.degree_bound = 3
    again = pickle.loads(pickle.dumps(config))
    assert again.degree_bound == 3.0
    assert again.coefficient_bound == 'auto'


def test_a_result_reports_the_five_bounds_its_paths_were_tracked_with():
    result = bertini.nag_algorithm.ZeroDimSolver(two_quadrics()).solve()
    bounds = result.adaptive_precision_bounds
    assert set(bounds) == set(BOUNDS)
    assert all(isinstance(value, float) for value in bounds.values())
    assert bounds['function_eval_error_bound'] == bounds['degree_bound'] * bounds['coefficient_bound']


def test_a_bound_set_on_the_solver_is_the_one_the_result_reports():
    solver = bertini.nag_algorithm.ZeroDimSolver(two_quadrics())
    solver.set(coefficient_bound=50)
    bounds = solver.solve().adaptive_precision_bounds
    assert bounds['coefficient_bound'] == 50.0
    assert bounds['function_eval_error_bound'] == bounds['degree_bound'] * 50.0


def test_a_result_says_which_gamma_the_homotopy_the_solver_built_had():
    result = bertini.nag_algorithm.ZeroDimSolver(two_quadrics()).solve()
    assert result.gamma != 'none' and result.gamma is not None
    assert abs(abs(complex(result.gamma.eval())) - 1) < 1e-14   # the gamma trick: modulus one


def test_a_solve_at_fixed_precision_reports_no_adaptive_precision_bounds():
    result = bertini.nag_algorithm.ZeroDimSolver(two_quadrics(), mptype='double').solve()
    assert result.adaptive_precision_bounds is None
