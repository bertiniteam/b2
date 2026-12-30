# This file is part of Bertini 2.
#
# python/test/system_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/system_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/system_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

__author__ = 'James Collins'

from bertini import *
from bertini.symbolics import *
from bertini.symbolics import *
from bertini.symbolics import *
from bertini.tracking import *

import numpy as np
import pytest

import bertini.multiprec as mp
from bertini.multiprec import real_mp as mpfr_float
from bertini.multiprec import complex_mp as mpfr_complex


# global default precision is reset to 30 before every test by the autouse
# _reset_precision fixture in python/test/conftest.py.


@pytest.fixture
def xyzt():
    return Variable("x"), Variable("y"), Variable("z"), Variable("t")


def test_tracker_linear(xyzt):
    x, y, z, t = xyzt
    s = System()

    vars = VariableGroup()
    vars.append(y)
    s.add_function(y-t)
    s.add_path_variable(t)
    s.add_variable_group(vars)

    ampconfig = amp_config_from(s)

    tracker = AMPTracker(s)

    stepping_pref = SteppingConfig()
    newton_pref = NewtonConfig()

    tracker.setup(Predictor.Euler, 1e-5, 1e5, stepping_pref, newton_pref)
    tracker.precision_setup(ampconfig)

    t_start = mpfr_complex(1)
    t_end = mpfr_complex(0)

    y_start = np.array([mpfr_complex(1)])

    y_end = np.array([mpfr_complex(0)] * s.num_variables())

    tracker.track_path(y_end, t_start, t_end, y_start)

    assert y_end.shape == (s.num_variables(),)
    assert mp.abs(y_end[0]-mpfr_complex(0)) <= 1e-5


def test_tracker_quad(xyzt):
    x, y, z, t = xyzt
    s = System()

    vars = VariableGroup()
    vars.append(y)
    s.add_function(y-t**2)
    s.add_path_variable(t)
    s.add_variable_group(vars)


    ampconfig = amp_config_from(s)

    tracker = AMPTracker(s)

    stepping_pref = SteppingConfig()
    newton_pref = NewtonConfig()

    tracker.setup(Predictor.Euler, 1e-5, 1e5, stepping_pref, newton_pref)
    tracker.precision_setup(ampconfig)

    t_start = mpfr_complex(1)
    t_end = mpfr_complex(-1)

    y_start = np.array([mpfr_complex(1)])

    y_end = np.array([mpfr_complex(0)] * s.num_variables())

    tracker.track_path(y_end, t_start, t_end, y_start)

    assert y_end.shape == (s.num_variables(),)
    assert mp.abs(y_end[0]-mpfr_complex(1)) <= 1e-5


def test_tracker_sqrt(xyzt):
    x, y, z, t = xyzt
    s = System()

    vars = VariableGroup()
    vars.append(y); vars.append(x)
    s.add_function(x-t)
    s.add_function(y**2 - x)
    s.add_path_variable(t)
    s.add_variable_group(vars)
    ampconfig = amp_config_from(s)

    tracker = AMPTracker(s)

    stepping_pref = SteppingConfig()
    newton_pref = NewtonConfig()

    tracker.setup(Predictor.Euler, 1e-5, 1e5, stepping_pref, newton_pref)
    tracker.precision_setup(ampconfig)

    t_start = mpfr_complex(1)
    t_end = mpfr_complex(0)

    y_start = np.array([mpfr_complex(1), mpfr_complex(1)])

    y_end = np.array([mpfr_complex(0)] * s.num_variables())

    track_success = tracker.track_path(y_end, t_start, t_end, y_start)

    assert track_success == SuccessCode.Success
    assert y_end.shape == (s.num_variables(),)
    assert mp.abs(y_end[0]-mpfr_complex(0)) <= 1e-5
    assert mp.abs(y_end[1]-mpfr_complex(0)) <= 1e-5

    y_start = np.array([mpfr_complex(1), mpfr_complex(-1)])

    tracker.track_path(y_end, t_start, t_end, y_start)

    assert y_end.shape == (s.num_variables(),)
    assert mp.abs(y_end[0]-mpfr_complex(0)) <= 1e-5
    assert mp.abs(y_end[1]-mpfr_complex(0)) <= 1e-5

    y_start = np.array([mpfr_complex(-1), mpfr_complex(-1)])

    tracker.track_path(y_end, t_start, t_end, y_start)

    assert y_end.shape == (s.num_variables(),)
    assert mp.abs(y_end[0]-mpfr_complex(0)) <= 1e-5
    assert mp.abs(y_end[1]-mpfr_complex(0)) <= 1e-5

    y_start = np.array([mpfr_complex(-1), mpfr_complex(0, 1)])

    track_success = tracker.track_path(y_end, t_start, t_end, y_start)

    assert track_success == SuccessCode.Success
    assert y_end.shape == (s.num_variables(),)
    assert mp.abs(y_end[0]-mpfr_complex(0)) <= 1e-5
    assert mp.abs(y_end[1]-mpfr_complex(0)) <= 1e-5


def test_tracker_decic(xyzt):
    """Track y - t^10 from (t=1,y=1) to (t=-2,y=1024).

    Mirrors C++ AMP_tracker_basics/AMP_tracker_track_decic.
    """
    x, y, z, t = xyzt
    s = System()

    vars = VariableGroup()
    vars.append(y)
    s.add_function(y - t**10)
    s.add_path_variable(t)
    s.add_variable_group(vars)

    ampconfig = amp_config_from(s)
    tracker = AMPTracker(s)

    tracker.setup(Predictor.Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig())
    tracker.precision_setup(ampconfig)

    t_start = mpfr_complex(1)
    t_end = mpfr_complex(-2)

    y_start = np.array([mpfr_complex(1)])
    y_end = np.array([mpfr_complex(0)] * s.num_variables())

    code = tracker.track_path(y_end, t_start, t_end, y_start)

    assert code == SuccessCode.Success
    assert y_end.shape == (s.num_variables(),)
    assert mp.abs(y_end[0] - mpfr_complex(1024)) <= 1e-5


def test_tracker_nonhomogeneous_prec16():
    """Two-variable nonhomogeneous system tracked from precision-16 start.

    Mirrors C++ AMP_simple_nonhomogeneous_system_trackable_initialprecision16.
    System: x^2 + (1-t)*x - 1 = 0, y^2 + (1-t)*x*y - 2 = 0
    Known solution: (x,y) ≈ (0.6180, 1.1386)
    """
    mp.default_precision(16)

    x = Variable("x")
    y = Variable("y")
    t = Variable("t")

    s = System()
    vars = VariableGroup()
    vars.append(x); vars.append(y)
    s.add_function(x**2 + (1 - t) * x - 1)
    s.add_function(y**2 + (1 - t) * x * y - 2)
    s.add_path_variable(t)
    s.add_variable_group(vars)

    ampconfig = amp_config_from(s)
    tracker = AMPTracker(s)
    tracker.setup(Predictor.Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig())
    tracker.precision_setup(ampconfig)

    t_start = mpfr_complex(1)
    t_end = mpfr_complex(0)

    start = np.array([mpfr_complex(1), mpfr_complex("1.41421356237309504880168872421")])
    end = np.array([mpfr_complex(0)] * s.num_variables())

    code = tracker.track_path(end, t_start, t_end, start)

    assert code == SuccessCode.Success
    assert end.shape == (s.num_variables(),)
    assert mp.abs(end[0] - mpfr_complex("6.180339887498949e-01")) < 1e-5
    assert mp.abs(end[1] - mpfr_complex("1.138564265110173e+00")) < 1e-5


def test_tracker_nonhomogeneous_prec30():
    """Same system as test_tracker_nonhomogeneous_prec16 but starting at precision 30.

    Mirrors C++ AMP_simple_nonhomogeneous_system_trackable_initialprecision30.
    Also verifies that precision_preservation(True) keeps default_precision at 30.
    """
    x = Variable("x")
    y = Variable("y")
    t = Variable("t")

    s = System()
    vars = VariableGroup()
    vars.append(x); vars.append(y)
    s.add_function(x**2 + (1 - t) * x - 1)
    s.add_function(y**2 + (1 - t) * x * y - 2)
    s.add_path_variable(t)
    s.add_variable_group(vars)

    ampconfig = amp_config_from(s)
    tracker = AMPTracker(s)
    tracker.setup(Predictor.Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig())
    tracker.precision_setup(ampconfig)
    tracker.precision_preservation(True)

    t_start = mpfr_complex(1)
    t_end = mpfr_complex(0)

    start = np.array([mpfr_complex(1), mpfr_complex("1.414")])
    end = np.array([mpfr_complex(0)] * s.num_variables())

    code = tracker.track_path(end, t_start, t_end, start)

    assert mp.default_precision() == 30
    assert code == SuccessCode.Success
    assert end.shape == (s.num_variables(),)
    assert mp.abs(end[0] - mpfr_complex("6.180339887498949e-01")) < 1e-5
    assert mp.abs(end[1] - mpfr_complex("1.138564265110173e+00")) < 1e-5


def test_tracker_nonhomogeneous_prec100():
    """Same system tracked from precision-100 start.

    Mirrors C++ AMP_simple_nonhomogeneous_system_trackable_initialprecision100.
    """
    mp.default_precision(100)

    x = Variable("x")
    y = Variable("y")
    t = Variable("t")

    s = System()
    vars = VariableGroup()
    vars.append(x); vars.append(y)
    s.add_function(x**2 + (1 - t) * x - 1)
    s.add_function(y**2 + (1 - t) * x * y - 2)
    s.add_path_variable(t)
    s.add_variable_group(vars)

    ampconfig = amp_config_from(s)
    tracker = AMPTracker(s)
    tracker.setup(Predictor.Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig())
    tracker.precision_setup(ampconfig)

    t_start = mpfr_complex(1)
    t_end = mpfr_complex(0)

    start = np.array([mpfr_complex(1), mpfr_complex("1.41421356237309504880168872421")])
    end = np.array([mpfr_complex(0)] * s.num_variables())

    code = tracker.track_path(end, t_start, t_end, start)

    assert code == SuccessCode.Success
    assert end.shape == (s.num_variables(),)
    assert mp.abs(end[0] - mpfr_complex("6.180339887498949e-01")) < 1e-5
    assert mp.abs(end[1] - mpfr_complex("1.138564265110173e+00")) < 1e-5


def test_tracker_fails_singularity_on_path(xyzt):
    """Path with a singularity at t=0.5 should not succeed.

    Mirrors C++ AMP_tracker_basics/AMP_tracker_fails_with_singularity_on_path.
    System: x^2 - (2t-1) = 0, y^2 - (2t-1) = 0
    The discriminant vanishes at t=0.5, making the path singular there.
    """
    x, y, z, t = xyzt

    s_val = -1 * (1 - t) + 1 * t  # = 2t - 1; zero at t=0.5

    s = System()
    vars = VariableGroup()
    vars.append(x); vars.append(y)
    s.add_function(x**2 - s_val)
    s.add_function(y**2 - s_val)
    s.add_path_variable(t)
    s.add_variable_group(vars)

    ampconfig = amp_config_from(s)
    tracker = AMPTracker(s)
    tracker.setup(Predictor.Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig())
    tracker.precision_preservation(True)
    tracker.precision_setup(ampconfig)

    t_start = mpfr_complex(1)
    t_end = mpfr_complex(0)

    start = np.array([mpfr_complex(1), mpfr_complex(1)])
    end = np.array([mpfr_complex(0)] * s.num_variables())

    code = tracker.track_path(end, t_start, t_end, start)

    assert code != SuccessCode.Success
    assert mp.default_precision() == 30


def test_tracker_singular_start(xyzt):
    x, y, z, t = xyzt
    s = System()

    vars = VariableGroup()
    vars.append(y); vars.append(x)
    s.add_function(x**2 + (1-t)*x)
    s.add_function(y**2 + (1-t)*y)
    s.add_path_variable(t)
    s.add_variable_group(vars)
    ampconfig = amp_config_from(s)

    tracker = AMPTracker(s)

    stepping_pref = SteppingConfig()
    newton_pref = NewtonConfig()

    tracker.setup(Predictor.Euler, 1e-5, 1e5, stepping_pref, newton_pref)
    tracker.precision_setup(ampconfig)

    t_start = mpfr_complex(1)
    t_end = mpfr_complex(0)

    y_start = np.array([mpfr_complex(0), mpfr_complex(0)])

    y_end = np.array([mpfr_complex(0)] * s.num_variables())

    track_success = tracker.track_path(y_end, t_start, t_end, y_start)

    assert track_success == SuccessCode.SingularStartPoint
    assert y_end.shape == (s.num_variables(),)


# --- #550: the precision a track starts at -------------------------------------------------------

def _two_variable_homotopy():
    x = Variable("x")
    y = Variable("y")
    t = Variable("t")
    s = System()
    vars = VariableGroup()
    vars.append(x); vars.append(y)
    s.add_function(x**2 + (1 - t) * x - 1)
    s.add_function(y**2 + (1 - t) * x * y - 2)
    s.add_path_variable(t)
    s.add_variable_group(vars)
    return s


def _precision_of_each_step(tracker, s, start):
    """Track from t=1 to t=0 and return the tracker's precision at each successful step, and the end point."""
    import bertini.tracking as tr
    seen = []
    obs = tr.observers.amp.CallbackObserver()
    obs.on(tr.observers.amp.SuccessfulStep, lambda e: seen.append(e.tracker().precision))
    tracker.add_observer(obs)
    end = np.array([mpfr_complex(0)] * s.num_variables())
    code = tracker.track_path(end, mpfr_complex(1), mpfr_complex(0), start)
    tracker.remove_observer(obs)
    assert code == SuccessCode.Success
    return seen, end


def _amp_tracker_for(s):
    tracker = AMPTracker(s)
    tracker.setup(Predictor.Euler, 1e-5, 1e5, SteppingConfig(), NewtonConfig())
    tracker.precision_setup(amp_config_from(s))
    return tracker


def test_start_precision_is_unset_until_set_and_none_clears_it():
    tracker = _amp_tracker_for(_two_variable_homotopy())
    assert tracker.start_precision is None
    tracker.start_precision = DOUBLE_PRECISION_DIGITS
    assert tracker.start_precision == 16
    tracker.start_precision = np.int64(40)            # a numpy integer is a whole number too
    assert tracker.start_precision == 40
    assert type(tracker.start_precision) is int
    tracker.start_precision = None
    assert tracker.start_precision is None


@pytest.mark.parametrize("value, error", [(10, ValueError), (0, ValueError), (-3, ValueError),
                                          (16.0, TypeError), (True, TypeError), ("16", TypeError)])
def test_start_precision_refuses_what_is_not_a_precision(value, error):
    tracker = _amp_tracker_for(_two_variable_homotopy())
    with pytest.raises(error, match="start_precision"):
        tracker.start_precision = value
    assert tracker.start_precision is None


def test_a_track_starts_at_its_start_points_precision_unless_told_otherwise():
    """#550: a point made in Python is at the default precision (30 here), and the track starts there;
    with start_precision at double precision it starts in double, from the same point, and ends
    at the same root."""
    s = _two_variable_homotopy()
    start = np.array([mpfr_complex(1), mpfr_complex("1.41421356237309504880168872421")])
    assert start[0].precision == 30

    tracker = _amp_tracker_for(s)
    steps_by_point, end_by_point = _precision_of_each_step(tracker, s, start)
    assert steps_by_point[0] == 30

    tracker.start_precision = DOUBLE_PRECISION_DIGITS
    steps_in_double, end_in_double = _precision_of_each_step(tracker, s, start)
    assert steps_in_double[0] == DOUBLE_PRECISION_DIGITS

    # and it holds for the next track too, until cleared
    steps_again, _ = _precision_of_each_step(tracker, s, start)
    assert steps_again[0] == DOUBLE_PRECISION_DIGITS
    tracker.start_precision = None
    steps_cleared, _ = _precision_of_each_step(tracker, s, start)
    assert steps_cleared[0] == 30

    for end in (end_by_point, end_in_double):
        assert mp.abs(end[0] - mpfr_complex("6.180339887498949e-01")) < 1e-5
        assert mp.abs(end[1] - mpfr_complex("1.138564265110173e+00")) < 1e-5


def test_track_path_says_where_an_amp_track_starts():
    assert "start_precision" in AMPTracker.track_path.__doc__
    assert "start_precision" not in DoublePrecisionTracker.track_path.__doc__
