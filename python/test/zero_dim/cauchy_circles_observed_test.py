#This file is part of Bertini 2.
#
#cauchy_circles_observed_test.py is free software: you can redistribute it and/or modify
#it under the terms of the GNU General Public License as published by
#the Free Software Foundation, either version 3 of the License, or
#(at your option) any later version.
#
#cauchy_circles_observed_test.py is distributed in the hope that it will be useful,
#but WITHOUT ANY WARRANTY; without even the implied warranty of
#MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#GNU General Public License for more details.
#
#You should have received a copy of the GNU General Public License
#along with this file.  If not, see <http://www.gnu.org/licenses/>.
#
# Copyright(C) Bertini2 Development Team

"""The Cauchy endgame's circles reach a path's observers, in t (#542, ADR-0098).

The endgame goes around its circles on a tracker of its own, over the log-polar homotopy
H(x, c + e^w), and forwards that tracker's events to the path's tracker (ADR-0095).  A
PathDataCollector on the path therefore records the circles, with their times on the path in t,
and says which points were tracked in log-polar time.
"""

import numpy as np
import pytest

import bertini


def _solve_with_collectors(num_threads):
    bertini.recording(False)
    bertini.random.set_random_seed(11)
    x, y = bertini.variables(['x', 'y'])
    system = bertini.System()
    system.add_variable_group(x, y)
    system.add([(x - 1)**3 + y**2 * x, y**3 - (x - 1)**2])     # a multiple root at (1, 0)
    solver = bertini.nag_algorithm.ZeroDimSolver(system, mptype='adaptive', endgame='cauchy')
    cfg = solver.get_config(bertini.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = num_threads
    solver.set_config(cfg)
    solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')
    solver.solve(show_progress=False)
    return solver


@pytest.mark.parametrize('num_threads', [1, 2])
def test_the_circles_reach_the_paths_collector_in_t(num_threads):
    solver = _solve_with_collectors(num_threads)
    circle_points = 0
    for path in solver.paths:
        steps = path.observers.steps
        times = steps.times()
        tracker_times = steps.tracker_times()
        centers = steps.log_polar_centers()
        on_circle = ~np.isnan(centers)
        circle_points += int(on_circle.sum())
        # off the circles, the tracker's time is the path's time
        assert np.array_equal(times[~on_circle], tracker_times[~on_circle])
        # on them, the time on the path is c + e^w, and its distance to c is e^(Re w): on the circle
        if on_circle.any():
            c, w, t = centers[on_circle], tracker_times[on_circle], times[on_circle]
            assert np.allclose(t, c + np.exp(w), rtol=1e-12, atol=0)
            assert np.allclose(np.abs(t - c), np.exp(w.real), rtol=1e-12, atol=0)
    assert circle_points > 0, "no path's collector heard a circle"


def test_the_same_path_is_heard_the_same_on_one_thread_and_two():
    one = {p.index: p.observers.steps.times() for p in _solve_with_collectors(1).paths}
    two = {p.index: p.observers.steps.times() for p in _solve_with_collectors(2).paths}
    assert one.keys() == two.keys()
    for index in one:
        assert np.array_equal(one[index], two[index])


def test_a_recorded_tangent_is_the_derivative_of_the_path():
    """On x^3 = t + 1, x(t) = (t + 1)^(1/3), so dx/dt = 1 / (3 x^2) at every recorded point."""
    from bertini.tracking import AMPTracker, SteppingConfig, NewtonConfig, Predictor, amp_config_from
    from bertini.multiprec import complex_mp
    x, t = bertini.Variable("x"), bertini.Variable("t")
    s = bertini.System()
    group = bertini.VariableGroup()
    group.append(x)
    s.add_function(x**3 - t - 1)
    s.add_path_variable(t)
    s.add_variable_group(group)
    tracker = AMPTracker(s)
    tracker.setup(Predictor.RKF45, 1e-8, 1e5, SteppingConfig(), NewtonConfig())
    tracker.precision_setup(amp_config_from(s))
    collector = tracker.observers.PathDataCollector(tangents=True)
    tracker.add_observer(collector)
    end = np.array([complex_mp(0)])
    tracker.track_path(end, complex_mp(0), complex_mp(7), np.array([complex_mp(1)]))
    tracker.remove_observer(collector)

    assert collector.records_tangents() and len(collector) > 3
    xs = collector.points()[:, 0]
    tangents = collector.tangents()[:, 0]
    assert np.allclose(tangents, 1 / (3 * xs**2), rtol=1e-12, atol=0)


def test_tangents_need_internal_coordinates():
    from bertini.tracking.observers import amp
    with pytest.raises(Exception, match='internal coordinates'):
        amp.PathDataCollector(coordinates='user', tangents=True)


def test_recording_tangents_does_not_change_the_solve():
    """Asking the tracker for its tangent evaluates the homotopy where its next prediction starts,
    at its precision: a solve with tangents recorded is bit for bit the one without."""
    def solve(tangents):
        bertini.recording(False)
        bertini.random.set_random_seed(11)
        x, y = bertini.variables(['x', 'y'])
        system = bertini.System()
        system.add_variable_group(x, y)
        system.add([(x - 1)**3 + y**2 * x, y**3 - (x - 1)**2])
        solver = bertini.nag_algorithm.ZeroDimSolver(system, mptype='adaptive', endgame='cauchy')
        cfg = solver.get_config(bertini.nag_algorithm.ZeroDimConfig)
        cfg.num_threads = 1
        solver.set_config(cfg)
        Collector = solver.observer_types.PathDataCollector
        solver.observe_paths(lambda: Collector(tangents=tangents), name='steps')
        solver.solve(show_progress=False)
        return solver

    plain, with_tangents = solve(False), solve(True)
    for a, b in zip(plain.paths, with_tangents.paths):
        assert np.array_equal(a.observers.steps.points(), b.observers.steps.points())
        assert np.array_equal(a.observers.steps.times(), b.observers.steps.times())
    assert [repr(p) for p in plain.all_solutions()] == [repr(p) for p in with_tangents.all_solutions()]


def test_a_homotopy_in_log_polar_time_is_the_homotopy_at_c_plus_e_to_the_w():
    from bertini.multiprec import complex_mp
    x, t, w = bertini.Variable('x'), bertini.Variable('t'), bertini.Variable('w')
    H = bertini.System()
    group = bertini.VariableGroup()
    group.append(x)
    H.add_function(x**3 - t)
    H.add_path_variable(t)
    H.add_variable_group(group)
    c = complex_mp('0.25', '-0.5')
    Hw = H.substitute_path_variable(w, bertini.exp(w) + c)
    point = np.array([complex_mp('1.5', '0.25')])
    for wv in (complex_mp(-3), complex_mp('-2.5', '2')):
        tv = c + bertini.exp(wv)
        assert abs(complex(Hw.eval(point, wv)[0]) - complex(H.eval(point, tv)[0])) < 1e-25
    with pytest.raises(Exception):
        H.substitute_path_variable(w, bertini.exp(w) + x)     # t(w) may use w alone
