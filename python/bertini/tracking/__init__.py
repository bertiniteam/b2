# This file is part of Bertini 2.
#
# python/bertini/tracking/__init__.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/tracking/__init__.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/tracking/__init__.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""
Tracking-specific things -- trackers, configs
"""
from bertini._pybertini import tracking as _pybtracking
from bertini._pybertini.tracking import *

# trackers gain configure()/config_names() built on their type-list config interface;
# configs gain update()/to_dict()/from_dict()/repr/eq.
from ..config import _enhance_owners, _enhance_all
_enhance_owners(_pybtracking)
_enhance_all(_pybtracking)

__all__ = dir(_pybtracking)


# What an observer may return from Observe() to control its own subscription.
# Returning None (the usual case) means KeepObserving.
from bertini._pybertini.detail import ObserveResult

_obs_amp = _pybtracking.observers.amp
_obs_dbl = _pybtracking.observers.double
_obs_mul = _pybtracking.observers.multiple

AMPTracker.observers = _obs_amp
DoublePrecisionTracker.observers = _obs_dbl
MultiplePrecisionTracker.observers = _obs_mul

# observer_types and event_types are the names for what goes with a tracker; `observers`, the
# module holding both, is kept, since code written before 5.0 uses it
def _attach_types(cls, module):
    from .._observer_types import ObserverTypes, EventTypes
    cls._observers_module = module
    cls.observer_types = property(lambda self: ObserverTypes(tracker=module),
                                  doc="The observer classes that go with this tracker.")
    cls.event_types = property(lambda self: EventTypes(tracker=module),
                               doc="The event classes this tracker emits.")


_attach_types(AMPTracker, _obs_amp)
_attach_types(DoublePrecisionTracker, _obs_dbl)
_attach_types(MultiplePrecisionTracker, _obs_mul)


def _make_callback_observer(obs_mod):
    class CallbackObserver(obs_mod.CustomObserver):
        """Observer that routes events to registered Python callables.

        The event type passed to :meth:`on` may be an event class, a tuple of
        classes, or simply the event's **name as a string** (resolved against this
        observer's own precision)::

            obs = CallbackObserver()
            obs.on("TrackingStarted", lambda e: print("tracking started"))
            obs.on("PrecisionChanged",
                   lambda e: print(e.previous(), "->", e.next()))
            tracker.add_observer(obs)
            tracker.track_path(...)
            tracker.remove_observer(obs)
        """
        def __init__(self):
            super().__init__()
            self._callbacks = {}

        def on(self, event_type, callback):
            """Register *callback* for events of *event_type*.

            *event_type* may be an event class, a tuple of classes, or the event
            name as a string.  Returns self for chaining.
            """
            if isinstance(event_type, str):
                event_type = getattr(obs_mod, event_type)
            self._callbacks.setdefault(event_type, []).append(callback)
            return self

        def Observe(self, event):
            for event_type, callbacks in self._callbacks.items():
                if isinstance(event, event_type):
                    for cb in callbacks:
                        cb(event)

    return CallbackObserver


_obs_amp.CallbackObserver = _make_callback_observer(_obs_amp)
_obs_dbl.CallbackObserver = _make_callback_observer(_obs_dbl)
_obs_mul.CallbackObserver = _make_callback_observer(_obs_mul)


# Precision-agnostic event handles.  Tracker events are templated on the emitter,
# so each precision has its own SuccessfulStep/TrackingStarted/... class.  This
# bundles each event name into a tuple of the three precision variants, which works
# directly with isinstance() and with CallbackObserver.on() -- so user code can say
# `events.SuccessfulStep` once instead of picking observers.amp/double/multiple.
from types import SimpleNamespace as _SimpleNamespace
from bertini._pybertini.detail import AnyEvent as _AnyEvent

def _build_events(*modules):
    ev = _SimpleNamespace()
    base = modules[0]
    names = [n for n in dir(base)
             if isinstance(getattr(base, n), type)
             and issubclass(getattr(base, n), _AnyEvent)]
    for n in names:
        setattr(ev, n, tuple(getattr(m, n) for m in modules if hasattr(m, n)))
    return ev

events = _build_events(_obs_amp, _obs_dbl, _obs_mul)


def _make_path_observers(obs_mod):
    """Build the path-collecting observers for one precision's observer module.

    Returns ``(PathDataCollector, PathCollectionObserver)``.  ``obs_mod`` is e.g.
    ``bertini.tracking.observers.amp`` and supplies ``.CustomObserver`` plus the event
    classes ``SuccessfulStep`` / ``TrackingStarted`` / ``TrackingEnded``.
    """

    class PathDataCollector(obs_mod._PathDataCollector):
        """Collects one tracked path into a time series, for plotting.

        On every successful step it records the time, the space point, and a few step
        diagnostics, and it records the first start point it sees, so the series begins where
        the path does.  The collecting is done in C++, so a solve does not enter Python for it,
        on any number of threads.

        Everything is converted to double precision as it is collected, whatever precision the
        tracker is at: an adaptive-precision tracker's numbers do not pack into one numpy array,
        and double is plenty for a picture.  The collected data is offered as typed numpy arrays
        (or, optionally, a pandas DataFrame)::

            solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')
            result = solver.solve()
            b = result.paths[3].observers.steps
            t   = b.times()          # complex, shape (n_steps,)
            z   = b.points()         # complex, shape (n_steps, n_coordinates)
            dgn = b.diagnostics()    # float,   shape (n_steps, 4): |t|, cond, prec, stepsize

        or, on a tracker you run yourself, ``tracker.add_observer(b)`` around ``track_path``.

        Parameters
        ----------
        coordinates : {'internal', 'user'}, optional
            The coordinates of ``points()``.  ``'internal'``, the default, is what the tracker
            has: homogenized, with the homogenizing coordinate first, so ``z[:, 1:] / z[:, 0:1]``
            are yours.  ``'user'`` records them in your coordinates, dehomogenized as each is
            collected: ``lambda: PathDataCollector(coordinates='user')`` in ``observe_paths``.
        tangents : bool, optional
            Also record the tangent to the path at each point, ``dx/ds`` in the tracker's own
            path variable ``s`` (see :meth:`tangents`), for drawing the path between steps as the
            cubic that matches the points and their tangents.  One linear solve per point.
            Tangents are in internal coordinates, so they need ``coordinates='internal'``.

        Notes
        -----
        Where the Cauchy endgame goes around its circles, the tracker tracks in log-polar time
        ``w = log(t - c)``: :meth:`times` are still ``t``, :meth:`tracker_times` are ``w``, and
        :meth:`log_polar_centers` gives ``c`` there (NaN elsewhere).  Step sizes and tangents are
        in the tracker's own variable.
        """

        #: column order of the float array returned by :meth:`diagnostics`.
        DIAGNOSTIC_COLUMNS = ("abs_t", "condition_number", "precision", "stepsize")

        def __init__(self, coordinates='internal', tangents=False):
            if coordinates not in ('internal', 'user'):
                raise ValueError("coordinates must be 'internal' or 'user', not {!r}".format(coordinates))
            super().__init__(coordinates == 'user', bool(tangents))
            #: the time this track started at, if known (set by PathCollectionObserver
            #: from the TrackingStarted event).  Lets you tell a main homotopy path
            #: (starts at the global start time) from an endgame sub-track (starts
            #: near the endgame boundary), since one tracker runs both.
            self.start_time = None

        @property
        def coordinates(self):
            """``'internal'`` or ``'user'``: the coordinates of ``points()``."""
            return 'user' if self.in_user_coordinates() else 'internal'

        def __len__(self):
            return self.num_points()

        def points(self):
            """Each recorded point, a row: complex, shape ``(n_steps, n_coordinates)``."""
            import numpy as np
            return np.asarray(super().points(), dtype=complex)

        def diagnostics(self):
            """``|t|``, condition number, precision and step size at each recorded point: float,
            shape ``(n_steps, 4)``, the columns named by :attr:`DIAGNOSTIC_COLUMNS`.  The condition
            number is NaN where the track had computed none: at the start of each track of a
            fixed-precision tracker."""
            import numpy as np
            return np.asarray(super().diagnostics(), dtype=float)

        def times(self):
            """The time on the path at each recorded point, ``t``: complex, shape ``(n_steps,)``."""
            import numpy as np
            return np.asarray(super().times(), dtype=complex).reshape(-1)

        def tracker_times(self):
            """The tracker's own time at each recorded point: ``t``, or ``w = log(t - c)`` where it
            tracked in log-polar time.  Complex, shape ``(n_steps,)``."""
            import numpy as np
            return np.asarray(super().tracker_times(), dtype=complex).reshape(-1)

        def log_polar_centers(self):
            """The center ``c`` where the tracker tracked in log-polar time, else NaN: says which
            variable :meth:`tracker_times`, the step sizes and the tangents are in.  Complex, shape
            ``(n_steps,)``."""
            import numpy as np
            return np.asarray(super().log_polar_centers(), dtype=complex).reshape(-1)

        def tangents(self):
            """The tangent ``dx/ds`` at each recorded point, a row, in internal coordinates and the
            tracker's own variable ``s`` (``t``, or ``w`` where :meth:`log_polar_centers` is not
            NaN).  Complex, shape ``(n_steps, n_coordinates)``; empty unless made with
            ``tangents=True``."""
            import numpy as np
            return np.asarray(super().tangents(), dtype=complex)

        def as_dataframe(self):
            """Return the whole path as a pandas DataFrame with named columns.

            Requires pandas (``pip install pandas``).  Columns: ``t`` (complex),
            one ``z{i}`` (complex) per variable, then the diagnostic columns.
            """
            try:
                import pandas as pd
            except ImportError as e:  # pragma: no cover - exercised only without pandas
                raise ImportError(
                    "PathDataCollector.as_dataframe() needs pandas; "
                    "install it, or use times()/points()/diagnostics() instead."
                ) from e
            import numpy as np
            data = {"t": self.times()}
            pts = self.points()
            for i in range(pts.shape[1] if pts.size else 0):
                data["z{}".format(i)] = pts[:, i]
            diag = self.diagnostics()
            for j, name in enumerate(self.DIAGNOSTIC_COLUMNS):
                data[name] = diag[:, j] if diag.size else np.empty(0)
            return pd.DataFrame(data)

    class PathCollectionObserver(obs_mod.CustomObserver):
        """A meta-observer: collects *every* track a tracker makes, each as its own series.

        Attach one of these to a tracker you run yourself.  Each time the tracker starts a path it spins up a fresh
        :class:`PathDataCollector`, attaches it, and -- when the path ends --
        harvests it into :attr:`series` and detaches it.  Attaching/detaching
        happens from inside ``Observe`` and relies on the observable deferring
        those mutations until the current notification finishes.

        After the run, :attr:`series` is a list of finished ``PathDataCollector``
        objects, one per path, in the order the tracker ran them::

            a = PathCollectionObserver()
            tracker.add_observer(a)
            tracker.track_path(...)
            tracker.track_path(...)
            for path in a.series:
                t, z = path.times(), path.points()
                ...

        A solver hands out no tracker.  In a solve, ask for one on each path, and it collects the
        tracks of that path -- the track to the endgame boundary, then the endgame's::

            solver.observe_paths(solver.observer_types.PathCollectionObserver, name='tracks')
            result = solver.solve()
            result.paths[3].observers.tracks.series
        """

        def __init__(self):
            super().__init__()
            self.series = []      # list[PathDataCollector], one finished path each
            self._active = None
            self._tracker = None

        def Observe(self, event):
            if isinstance(event, obs_mod.TrackingStarted):
                trk = event.tracker()
                collector = PathDataCollector()
                collector.start_time = complex(trk.current_time())
                self._active = collector
                self._tracker = trk
                trk.add_observer(collector)        # deferred; starts on the next event
            elif isinstance(event, obs_mod.TrackingEnded):
                if self._active is not None:
                    self._tracker.remove_observer(self._active)   # deferred
                    self.series.append(self._active)
                    self._active = None
                    self._tracker = None

        def __len__(self):
            return len(self.series)

    return PathDataCollector, PathCollectionObserver


for _m in (_obs_amp, _obs_dbl, _obs_mul):
    _m.PathDataCollector, _m.PathCollectionObserver = _make_path_observers(_m)


# track_path takes a point vector straight from the caller, so it gets the same conversion the
# other point-taking seams have (issues #348, #367): a list, or an object-dtype array of
# multiprecision values, is the same vector to a caller as the array whose dtype happens to match,
# and must not answer with a dump of C++ Eigen signatures.  Only the start point is converted;
# the times and the result slot pass through untouched.
from .._points import coerce_point_vector as _coerce_point_vector


def _wrap_track_path(tracker_cls):
    """Give one tracker class a track_path that converts its start point at the seam."""
    native = tracker_cls.track_path

    def track_path(self, *args, **kwargs):
        if args:
            args = args[:-1] + (_coerce_point_vector(args[-1]),)
        elif 'start_point' in kwargs:
            kwargs = dict(kwargs, start_point=_coerce_point_vector(kwargs['start_point']))
        return native(self, *args, **kwargs)

    doc = ((native.__doc__ or "").rstrip() + "\n\n" +
           "The start point may be a numpy array (double or multiprecision), a "
           "plain list or tuple of numbers, or an object-dtype array of them; it "
           "is converted here to the vector the native overloads take.")
    if tracker_cls is AMPTracker:
        doc += ("\n\nA track starts at the start point's precision unless start_precision is set; "
                "a multiprecision point made in Python is at the default precision, 20 digits "
                "unless changed.  The precision comes down only past a margin, so a track begun "
                "at 20 digits can stay there where double precision would do: set "
                "start_precision = bertini.DOUBLE_PRECISION_DIGITS to start in double (#550).")
    track_path.__doc__ = doc
    tracker_cls.track_path = track_path


def _newton_refine(self, point, time, tolerance=None, max_iterations=None, directory=None):
    # bertini._refine needs names this package defines, so it is imported when called
    from bertini._refine import _tracker_newton_refine
    return _tracker_newton_refine(self, point, time, tolerance, max_iterations, directory)


for _t in (AMPTracker, DoublePrecisionTracker, MultiplePrecisionTracker):
    _wrap_track_path(_t)
    _t.newton_refine = _newton_refine
