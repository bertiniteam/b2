# This file is part of Bertini 2.
#
# python/bertini/nag_algorithm/_path_observers.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/nag_algorithm/_path_observers.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/nag_algorithm/_path_observers.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Observers on each path of a solve: ``observe_paths``, ``observer_types`` and ``solver.paths``.

An observer of a solve belongs to a path.  The solver is asked for a kind of observer; it makes a
fresh one for each path, attaches it to whatever runs that path, and stores it with the path.  That
is the same in a serial, a threaded and an MPI solve.  The observer itself is an ordinary one and is
told nothing about the path or the solve.
"""

import pickle
import weakref

from bertini._pybertini.detail import AnyAbstractObserver as _AnyObserver


def _defined_in_cxx(cls):
    return '_pybertini' in (getattr(cls, '__module__', '') or '')


def _why_not_sendable(observer):
    """None if this observer can travel between the ranks of an MPI solve, else the reason.

    An observer written in Python keeps what it gathers in its ``__dict__``, which is pickled.  One
    of b2's own C++ observers keeps it in C++, and travels only if it says how, with
    ``__getstate__`` and ``__setstate__``.
    """
    for cls in type(observer).__mro__:
        if not _defined_in_cxx(cls) or not issubclass(cls, _AnyObserver):
            continue
        if cls.__name__ in ('CustomObserver', 'AnyAbstractObserver'):
            continue    # the bases a Python observer is written on; they hold nothing
        if '__getstate__' in vars(cls) and '__setstate__' in vars(cls):
            return None
        return ('{} keeps what it gathers in C++ and cannot yet be sent from the rank that runs '
                'a path'.format(cls.__name__))
    return None


def _has_own_state_methods(observer):
    return any('__setstate__' in vars(cls) for cls in type(observer).__mro__ if cls is not object)


def _write(observer):
    state = observer.__getstate__() if _has_own_state_methods(observer) else dict(vars(observer))
    return pickle.dumps(state)


def _read(observer, written):
    state = pickle.loads(written)
    if _has_own_state_methods(observer):
        observer.__setstate__(state)
    else:
        vars(observer).update(state)


def _observe_paths(self, what, *, name, paths=None, store=True, on_path_complete=None):
    """Ask for an observer on each path of the solves that follow.

    For each path, the solver makes a fresh observer, attaches it to the tracker that runs the
    path, to its endgame, or to both -- by the kind of thing the observer observes -- and takes it
    off when the path ends.  You do not need to know how the solve is run: serial, threaded and
    MPI solves give the same::

        solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')
        solver.solve()
        solver.paths[17].observers.steps

    An observer written in Python is called with the GIL held, once for each event it hears, so
    on many threads it slows the solve: about twice the time on 8 threads for an observer of every
    tracker step.  b2's own observers, from ``solver.observer_types``, do not have that cost.

    Parameters
    ----------
    what : class or callable
        Called with no arguments to make each path's observer: usually the observer class itself,
        or ``lambda: MyObserver(every=10)`` when it takes arguments.  It is called once when the
        request is made, to check it.  An observer that is already made is refused: one object
        cannot watch several paths at once.
    name : str
        The name of the request: where the observer appears under ``solver.paths[i].observers``,
        and how errors refer to it.
    paths : iterable of int or callable, optional
        Which paths get an observer: their indices, or a function of the index that says.  All
        of them by default.
    store : bool, optional
        Whether the observer is stored with its path when the path ends, for you to read.  If
        not, it hears its path and is let go.  In an MPI solve a stored observer travels from the
        rank that ran the path, so it has to be sendable; ``solve`` says so at its start if it
        is not.
    on_path_complete : callable, optional
        Called with each finished path (what ``solver.paths[i]`` gives), right after the path
        finishes, one call at a time, also in a threaded solve.  The observer is then released, so
        memory holds only the paths in progress.  Requires ``store``.
    """
    if isinstance(what, _AnyObserver):
        raise TypeError(
            "observe_paths makes a fresh observer for each path, so give it the class, or a function "
            "that makes one, not an observer that is already made: observe_paths({}, name={!r})".format(
                type(what).__name__, name))
    if not callable(what):
        raise TypeError("observe_paths needs an observer class, or a function of no arguments that "
                        "makes an observer; got {!r}".format(what))
    if not isinstance(name, str):
        raise TypeError("name must be a string")

    probe = what()
    if not isinstance(probe, _AnyObserver):
        raise TypeError("observe_paths({!r}): what it makes is not an observer, but {!r}".format(name, probe))
    sendable = _why_not_sendable(probe) is None

    # the solver checks a request by making one observer; give it the one made here
    first = [probe]
    def make():
        return first.pop() if first else what()

    call = None
    if on_path_complete is not None:
        solver = weakref.ref(self)
        def call(path_index):
            on_path_complete(Path(solver(), path_index))

    if paths is not None and not callable(paths):
        paths = [int(i) for i in paths]

    self._observe_paths(make, name, paths, bool(store), call,
                        _write if sendable else None, _read if sendable else None)


def _stop_observing_paths(self, name):
    """Stop making the observer with this name on each path.

    Observers it made in the last solve are no longer reachable through ``solver.paths``.
    """
    self._stop_observing_paths(name)


class _Observers:
    """The observers that watched one attempt at one path, by the names they were asked for with."""

    def __init__(self, solver, path_index, attempt=None):
        object.__setattr__(self, '_where', (solver, path_index, attempt))

    def __getattr__(self, name):
        solver, path_index, attempt = object.__getattribute__(self, '_where')
        if name.startswith('__') or name not in solver._path_observer_names():
            raise AttributeError(
                "no observer named {!r} was asked for on each path; there are: {}".format(
                    name, ', '.join(solver._path_observer_names()) or 'none'))
        return solver._path_observer(path_index, name, attempt)

    def __getitem__(self, name):
        return getattr(self, name)

    def __dir__(self):
        solver, _, _ = object.__getattribute__(self, '_where')
        return list(solver._path_observer_names())

    def __repr__(self):
        solver, path_index, _ = object.__getattribute__(self, '_where')
        return '<observers of path {}: {}>'.format(path_index, ', '.join(solver._path_observer_names()) or 'none')


class Attempt:
    """One attempt at a path, and the observers that watched it.

    A path is attempted again when it is found to have crossed another at the endgame boundary.
    Only the last attempt's solution and metadata are kept; every attempt's observers are.
    """

    def __init__(self, solver, path_index, attempt):
        self.index = path_index
        self.attempt = attempt
        self.observers = _Observers(solver, path_index, attempt)

    def __repr__(self):
        return '<attempt {} at path {}>'.format(self.attempt, self.index)


class Path:
    """One path of the last solve: ``solver.paths[i]``.

    Attributes
    ----------
    index : int
        The path's index: the position of its start point.
    solution
        The path's endpoint in your coordinates; empty if it reached none.
    metadata
        The path's metadata, as in ``solver.solution_metadata()``.
    observers
        The observers that watched the path, by the names given to ``observe_paths``:
        ``path.observers.steps``.  One that is not there is never given as an empty one; asking
        for it raises :class:`bertini.InvalidOperation`, which says why: the path was not selected,
        the observer was not stored, the path was not tracked, or the observer was released.
    attempts
        Every attempt at the path that has observers stored, oldest first.  ``observers`` is the
        last one's.
    """

    def __init__(self, solver, path_index):
        self._solver = solver
        self.index = path_index
        self.observers = _Observers(solver, path_index)

    @property
    def solution(self):
        return self._solver._path_solution(self.index, True)

    @property
    def metadata(self):
        return self._solver.solution_metadata()[self.index]

    @property
    def was_tracked(self):
        """Whether the last solve tracked this path.  A path that was recalled from records, not
        asked for, or never started was not tracked, and nothing watched it."""
        return self._solver._num_path_attempts(self.index) > 0

    @property
    def attempts(self):
        return [Attempt(self._solver, self.index, k)
                for k in range(self._solver._num_path_attempts(self.index))]

    def __repr__(self):
        return '<path {}>'.format(self.index)


class Paths:
    """The paths of the last solve, by index: ``solver.paths[i]``, ``for path in solver.paths``."""

    def __init__(self, solver):
        self._solver = solver

    def __len__(self):
        return self._solver._num_paths()

    def __getitem__(self, path_index):
        if isinstance(path_index, slice):
            return [Path(self._solver, i) for i in range(*path_index.indices(len(self)))]
        n = len(self)
        i = int(path_index)
        if i < 0:
            i += n
        if not 0 <= i < n:
            raise IndexError('there is no path {}: the last solve had {}'.format(path_index, n))
        return Path(self._solver, i)

    def __iter__(self):
        return (Path(self._solver, i) for i in range(len(self)))

    def __repr__(self):
        return '<{} paths>'.format(len(self))


class ObserverTypes:
    """The observer classes that go with one solver, tracker or endgame.

    Observers are written for a kind of tracker or endgame.  This gives the ones for this object,
    so nobody picks ``observers.amp_cauchy`` by hand, and a name that does not exist is an error at
    once::

        solver.observer_types.SampleSequenceCollector
        solver.observer_types.tracker.CustomObserver
        solver.observer_types.endgame.CustomObserver

    A name that a tracker and an endgame both have, such as ``CustomObserver``, is taken from
    ``.tracker`` or ``.endgame``.
    """

    def __init__(self, tracker=None, endgame=None):
        self.tracker = tracker
        self.endgame = endgame

    def _sources(self):
        return [(kind, module) for kind, module in (('tracker', self.tracker), ('endgame', self.endgame))
                if module is not None]

    def __getattr__(self, name):
        if name.startswith('_'):
            raise AttributeError(name)
        found = [(kind, getattr(module, name)) for kind, module in self._sources() if hasattr(module, name)]
        if len(found) == 1:
            return found[0][1]
        if not found:
            raise AttributeError('there is no observer type {!r} here; there are: {}'.format(
                name, ', '.join(dir(self))))
        raise AttributeError('{0!r} is an observer type of both the tracker and the endgame; say which: '
                             'observer_types.tracker.{0} or observer_types.endgame.{0}'.format(name))

    def __dir__(self):
        names = set()
        for _, module in self._sources():
            names.update(n for n in dir(module) if n[0].isupper())
        return sorted(names)

    def __repr__(self):
        return '<observer types: {}>'.format(', '.join(dir(self)))
