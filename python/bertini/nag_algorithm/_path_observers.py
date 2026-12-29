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

"""Observers on each path of a solve: ``observe_paths``, ``observer_types`` and ``result.paths``.

An observer of a solve belongs to a path.  The solver is asked for a kind of observer; it makes a
fresh one for each path, attaches it to whatever runs that path, and stores it with the path.  That
is the same in a serial, a threaded and an MPI solve.  The observer itself is an ordinary one and is
told nothing about the path or the solve.  What a solve stored is read from its result:
``result.paths[i].observers``.
"""

import pickle
import weakref

from bertini._pybertini.detail import AnyAbstractObserver as _AnyObserver

from .._observer_types import ObserverTypes, EventTypes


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


def _state_class(observer):
    """The class whose ``__setstate__`` this observer uses, or None if it has none of its own."""
    for cls in type(observer).__mro__:
        if cls is not object and '__setstate__' in vars(cls):
            return cls
    return None


def _write(observer):
    """What this observer holds, as bytes, to send from the rank that ran its path.

    One of b2's C++ observers gives what it holds in C++ with ``__getstate__``; a Python class
    derived from it may hold more in its ``__dict__``, and both travel.  An observer written
    wholly in Python that defines its own ``__getstate__`` is taken at its word.
    """
    owner = _state_class(observer)
    if owner is None:
        return pickle.dumps(('dict', dict(vars(observer))))
    if _defined_in_cxx(owner):
        return pickle.dumps(('both', observer.__getstate__(), dict(vars(observer))))
    return pickle.dumps(('own', observer.__getstate__()))


def _read(observer, written):
    """Read what :func:`_write` wrote into a fresh observer."""
    kind, *state = pickle.loads(written)
    if kind == 'dict':
        vars(observer).update(state[0])
    elif kind == 'both':
        observer.__setstate__(state[0])
        vars(observer).update(state[1])
    else:
        observer.__setstate__(state[0])


def _observe_paths(self, what, *, name, paths=None, store=True, on_path_complete=None):
    """Ask for an observer on each path of the solves that follow.

    For each path, the solver makes a fresh observer, attaches it to the tracker that runs the
    path, to its endgame, or to both -- by the kind of thing the observer observes -- and takes it
    off when the path ends.  You do not need to know how the solve is run: serial, threaded and
    MPI solves give the same::

        solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')
        result = solver.solve()
        result.paths[17].observers.steps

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
        The name of the request: where the observer appears under ``result.paths[i].observers``,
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
        Called with each finished path (what ``result.paths[i]`` gives), right after the path
        finishes, one call at a time, also in a threaded solve.  The observer is then released, so
        memory holds only the paths in progress.  The path reads the solve while it is running, so
        use it inside the function: it raises ``RuntimeError`` once the function has returned.
        Requires ``store``.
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

    # The solver checks a request by making one observer: give it the one made here.  That one
    # then watches the first path, so that checking makes nothing that is thrown away.
    first = [probe]
    def make():
        try:
            return first.pop()      # atomic, so two threads cannot both get it
        except IndexError:
            return what()

    call = None
    if on_path_complete is not None:
        def call(result, path_index):
            lent = _LentResult(result)
            try:
                on_path_complete(Path(lent, path_index))
            finally:
                lent._take_back()

    if paths is not None and not callable(paths):
        paths = [int(i) for i in paths]

    self._observe_paths(make, name, paths, bool(store), call,
                        _write if sendable else None, _read if sendable else None)
    first.append(probe)


def _stop_observing_paths(self, name):
    """Stop making the observer with this name on each path.

    Observers it made in a solve that has finished stay with the result of that solve.
    """
    self._stop_observing_paths(name)


class _LentResult:
    """A solve's result, lent for the length of one call of an ``on_path_complete`` function.

    The result of a solve that is running is still being filled in, and it is handed over to the
    caller only when the solve returns.  A path given to the function reads it through this, which
    stops answering when the function returns.
    """

    def __init__(self, result):
        object.__setattr__(self, '_lent', result)

    def _take_back(self):
        object.__setattr__(self, '_lent', None)

    def __getattr__(self, name):
        result = object.__getattribute__(self, '_lent')
        if result is None:
            raise RuntimeError(
                "this path belongs to a solve that was still running when it was given to your "
                "on_path_complete function, which has returned: read what you need from the path "
                "inside the function, or from the result the solve returns")
        return getattr(result, name)


class _Observers:
    """The observers that watched one attempt at one path, by the names they were asked for with."""

    def __init__(self, result, path_index, attempt=None):
        object.__setattr__(self, '_where', (result, path_index, attempt))

    def __getattr__(self, name):
        result, path_index, attempt = object.__getattribute__(self, '_where')
        if name.startswith('__') or name not in result._path_observer_names():
            raise AttributeError(
                "no observer named {!r} was asked for on each path; there are: {}".format(
                    name, ', '.join(result._path_observer_names()) or 'none'))
        return result._path_observer(path_index, name, attempt)

    def __getitem__(self, name):
        return getattr(self, name)

    def __dir__(self):
        result, _, _ = object.__getattribute__(self, '_where')
        return list(result._path_observer_names())

    def __repr__(self):
        result, path_index, _ = object.__getattribute__(self, '_where')
        return '<observers of path {}: {}>'.format(path_index, ', '.join(result._path_observer_names()) or 'none')


class Attempt:
    """One attempt at a path, and the observers that watched it.

    A path is attempted again when it is found to have crossed another at the endgame boundary.
    Only the last attempt's solution and metadata are kept; every attempt's observers are.
    """

    def __init__(self, result, path_index, attempt):
        self.index = path_index
        self.attempt = attempt
        self.observers = _Observers(result, path_index, attempt)

    def __repr__(self):
        return '<attempt {} at path {}>'.format(self.attempt, self.index)


class Path:
    """One path of a solve: ``result.paths[i]``.

    A path reads the result of its solve, and keeps it alive.

    Attributes
    ----------
    index : int
        The path's index: the position of its start point.
    observers
        The observers that watched the path, by the names given to ``observe_paths``:
        ``path.observers.steps``.  One that is not there is never given as an empty one; asking
        for it raises :class:`bertini.InvalidOperation`, which says why: the path was not selected,
        the observer was not stored, the path was not tracked, or the observer was released.

    Its ``solution``, ``endpoint``, ``metadata``, ``attempts`` and ``was_tracked`` are described below.
    """

    def __init__(self, result, path_index):
        self._result = result
        self.index = path_index
        self.observers = _Observers(result, path_index)

    @property
    def solution(self):
        """The solution this path ended at: the entry of ``result.solutions`` that has the path among
        its ``paths``, or ``None`` if the path did not end at a finite solution (it went to infinity,
        failed, was not run, or ended at a nonsolution).  A path of a multiple solution that is not its
        representative ended at the representative's solution.  It is ``None`` while the solve is
        still running."""
        place = self._result.ended_at_solution(self.index)
        if place is None:
            return None
        from bertini.records import Solution
        representative = self._result.paths_ending_at_solution(place)[0]
        run_id = self._result.records_run_id()
        return Solution(self._result._path_solution(representative, True),
                        provenance=({'run': run_id, 'index': representative} if run_id else None),
                        index=place, result=self._result)

    @property
    def endpoint(self):
        """The path's own endpoint in your coordinates, whatever it is; empty if it reached none."""
        return self._result._path_solution(self.index, True)

    @property
    def metadata(self):
        """The path's metadata, as in ``result.path_metadata()``."""
        return self._result.path_metadata()[self.index]

    @property
    def was_tracked(self):
        """Whether the solve tracked this path.  A path that was recalled from records, one the solve
        was told not to track (``NotSelected``) and one that never started were not tracked, and nothing
        watched them."""
        return self._result._num_path_attempts(self.index) > 0

    @property
    def attempts(self):
        """Every attempt at the path that has observers stored, oldest first."""
        return [Attempt(self._result, self.index, k)
                for k in range(self._result._num_path_attempts(self.index))]

    def __repr__(self):
        return '<path {}>'.format(self.index)


class Paths:
    """The paths of a solve, by index: ``result.paths[i]``, ``for path in result.paths``."""

    def __init__(self, result):
        self._result = result

    def __len__(self):
        return self._result._num_paths()

    def __getitem__(self, path_index):
        if isinstance(path_index, slice):
            return [Path(self._result, i) for i in range(*path_index.indices(len(self)))]
        n = len(self)
        i = int(path_index)
        if i < 0:
            i += n
        if not 0 <= i < n:
            raise IndexError('there is no path {}: the solve had {}'.format(path_index, n))
        return Path(self._result, i)

    def __iter__(self):
        return (Path(self._result, i) for i in range(len(self)))

    def __repr__(self):
        return '<{} paths>'.format(len(self))
