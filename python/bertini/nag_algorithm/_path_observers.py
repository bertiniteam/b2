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
from bertini._pybertini.nag_algorithms import _PathEnding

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


class Track:
    """The track of one path from its start to the endgame boundary: ``path.tracks.pre_endgame``.

    A zero-dimensional solve tracks each path in two parts.  This is the first: one run of the
    tracker, which stops at the endgame boundary and hands the path to the endgame there.

    Attributes
    ----------
    index : int
        The index of the path this is the track of.
    """

    def __init__(self, result, path_index):
        """The track to the endgame boundary of the path with index ``path_index`` of the bound ``result``."""
        self._result = result
        self.index = path_index

    @property
    def endpoint(self):
        """Where the track ended, in the user's coordinates: the path's point at the endgame boundary,
        dehomogenized through ``result.target_system`` as the path's endpoint is, a
        :class:`~bertini.records.Point`.  ``None`` if the track did not reach the boundary."""
        coordinates = self._result._endgame_boundary_point(self.index, True)
        if len(coordinates) == 0:
            return None
        from bertini.records import Point
        # no provenance: the records refer to a path's endpoint, and this point is not one
        return Point._from_result(coordinates, self._result)

    @property
    def endpoint_internal_coordinates(self):
        """The path's point at the endgame boundary in the solver's homogenized coordinates, on the
        patch of ``result.target_system``: where the endgame began.  ``None`` if the track did not
        reach the boundary."""
        coordinates = self._result._endgame_boundary_point(self.index, False)
        return None if len(coordinates) == 0 else coordinates

    @property
    def metadata(self):
        """What the run of the tracker did: how it ended, its steps, its precision and its time, a
        ``TrackMetaData``.  The same object as ``path.metadata.pre_endgame``."""
        return self._result.path_metadata()[self.index].pre_endgame

    def __repr__(self):
        return '<track of path {} to the endgame boundary>'.format(self.index)


class EndgameTrack:
    """The endgame of one path, from the endgame boundary to the target: ``path.tracks.endgame``.

    It is one track however the endgame went: a Cauchy endgame's circles and its whole approach to
    the target are all in it, and its step counts are totals over them.

    Attributes
    ----------
    index : int
        The index of the path this is the endgame of.
    """

    def __init__(self, result, path_index):
        """The endgame of the path with index ``path_index`` of the bound ``result``."""
        self._result = result
        self.index = path_index

    @property
    def endpoint(self):
        """Where the endgame ended, in the user's coordinates: the path's endpoint, the same point as
        ``path.endpoint``, a :class:`~bertini.records.Point`.  ``None`` if the path reached no endpoint
        there, as at infinity."""
        return Path(self._result, self.index).endpoint

    @property
    def endpoint_internal_coordinates(self):
        """Where the endgame ended, in the solver's homogenized coordinates, on the patch of
        ``result.target_system``: the same point as ``path.endpoint_internal_coordinates``.
        ``None`` if the path reached no endpoint."""
        return Path(self._result, self.index).endpoint_internal_coordinates

    @property
    def metadata(self):
        """What the endgame computed and what was measured at its endpoint: how it ended, the condition
        numbers, the cycle number, the accuracy and the rest, an ``EndgameMetaData``.  The same
        object as ``path.metadata.endgame``.  The samples it passed through are heard by an observer,
        ``SampleSequenceCollector``."""
        return self._result.path_metadata()[self.index].endgame

    def __repr__(self):
        return '<endgame of path {}>'.format(self.index)


class PathTracks:
    """The two tracks of one path of a zero-dimensional solve: ``path.tracks``.

    Attributes
    ----------
    pre_endgame : Track
        The track from the path's start to the endgame boundary.
    endgame : EndgameTrack
        The endgame, from the endgame boundary to the target.
    """

    def __init__(self, result, path_index):
        """The tracks of the path with index ``path_index`` of the bound ``result``."""
        self.pre_endgame = Track(result, path_index)
        self.endgame = EndgameTrack(result, path_index)

    def __repr__(self):
        return '<tracks of path {}: pre_endgame, endgame>'.format(self.pre_endgame.index)


class Path:
    """One path of a solve: ``result.paths[i]``, the path that began at start point ``i``.

    A path ends in one of five ways: at a solution, at infinity, at a point that is not a solution,
    nowhere because it failed, or not at all because the solve was told not to track it.  What it
    computed is its :attr:`endpoint`.  The solution it ended at, if it ended at one, is its
    :attr:`solution`.

    **An endpoint is not a solution.**  The endpoint is this path's own point.  A solution is a
    distinct point that one or more paths ended at, and its coordinates are the endpoint of its
    representative path.  The two paths to a double root have two endpoints, which agree to the
    accuracy they were computed to and differ in their last digits, and both have the same
    ``solution``.

    A path reads the result of its solve, and keeps it alive.  Two paths are equal when they are
    the same path of the same result.

    Attributes
    ----------
    index : int
        The path's index: the place of its start point, and its place in ``result.paths``.
    observers
        The observers that watched the path, by the names given to ``observe_paths``:
        ``path.observers.steps``.  One that is not there is never given as an empty one; asking
        for it raises :class:`bertini.InvalidOperation`, which says why: the path was not selected,
        the observer was not stored, the path was not tracked, or the observer was released.
    """

    def __init__(self, result, path_index):
        """The path with index ``path_index`` of the bound ``result``."""
        self._result = result
        self.index = path_index
        self.observers = _Observers(result, path_index)

    def __eq__(self, other):
        if not isinstance(other, Path):
            return NotImplemented
        return self._result is other._result and self.index == other.index

    def __hash__(self):
        return hash((id(self._result), self.index))

    @property
    def endpoint(self):
        """What the path computed, in the user's coordinates: a :class:`~bertini.records.Point`. ``None``
        if the path reached no endpoint. If the path ended at a solution, its endpoint agrees with the
        solution to the accuracy it was computed to, and is equal to it only for the solution's
        representative path."""
        coordinates = self._result._path_solution(self.index, True)
        if len(coordinates) == 0:
            return None
        from bertini.records import Point
        provenance = {'run': self._result.run_id(), 'index': self.index} if self._result.was_recorded() else None
        return Point._from_result(coordinates, self._result, provenance=provenance)

    @property
    def endpoint_internal_coordinates(self):
        """The endpoint in the solver's homogenized coordinates, on the patch of ``result.target_system``.
        ``None`` if the path reached no endpoint. These are the coordinates to continue from, for
        example as start points of another solve that reuses the target system's patch."""
        coordinates = self._result._path_solution(self.index, False)
        return None if len(coordinates) == 0 else coordinates

    @property
    def start(self):
        """Which point the path started at, a :class:`~bertini.records.StartReference`: its index in
        the set it was taken from, and that set's run.  ``generic.solutions[path.start]`` is the
        solution it started at, when the start points were ``generic``'s solutions."""
        from bertini.records import StartReference
        index, run_id = self._result._path_start(self.index)
        return StartReference(index, run_id)

    @property
    def random_stream_key(self):
        """The key of the random streams the path drew from: its index, unless the solve's start
        points carried keys.  A point taken from a result carries the key its path had there, so a
        later solve from this path's solution draws for it what it drew here."""
        return self._result._path_random_stream_key(self.index)

    @property
    def parameters(self):
        """The values of the parameters at the end of the path, as a dict keyed by the parameters:
        the member of the family its endpoint goes with.  The result's, unless the solve gave each
        path its own values."""
        return self._result._path_parameters(self.index)

    @property
    def start_parameters(self):
        """The values of the parameters at the start of the path, as a dict keyed by the
        parameters.  The result's, unless the solve gave each path its own values.

        Raises :class:`~bertini.InvalidOperation` when the homotopy was a system you built."""
        return self._result._path_start_parameters(self.index)

    @property
    def solution(self):
        """The solution this path ended at: the entry of ``result.solutions`` that has it among its
        ``paths``. ``None`` if the path did not end at a finite solution: it ended at infinity or at a
        nonsolution, failed, or was not tracked. A path of a multiple solution that is not its
        representative ended at the representative's solution. It is ``None`` while the solve is still
        running."""
        index = self._result.ended_at_solution(self.index)
        if index is None:
            return None
        from bertini.records import _solution_entry
        return _solution_entry(self._result, index)

    @property
    def metadata(self):
        """What is known of the path, stage by stage: ``metadata.pre_endgame`` (the track to the endgame
        boundary), ``metadata.midpath`` (what the check for crossed paths found), ``metadata.endgame``
        (its condition number, cycle number, precision and the rest), ``metadata.endpoint`` (finite,
        real, nonsolution) and ``metadata.solution`` (multiplicity, representative, singular)."""
        return self._result.path_metadata()[self.index]

    @property
    def tracks(self):
        """The path's two tracks, a :class:`~bertini.nag_algorithm.PathTracks`: ``tracks.pre_endgame``,
        from the start to the endgame boundary, and ``tracks.endgame``, from there to the target.  Each
        has its endpoint, in the user's coordinates and in the solver's internal ones, as the path
        has, and its metadata."""
        return PathTracks(self._result, self.index)

    @property
    def was_tracked(self):
        """Whether the solve tracked this path. A path that was recalled from records, one the solve was
        told not to track (``NotSelected``) and one that never started were not tracked, and nothing
        watched them."""
        return self._result._num_path_attempts(self.index) > 0

    @property
    def attempts(self):
        """Every attempt at the path that has observers stored, oldest first."""
        return [Attempt(self._result, self.index, k)
                for k in range(self._result._num_path_attempts(self.index))]

    def __repr__(self):
        if isinstance(self._result, _LentResult):
            return '<path {}>'.format(self.index)     # how it ended is not settled while the solve runs
        ending = self._result.how_path_ended(self.index)
        if ending == _PathEnding.solution:
            index = self._result.ended_at_solution(self.index)
            how = 'ended at a solution' if index is None else 'ended at solution {}'.format(index)
        else:
            how = {_PathEnding.nonsolution: 'ended at a nonsolution',
                   _PathEnding.infinite: 'ended at infinity',
                   _PathEnding.failed: 'failed',
                   _PathEnding.not_selected: 'not selected'}[ending]
        return '<path {}: {}>'.format(self.index, how)


class Paths:
    """The paths of a solve, ``result.paths``, or a view of some of them.

    Entry ``i`` of ``result.paths`` is the :class:`Path` with ``.index == i``, the path that began at
    start point ``i``.  It is indexed, sliced and iterated like a list, and has a length.

    A view holds some of the same paths.  The views count what the solve's report counts:

    * ``infinite`` -- the paths that ended at infinity (``report.num_infinite``);
    * ``failed`` -- the paths that ended nowhere: the tracker gave up, or the path was never begun or
      was stopped (``report.num_failed``);
    * ``nonsolutions`` -- the paths that ended at a finite point that is not a solution of the system,
      as a randomized over-determined system has (``report.num_nonsolutions``);
    * ``not_selected`` -- the paths that were not tracked because the solve was told to track only
      others (``report.num_paths_not_selected``).

    The other paths ended at a solution, which ``path.solution`` names.  ``solution.paths`` is a view
    too: the paths that ended at one solution, the representative first.

    A view never renumbers.  Its entries are the same paths, each with its own ``.index``:
    ``result.paths.infinite[0].index`` is the index of the first path that ended at infinity.  A
    slice is a view too, and every collection of paths has the same views: the kinds do not overlap,
    so a view of a view is empty or the same.

    Whole columns: :attr:`endpoints` and :attr:`metadata` give every path's endpoint and metadata, in
    the order of the collection.
    """

    def __init__(self, result, indices=None, adjectives=(), where=None):
        """Paths of the bound ``result``: those with ``indices`` (all of them by default), in that order.

        ``adjectives`` (``('infinite',)``) and ``where`` (``'ending at solution 3'``) say what they are.
        """
        self._result = result
        self._is_whole = indices is None
        self._indices = range(result._num_paths()) if indices is None else list(indices)
        self._adjectives = tuple(adjectives)
        self._where = where

    def __len__(self):
        return len(self._indices)

    def __iter__(self):
        return (Path(self._result, i) for i in self._indices)

    def __getitem__(self, key):
        if isinstance(key, slice):
            return Paths(self._result, self._indices[key], self._adjectives, self._where)
        from bertini.records import _position
        position = _position(key, len(self), 'path', self._describe(),
                             None if self._is_whole else 'result.paths[index]')
        return Path(self._result, self._indices[position])

    def _view(self, ending, adjective):
        endings = self._result.how_paths_ended()
        return Paths(self._result, [i for i in self._indices if endings[i] == ending],
                     self._adjectives + (adjective,), self._where)

    @property
    def infinite(self):
        """The paths among these that ended at infinity, each keeping its ``.index``."""
        return self._view(_PathEnding.infinite, 'infinite')

    @property
    def failed(self):
        """The paths among these that failed, each keeping its ``.index``."""
        return self._view(_PathEnding.failed, 'failed')

    @property
    def nonsolutions(self):
        """The paths among these that ended at a nonsolution, each keeping its ``.index``."""
        return self._view(_PathEnding.nonsolution, 'nonsolution')

    @property
    def not_selected(self):
        """The paths among these that the solve was told not to track, each keeping its ``.index``."""
        return self._view(_PathEnding.not_selected, 'not selected')

    @property
    def endpoints(self):
        """Every path's endpoint, in the order of the collection: a list of
        :class:`~bertini.records.Point` in the user's coordinates, ``None`` for a path that reached none."""
        from bertini.records import Point
        all_endpoints = self._result.endpoints(True)
        run_id = self._result.run_id() if self._result.was_recorded() else None

        def endpoint(i):
            coordinates = all_endpoints[i]
            if len(coordinates) == 0:
                return None
            return Point._from_result(coordinates.copy(), self._result,
                                      provenance=({'run': run_id, 'index': i} if run_id else None))
        return [endpoint(i) for i in self._indices]

    @property
    def metadata(self):
        """Every path's metadata, in the order of the collection: a list of ``ZeroDimMetaData``."""
        all_metadata = self._result.path_metadata()
        return [all_metadata[i] for i in self._indices]

    def _is_numbered_in_order(self):
        return all(i == position for position, i in enumerate(self._indices))

    def _describe(self):
        words = ['{}'.format(len(self))] + list(self._adjectives) + ['path' if len(self) == 1 else 'paths']
        if self._where:
            words.append(self._where)
        return ' '.join(words)

    def __repr__(self):
        if self._is_numbered_in_order() and not self._where:
            return '<{}>'.format(self._describe())
        from bertini.records import _indices_text
        if not self._indices:
            return '<{}>'.format(self._describe())
        return '<{}: {}>'.format(self._describe(), _indices_text(list(self._indices)))
