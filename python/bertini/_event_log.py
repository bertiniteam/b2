# This file is part of Bertini 2.
#
# python/bertini/_event_log.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/_event_log.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/_event_log.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""EventLog: everything one path did, in order, to read afterwards."""

import collections

from bertini._pybertini.detail import AnyAbstractObserver as _AnyObserver


#: One line of an :class:`EventLog`.  ``source`` is ``'tracker'`` or ``'endgame'``; ``time`` is the
#: emitter's time on the path when the event arrived (t, also while the Cauchy endgame tracks its
#: circles in log-polar time), ``precision`` the tracker's precision in digits and ``stepsize`` its
#: step size, in the tracker's own variable (``None`` for an endgame's event); ``note`` says what
#: else the event carried.
Entry = collections.namedtuple('Entry', 'name source time precision stepsize note')


class EventLog(_AnyObserver):
    """Records every event of a path, from its tracker and from its endgame, in the order they
    happened.

    It is the tool for looking at one path that misbehaves.  Ask for it on that path, have the
    solve run that path alone, and read what it did::

        solver.observe_paths(bertini.EventLog, name='log', paths=[17])
        solver.set_paths_to_track([17])
        solver.solve()
        print(solver.paths[17].observers.log)

    A path tracked alone is the same computation as in the full solve, so what the log shows is
    what happened there.

    It observes anything, so on a path it hears both the tracker and the endgame; attached by hand
    to a tracker or an endgame, it logs that one.  It is written in Python and is called for every
    event, so keep it to the paths you are looking at (``paths=``): on every path of a threaded
    solve it would slow the solve several times over.

    Attributes
    ----------
    entries : list of Entry
        One for each event: ``name``, ``source`` (``'tracker'`` or ``'endgame'``), ``time``,
        ``precision``, ``stepsize`` and ``note``.
    """

    def __init__(self):
        super().__init__()
        self.entries = []

    def Observe(self, event):
        """Add an entry for this event."""
        name = type(event).__name__.lstrip('_')
        for suffix in ('Double', 'Multiple'):       # a class behind one name, for one number type
            if name.endswith(suffix) and name[:-len(suffix)] in ('SuccessfulPredict', 'SuccessfulCorrect', 'Initializing'):
                name = name[:-len(suffix)]
        note = ''
        if hasattr(event, 'previous') and hasattr(event, 'next'):
            note = 'precision {} -> {}'.format(event.previous(), event.next())

        if hasattr(event, 'tracker'):
            tracker = event.tracker()
            if hasattr(event, 'start_time'):
                # the track has not begun: the tracker still shows where its last one left it
                note = 'from t = {} to t = {}'.format(complex(event.start_time()), complex(event.end_time()))
                self.entries.append(Entry(name, 'tracker', complex(event.start_time()), None, None, note))
                return
            self.entries.append(Entry(name, 'tracker', complex(tracker.time_on_path()),
                                      int(tracker.current_precision()), float(tracker.current_stepsize()), note))
        elif hasattr(event, 'endgame'):
            endgame = event.endgame()
            if hasattr(event, 'new_time'):
                time = complex(event.new_time())
            elif name == 'Initializing':
                time = None     # the run has no sample yet
            else:
                time = complex(endgame.latest_time())
            if name in ('ApproximatedRoot', 'Converged'):
                note = 'cycle number {}, approximate error {:.3g}'.format(
                    endgame.cycle_number(), float(endgame.approximate_error()))
            elif name == 'ClosedLoop':
                note = 'cycle number {}'.format(endgame.cycle_number())
            self.entries.append(Entry(name, 'endgame', time, None, None, note))
        else:
            self.entries.append(Entry(name, 'endgame' if 'WhileRefining' in name else '?', None, None, None, note))

    def __len__(self):
        return len(self.entries)

    def names(self):
        """The name of each event, in order."""
        return [entry.name for entry in self.entries]

    def count(self, name):
        """How many events of this name were heard."""
        return sum(entry.name == name for entry in self.entries)

    def summary(self):
        """How many events of each name were heard, most frequent first."""
        return collections.Counter(self.names()).most_common()

    def where(self, name=None, source=None):
        """The entries with this name, from this source (``'tracker'`` or ``'endgame'``), with
        their positions in the log: ``[(position, entry), ...]``."""
        return [(i, entry) for i, entry in enumerate(self.entries)
                if (name is None or entry.name == name) and (source is None or entry.source == source)]

    def format(self, first=None, last=None):
        """The log as text, one event to a line; ``first`` and ``last`` bound the positions shown."""
        lines = ['{:>6}  {:<8}{:<36}{:>12}  {:>5}  {:>10}'.format(
            '#', 'from', 'event', '|t|', 'prec', 'stepsize')]
        for i, entry in list(enumerate(self.entries))[first:last]:
            lines.append('{:>6}  {:<8}{:<36}{:>12}  {:>5}  {:>10}  {}'.format(
                i, entry.source, entry.name,
                '' if entry.time is None else '{:.4e}'.format(abs(entry.time)),
                '' if entry.precision is None else entry.precision,
                '' if entry.stepsize is None else '{:.3e}'.format(entry.stepsize),
                entry.note).rstrip())
        return '\n'.join(lines)

    def __str__(self):
        return self.format()

    def __repr__(self):
        return '<EventLog: {} events>'.format(len(self))
