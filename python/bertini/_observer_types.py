# This file is part of Bertini 2.
#
# python/bertini/_observer_types.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/_observer_types.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/_observer_types.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The observer classes and the event classes that go with a solver, a tracker or an endgame.

``observer_types`` and ``event_types`` on those objects are built here.  Observers and events are
written for a kind of tracker or endgame, and live side by side in one module for each kind; these
give the ones for the object at hand, observers and events apart.
"""

import functools
import types

from bertini._pybertini.detail import AnyAbstractObserver as _AnyObserver
from bertini._pybertini.detail import AnyEvent as _AnyEvent


@functools.lru_cache(maxsize=None)
def _public_types_in(module, base):
    """{name: class} of the public classes in a bound module that derive from ``base``.

    A function of the module and the base alone, which do not change while the program runs, so
    it is computed once per pair (b2#669); the mapping is read-only, since every caller shares it.
    """
    # A name with a leading underscore is a class behind another name: an event that carries a
    # point is one class for each number type, all under the event's one public name.
    return types.MappingProxyType(
        {n: getattr(module, n) for n in dir(module)
         if not n.startswith('_')
         and isinstance(getattr(module, n), type) and issubclass(getattr(module, n), base)})


class _TypesOf:
    """The classes of one kind (observers, or events) that go with a tracker, an endgame, or both.

    A name that only one of the two has is reached directly; a name both have, such as
    ``CustomObserver`` or ``PrecisionChanged``, is reached through ``.tracker`` or ``.endgame``.
    """

    _base = None        # the class every member derives from
    _what = 'type'      # for messages

    def __init__(self, tracker=None, endgame=None, of_both=None):
        # tracker, endgame: the modules their observers and events are defined in, or None
        # of_both: {name: class}, those that go with a tracker and an endgame alike
        object.__setattr__(self, '_modules', {'tracker': tracker, 'endgame': endgame})
        object.__setattr__(self, '_of_both', dict(of_both or {}))

    def _names_in(self, kind):
        module = object.__getattribute__(self, '_modules')[kind]
        if module is None:
            return {}
        return _public_types_in(module, type(self)._base)

    @property
    def tracker(self):
        """Those of the tracker alone."""
        return type(self)(tracker=object.__getattribute__(self, '_modules')['tracker'])

    @property
    def endgame(self):
        """Those of the endgame alone."""
        return type(self)(endgame=object.__getattribute__(self, '_modules')['endgame'])

    def __getattr__(self, name):
        if name.startswith('_'):
            raise AttributeError(name)
        of_both = object.__getattribute__(self, '_of_both')
        if name in of_both:
            return of_both[name]
        found = [(kind, self._names_in(kind)[name]) for kind in ('tracker', 'endgame')
                 if name in self._names_in(kind)]
        if len(found) == 1:
            return found[0][1]
        what = type(self)._what
        if not found:
            raise AttributeError('there is no {} {!r} here; there are: {}'.format(
                what, name, ', '.join(dir(self)) or 'none'))
        attribute = what.replace(' ', '_') + 's'
        raise AttributeError('{0!r} is {1} {2} of both the tracker and the endgame; say which: '
                             '{3}.tracker.{0} or {3}.endgame.{0}'.format(
                                 name, 'an' if what[0] in 'aeiou' else 'a', what, attribute))

    def __dir__(self):
        return sorted(set(self._names_in('tracker')) | set(self._names_in('endgame'))
                      | set(object.__getattribute__(self, '_of_both')))

    def __repr__(self):
        return '<{}s: {}>'.format(type(self)._what, ', '.join(dir(self)) or 'none')


class ObserverTypes(_TypesOf):
    """The observer classes that go with one solver, tracker or endgame.

    Observers are written for a kind of tracker or endgame.  This gives the ones for this object,
    so nobody picks ``observers.amp_cauchy`` by hand, and a name that does not exist is an error at
    once::

        solver.observer_types.SampleSequenceCollector
        solver.observer_types.tracker.CustomObserver
        solver.observer_types.endgame.CustomObserver

    Only observers are here.  The events they hear are in ``event_types``.
    """

    _base = _AnyObserver
    _what = 'observer type'


class EventTypes(_TypesOf):
    """The event classes that one solver's tracker and endgame emit, or one tracker's or endgame's.

    For telling events apart in an observer::

        if isinstance(event, solver.event_types.SuccessfulStep): ...
        if isinstance(event, solver.event_types.tracker.PrecisionChanged): ...
    """

    _base = _AnyEvent
    _what = 'event type'
