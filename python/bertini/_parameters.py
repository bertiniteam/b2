# This file is part of Bertini 2.
#
# python/bertini/_parameters.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/_parameters.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/_parameters.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Parameters of a :class:`~bertini.System`: the methods that give a variable the parameter role
and give parameters values, attached to the bound ``System`` class.

A parameter is a :class:`~bertini.Variable` that the functions of a system may mention and that is
not solved for.  A system with parameters is a family of systems, one for each choice of their
values, and :meth:`System.specialize` picks a member::

    x, y, s = bertini.variables(['x', 'y', 's'])
    family = bertini.System()
    family.add_variable_group([x, y])
    family.add_parameter(s)
    family.add_function(x**2 + y**2 - 1)
    family.add_function(2*y - s)

    member = family.specialize(s='3/4')

Every slice of a system is a parameter too, whose values are slices.  The slice it was added
with is its first value, and :meth:`System.specialize` gives it another::

    sliced = F.clone().add(witness_slice, name='L')
    L = sliced.slices.L                         # a SliceValuedParameter; sliced.slices[0] is the same
    elsewhere = sliced.specialize({L: another_slice})

A slice can be added before any slice is known, and given its value later::

    sliced = F.clone().add_slice(dimension=2, name='L')
"""

from bertini._coefficients import to_symbolic, _is_float, _float_refusal
from bertini._pybertini.function_tree.symbol import Variable as _Variable
from bertini._pybertini.container import VariableGroup as _VariableGroup
from bertini._pybertini.nag_algorithms import Slice as _Slice, SliceValuedParameter as _SliceValuedParameter

_native = {}


def _as_variable_group(parameters, method):
    """The parameters as a VariableGroup, from a VariableGroup or any iterable of Variables."""
    if isinstance(parameters, _VariableGroup):
        return parameters
    if isinstance(parameters, _Variable):
        return _VariableGroup([parameters])
    try:
        listed = list(parameters)
    except TypeError:
        listed = None
    if not listed or not all(isinstance(p, _Variable) for p in listed):
        raise TypeError(f"{method} takes a Variable, or a non-empty list of Variables")
    return _VariableGroup(listed)


def _exact_parameter_value(value):
    """A parameter's value as an exact number node, by the rules of :func:`bertini.to_symbolic`:
    an integer or a rational (a ``Fraction``, ``'3/4'``, the decimal ``'0.37'``) stays exact at
    every precision, and a multiprecision number is the binary number it holds.  A float is
    refused: a value defines the system that is solved, so it has to be the number that was
    meant (ADR-0105)."""
    if _is_float(value):
        raise _float_refusal(value, "as a parameter value")
    if isinstance(value, bool):
        raise TypeError("a bool is not a parameter value")
    return to_symbolic(value)


def _slice_handles(system):
    """The slices of ``system`` as handles, in the order they were added.  Each remembers the
    system it was taken from, so that its ``value`` can be read."""
    handles = list(_native['slices'](system))
    for handle in handles:
        handle._system = system
    return handles


def _all_parameters(system):
    """Everything of ``system`` that takes a value: its parameter symbols in the order they were
    added, then its slices in the order they were added."""
    return list(_native['parameters'](system)) + _slice_handles(system)


def _named_parameter(system, name):
    """The parameter symbol or the slice of ``system`` with this name: a Variable, or a
    SliceValuedParameter."""
    everything = _all_parameters(system)
    for p in everything:
        if p.name == name:
            return p
    names = ', '.join(p.name for p in everything if p.name) or 'none'
    raise KeyError(f"this system has no parameter or slice named {name!r} (the names it has: {names})")


def _slice_value(parameter, value):
    """The value given to a slice of a system: a Slice, and nothing else."""
    if not isinstance(value, _Slice):
        raise TypeError(f"{parameter} takes a Slice as its value, and was given a {type(value).__name__}")
    return value


def _value_of_a_slice(self):
    """The :class:`~bertini.Slice` this slice of a system holds now, in the system it was taken
    from.  Raises when it has none yet: one added with ``add_slice(dimension=...)`` has no value
    until ``specialize`` or ``set_parameter_values`` gives it one."""
    system = getattr(self, '_system', None)
    if system is None:
        raise AttributeError("this handle was not taken from a system; take it from system.slices")
    return _native['slice_value'](system, self)



def _parameters_and_values(system, values, named, may_be_empty=False):
    """Four lists: the parameter symbols and their exact values, then the slices of the system
    and the slices they are given.  From a dict keyed by parameters (or their names) and/or
    keyword arguments named after parameters."""
    pairs = {}

    def as_key(parameter):
        # a named one is its name; a slice with no name is its place among the system's slices;
        # a handle to some rows of a slice is another key than the slice
        which = parameter.name if parameter.name else ('place', parameter.place)
        if isinstance(parameter, _SliceValuedParameter) and parameter.is_part():
            return (which, tuple(parameter.part_rows()))
        return which

    if values is not None:
        try:
            items = list(values.items())
        except AttributeError:
            raise TypeError("give parameter values as keyword arguments, specialize(s=value), or as a "
                            "dict keyed by the parameters, specialize({s: value})") from None
        for key, value in items:
            if isinstance(key, _Slice):
                raise TypeError("a Slice is a value, and cannot say which slice of the system it is for.  "
                                "Key the value by the system's slice: {system.slices[0]: another_slice}, "
                                "or {system.slices.L: another_slice} for one named L")
            parameter = key if isinstance(key, (_Variable, _SliceValuedParameter)) else _named_parameter(system, key)
            pairs[as_key(parameter)] = (parameter, value)
    for name, value in named.items():
        if name in pairs:
            raise TypeError(f"the parameter {name!r} is given a value twice")
        pairs[name] = (_named_parameter(system, name), value)
    if not pairs and not may_be_empty:
        raise TypeError("no parameter values were given")
    symbols = [(p, v) for p, v in pairs.values() if isinstance(p, _Variable)]
    slices = [(p, v) for p, v in pairs.values() if isinstance(p, _SliceValuedParameter)]
    return ([p for p, _ in symbols], [_exact_parameter_value(v) for _, v in symbols],
            [p for p, _ in slices], [_slice_value(p, v) for p, v in slices])


def _values_as_lists(system, values, which_end):
    """The start or the target of a parameter homotopy, as the four lists the binding takes.  An
    end is a dict keyed by parameters; the target may name nothing, which the homotopy then
    refuses in its own words."""
    if not isinstance(values, dict):
        raise TypeError(f"the {which_end} of a parameter homotopy is a dict of values keyed by the "
                        f"parameters, as in {which_end}={{L: a_slice}}")
    return _parameters_and_values(system, values, {}, may_be_empty=True)


def _rows_of_a_slice(self, key):
    """A handle to some of this slice's linear forms: ``L[-1]`` the last, ``L[1:]`` all but the
    first, ``L[[0, 2]]`` the listed ones.  It takes a :class:`~bertini.Slice` of that many linear
    forms, and is how one form of a slice is given another value while the rest stay::

        one_form_replaced = sliced.specialize({L[-1]: another_linear})

    Indexing follows :class:`~bertini.Slice`: an index gives part of the same kind of thing."""
    if self.is_part():
        raise TypeError("this handle is already to some rows of a slice; index the handle to the whole slice")
    n = self.dimension()
    if isinstance(key, slice):
        rows = list(range(*key.indices(n)))
    elif isinstance(key, (list, tuple)):
        rows = [int(k) + n if int(k) < 0 else int(k) for k in key]
    else:
        k = int(key)
        if k < 0:
            k += n
        if not (0 <= k < n):
            raise IndexError(f"linear form index {key!r} out of range [0, {n})")
        rows = [k]
    part = _native['rows_of_a_slice'](self, rows)
    system = getattr(self, '_system', None)
    if system is not None:
        part._system = system
    return part


class _ByNameOrPlace:
    """What ``system.parameters`` and ``system.slices`` share: entries reached by name as an
    attribute, by name or place as an item, iterated in the order they were added."""

    _what = 'entry'          # the word for one entry, in messages
    _how_to_add = ''         # a sentence for someone who assigns to an attribute

    def __init__(self, system):
        object.__setattr__(self, '_system', system)

    def _list(self):
        raise NotImplementedError

    def _named(self, name):
        for entry in self._list():
            if entry.name == name:
                return entry
        names = ', '.join(e.name for e in self._list() if e.name) or 'none'
        raise KeyError(f"this system has no {self._what} named {name!r} (the names it has: {names})")

    def __getattr__(self, name):
        if name.startswith('_'):
            raise AttributeError(name)
        try:
            return self._named(name)
        except KeyError as e:
            raise AttributeError(e.args[0]) from None

    def __setattr__(self, name, value):
        raise AttributeError(self._how_to_add)

    def __getitem__(self, key):
        if isinstance(key, str):
            return self._named(key)
        return self._list()[key]

    def __dir__(self):
        return [e.name for e in self._list() if e.name]

    def __iter__(self):
        return iter(self._list())

    def __len__(self):
        return len(self._list())

    def __contains__(self, entry):
        return any(e is entry or (type(e) is type(entry) and e == entry) for e in self._list())


class Parameters(_ByNameOrPlace):
    """The parameter symbols of a system, by name: ``system.parameters.s`` is the one named ``s``.

    A parameter is an object, and it is what a dict of parameter values is keyed by: the
    :class:`~bertini.Variable` itself.  Iterating gives them in the order they were added;
    ``len`` counts them; ``p in system.parameters`` asks whether a variable is one of them.

    A system's slices take values too, and are found in ``system.slices``.
    """

    _what = 'parameter'
    _how_to_add = ("a parameter symbol is added with System.add_parameter, and is given a value with "
                   "System.specialize")

    def _list(self):
        return list(_native['parameters'](self._system))

    def __repr__(self):
        names = ', '.join(p.name for p in self._list())
        return f"<parameters: {names}>" if names else "<no parameters>"


class Slices(_ByNameOrPlace):
    """The slices of a system: ``system.slices.L`` is the one named ``L``, and ``system.slices[0]``
    the first.

    Each entry is a :class:`~bertini.SliceValuedParameter`: the place in the system where a slice
    goes.  It is what a dict of values is keyed by, ``{system.slices[0]: another_slice}``, and its
    ``value`` is the :class:`~bertini.Slice` it holds now.  Every slice of a system is a parameter
    of it.  Linear rows added as equations (``add_linear``, ``add_linear_forms``) are not slices
    and are not here.

    Iterating gives the slices in the order they were added; ``len`` counts them.
    """

    _what = 'slice'
    _how_to_add = ("a slice is added with System.add(slice) or System.add_slice(dimension=...), and is "
                   "given another value with System.specialize")

    def _list(self):
        return _slice_handles(self._system)

    def __repr__(self):
        names = ', '.join(s.name if s.name else 'a slice with no name' for s in self._list())
        return f"<slices: {names}>" if names else "<no slices>"


def add_parameter(self, parameter):
    """Give a variable the parameter role in this system.  Returns the system.

    A parameter is a variable the functions may mention that is not solved for.  It counts as a
    coefficient for degrees, and it takes its value from :meth:`specialize`.  A variable has one
    role in a system: one that is in a variable group, or is the path variable, cannot also be a
    parameter.

    Parameters
    ----------
    parameter : Variable
        The variable to make a parameter.
    """
    _native['add_parameters'](self, _as_variable_group(parameter, 'add_parameter'))
    return self


def add_parameters(self, parameters):
    """Give several variables the parameter role in this system.  Returns the system.

    Parameters
    ----------
    parameters : list of Variable, or VariableGroup
        The variables to make parameters, in order.
    """
    _native['add_parameters'](self, _as_variable_group(parameters, 'add_parameters'))
    return self


def specialize(self, values=None, /, **named):
    """A copy of this system with parameters given values.

    The parameters stay parameters.  The copy shares this system's compiled program and has its
    own values, so making one is cheap.  Parameters that are not named keep what they have, so
    specializing may be partial, and a member may be specialized again::

        member  = family.specialize(s='3/4')
        sibling = member.specialize(s='5/4')
        same    = family.specialize({family.parameters.s: '3/4'})

    A value is an exact number, by the rules of :func:`bertini.to_symbolic`: an ``int``, a
    ``Fraction`` or an exact string (``'3/4'``, ``'0.37'``) is held exactly at every precision, and
    a multiprecision number is the binary number it holds.  A Python float is refused.

    A slice of the system takes a :class:`~bertini.Slice` of the system's variables, with as many
    linear forms as it was added with::

        elsewhere = sliced.specialize({sliced.slices[0]: another_slice})
        elsewhere = sliced.specialize(L=another_slice)          # one that was named L

    Parameters
    ----------
    values : dict, optional
        Values keyed by the parameters themselves (or by their names).
    **named
        Values by parameter name.

    Returns
    -------
    System
        The specialized system.
    """
    return _native['specialize'](self, *_parameters_and_values(self, values, named))


def set_parameter_values(self, values=None, /, **named):
    """Give parameters of this system values, in place.  Returns the system.

    The same as :meth:`specialize`, without the copy.

    Parameters
    ----------
    values : dict, optional
        Values keyed by the parameters themselves (or by their names).
    **named
        Values by parameter name.
    """
    _native['set_parameter_values'](self, *_parameters_and_values(self, values, named))
    return self


def parameter_values(self):
    """The value of each parameter, as a dict keyed by the parameters: the parameter symbols in
    the order they were added, then the system's slices.  A symbol's value is the exact number it
    was given as (an ``Integer``, ``Rational`` or ``Complex`` node, as
    :func:`bertini.to_symbolic` makes).  A slice's value is the :class:`~bertini.Slice` it holds.
    One that has no value yet maps to ``None``."""
    values = {p: (_native['parameter_value'](self, p) if _native['has_parameter_value'](self, p) else None)
              for p in _native['parameters'](self)}
    for s in _slice_handles(self):
        values[s] = _native['slice_value'](self, s) if _native['has_slice_value'](self, s) else None
    return values


def add_slice(self, *, dimension, name=None):
    """Add a slice that has no value yet.  Returns the system.

    The slice is ``dimension`` linear forms over this system's variables, with no coefficients.
    :meth:`specialize` or :meth:`set_parameter_values` gives it a :class:`~bertini.Slice`; until
    then the system cannot be evaluated, as with a parameter symbol that has no value::

        sliced = F.clone().add_slice(dimension=2, name='L')
        member = sliced.specialize(L=witness_slice)

    A slice whose coefficients are already known is added with ``system.add(slice)``.

    Parameters
    ----------
    dimension : int
        The number of linear forms; at least one.
    name : str, optional
        A name for the slice.  A slice has a name only when given one; without one it is reached
        by its place, ``system.slices[0]``.
    """
    if isinstance(dimension, bool) or not isinstance(dimension, int) or dimension < 1:
        raise TypeError("dimension is the number of linear forms: a positive int")
    if name is not None and (not isinstance(name, str) or not name):
        raise TypeError("a slice's name is a non-empty string; leave name out for a slice with no name")
    _native['add_slice_of_dimension'](self, dimension, name or '')
    return self


def install(System):
    """Attach the parameter methods to the bound ``System`` class (idempotent)."""
    if getattr(System, "_b2_parameters_installed", False):
        return
    _native['parameters'] = System._parameters
    _native['add_parameters'] = System._add_parameters
    _native['specialize'] = System._specialize
    _native['set_parameter_values'] = System._set_parameter_values
    _native['parameter_value'] = System._parameter_value
    _native['has_parameter_value'] = System._has_parameter_value
    _native['slices'] = System._slices
    _native['slice_value'] = System._slice_value
    _native['has_slice_value'] = System._has_slice_value
    _native['add_slice_of_dimension'] = System._add_slice_of_dimension
    System.add_slice = add_slice
    System.slices = property(lambda self: Slices(self),
                             doc="The slices of this system: ``system.slices.L``, ``system.slices[0]``.")
    _SliceValuedParameter.value = property(_value_of_a_slice, doc=_value_of_a_slice.__doc__)
    _native['rows_of_a_slice'] = _SliceValuedParameter._rows
    _SliceValuedParameter.__getitem__ = _rows_of_a_slice
    _SliceValuedParameter.__iter__ = None       # indexed, and never walked: Python would try the indices
    System.add_parameter = add_parameter
    System.add_parameters = add_parameters
    System.specialize = specialize
    System.set_parameter_values = set_parameter_values
    System.parameter_values = parameter_values
    System.parameters = property(lambda self: Parameters(self),
                                 doc="The parameter symbols of this system, by name: ``system.parameters.s``.")
    System._b2_parameters_installed = True
