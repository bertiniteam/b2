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

A slice may be a parameter too.  It is added with ``is_parameter=True``, the slice it was added
with is its first value, and :meth:`System.specialize` gives it another::

    sliced = F.clone().add(witness_slice, name='L', is_parameter=True)
    L = sliced.parameters.L                     # a SliceParameter
    elsewhere = sliced.specialize(L=another_slice)
"""

from bertini._coefficients import to_symbolic, _is_float, _float_refusal
from bertini._pybertini.function_tree.symbol import Variable as _Variable
from bertini._pybertini.container import VariableGroup as _VariableGroup
from bertini._pybertini.nag_algorithms import Slice as _Slice, SliceParameter as _SliceParameter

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


def _all_parameters(system):
    """Every parameter of ``system``: its parameter symbols in the order they were added, then
    its slice parameters in the order they were added."""
    return list(_native['parameters'](system)) + list(_native['slice_parameters'](system))


def _named_parameter(system, name):
    """The parameter of ``system`` with this name: a Variable, or a SliceParameter."""
    everything = _all_parameters(system)
    for p in everything:
        if p.name == name:
            return p
    names = ', '.join(p.name for p in everything if p.name) or 'none'
    raise KeyError(f"this system has no parameter named {name!r} (its named parameters: {names})")


def _slice_value(parameter, value):
    """A slice parameter's value: a Slice, and nothing else."""
    if not isinstance(value, _Slice):
        raise TypeError(f"{parameter} takes a Slice as its value, and was given a {type(value).__name__}")
    return value


def _parameters_and_values(system, values, named):
    """Four lists: the parameter symbols and their exact values, then the slice parameters and
    their slices.  From a dict keyed by parameters (or their names) and/or keyword arguments named
    after parameters."""
    pairs = {}

    def key_of(parameter):
        # a named parameter is its name; an unnamed slice parameter is its place
        return parameter.name if parameter.name else ('place', parameter.place)

    if values is not None:
        try:
            items = list(values.items())
        except AttributeError:
            raise TypeError("give parameter values as keyword arguments, specialize(s=value), or as a "
                            "dict keyed by the parameters, specialize({s: value})") from None
        for key, value in items:
            parameter = key if isinstance(key, (_Variable, _SliceParameter)) else _named_parameter(system, key)
            pairs[key_of(parameter)] = (parameter, value)
    for name, value in named.items():
        if name in pairs:
            raise TypeError(f"the parameter {name!r} is given a value twice")
        pairs[name] = (_named_parameter(system, name), value)
    if not pairs:
        raise TypeError("no parameter values were given")
    symbols = [(p, v) for p, v in pairs.values() if isinstance(p, _Variable)]
    slices = [(p, v) for p, v in pairs.values() if isinstance(p, _SliceParameter)]
    return ([p for p, _ in symbols], [_exact_parameter_value(v) for _, v in symbols],
            [p for p, _ in slices], [_slice_value(p, v) for p, v in slices])


class Parameters:
    """The parameters of a system, by name: ``system.parameters.s`` is the parameter named ``s``.

    A parameter is an object, and it is what a dict of parameter values is keyed by.  For a
    parameter symbol it is the :class:`~bertini.Variable` itself.  For a slice added with
    ``is_parameter=True`` it is a :class:`~bertini.SliceParameter`, whose values are slices.

    Iterating gives the parameter symbols in the order they were added, then the slice parameters
    in the order they were added; ``len`` counts them; ``p in system.parameters`` asks whether
    something is one of them.  A slice parameter that was given no name is reached by its place:
    ``system.parameters[0]`` when it is the only parameter.
    """

    def __init__(self, system):
        object.__setattr__(self, '_system', system)

    def _list(self):
        return _all_parameters(self._system)

    def __getattr__(self, name):
        if name.startswith('_'):
            raise AttributeError(name)
        try:
            return _named_parameter(self._system, name)
        except KeyError as e:
            raise AttributeError(e.args[0]) from None

    def __setattr__(self, name, value):
        raise AttributeError("a parameter symbol is added with System.add_parameter, a slice with "
                             "System.add(slice, is_parameter=True), and both are given values with "
                             "System.specialize")

    def __getitem__(self, key):
        if isinstance(key, str):
            return _named_parameter(self._system, key)
        return self._list()[key]

    def __dir__(self):
        return [p.name for p in self._list() if p.name]

    def __iter__(self):
        return iter(self._list())

    def __len__(self):
        return len(self._list())

    def __contains__(self, parameter):
        return any(p is parameter or (type(p) is type(parameter) and p == parameter) for p in self._list())

    def __repr__(self):
        names = ', '.join(p.name if p.name else 'a slice with no name' for p in self._list())
        return f"<parameters: {names}>" if names else "<no parameters>"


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

    A slice parameter takes a :class:`~bertini.Slice` of the system's variables, with as many
    linear forms as the slice it was added with::

        elsewhere = sliced.specialize(L=another_slice)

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
    """The value of each parameter, as a dict keyed by the parameters, in the order they were
    added.  A value is the exact number it was given as (an ``Integer``, ``Rational`` or
    ``Complex`` node, as :func:`bertini.to_symbolic` makes).  A parameter that has no value yet
    maps to ``None``.  A slice parameter maps to the :class:`~bertini.Slice` it holds; it always
    has one."""
    values = {p: (_native['parameter_value'](self, p) if _native['has_parameter_value'](self, p) else None)
              for p in _native['parameters'](self)}
    for p in _native['slice_parameters'](self):
        values[p] = _native['slice_parameter_value'](self, p)
    return values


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
    _native['slice_parameters'] = System._slice_parameters
    _native['slice_parameter_value'] = System._slice_parameter_value
    System.add_parameter = add_parameter
    System.add_parameters = add_parameters
    System.specialize = specialize
    System.set_parameter_values = set_parameter_values
    System.parameter_values = parameter_values
    System.parameters = property(lambda self: Parameters(self),
                                 doc="The parameters of this system, by name: ``system.parameters.s``.")
    System._b2_parameters_installed = True
