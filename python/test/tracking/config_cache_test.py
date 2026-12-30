# This file is part of Bertini 2.
#
# python/test/tracking/config_cache_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/tracking/config_cache_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/tracking/config_cache_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The config helpers keep what depends on classes alone (b2#669), and answer as they did before.

``writable_fields``, the field table under ``update`` and the observer and event types of a module
are computed once per class (or per combination of classes) and kept.  These tests check that the
kept answers are the ones a fresh computation gives, and that routing a field by name still refuses
what it refused before.
"""

import types

import pytest

import bertini as pb
import bertini._pybertini
from bertini import config
from bertini import _observer_types


def _bound_modules():
    """Every module of the native bindings."""
    found, todo = set(), [bertini._pybertini]
    while todo:
        module = todo.pop()
        if module in found:
            continue
        found.add(module)
        todo.extend(v for v in vars(module).values()
                    if isinstance(v, types.ModuleType) and v.__name__.startswith('bertini._pybertini'))
    return found


def _config_classes():
    """Every bound config class, as bertini.config found them at import."""
    return sorted({v for m in _bound_modules() for v in vars(m).values()
                   if isinstance(v, type) and getattr(v, '_b2_config_enhanced', False)},
                  key=lambda c: c.__qualname__)


def _square_system():
    x, y = pb.Variable('x'), pb.Variable('y')
    s = pb.System()
    s.add_variable_group(pb.VariableGroup([x, y]))
    s.add_function(x**2 + y**2 - 1)
    s.add_function(x + y)
    return s


def test_there_are_config_classes_to_check():
    assert len(_config_classes()) >= 15


@pytest.mark.parametrize('cls', _config_classes(), ids=lambda c: c.__name__)
def test_the_kept_fields_of_a_config_are_the_fields_it_has(cls):
    assert config.writable_fields(cls) == config.writable_fields.__wrapped__(cls)
    assert config.writable_fields(cls) == cls._b2_fields


@pytest.mark.parametrize('endgame', ['powerseries', 'cauchy'])
@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_the_kept_field_table_of_a_solver_is_the_one_computed_afresh(endgame, mptype):
    solver = pb.ZeroDimSolver(_square_system(), endgame=endgame, mptype=mptype)
    holders = config._config_holders(solver)
    key = tuple(tuple(h.config_types()) for h in holders)
    assert config._field_table(key) == config._field_table.__wrapped__(key)

    owners, collisions = config._field_owners(solver)
    assert collisions == {}
    for field, (holder, cls) in owners.items():
        assert any(c is cls for c in holder.config_types()), field


def test_a_solver_routes_every_endgames_fields_whichever_is_selected():
    # A solver holds every endgame's settings (ADR-0122), so the endgame setting does not change
    # which fields it routes: a field of either endgame's config reaches a solver with either.
    power_only = set(config.writable_fields(pb.endgame.PowerSeriesConfig))
    cauchy_only = set(config.writable_fields(pb.endgame.CauchyConfig))
    power_only, cauchy_only = power_only - cauchy_only, cauchy_only - power_only
    assert power_only and cauchy_only
    for endgame in ('powerseries', 'cauchy'):
        routed = set(config._field_owners(pb.ZeroDimSolver(_square_system(), endgame=endgame))[0])
        assert power_only <= routed
        assert cauchy_only <= routed


def test_adaptive_and_double_solvers_do_not_share_a_table():
    # A field of the adaptive-precision config is routed on an adaptive solver only, whichever
    # kind was asked about first.
    adaptive = pb.ZeroDimSolver(_square_system(), mptype='adaptive')
    double = pb.ZeroDimSolver(_square_system(), mptype='double')
    amp_only = set(config.writable_fields(pb.tracking.AMPConfig)) - set(config.writable_fields(pb.tracking.FixedPrecisionConfig))
    assert amp_only
    for first in (adaptive, double):
        config._field_owners(first)
        assert amp_only <= set(config._field_owners(adaptive)[0])
        assert not amp_only & set(config._field_owners(double)[0])


def test_a_field_is_routed_to_the_live_holder_of_each_solver():
    # The table is shared by two solvers of one kind; the holders it is bound to are each solver's.
    one = pb.ZeroDimSolver(_square_system())
    two = pb.ZeroDimSolver(_square_system())
    one.update(max_step_size="0.05", final_tolerance="1e-9")
    two.update(max_step_size="0.25")
    assert one.get_config('stepping').max_step_size == pb.multiprec.real_mp("0.05")
    assert two.get_config('stepping').max_step_size == pb.multiprec.real_mp("0.25")
    assert one.get_config(pb.endgame.EndgameConfig).final_tolerance == 1e-9
    assert two.get_config(pb.endgame.EndgameConfig).final_tolerance != 1e-9


class _Field:
    """A writable attribute, as a bound config's field is: a data descriptor."""

    def __set_name__(self, owner, name):
        self.name = '_' + name

    def __get__(self, obj, objtype=None):
        return self if obj is None else getattr(obj, self.name, 0)

    def __set__(self, obj, value):
        setattr(obj, self.name, value)


class _OneConfig:
    shared = _Field()
    only_one = _Field()

    def update(self, **kw):
        for k, v in kw.items():
            setattr(self, k, v)
        return self


class _OtherConfig:
    shared = _Field()
    only_other = _Field()

    def update(self, **kw):
        for k, v in kw.items():
            setattr(self, k, v)
        return self


class _OwnerOfBoth:
    """An owner whose two configs share a field name, which no bound owner has."""

    def __init__(self):
        self.configs = {_OneConfig: _OneConfig(), _OtherConfig: _OtherConfig()}

    def config_types(self):
        return [_OneConfig, _OtherConfig]

    def get_config(self, cls):
        return self.configs[cls]

    def set_config(self, cfg):
        self.configs[type(cfg)] = cfg


def test_a_field_two_configs_of_one_owner_share_is_still_refused():
    owner = _OwnerOfBoth()
    for _ in range(2):          # computed, then kept
        with pytest.raises(AttributeError, match='ambiguous'):
            config.update(owner, shared=1)
    config.update(owner, only_one=2, only_other=3)
    assert owner.configs[_OneConfig].only_one == 2
    assert owner.configs[_OtherConfig].only_other == 3


def test_an_unknown_field_is_still_refused_once_the_table_is_kept():
    solver = pb.ZeroDimSolver(_square_system())
    solver.update(final_tolerance="1e-9")
    for _ in range(2):
        with pytest.raises(AttributeError, match="no config field 'final_tolerence'.*final_tolerance"):
            solver.update(final_tolerence="1e-9")


def test_the_kept_observer_types_are_the_ones_found_afresh():
    solver = pb.ZeroDimSolver(_square_system())
    for kinds in (solver.observer_types, solver.event_types):
        modules = object.__getattribute__(kinds, '_modules')
        for module in modules.values():
            if module is None:
                continue
            base = type(kinds)._base
            kept = _observer_types._public_types_in(module, base)
            assert dict(kept) == dict(_observer_types._public_types_in.__wrapped__(module, base))
            assert kept, module
            with pytest.raises(TypeError):
                kept['x'] = int         # shared by every caller, so it cannot be changed
