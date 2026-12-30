# This file is part of Bertini 2.
#
# python/test/tracking/config_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/tracking/config_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/tracking/config_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Tests for the Pythonic config ergonomics (bertini.config) on trackers and
nag_algorithms: update()/repr/to_dict/from_dict/eq on configs, and
config_types()/get_config()/set_config()/configure() on owners."""

import pytest

import bertini as pb
from bertini import AMPTracker
from bertini.tracking import SteppingConfig, NewtonConfig
from bertini import ZeroDimSolver
from bertini.nag_algorithm import TolerancesConfig


def _square_system():
    x, y = pb.Variable('x'), pb.Variable('y')
    s = pb.System()
    s.add_function(x**2 + y**2 - 1)
    s.add_function(x + y)
    s.add_variable_group(pb.VariableGroup([x, y]))
    return s


# ---------------------------------------------- pure config-struct conveniences

def test_update_is_chainable_and_sets_fields():
    c = SteppingConfig().update(min_num_steps=3, max_num_steps=999)
    assert isinstance(c, SteppingConfig)
    assert c.min_num_steps == 3
    assert c.max_num_steps == 999


def test_update_rejects_unknown_field():
    with pytest.raises(AttributeError):
        SteppingConfig().update(not_a_real_field=5)


def test_repr_shows_class_and_fields():
    text = repr(SteppingConfig().update(min_num_steps=7))
    assert text.startswith("SteppingConfig(")
    assert "min_num_steps=7" in text


def test_to_dict_and_from_dict_roundtrip():
    c = NewtonConfig().update(max_num_newton_iterations=4, min_num_newton_iterations=2)
    d = c.to_dict()
    assert d['max_num_newton_iterations'] == 4
    assert NewtonConfig.from_dict(d) == c


def test_equality_by_value():
    a = SteppingConfig().update(min_num_steps=5)
    b = SteppingConfig().update(min_num_steps=5)
    c = SteppingConfig().update(min_num_steps=6)
    assert a == b
    assert a != c


def test_update_accepts_string_for_mpfr_field():
    # strings are the blessed noise-free input for numeric settings
    c = SteppingConfig().update(max_step_size="0.05")
    assert c.max_step_size == pb.multiprec.real_mp("0.05")


def test_update_accepts_mpfr_float_for_mpfr_field():
    c = SteppingConfig().update(max_step_size=pb.multiprec.real_mp("0.25"))
    assert c.max_step_size == pb.multiprec.real_mp("0.25")


def test_update_rejects_python_float_for_mpfr_field():
    # floats stay rejected by policy: 0.05 the double is not 1/20
    with pytest.raises(TypeError):
        SteppingConfig().update(max_step_size=0.05)


def test_update_accepts_string_for_double_tolerance_field():
    # NumErrorT (tolerance) fields are plain doubles -- a high-precision number would have no value
    # there -- but update() still takes the same noise-free string spelling as the exact fields, so
    # the whole config surface is uniform.  (Regression: these used to throw Boost ArgumentError.)
    assert TolerancesConfig().update(newton_during_endgame="1e-11").newton_during_endgame == 1e-11
    assert TolerancesConfig().update(newton_before_endgame="1e-7").newton_before_endgame == 1e-7


def test_update_accepts_string_for_min_step_size():
    # min_step_size is a plain double (def_readwrite) where its siblings are mpq_rational; update()
    # papers over that difference so a string works on every stepping field alike.
    from bertini.tracking import SteppingConfig as SC
    assert SC().update(min_step_size="1e-50").min_step_size == 1e-50


def test_update_accepts_string_for_integer_field():
    from bertini.tracking import NewtonConfig
    assert NewtonConfig().update(max_num_newton_iterations="4").max_num_newton_iterations == 4


def test_update_float_still_works_on_double_fields():
    # the float-rejection policy is only for the exact (mpq/mpfr) fields; a plain double is the
    # natural input for a NumErrorT tolerance and must keep working.
    assert TolerancesConfig().update(newton_during_endgame=1e-11).newton_during_endgame == 1e-11


def test_zero_dim_config_is_precision_agnostic():
    # ZeroDimConfig is no longer templated on the complex type: there is one config, keyed 'zero_dim'
    # on every precision model (was zero_dim_config_double_prec / _multiprec).  This is what lets a
    # carried settings bundle apply across a double, multiple, or adaptive solver unchanged.
    from bertini.nag_algorithm import ZeroDimConfig
    import bertini.nag_algorithm as na
    assert not hasattr(na, 'ZeroDimConfigDoublePrec')
    assert not hasattr(na, 'ZeroDimConfigMultiprec')

    x, y = pb.Variable('x'), pb.Variable('y')
    s = pb.System()
    s.add_function(x * x + y * y - 1); s.add_function(x + y)
    s.add_variable_group(pb.VariableGroup([x, y]))
    for mptype in ('double', 'multiple', 'adaptive'):
        names = pb.ZeroDimSolver(s, mptype=mptype).config_names()
        assert 'zero_dim' in names, names


def test_zero_dim_config_times_accept_strings():
    # the homotopy times are stored precision-free (mpq_rational) but exposed as real and take the
    # same string spelling as every other numeric field.
    from bertini.nag_algorithm import ZeroDimConfig
    c = ZeroDimConfig().update(endgame_boundary="0.05", start_time="1", target_time="0")
    assert c.endgame_boundary == pb.multiprec.real_mp("0.05")


def test_regeneration_slice_tolerances_are_prefixed():
    # RegenerationConfig's tolerances are the slice-MOVING tracking tolerances (Bertini 1's SliceTol*
    # family), distinct from the main tracking tolerances in TolerancesConfig.  They carry a slice_
    # prefix so every config field name is unique across structs -- the precondition for routing a
    # field to its config without naming the struct.
    from bertini.nag_algorithm import RegenerationConfig
    c = RegenerationConfig().update(slice_newton_before_endgame="1e-7",
                                    slice_newton_during_endgame="1e-8",
                                    slice_final_tolerance="1e-12")
    assert c.slice_newton_before_endgame == 1e-7
    assert c.slice_final_tolerance == 1e-12
    # the un-prefixed names belong only to TolerancesConfig now
    assert not hasattr(c, 'newton_before_endgame')
    assert not hasattr(c, 'final_tolerance')


def test_no_field_name_collisions_across_configs():
    # The slice_ rename leaves every config field name unique across all of an owner's configs, which
    # is what lets a field be routed to its owning config unambiguously.
    from bertini import ZeroDimSolver as ZD
    from bertini.nag_algorithm import TolerancesConfig, RegenerationConfig
    from bertini.config import writable_fields
    tol = set(writable_fields(TolerancesConfig))
    regen = set(writable_fields(RegenerationConfig))
    assert tol & regen == set(), "tolerances/regeneration still share field names: {}".format(tol & regen)


def test_update_rejects_garbage_string():
    with pytest.raises(Exception):
        SteppingConfig().update(max_step_size="not a number")


def test_string_value_roundtrips_through_to_dict():
    c = SteppingConfig().update(max_step_size="0.125")
    d = c.to_dict()
    assert d['max_step_size'] == pb.multiprec.real_mp("0.125")
    assert SteppingConfig.from_dict(d) == c


# -------------------------------------------------------------- tracker configs

@pytest.fixture
def tracker():
    return AMPTracker(_square_system())


def test_config_names_lists_the_typelist(tracker):
    names = tracker.config_names()
    assert 'stepping' in names
    assert 'newton' in names
    # the AMP tracker's precision config is AdaptiveMultiplePrecisionConfig (AMPConfig)
    assert 'amp' in names


def test_set_config_then_get_config_roundtrips(tracker):
    tracker.set_config(NewtonConfig().update(max_num_newton_iterations=9))
    assert tracker.get_config(NewtonConfig).max_num_newton_iterations == 9


def test_configure_one_call_many_subconfigs(tracker):
    tracker.configure(stepping={'min_num_steps': 11},
                      newton={'max_num_newton_iterations': 6})
    assert tracker.get_config(SteppingConfig).min_num_steps == 11
    assert tracker.get_config(NewtonConfig).max_num_newton_iterations == 6


def test_get_stepping_internal_ref_updates_in_place(tracker):
    # the legacy mutable accessor + update() edits the live config
    tracker.get_stepping().update(min_num_steps=21)
    assert tracker.get_config(SteppingConfig).min_num_steps == 21


# ------------------------------------------------------------ algorithm configs
# Previously there was no way to touch an algorithm's configs from Python.

@pytest.fixture
def solver():
    return ZeroDimSolver(_square_system(), endgame='cauchy', mptype='adaptive', startsystem='binomial')


def test_algorithm_exposes_its_configs(solver):
    names = solver.config_names()
    assert 'tolerances' in names
    assert 'post_processing' in names


def test_set_and_get_algorithm_config(solver):
    tol = solver.get_config(TolerancesConfig).update(newton_during_endgame=1e-11)
    solver.set_config(tol)
    assert solver.get_config(TolerancesConfig) == tol


# ------------------------------------------------ owner.update(**fields) field router

def test_owner_update_routes_fields_by_name(solver):
    # the headline ergonomic: set fields on the owner without naming the config struct -- each field
    # goes to whichever config owns it.
    from bertini.nag_algorithm import ZeroDimConfig
    solver.update(newton_during_endgame="1e-11", max_num_crossed_path_resolve_attempts=3)
    assert solver.get_config(TolerancesConfig).newton_during_endgame == 1e-11
    assert solver.get_config(ZeroDimConfig).max_num_crossed_path_resolve_attempts == 3


def test_owner_update_is_chainable(solver):
    assert solver.update(final_tolerance="1e-9") is solver


def test_owner_update_accepts_strings(solver):
    # strings work through the router for every numeric field, same as the per-config update().
    solver.update(newton_during_endgame="1e-12")
    assert solver.get_config(TolerancesConfig).newton_during_endgame == 1e-12


def test_tracker_update_routes_to_its_configs(tracker):
    from bertini.tracking import SteppingConfig, NewtonConfig
    tracker.update(max_step_size="0.05", max_num_newton_iterations=2)
    assert tracker.get_config(SteppingConfig).max_step_size == pb.multiprec.real_mp("0.05")
    assert tracker.get_config(NewtonConfig).max_num_newton_iterations == 2


def test_owner_update_reaches_the_tracker_and_endgame(solver):
    # b2#364.  max_step_size lives on the tracker's SteppingConfig and num_sample_points on the
    # endgame's EndgameConfig, neither of them on the algorithm's own configs.  The solver keeps
    # its settings in those objects, and reaches them through live references, so one flat call
    # routes to each -- no get/modify/set dance on sub-objects.  (This used to raise.)
    from bertini.tracking import SteppingConfig
    from bertini.endgame import EndgameConfig
    solver.update(max_step_size="0.05", num_sample_points=6)
    assert solver.get_config(SteppingConfig).max_step_size == pb.multiprec.real_mp("0.05")
    assert solver.get_config(EndgameConfig).num_sample_points == 6
    # and the same settings are reached by name
    assert solver.get_config('stepping').max_step_size == pb.multiprec.real_mp("0.05")


def test_no_field_name_is_shared_by_two_configs(solver):
    # final_tolerance used to be in two structs at once -- the solver's TolerancesConfig and the
    # endgame's EndgameConfig -- so the router had to pick one, and a push kept them in step.  The
    # endgame owns it now, being what achieves it, so there is nothing to disambiguate: the flat
    # name and the config both reach the same one value.
    from bertini.nag_algorithm import TolerancesConfig
    from bertini.endgame import EndgameConfig
    assert 'final_tolerance' not in pb.config.writable_fields(TolerancesConfig)

    solver.update(final_tolerance="1e-9")
    assert solver.get_config(EndgameConfig).final_tolerance == 1e-9
    solver.configure(endgame={'final_tolerance': "1e-7"})
    assert solver.get_config(EndgameConfig).final_tolerance == 1e-7


def test_the_trackers_own_settings_are_a_config(tracker):
    # b2#457.  The predictor, the tracking tolerance and the path truncation threshold were bare
    # members reachable only through their own methods.  They are a config now, so the flat router
    # and the bespoke accessors are two views of one value.
    from bertini.tracking import TrackerConfig, Predictor
    assert 'tracker' in tracker.config_names()

    tracker.update(tracking_tolerance=1e-7, path_truncation_threshold=1e7)
    assert tracker.get_config(TrackerConfig).tracking_tolerance == 1e-7
    assert tracker.tracking_tolerance() == 1e-7
    assert tracker.infinite_truncation_tolerance() == 1e7

    tracker.update(predictor=Predictor.Euler)
    assert tracker.get_config(TrackerConfig).predictor == Predictor.Euler
    assert tracker.predictor() == Predictor.Euler


def test_the_solver_can_set_the_trackers_own_settings(solver):
    # b2#457.  path_truncation_threshold had no route through the solver at all -- the only way in
    # was to fetch the tracker and call its method.
    from bertini.tracking import TrackerConfig
    solver.update(path_truncation_threshold=1e3)
    assert solver.get_config(TrackerConfig).path_truncation_threshold == 1e3


def test_exact_rational_settings_take_every_exact_spelling(solver):
    # b2#364's second half: sample_factor is an exact rational.  '1/10' and '0.1' are the same
    # number and both are exact; a Python float is refused, and says why.
    from fractions import Fraction
    rational = pb.multiprec.rational_mp
    for spelling in ("1/10", "0.1", Fraction(1, 10), rational("1/10")):
        solver.update(sample_factor=spelling)
        assert solver.get_config('endgame').sample_factor == rational("1/10")
    solver.update(sample_factor=2)                     # an int is exact too
    assert solver.get_config('endgame').sample_factor == rational("2")
    with pytest.raises(TypeError) as caught:
        solver.update(sample_factor=0.1)
    assert "exact" in str(caught.value)                # names the policy, not a float parser


def test_the_last_unreachable_settings_are_reachable(solver):
    # b2#364, the stragglers.  Three settings the solver's surface could not name: the midpath
    # checker's tolerance (it lived only on the checker, in no config list), and two fields that
    # were never exported to Python at all.
    from bertini.nag_algorithm import MidPathConfig, ZeroDimConfig
    from bertini.endgame import EndgameConfig

    solver.update(same_point_tolerance=1e-4,
                  refine_when_increasing_precision=True,
                  initial_precision=40)
    assert solver.get_config(MidPathConfig).same_point_tolerance == 1e-4
    assert solver.get_config(EndgameConfig).refine_when_increasing_precision is True
    assert solver.get_config(ZeroDimConfig).initial_precision == 40

    # and by config name, the explicit form
    solver.configure(mid_path={'same_point_tolerance': 1e-6})
    assert solver.get_config('mid_path').same_point_tolerance == 1e-6

    # the path variable's name is a construction-time choice, but it is settable on a config
    cfg = ZeroDimConfig()
    cfg.path_variable_name = 'tau'
    assert cfg.path_variable_name == 'tau'


def test_owner_update_rejects_unknown_field(solver):
    with pytest.raises(AttributeError):
        solver.update(finaltol="1e-9")


def test_a_misspelled_field_suggests_the_one_meant(solver):
    # A settings call names fields as keywords, so a typo is silent at the call site and the
    # message is the only place it can be caught.  Listing every valid name says what exists,
    # not what was meant.
    with pytest.raises(AttributeError) as caught:
        solver.update(final_tolerence="1e-9")
    assert "'final_tolerance'" in str(caught.value)

    # including for a field that lives on the tracker or the endgame
    with pytest.raises(AttributeError) as caught:
        solver.update(max_stepsize="0.05")
    assert "'max_step_size'" in str(caught.value)
    with pytest.raises(AttributeError) as caught:
        solver.update(num_sample_point=6)
    assert "'num_sample_points'" in str(caught.value)

    # and a config NAME, not just a field
    with pytest.raises(KeyError) as caught:
        solver.get_config('steppping')
    assert "'stepping'" in str(caught.value)

    # nothing close, no guess -- the valid names are still listed
    with pytest.raises(AttributeError) as caught:
        solver.update(wildly_unrelated_xyzzy=1)
    assert "Did you mean" not in str(caught.value)
    assert "final_tolerance" in str(caught.value)


def test_a_misspelled_field_on_a_config_suggests_too():
    from bertini.tracking import SteppingConfig
    with pytest.raises(AttributeError) as caught:
        SteppingConfig().update(max_stepsize="0.05")
    assert "'max_step_size'" in str(caught.value)


# ------------------------------------------------ get_settings / set_settings (the carry)

def _square():
    x, y = pb.Variable('x'), pb.Variable('y')
    s = pb.System()
    s.add_function(x ** 2 + y ** 2 - 1); s.add_function(x + y)
    s.add_variable_group(pb.VariableGroup([x, y]))
    return s


def test_get_settings_is_a_named_dict_of_configs():
    a = ZeroDimSolver(_square(), endgame='cauchy', mptype='adaptive', startsystem='binomial')
    settings = a.get_settings()
    assert set(settings) == set(a.config_names())
    assert isinstance(settings['tolerances'], TolerancesConfig)


def test_get_settings_as_dict_is_a_flat_field_dict():
    a = ZeroDimSolver(_square(), endgame='cauchy', mptype='adaptive', startsystem='binomial')
    a.update(newton_during_endgame="1e-12")
    flat = a.get_settings(as_dict=True)
    # flat {field: value}, no struct layer (fields from all the solver-owned configs)
    assert 'newton_during_endgame' in flat and 'condition_number_threshold' in flat
    assert all(not hasattr(v, 'to_dict') for v in flat.values())
    assert float(flat['newton_during_endgame']) == 1e-12
    # the config-keyed default is unchanged (still what set_settings consumes)
    assert set(a.get_settings()) == set(a.config_names())


def test_get_settings_as_dict_round_trips_through_set():
    a = ZeroDimSolver(_square(), mptype='adaptive')
    a.update(newton_during_endgame="1e-10")
    b = ZeroDimSolver(_square(), mptype='adaptive')
    b.set(**a.get_settings(as_dict=True))       # flat dict applies straight through set()
    assert b.get_config(TolerancesConfig).newton_during_endgame == 1e-10


def test_settings_round_trip_onto_another_solver():
    from bertini.nag_algorithm import ZeroDimConfig
    a = ZeroDimSolver(_square(), endgame='cauchy', mptype='adaptive', startsystem='binomial')
    a.update(newton_during_endgame="1e-12", max_num_crossed_path_resolve_attempts=4)

    b = ZeroDimSolver(_square(), endgame='cauchy', mptype='adaptive', startsystem='binomial')
    b.set_settings(a.get_settings())
    assert b.get_config(TolerancesConfig).newton_during_endgame == 1e-12
    assert b.get_config(ZeroDimConfig).max_num_crossed_path_resolve_attempts == 4


def test_settings_carry_across_precision_models():
    # the de-templated, precision-agnostic configs are what make this work: a bundle from a multiple-
    # precision solver applies to a double or adaptive one.  This is the cross-stage carry an
    # NID-style workflow needs.  Its fixed precision is the one setting that does not carry to a
    # double solver, which works at 16 digits and refuses any other: an adaptive solver has no
    # fixed precision, and skips it.
    src = pb.ZeroDimSolver(_square(), mptype='multiple')
    src.update(newton_during_endgame="1e-11")
    for mptype in ('double', 'adaptive'):
        dst = pb.ZeroDimSolver(_square(), mptype=mptype)
        bundle = src.get_settings()
        if mptype == 'double':
            with pytest.raises(ValueError, match='fixed at 16'):
                dst.set_settings(bundle)
            bundle = {name: config for name, config in bundle.items() if name != 'fixed_precision'}
        dst.set_settings(bundle)
        assert dst.get_config(TolerancesConfig).newton_during_endgame == 1e-11


def test_settings_bundle_is_picklable():
    import pickle
    a = ZeroDimSolver(_square(), endgame='cauchy', mptype='adaptive', startsystem='binomial')
    a.update(newton_during_endgame="1e-9")
    restored = pickle.loads(pickle.dumps(a.get_settings()))
    b = ZeroDimSolver(_square(), endgame='cauchy', mptype='adaptive', startsystem='binomial')
    b.set_settings(restored)
    assert b.get_config(TolerancesConfig).newton_during_endgame == 1e-9


def test_set_settings_skips_inapplicable_by_default_strict_raises():
    from bertini import AMPTracker
    settings = ZeroDimSolver(_square(), endgame='cauchy', mptype='adaptive', startsystem='binomial').get_settings()
    trk = AMPTracker(_square())            # a tracker has no 'tolerances' / 'zero_dim'
    trk.set_settings(settings)             # non-strict: silently skips them
    with pytest.raises(KeyError):
        trk.set_settings(settings, strict=True)


def test_set_settings_accepts_dict_of_fields():
    a = ZeroDimSolver(_square(), endgame='cauchy', mptype='adaptive', startsystem='binomial')
    a.set_settings({'tolerances': {'newton_during_endgame': '1e-10'}})
    assert a.get_config(TolerancesConfig).newton_during_endgame == 1e-10


# ------------------------------------------------ FixedPrecisionConfig.precision

def test_fixed_multiple_precision_set_via_config():
    # set a fixed-multiple solve's precision on the solver's FixedPrecisionConfig -- no
    # default_precision()-before-construct dance -- and it runs at that precision.
    import bertini as b
    from bertini.tracking import FixedPrecisionConfig
    b.default_precision(30)
    x = b.Variable('x'); s = b.System()
    s.add_function(x * x - 1); s.add_variable_group(b.VariableGroup([x]))
    solver = b.ZeroDimSolver(s, mptype='multiple')
    assert solver.get_config(FixedPrecisionConfig).precision == 30   # the precision in effect
    assert {m.max_precision_used for m in solver.solve().paths.metadata} == {30}
    solver.update(precision=70)
    assert solver.get_config(FixedPrecisionConfig).precision == 70
    result = solver.solve()
    assert len(result.solutions) == 2
    assert {m.max_precision_used for m in result.paths.metadata} == {70}   # the solve ran at 70
    with pytest.raises(ValueError, match='number of digits'):
        solver.update(precision=0)                                     # 0 is no precision
    assert solver.get_config(FixedPrecisionConfig).precision == 70


@pytest.mark.parametrize("mptype", ["multiple", "adaptive"])
def test_a_solver_built_at_a_precision_leaves_the_default_alone(mptype):
    # precision= is the solver's, not the session's (#119): building one used to set the default
    # precision as a side effect
    import bertini as b
    b.default_precision(30)
    x = b.Variable('x'); s = b.System()
    s.add_function(x * x - 2); s.add_variable_group(b.VariableGroup([x]))
    solver = b.ZeroDimSolver(s, mptype=mptype, precision=70)
    assert b.default_precision() == 30
    result = solver.solve()
    assert b.default_precision() == 30
    assert len(result.solutions) == 2
    if mptype == "multiple":
        assert all(b.precision(p) == 70 for p in result.solutions)


@pytest.mark.parametrize("mptype", ["multiple", "adaptive"])
def test_a_homotopy_solver_built_at_a_precision_starts_from_points_at_it(mptype):
    # start points given as floats are made at the solver's precision, not the default's: a fixed
    # multiple-precision tracker refused to start from them once precision= stopped setting the
    # default (#119)
    import bertini as b
    from bertini import nag_algorithm as na
    b.default_precision(30)
    x = b.Variable('x')
    target = b.System(); target.add_function(x * x - 2); target.add_variable_group(b.VariableGroup([x]))
    start = b.System(); start.add_function(x * x - 1); start.add_variable_group(b.VariableGroup([x]))
    solver = na.HomotopySolver(na.straight_line_homotopy(target, start, gamma='random'),
                               mptype=mptype, precision=70)
    result = solver.solve([[1.0], [-1.0]])
    assert b.default_precision() == 30
    assert len(result.solutions) == 2


@pytest.mark.parametrize("default", [20, 30, 70])
def test_a_solution_comes_back_at_the_precision_of_its_endpoint(default):
    # in user coordinates as in internal ones, whatever the default precision (#656): they used to
    # be made at the thread's precision, so a path that ended in double came back at the default
    import bertini as b
    b.default_precision(default)
    x = b.Variable('x'); s = b.System()
    s.add_function(x * x - 2); s.add_variable_group(b.VariableGroup([x]))
    solver = b.ZeroDimSolver(s, mptype='adaptive')
    result = solver.solve()
    internal = [p.endpoint_in_internal_coordinates for p in result.paths]
    user = result.paths.endpoints
    assert len(user) == 2
    for p_internal, p_user in zip(internal, user):
        assert b.precision(p_user) == b.max_precision(p_internal)


def test_double_precision_rejects_a_different_precision():
    import bertini as b
    from bertini.tracking import FixedPrecisionConfig
    x = b.Variable('x'); s = b.System()
    s.add_function(x * x - 1); s.add_variable_group(b.VariableGroup([x]))
    solver = b.ZeroDimSolver(s, mptype='double')
    assert solver.get_config(FixedPrecisionConfig).precision == 16                  # double is double
    assert {m.max_precision_used for m in solver.solve().paths.metadata} == {16}
    with pytest.raises(ValueError, match='fixed at 16'):
        solver.update(precision=50)                                                  # refused at once
    assert solver.get_config(FixedPrecisionConfig).precision == 16


@pytest.mark.parametrize('precision', [20, 50], indirect=True)
def test_an_exact_setting_is_the_number_it_says_at_any_precision(solver, precision):
    # '0.1' went through a real_mp and was stored as one tenth to the session's precision, so the
    # default written out was a different setting from the default; '1/10' was refused, although
    # the message refusing a float recommends it.
    from fractions import Fraction
    default = solver.settings_digest()
    for spelling in ('0.1', '1/10', Fraction(1, 10)):
        solver.update(max_step_size=spelling, initial_step_size=spelling, endgame_boundary=spelling)
        assert solver.settings_digest() == default
    solver.update(max_step_size='1/9')
    assert solver.settings_digest() != default
