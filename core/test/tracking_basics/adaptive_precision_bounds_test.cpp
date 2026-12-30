//This file is part of Bertini 2.
//
//adaptive_precision_bounds_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//adaptive_precision_bounds_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with adaptive_precision_bounds_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

// The bounds of the adaptive-precision criteria: each is a number the caller chose or auto, and
// an auto bound is worked out from the system that is tracked.

#include <boost/test/unit_test.hpp>

#include <sstream>

#include "bertini2/trackers/config.hpp"
#include "bertini2/trackers/amp_tracker.hpp"
#include "bertini2/records/config_encoding.hpp"
#include "bertini2/random.hpp"

namespace adaptive_precision_bounds_test_tests {

BOOST_AUTO_TEST_SUITE(adaptive_precision_bounds)

using bertini::System;
using bertini::tracking::AdaptivePrecisionBound;
using bertini::tracking::AdaptiveMultiplePrecisionConfig;

// x^2 + y^2 - 4 and x*y - 1: degree 2, largest coefficient 4.
System TwoQuadrics()
{
    auto x = bertini::node::Variable::Make("x");
    auto y = bertini::node::Variable::Make("y");
    System sys;
    sys.AddVariableGroup(bertini::VariableGroup{x, y});
    sys.AddFunction(x*x + y*y - 4);
    sys.AddFunction(x*y - 1);
    return sys;
}


BOOST_AUTO_TEST_CASE(a_bound_is_auto_until_it_is_given_a_number)
{
    AdaptivePrecisionBound bound;
    BOOST_CHECK(bound.IsAuto());
    BOOST_CHECK_THROW(bound.StatedValue(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(static_cast<bertini::NumErrorT>(bound), bertini::InvalidOperation);

    bound = 1000;
    BOOST_CHECK(!bound.IsAuto());
    BOOST_CHECK_EQUAL(bound.StatedValue(), 1000.0);
    BOOST_CHECK_EQUAL(static_cast<bertini::NumErrorT>(bound), 1000.0);

    bound = AdaptivePrecisionBound::Auto();
    BOOST_CHECK(bound.IsAuto());
}


BOOST_AUTO_TEST_CASE(a_bound_prints_as_its_number_or_as_auto)
{
    std::ostringstream chosen, left_auto;
    chosen << AdaptivePrecisionBound::Value(12.5);
    left_auto << AdaptivePrecisionBound::Auto();
    BOOST_CHECK_EQUAL(chosen.str(), "12.5");
    BOOST_CHECK_EQUAL(left_auto.str(), "auto");
}


BOOST_AUTO_TEST_CASE(every_bound_of_a_default_config_is_auto)
{
    AdaptiveMultiplePrecisionConfig config;
    BOOST_CHECK(config.coefficient_bound.IsAuto());
    BOOST_CHECK(config.degree_bound.IsAuto());
    BOOST_CHECK(config.linear_solve_error_bound.IsAuto());
    BOOST_CHECK(config.jacobian_eval_error_bound.IsAuto());
    BOOST_CHECK(config.function_eval_error_bound.IsAuto());
    BOOST_CHECK(!config.HasTheBoundsTheCriteriaRead());
}


BOOST_AUTO_TEST_CASE(the_auto_bounds_are_worked_out_from_the_system)
{
    auto const sys = TwoQuadrics();
    bertini::SetGlobalSeed(7);
    auto const worked_out = AdaptiveMultiplePrecisionConfig{}.WithAutoBoundsWorkedOutFrom(sys);

    BOOST_CHECK(worked_out.HasTheBoundsTheCriteriaRead());
    BOOST_CHECK_EQUAL(worked_out.linear_solve_error_bound.StatedValue(), 4.0);   // two variables, squared
    BOOST_CHECK_EQUAL(worked_out.degree_bound.StatedValue(), 2.0);
    auto const B = worked_out.coefficient_bound.StatedValue();
    BOOST_CHECK_GT(B, 0.0);
    BOOST_CHECK_EQUAL(worked_out.jacobian_eval_error_bound.StatedValue(), 2.0*1.0*B);
    BOOST_CHECK_EQUAL(worked_out.function_eval_error_bound.StatedValue(), 2.0*B);
}


BOOST_AUTO_TEST_CASE(a_bound_the_caller_chose_is_kept_and_the_others_follow_from_it)
{
    auto const sys = TwoQuadrics();
    AdaptiveMultiplePrecisionConfig config;
    config.coefficient_bound = 1000;
    auto const worked_out = config.WithAutoBoundsWorkedOutFrom(sys);

    BOOST_CHECK_EQUAL(worked_out.coefficient_bound.StatedValue(), 1000.0);
    BOOST_CHECK_EQUAL(worked_out.jacobian_eval_error_bound.StatedValue(), 2.0*1.0*1000.0);
    BOOST_CHECK_EQUAL(worked_out.function_eval_error_bound.StatedValue(), 2.0*1000.0);
    BOOST_CHECK(config.jacobian_eval_error_bound.IsAuto());   // the config itself is left as it was
}


BOOST_AUTO_TEST_CASE(the_same_seed_works_out_the_same_coefficient_bound)
{
    auto const sys = TwoQuadrics();
    bertini::SetGlobalSeed(11);
    auto const first = AdaptiveMultiplePrecisionConfig{}.WithAutoBoundsWorkedOutFrom(sys).coefficient_bound.StatedValue();
    bertini::SetGlobalSeed(11);
    auto const again = AdaptiveMultiplePrecisionConfig{}.WithAutoBoundsWorkedOutFrom(sys).coefficient_bound.StatedValue();
    BOOST_CHECK_EQUAL(first, again);
}


BOOST_AUTO_TEST_CASE(a_system_with_no_degree_needs_its_two_evaluation_bounds_chosen)
{
    auto x = bertini::node::Variable::Make("x");
    System analytic;
    analytic.AddVariableGroup(bertini::VariableGroup{x});
    analytic.AddFunction(exp(x) - 2);

    BOOST_CHECK_THROW(AdaptiveMultiplePrecisionConfig{}.WithAutoBoundsWorkedOutFrom(analytic), bertini::UnsuitableSystem);

    AdaptiveMultiplePrecisionConfig chosen;
    chosen.jacobian_eval_error_bound = 100;
    chosen.function_eval_error_bound = 10;
    auto const worked_out = chosen.WithAutoBoundsWorkedOutFrom(analytic);
    BOOST_CHECK(worked_out.HasTheBoundsTheCriteriaRead());
    BOOST_CHECK(worked_out.degree_bound.IsAuto());   // nothing reads it, and there is none to give
}


// x + 400 t (1 - t): its coefficient is 0 at both ends and 100 at t = 1/2, so a bound read off
// the two ends alone would miss it.
BOOST_AUTO_TEST_CASE(a_homotopy_s_coefficient_bound_is_taken_along_the_path_and_not_only_at_its_ends)
{
    auto x = bertini::node::Variable::Make("x");
    auto t = bertini::node::Variable::Make("t");
    System homotopy;
    homotopy.AddVariableGroup(bertini::VariableGroup{x});
    homotopy.AddPathVariable(t);
    homotopy.AddFunction(x + 400*t*(1-t));

    bertini::SetGlobalSeed(3);
    auto const B = homotopy.CoefficientBound<bertini::complex_dbl>();
    BOOST_CHECK_GE(B, 99.0);    // |x + 100| at |x| = 1
    BOOST_CHECK_LE(B, 101.0);   // and no time of the five gives more
}


BOOST_AUTO_TEST_CASE(an_auto_bound_is_in_the_identity_as_the_word_and_a_chosen_one_as_its_number)
{
    AdaptiveMultiplePrecisionConfig left_auto, chosen, chosen_alike;
    chosen.coefficient_bound = 1000;
    chosen_alike.coefficient_bound = 1000;

    auto const text = bertini::records::CanonicalEncoding(left_auto);
    BOOST_CHECK(text.find("coefficient_bound=auto") != std::string::npos);
    BOOST_CHECK(bertini::records::CanonicalEncoding(chosen).find("coefficient_bound=d64:") != std::string::npos);
    BOOST_CHECK(bertini::records::CanonicalEncoding(chosen) == bertini::records::CanonicalEncoding(chosen_alike));
    BOOST_CHECK(bertini::records::CanonicalEncoding(chosen) != text);
}


BOOST_AUTO_TEST_CASE(a_tracker_given_a_config_tracks_with_its_auto_bounds_worked_out)
{
    auto const sys = TwoQuadrics();
    auto t = bertini::node::Variable::Make("t");
    System homotopy = sys;
    homotopy.AddPathVariable(t);

    bertini::tracking::AMPTracker tracker(homotopy);
    BOOST_CHECK(tracker.AdaptivePrecisionInForce().HasTheBoundsTheCriteriaRead());

    AdaptiveMultiplePrecisionConfig config;
    config.coefficient_bound = 1000;
    tracker.Set(config);   // as set_config from Python does
    BOOST_CHECK_EQUAL(tracker.AdaptivePrecisionInForce().coefficient_bound.StatedValue(), 1000.0);
    BOOST_CHECK_EQUAL(tracker.AdaptivePrecisionInForce().function_eval_error_bound.StatedValue(), 2.0*1000.0);
    BOOST_CHECK(tracker.Get<AdaptiveMultiplePrecisionConfig>().function_eval_error_bound.IsAuto());   // kept as given
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace adaptive_precision_bounds_test_tests
