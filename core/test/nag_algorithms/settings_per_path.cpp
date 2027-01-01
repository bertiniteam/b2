//This file is part of Bertini 2.
//
//test/nag_algorithms/settings_per_path.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/nag_algorithms/settings_per_path.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/nag_algorithms/settings_per_path.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2015 - 2026 by Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/settings_per_path.cpp  Tests the settings a zero-dimensional solve's
paths run with: what replaces the tracker's settings at the endgame boundary
(SettingsDuringEndgame), and the settings some paths of one solve are given in place of the
solver's (SettingsPerPath).
*/

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/records/config_encoding.hpp"
#include <boost/json.hpp>
#include <boost/test/unit_test.hpp>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include "test/utility/select_endgame.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace settings_per_path_tests {

using namespace bertini;
using TrackerT = tracking::AMPTracker;
using SolverT = algorithm::ZeroDimSolver<TrackerT, System>;
using ResultT = SolverT::ResultT;
using algorithm::Endgame;
using algorithm::SettingsDuringEndgame;
using algorithm::SettingsForSomePaths;

// {x^2 + 3xy - 2y - 7, y^2 + xy - 4x - 11}: four paths, each to a nonsingular finite root.
System TwoConics()
{
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) + 3*x*y - 2*y - 7);
    sys.AddFunction(pow(y, 2) + x*y - 4*x - 11);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}

// A solver of TwoConics with the power-series endgame, built under a fixed seed, for a number of threads.
std::unique_ptr<SolverT> MakeSolver(unsigned num_threads)
{
    SetGlobalSeed(20261231);
    auto solver = std::make_unique<SolverT>(TwoConics());
    solver->DefaultSetup();
    auto zero_dim = solver->Get<algorithm::ZeroDimConfig>();
    zero_dim.endgame = Endgame::PowerSeries;
    zero_dim.num_threads = num_threads;
    solver->Set(zero_dim);
    return solver;
}

// Whether a path of one result is the path of the same index of another, to the last bit: the
// metadata of every stage (which leaves out the wall-clock times) and both endpoints.
bool IsTheSamePath(ResultT const& one, ResultT const& other, std::size_t path_index)
{
    auto const a = one.Paths()[path_index];
    auto const b = other.Paths()[path_index];
    return a.Metadata() == b.Metadata()
        && a.EndpointInternalCoordinates() == b.EndpointInternalCoordinates()
        && a.Tracks().PreEndgame().EndpointInternalCoordinates() == b.Tracks().PreEndgame().EndpointInternalCoordinates();
}

// The largest difference between the endpoints of one path in two results.
double EndpointDistance(ResultT const& one, ResultT const& other, std::size_t path_index)
{
    return static_cast<double>((one.Paths()[path_index].Endpoint()
                                - other.Paths()[path_index].Endpoint()).template lpNorm<Eigen::Infinity>());
}

// The seed the solves of a test that compares solves with other settings run under.  Solves asked
// different things derive seeds of their own, and a ZeroDimSolver builds its homotopy from its
// solve's seed (ADR-0130), so such solves are compared under one stated seed: then they have one
// homotopy, and a path the settings do not reach is the same path.
constexpr unsigned long SeedOfTheComparedSolves = 20261231;

// Stepping settings whose steps are at most one two-hundredth.
tracking::SteppingConfig SmallSteps()
{
    tracking::SteppingConfig stepping;
    stepping.initial_step_size = mpq_rational(1, 200);
    stepping.max_step_size = mpq_rational(1, 200);
    return stepping;
}


BOOST_AUTO_TEST_SUITE(settings_during_endgame)

BOOST_AUTO_TEST_CASE(stepping_given_for_the_endgame_takes_effect_at_the_boundary_and_not_before)
{
    ScopedSolveSeed const under_one_seed(SeedOfTheComparedSolves);
    auto const made = MakeSolver(1);
    auto& solver = *made;
    auto const as_before = solver.Solve();

    SettingsDuringEndgame during_endgame;
    during_endgame.stepping = SmallSteps();
    solver.Set(during_endgame);
    auto const with_small_steps = solver.Solve();

    BOOST_REQUIRE_EQUAL(as_before.Paths().size(), 4u);
    for (std::size_t ii = 0; ii < 4; ++ii)
    {
        auto const& before = as_before.Paths()[ii].Metadata();
        auto const& after = with_small_steps.Paths()[ii].Metadata();
        BOOST_REQUIRE(after.endgame.success_code == SuccessCode::Success);
        // the track to the boundary is the same track, to the last bit
        BOOST_CHECK(after.pre_endgame == before.pre_endgame);
        // the endgame took the smaller steps
        BOOST_CHECK_GT(after.endgame.num_successful_steps, before.endgame.num_successful_steps);
        BOOST_CHECK_SMALL(EndpointDistance(as_before, with_small_steps, ii), 1e-8);
    }
}

BOOST_AUTO_TEST_CASE(a_predictor_given_for_the_endgame_takes_effect_at_the_boundary_and_not_before)
{
    ScopedSolveSeed const under_one_seed(SeedOfTheComparedSolves);
    auto const made = MakeSolver(1);
    auto& solver = *made;
    auto const as_before = solver.Solve();

    SettingsDuringEndgame during_endgame;
    during_endgame.predictor = tracking::Predictor::Euler;
    solver.Set(during_endgame);
    auto const with_euler = solver.Solve();

    for (std::size_t ii = 0; ii < 4; ++ii)
    {
        auto const& before = as_before.Paths()[ii].Metadata();
        auto const& after = with_euler.Paths()[ii].Metadata();
        BOOST_REQUIRE(after.endgame.success_code == SuccessCode::Success);
        BOOST_CHECK(after.pre_endgame == before.pre_endgame);
        // another predictor predicts other points, so the endgame is not the same to the last bit
        BOOST_CHECK(!(after.endgame == before.endgame));
        BOOST_CHECK_SMALL(EndpointDistance(as_before, with_euler, ii), 1e-8);
    }
}

BOOST_AUTO_TEST_CASE(settings_for_the_endgame_are_gone_from_the_tracker_when_they_are_taken_back)
{
    for (unsigned num_threads : {1u, 4u})
    {
        auto const made = MakeSolver(num_threads);
        auto& solver = *made;
        auto const first = solver.Solve();

        SettingsDuringEndgame during_endgame;
        during_endgame.stepping = SmallSteps();
        during_endgame.newton = tracking::NewtonConfig{4, 2};
        during_endgame.predictor = tracking::Predictor::RKDormandPrince56;
        solver.Set(during_endgame);
        solver.Solve();

        solver.Set(SettingsDuringEndgame{});
        auto const again = solver.Solve();
        for (std::size_t ii = 0; ii < 4; ++ii)
            BOOST_CHECK_MESSAGE(IsTheSamePath(first, again, ii),
                                "path " << ii << " differs after settings for the endgame were set and taken back, with "
                                << num_threads << " thread(s)");
    }
}

BOOST_AUTO_TEST_CASE(settings_for_the_endgame_are_part_of_the_solvers_identity)
{
    auto const made = MakeSolver(1);
    auto& solver = *made;
    auto const digest_without = solver.SettingsDigestHex();
    auto const run_without = solver.Solve().RunId();

    SettingsDuringEndgame during_endgame;
    during_endgame.newton = tracking::NewtonConfig{3, 1};
    solver.Set(during_endgame);
    BOOST_CHECK(solver.SettingsDigestHex() != digest_without);
    BOOST_CHECK(solver.Solve().RunId() != run_without);

    solver.Set(SettingsDuringEndgame{});
    BOOST_CHECK_EQUAL(solver.SettingsDigestHex(), digest_without);
}

BOOST_AUTO_TEST_CASE(the_encoding_says_which_members_are_given_and_gives_each_config_a_line)
{
    BOOST_CHECK_EQUAL(records::CanonicalEncoding(SettingsDuringEndgame{}),
                      "(cfg SettingsDuringEndgame stepping=as_before newton=as_before predictor=as_before)");

    SettingsDuringEndgame during_endgame;
    during_endgame.newton = tracking::NewtonConfig{3, 1};
    during_endgame.predictor = tracking::Predictor::Euler;
    BOOST_CHECK_EQUAL(records::CanonicalEncoding(during_endgame),
                      "(cfg SettingsDuringEndgame stepping=as_before newton=given predictor=Euler)\n"
                      "(cfg NewtonDuringEndgame max_num_newton_iterations=3 min_num_newton_iterations=1)");

    during_endgame.stepping = tracking::SteppingConfig{};
    auto const text = records::CanonicalEncoding(during_endgame);
    BOOST_CHECK(text.find("stepping=given") != std::string::npos);
    BOOST_CHECK(text.find("\n(cfg SteppingDuringEndgame initial_step_size=1/10 ") != std::string::npos);
}

BOOST_AUTO_TEST_CASE(with_the_endgame_off_the_step_budget_is_checked_with_the_stepping_for_the_endgame)
{
    auto const made = MakeSolver(1);
    auto& solver = *made;
    auto zero_dim = solver.Get<algorithm::ZeroDimConfig>();
    zero_dim.endgame = Endgame::None;
    solver.Set(zero_dim);

    // three steps of a hundredth cannot cross from the boundary, 1/10, to the target time
    SettingsDuringEndgame during_endgame;
    during_endgame.stepping = tracking::SteppingConfig{};
    during_endgame.stepping->max_step_size = mpq_rational(1, 100);
    during_endgame.stepping->max_num_steps = 3;
    solver.Set(during_endgame);
    BOOST_CHECK_THROW(solver.Solve(), InvalidArgument);

    // and with the power-series endgame, whose own tracking calls are shorter, it is not refused
    zero_dim.endgame = Endgame::PowerSeries;
    solver.Set(zero_dim);
    during_endgame.stepping->max_num_steps = 100000;
    solver.Set(during_endgame);
    BOOST_CHECK_NO_THROW(solver.Solve());
}

BOOST_AUTO_TEST_SUITE_END()


BOOST_AUTO_TEST_SUITE(settings_per_path)

BOOST_AUTO_TEST_CASE(a_path_given_a_wall_clock_budget_is_cut_by_it_and_the_other_paths_are_as_they_were)
{
    ScopedSolveSeed const under_one_seed(SeedOfTheComparedSolves);
    for (unsigned num_threads : {1u, 4u})
    {
        auto const made = MakeSolver(num_threads);
        auto& solver = *made;
        auto const as_before = solver.Solve();

        SettingsForSomePaths for_path_two;
        for_path_two.paths = {2};
        for_path_two.tracker = solver.Get<tracking::TrackerConfig>();
        for_path_two.tracker->max_path_wall_clock_duration = 1e-9;   // a nanosecond: gone before the first step
        auto const result_zd = solver.Solve({for_path_two});

        auto const& cut = result_zd.Paths()[2].Metadata();
        BOOST_CHECK(cut.pre_endgame.success_code == SuccessCode::WallClockLimitReached);
        BOOST_CHECK_EQUAL(cut.pre_endgame.wall_clock_limit_seconds, 1e-9);
        BOOST_CHECK(!result_zd.WasStoppedEarly());
        for (std::size_t ii : {0u, 1u, 3u})
        {
            BOOST_CHECK_MESSAGE(IsTheSamePath(as_before, result_zd, ii),
                                "path " << ii << " differs when path 2 has settings of its own, with "
                                << num_threads << " thread(s)");
            BOOST_CHECK_EQUAL(result_zd.Paths()[ii].Metadata().pre_endgame.wall_clock_limit_seconds, 0);
        }

        // the settings were that solve's only
        auto const afterwards = solver.Solve();
        for (std::size_t ii = 0; ii < 4; ++ii)
            BOOST_CHECK_MESSAGE(IsTheSamePath(as_before, afterwards, ii),
                                "path " << ii << " differs in the solve after one with settings per path, with "
                                << num_threads << " thread(s)");
    }
}

BOOST_AUTO_TEST_CASE(a_path_given_stepping_of_its_own_tracks_with_it)
{
    ScopedSolveSeed const under_one_seed(SeedOfTheComparedSolves);
    for (unsigned num_threads : {1u, 4u})
    {
        auto const made = MakeSolver(num_threads);
        auto& solver = *made;
        auto const as_before = solver.Solve();

        SettingsForSomePaths for_two_paths;
        for_two_paths.paths = {3, 0};
        for_two_paths.stepping = SmallSteps();
        auto const result_zd = solver.Solve({for_two_paths});

        for (std::size_t ii : {0u, 3u})
        {
            BOOST_CHECK(result_zd.Paths()[ii].Metadata().endgame.success_code == SuccessCode::Success);
            // from the start time to the boundary is nine tenths, so at least 180 steps of a two-hundredth
            BOOST_CHECK_GE(result_zd.Paths()[ii].Metadata().pre_endgame.num_successful_steps, 180u);
            BOOST_CHECK_SMALL(EndpointDistance(as_before, result_zd, ii), 1e-8);
        }
        for (std::size_t ii : {1u, 2u})
            BOOST_CHECK_MESSAGE(IsTheSamePath(as_before, result_zd, ii),
                                "path " << ii << " differs when paths 0 and 3 have stepping of their own, with "
                                << num_threads << " thread(s)");
    }
}

BOOST_AUTO_TEST_CASE(a_path_given_an_endgame_is_the_path_of_a_solve_that_runs_that_endgame)
{
    ScopedSolveSeed const under_one_seed(SeedOfTheComparedSolves);
    for (unsigned num_threads : {1u, 4u})
    {
        auto const made = MakeSolver(num_threads);
        auto& solver = *made;
        auto const all_power_series = solver.Solve();

        auto const solve_with = [&solver](Endgame which)
        {
            auto zero_dim = solver.Get<algorithm::ZeroDimConfig>();
            zero_dim.endgame = which;
            solver.Set(zero_dim);
            auto result_zd = solver.Solve();
            zero_dim.endgame = Endgame::PowerSeries;
            solver.Set(zero_dim);
            return result_zd;
        };
        auto const all_cauchy = solve_with(Endgame::Cauchy);
        auto const all_off = solve_with(Endgame::None);

        // path 0 with the solver's endgame, paths 1 and 3 with Cauchy, path 2 with the endgame off
        SettingsForSomePaths with_cauchy, with_none;
        with_cauchy.paths = {1, 3};
        with_cauchy.endgame = Endgame::Cauchy;
        with_none.paths = {2};
        with_none.endgame = Endgame::None;
        auto const mixed = solver.Solve({with_cauchy, with_none});

        BOOST_CHECK_MESSAGE(IsTheSamePath(all_power_series, mixed, 0), "path 0, " << num_threads << " thread(s)");
        BOOST_CHECK_MESSAGE(IsTheSamePath(all_cauchy, mixed, 1), "path 1, " << num_threads << " thread(s)");
        BOOST_CHECK_MESSAGE(IsTheSamePath(all_off, mixed, 2), "path 2, " << num_threads << " thread(s)");
        BOOST_CHECK_MESSAGE(IsTheSamePath(all_cauchy, mixed, 3), "path 3, " << num_threads << " thread(s)");
        // the endgame that is off estimates no cycle number
        BOOST_CHECK(!mixed.Paths()[2].Metadata().endgame.cycle_number.has_value());
        BOOST_CHECK(mixed.Paths()[1].Metadata().endgame.cycle_number.has_value());

        // and the solver's endgame is the solver's again
        auto const afterwards = solver.Solve();
        for (std::size_t ii = 0; ii < 4; ++ii)
            BOOST_CHECK_MESSAGE(IsTheSamePath(all_power_series, afterwards, ii),
                                "path " << ii << " afterwards, " << num_threads << " thread(s)");
    }
}

BOOST_AUTO_TEST_CASE(a_path_given_settings_for_its_endgame_runs_its_endgame_with_them)
{
    ScopedSolveSeed const under_one_seed(SeedOfTheComparedSolves);
    auto const made = MakeSolver(1);
    auto& solver = *made;
    // what each path's endgame passed through is heard by an observer
    using CollectorT = endgame::SampleSequenceCollector<endgame::EndgameSelector<TrackerT>::PSEG>;
    auto const samples = solver.ObservePaths<CollectorT>("samples");
    auto const as_before = solver.Solve();

    // five sample points for path 1 where the solver's endgame takes three, and for path 2
    // smaller steps from the boundary on
    SettingsForSomePaths more_samples, smaller_steps;
    more_samples.paths = {1};
    more_samples.endgame_config = solver.Get<endgame::EndgameConfig>();
    more_samples.endgame_config->num_sample_points = 5;
    smaller_steps.paths = {2};
    smaller_steps.during_endgame = SettingsDuringEndgame{};
    smaller_steps.during_endgame->stepping = SmallSteps();
    auto const result_zd = solver.Solve({more_samples, smaller_steps});

    BOOST_CHECK(IsTheSamePath(as_before, result_zd, 0));
    BOOST_CHECK(IsTheSamePath(as_before, result_zd, 3));

    auto const& sampled_more = result_zd.Paths()[1].Metadata();
    BOOST_CHECK(sampled_more.pre_endgame == as_before.Paths()[1].Metadata().pre_endgame);
    BOOST_CHECK(sampled_more.endgame.success_code == SuccessCode::Success);
    // the endgame approximates from a window of five samples where it took three: it computes two
    // more samples than it makes approximations
    auto const samples_beyond_approximations = [&samples](ResultT const& r)
    {
        auto const& collector = r.Paths()[1].Get(samples);
        return collector.NumSamples() - collector.approximations.size();
    };
    BOOST_CHECK_EQUAL(samples_beyond_approximations(result_zd), samples_beyond_approximations(as_before) + 2);

    auto const& small = result_zd.Paths()[2].Metadata();
    BOOST_CHECK(small.pre_endgame == as_before.Paths()[2].Metadata().pre_endgame);
    BOOST_CHECK_GT(small.endgame.num_successful_steps, as_before.Paths()[2].Metadata().endgame.num_successful_steps);
}

BOOST_AUTO_TEST_CASE(settings_for_a_path_the_solve_does_not_have_are_refused)
{
    auto const made = MakeSolver(1);
    auto& solver = *made;
    SettingsForSomePaths for_a_fifth_path;
    for_a_fifth_path.paths = {1, 4};
    for_a_fifth_path.newton = tracking::NewtonConfig{3, 1};
    BOOST_CHECK_THROW(solver.Solve({for_a_fifth_path}), std::out_of_range);
}

BOOST_AUTO_TEST_CASE(two_entries_that_give_one_path_the_same_setting_are_refused)
{
    auto const made = MakeSolver(1);
    auto& solver = *made;
    SettingsForSomePaths one, another, a_third;
    one.paths = {0, 1};
    one.newton = tracking::NewtonConfig{3, 1};
    another.paths = {1, 2};
    another.newton = tracking::NewtonConfig{4, 1};
    BOOST_CHECK_THROW(solver.Solve({one, another}), InvalidArgument);

    // two entries may give one path different settings
    a_third.paths = {1, 2};
    a_third.stepping = SmallSteps();
    BOOST_CHECK_NO_THROW(solver.Solve({one, a_third}));

    // and a path named twice in one entry is named once
    one.paths = {0, 1, 1};
    BOOST_CHECK_NO_THROW(solver.Solve({one}));
}

BOOST_AUTO_TEST_CASE(the_step_budget_is_checked_for_a_path_with_stepping_of_its_own)
{
    auto const made = MakeSolver(1);
    auto& solver = *made;
    SettingsForSomePaths for_path_one;
    for_path_one.paths = {1};
    for_path_one.stepping = tracking::SteppingConfig{};
    for_path_one.stepping->max_step_size = mpq_rational(1, 100);
    for_path_one.stepping->max_num_steps = 3;
    try
    {
        solver.Solve({for_path_one});
        BOOST_ERROR("a path whose step budget cannot reach the endgame boundary was not refused");
    }
    catch (InvalidArgument const& refusal)
    {
        BOOST_CHECK_MESSAGE(std::string(refusal.what()).rfind("for path 1, the step settings cannot reach", 0) == 0,
                            "the refusal reads: " << refusal.what());
    }
}

BOOST_AUTO_TEST_CASE(settings_per_path_are_part_of_what_a_solve_is_asked_and_a_wall_clock_budget_is_not)
{
    auto const made = MakeSolver(1);
    auto& solver = *made;
    auto const run_id_of = [&solver](algorithm::SettingsPerPath const& settings_per_path)
    {
        return solver.Solve(settings_per_path).RunId();
    };
    auto const run_without = run_id_of({});

    SettingsForSomePaths for_path_one;
    for_path_one.paths = {1};
    for_path_one.tolerances = solver.Get<algorithm::TolerancesConfig>();
    for_path_one.tolerances->newton_before_endgame = 1e-7;
    auto const run_with = run_id_of({for_path_one});
    BOOST_CHECK(run_with != run_without);
    BOOST_CHECK_EQUAL(run_id_of({for_path_one}), run_with);

    // settings that name no path are no settings
    SettingsForSomePaths for_no_path;
    for_no_path.newton = tracking::NewtonConfig{3, 1};
    BOOST_CHECK_EQUAL(run_id_of({for_no_path}), run_without);

    // the same paths in another order are the same ask
    SettingsForSomePaths forwards, backwards;
    forwards.paths = {0, 2};
    backwards.paths = {2, 0};
    forwards.newton = backwards.newton = tracking::NewtonConfig{3, 1};
    BOOST_CHECK_EQUAL(run_id_of({forwards}), run_id_of({backwards}));

    // a budget says how long to wait and not what the answer is
    SettingsForSomePaths an_hour, two_hours;
    an_hour.paths = two_hours.paths = {3};
    an_hour.tracker = two_hours.tracker = solver.Get<tracking::TrackerConfig>();
    an_hour.tracker->max_path_wall_clock_duration = 3600;
    two_hours.tracker->max_path_wall_clock_duration = 7200;
    BOOST_CHECK_EQUAL(run_id_of({an_hour}), run_id_of({two_hours}));
}

BOOST_AUTO_TEST_CASE(the_text_of_settings_per_path_reads_as_json_with_the_paths_and_configs_of_each_entry)
{
    SettingsForSomePaths one, another;
    one.paths = {5, 2};
    one.newton = tracking::NewtonConfig{3, 1};
    one.endgame = Endgame::Cauchy;
    another.paths = {7};
    another.during_endgame = SettingsDuringEndgame{};
    another.during_endgame->predictor = tracking::Predictor::Euler;

    auto const text = records::CanonicalSettingsPerPathText({one, another});
    BOOST_CHECK_EQUAL(text,
        std::string(records::ConfigEncodingVersion) + "\n"
        "(paths 2 5)\n"
        "(cfg Newton max_num_newton_iterations=3 min_num_newton_iterations=1)\n"
        "(cfg EndgameChoice choice=Cauchy)\n"
        "(paths 7)\n"
        "(cfg SettingsDuringEndgame stepping=as_before newton=as_before predictor=Euler)\n");

    auto const json = boost::json::parse(records::SettingsPerPathTextAsJson(text, "abc")).as_object();
    BOOST_CHECK_EQUAL(json.at("schema").as_string(), records::ConfigEncodingVersion);
    BOOST_CHECK_EQUAL(json.at("digest").as_string(), "abc");
    auto const& entries = json.at("settings_per_path").as_array();
    BOOST_REQUIRE_EQUAL(entries.size(), 2u);
    BOOST_CHECK(entries[0].at("paths") == boost::json::value(boost::json::array{2, 5}));
    BOOST_CHECK_EQUAL(entries[0].at("configs").at("Newton").at("max_num_newton_iterations").as_int64(), 3);
    BOOST_CHECK_EQUAL(entries[0].at("configs").at("EndgameChoice").at("choice").as_string(), "Cauchy");
    BOOST_CHECK(entries[1].at("paths") == boost::json::value(boost::json::array{7}));
    BOOST_CHECK_EQUAL(entries[1].at("configs").at("SettingsDuringEndgame").at("predictor").as_string(), "Euler");

    // no settings: the text is the version line, and the JSON has no entries
    auto const none = records::CanonicalSettingsPerPathText({});
    BOOST_CHECK_EQUAL(none, std::string(records::ConfigEncodingVersion) + "\n");
    BOOST_CHECK(boost::json::parse(records::SettingsPerPathTextAsJson(none, "abc")).at("settings_per_path").as_array().empty());
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace settings_per_path_tests
