//This file is part of Bertini 2.
//
//parameter_homotopy_records.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//parameter_homotopy_records.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with parameter_homotopy_records.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/parameter_homotopy_records.cpp  Tests the record of a solve of a family's
parameter homotopy (`b2rec/2`): its ask, the homotopy filed once with no values, the lines of the
run's file that say what each path runs with, the solve with a target for each path recorded and
recalled, and a recorded solve tracked again from its records.  Also the JSON form of parameter
values, which the run's file holds.
*/

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/nag_algorithms/solve_as_recorded.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/records/answers.hpp"
#include "bertini2/records/load_system.hpp"
#include "bertini2/records/parameter_homotopy_definition.hpp"
#include "bertini2/records/what_each_path_runs_with.hpp"
#include "bertini2/system/parameter_homotopy.hpp"
#include <boost/test/unit_test.hpp>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>
#include "test/utility/recalled_equals_computed.hpp"
#include "test/utility/scratch_dir.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace parameter_homotopy_records_tests {

using namespace bertini;
namespace fs = std::filesystem;

using TrackerT = tracking::AMPTracker;
using SolverT = algorithm::HomotopySolver<TrackerT, System>;

// x^2 - s, y - x - b, with parameter symbols s and b: the solutions are (r, r + b) for the two
// square roots r of s.
struct ShiftedSquareRoots
{
    std::shared_ptr<node::Variable> x = node::Variable::Make("x");
    std::shared_ptr<node::Variable> y = node::Variable::Make("y");
    std::shared_ptr<node::Variable> s = node::Variable::Make("s");
    std::shared_ptr<node::Variable> b = node::Variable::Make("b");
    System family;

    ShiftedSquareRoots()
    {
        family.AddVariableGroup(VariableGroup{x, y});
        family.AddParameter(s);
        family.AddParameter(b);
        family.AddFunction(x*x - s);
        family.AddFunction(y - x - b);
    }

    ParameterValues Start() const { return ParameterValues{{s, ExactNumber(4)}, {b, ExactNumber(0)}}; }

    // A target that names s alone, so b is held.
    ParameterValues ToS(mpq_rational const& real, mpq_rational const& imaginary) const
    {
        return ParameterValues{{s, ExactNumber(real, imaginary)}};
    }

    // The two solutions at the start, in the family's coordinates.
    static SampCont<complex_mp> StartPoints()
    {
        SampCont<complex_mp> points;
        for (int root : {2, -2})
        {
            Vec<complex_mp> p(2);
            p << complex_mp(root), complex_mp(root);
            points.push_back(p);
        }
        return points;
    }
};

// The unit circle x^2 + y^2 - 1 with a slice L of one linear form.
struct CircleWithASlice
{
    std::shared_ptr<node::Variable> x = node::Variable::Make("x");
    std::shared_ptr<node::Variable> y = node::Variable::Make("y");
    VariableGroup variables{x, y};
    System family;

    CircleWithASlice()
    {
        family.AddVariableGroup(variables);
        family.AddFunction(x*x + y*y - 1);
        family.AddSlice(Line("0", "1", "0"), "L");
    }

    Slice Line(std::string const& a, std::string const& b, std::string const& c) const
    {
        Mat<complex_mp> coefficients(1, 3);
        coefficients << complex_mp(a), complex_mp(b), complex_mp(c);
        return Slice::FromCoefficients(variables, coefficients);
    }
};

fs::path FreshDir(std::string const& name)
{
    auto path = test::ScratchRoot() / ("b2_parameter_homotopy_records_" + name);
    fs::remove_all(path);
    return path;
}

// A solver of a parameter homotopy, on the given number of threads.
std::unique_ptr<SolverT> MakeSolver(ParameterHomotopy const& homotopy, unsigned num_threads)
{
    auto solver = std::make_unique<SolverT>(homotopy);
    auto zero_dim = solver->Get<algorithm::ZeroDimConfig>();
    zero_dim.num_threads = num_threads;
    solver->Set(zero_dim);
    return solver;
}

// Whether a path of one result is a path of another, to the last bit: the metadata of its two
// tracking stages, which leaves out the wall-clock times, and both endpoints.
template<typename ResultT>
bool IsTheSamePath(ResultT const& one, ResultT const& other, std::size_t path)
{
    auto const a = one.Paths()[path];
    auto const b = other.Paths()[path];
    return a.Metadata().pre_endgame == b.Metadata().pre_endgame
        && a.Metadata().endgame == b.Metadata().endgame
        && a.EndpointInternalCoordinates() == b.EndpointInternalCoordinates()
        && a.Tracks().PreEndgame().EndpointInternalCoordinates() == b.Tracks().PreEndgame().EndpointInternalCoordinates();
}

template<typename ResultT>
void CheckTheSameBits(ResultT const& one, ResultT const& other)
{
    BOOST_REQUIRE_EQUAL(one.Paths().size(), other.Paths().size());
    for (std::size_t path = 0; path < one.Paths().size(); ++path)
        BOOST_CHECK_MESSAGE(IsTheSamePath(one, other, path), "path " << path);
}

// Three targets, each the target of two paths: the start points twice over, with one start.
struct ThreeTargetsTwoPathsEach
{
    ShiftedSquareRoots roots;
    SampCont<complex_mp> points;
    ParameterValuesPerPath starts, targets;

    ThreeTargetsTwoPathsEach()
    {
        std::vector<ParameterValues> const three{roots.ToS(9, 1), roots.ToS(mpq_rational(25, 4), -1), roots.ToS(16, 0)};
        for (auto const& target : three)
            for (auto const& point : ShiftedSquareRoots::StartPoints())
            {
                points.push_back(point);
                starts.push_back(roots.Start());
                targets.push_back(target);
            }
    }
};

// Counts the files under a folder, at any depth.
std::size_t NumFilesUnder(fs::path const& folder)
{
    if (!fs::exists(folder))
        return 0;
    std::size_t count = 0;
    for (auto const& entry : fs::recursive_directory_iterator(folder))
        count += entry.is_regular_file() ? 1 : 0;
    return count;
}

// The lines of a run's file of one kind.
std::vector<boost::json::object> LinesOfKind(std::vector<boost::json::object> const& run_file, std::string const& kind)
{
    std::vector<boost::json::object> lines;
    for (auto const& line : run_file)
        if (line.at("kind").as_string() == kind)
            lines.push_back(line);
    return lines;
}

// Asks the process to stop at the first step of the path it observes, once.
struct RequestsAStopAtItsFirstStep : public Observer<TrackerT>
{
    std::shared_ptr<bool> has_asked;   ///< Shared by every copy, so that only one solve is stopped.
    explicit RequestsAStopAtItsFirstStep(std::shared_ptr<bool> asked) : has_asked(std::move(asked)) {}
    ObserveResult Observe(AnyEvent const& e) override
    {
        using EmitterT = tracking::TrackerTraits<TrackerT>::EventEmitterType;
        if (!*has_asked && dynamic_cast<tracking::SuccessfulStep<EmitterT> const*>(&e))
        {
            *has_asked = true;
            RequestStop();
        }
        return ObserveResult::KeepObserving;
    }
};


BOOST_AUTO_TEST_SUITE(parameter_values_as_json)

BOOST_AUTO_TEST_CASE(values_with_symbols_read_back_with_the_same_digest)
{
    ShiftedSquareRoots roots;
    DefaultPrecision(40);
    ParameterValues values{{roots.s, ExactNumber(mpq_rational(1, 3), mpq_rational(-7, 8))},
                           {roots.b, ExactNumber(complex_mp("0.37", "-1.21"))}};
    DefaultPrecision(30);
    auto const json = values.AsJson();
    auto const read_back = ParameterValues::FromJson(json, roots.family);
    BOOST_CHECK_EQUAL(read_back.ContentDigest().Hex(), values.ContentDigest().Hex());

    // by name, in the order of the canonical text, each part exact: a fraction where there is no
    // exact decimal, and the binary literal as its exact decimal
    auto const& symbols = json.at("symbols").as_object();
    BOOST_CHECK_EQUAL(boost::json::serialize(symbols.at("s")), R"(["1/3","-0.875"])");
    auto const& b = symbols.at("b").as_array();
    BOOST_CHECK(ExactNumber::FromExactParts(std::string(b[0].as_string()), std::string(b[1].as_string()))
                    .CanonicalText().rfind("rat ", 0) == 0);
    BOOST_CHECK_EQUAL(std::string(symbols.begin()->key()), "b");

    // an integer value reads back as an integer
    ParameterValues whole{{roots.s, ExactNumber(mpq_rational(12, 3))}};
    BOOST_CHECK_EQUAL(boost::json::serialize(whole.AsJson().at("symbols")), R"({"s":["4","0"]})");
    BOOST_CHECK_EQUAL(ParameterValues::FromJson(whole.AsJson(), roots.family).Value(roots.s).CanonicalText(), "int 4");
}

BOOST_AUTO_TEST_CASE(values_with_slices_read_back_with_the_same_digest)
{
    CircleWithASlice circle;
    auto const L = circle.family.SliceNamed("L");
    Mat<complex_mp> coefficients(1, 3);
    coefficients << complex_mp("0.37", "0.21"), complex_mp("1.13", "-0.42"), complex_mp("-0.29", "0.66");
    ParameterValues whole{{L, Slice::FromCoefficients(circle.variables, coefficients)}};
    auto const read_back = ParameterValues::FromJson(whole.AsJson(), circle.family);
    BOOST_CHECK_EQUAL(read_back.ContentDigest().Hex(), whole.ContentDigest().Hex());
    auto const json = whole.AsJson();
    auto const& slice = json.at("slices").as_array().at(0).as_object();
    BOOST_CHECK_EQUAL(std::string(slice.at("name").as_string()), "L");
    BOOST_CHECK_EQUAL(boost::json::serialize(slice.at("variables")), R"(["x","y"])");
    BOOST_CHECK_EQUAL(slice.at("coefficients").as_array().at(0).as_array().size(), 3u);

    // one row of a slice of two
    System plane;
    plane.AddVariableGroup(circle.variables);
    plane.AddFunction(circle.x * circle.x + circle.y * circle.y - 1);
    Mat<complex_mp> two_rows(2, 3);
    two_rows << complex_mp(1), complex_mp(0), complex_mp(0), complex_mp(0), complex_mp(1), complex_mp(0);
    plane.AddSlice(Slice::FromCoefficients(circle.variables, two_rows), "M");
    Mat<complex_mp> one_row(1, 3);
    one_row << complex_mp("0.5"), complex_mp("-0.25"), complex_mp("0.125", "3");
    ParameterValues part;
    part.Set(plane.SliceNamed("M").Rows({1}), Slice::FromCoefficients(circle.variables, one_row));
    auto const part_read_back = ParameterValues::FromJson(part.AsJson(), plane);
    BOOST_CHECK_EQUAL(part_read_back.ContentDigest().Hex(), part.ContentDigest().Hex());
    BOOST_CHECK_EQUAL(boost::json::serialize(part.AsJson().at("slices").as_array().at(0).as_object().at("rows")), "[1]");
}

BOOST_AUTO_TEST_CASE(exact_text_reads_back_exactly)
{
    for (auto const& q : {mpq_rational(0), mpq_rational(-3, 8), mpq_rational(1, 3), mpq_rational(12345, 1),
                          mpq_rational(-1, 1024), mpq_rational(7, 50)})
        BOOST_CHECK_EQUAL(RationalFromExactText(ExactDecimalOrFractionText(q)), q);
    BOOST_CHECK_EQUAL(ExactDecimalOrFractionText(mpq_rational(-3, 8)), "-0.375");
    BOOST_CHECK_EQUAL(ExactDecimalOrFractionText(mpq_rational(7, 50)), "0.14");
    BOOST_CHECK_EQUAL(ExactDecimalOrFractionText(mpq_rational(2, 3)), "2/3");
    BOOST_CHECK_THROW(RationalFromExactText("1e-3"), ParseError);
    BOOST_CHECK_THROW(RationalFromExactText("1/0"), ParseError);
    BOOST_CHECK_EQUAL(ExactNumber::FromCanonicalText(ExactNumber(complex_mp("0.37", "-1.21")).CanonicalText())
                          .IsIdenticalTo(ExactNumber(complex_mp("0.37", "-1.21"))), true);
}

BOOST_AUTO_TEST_SUITE_END()


BOOST_AUTO_TEST_SUITE(parameter_homotopy_records)

BOOST_AUTO_TEST_CASE(the_ask_says_what_was_asked_and_the_gamma_the_solve_used)
{
    auto const dir = FreshDir("ask");
    SetGlobalSeed(11);
    ShiftedSquareRoots roots;
    auto solver = MakeSolver(MakeParameterHomotopyAsGiven(roots.family, Gamma::Random()), 1);
    solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const result_zd = solver->Solve(SampCont<complex_mp>(ShiftedSquareRoots::StartPoints()), roots.Start(), roots.ToS(9, 1));
    auto const run_file = records::RecordsDirectory(dir).RunFile(result_zd.RunId());
    auto const& ask = run_file.front().at("ask").as_object();
    for (auto const* slot : {"op", "tracker", "endgame", "parameter_homotopy", "gamma", "start_values", "target_values",
                             "config", "computed_by", "gamma_value", "start", "seed"})
        BOOST_CHECK_MESSAGE(ask.contains(slot), slot);
    for (auto const* slot : {"target", "homotopy", "homotopy_of_each_path", "values_of_each_path"})
        BOOST_CHECK_MESSAGE(!ask.contains(slot), slot);
    BOOST_CHECK_EQUAL(std::string(ask.at("gamma").as_string()), "random");
    BOOST_CHECK_EQUAL(std::string(ask.at("gamma_value").as_string()), result_zd.GammaUsed().StatedValue().CanonicalText());
    BOOST_CHECK_EQUAL(std::string(ask.at("start_values").as_string()), roots.Start().ContentDigest().Hex());
    // the slots of what is asked come first, in the order WhatIsAsked gives them
    std::vector<std::string> keys;
    for (auto const& slot : ask)
        keys.emplace_back(slot.key());
    BOOST_CHECK_EQUAL(keys.front(), "op");
    BOOST_CHECK_EQUAL(keys.back(), "seed");

    // the history's run line names the family's digest with no values
    bool found_the_run = false;
    for (auto const& entry : fs::directory_iterator(dir / "history"))
    {
        std::ifstream in(entry.path());
        for (std::string line; std::getline(in, line);)
        {
            auto const record = boost::json::parse(line).as_object();
            if (record.at("kind").as_string() != "run")
                continue;
            found_the_run = true;
            BOOST_CHECK_EQUAL(std::string(record.at("family_digest").as_string()), roots.family.ParameterizedSystemDigest().Hex());
            BOOST_CHECK(!record.contains("target_digest"));
            BOOST_CHECK(!record.contains("tracked_target"));
        }
    }
    BOOST_CHECK(found_the_run);
}

BOOST_AUTO_TEST_CASE(runs_that_differ_in_a_stated_gamma_or_a_target_value_have_different_ids)
{
    ShiftedSquareRoots roots;
    auto run_id = [&](ExactNumber const& gamma, ParameterValues const& target)
    {
        SetGlobalSeed(12);
        auto solver = MakeSolver(MakeParameterHomotopyAsGiven(roots.family, Gamma::Value(gamma)), 1);
        return solver->Solve(SampCont<complex_mp>(ShiftedSquareRoots::StartPoints()), roots.Start(), target).RunId();
    };
    auto const gamma = ExactNumber(mpq_rational(3, 5), mpq_rational(4, 5));
    auto const another_gamma = ExactNumber(mpq_rational(4, 5), mpq_rational(3, 5));
    auto const asked = run_id(gamma, roots.ToS(9, 1));
    BOOST_CHECK_EQUAL(run_id(gamma, roots.ToS(9, 1)), asked);
    BOOST_CHECK_NE(run_id(another_gamma, roots.ToS(9, 1)), asked);
    BOOST_CHECK_NE(run_id(gamma, roots.ToS(9, 2)), asked);
}

BOOST_AUTO_TEST_CASE(a_sweep_files_one_parameter_homotopy_and_no_system)
{
    auto const dir = FreshDir("sweep");
    SetGlobalSeed(13);
    ShiftedSquareRoots roots;
    auto solver = MakeSolver(MakeParameterHomotopyAsGiven(roots.family, Gamma::Random()), 1);
    solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    unsigned const num_members = 4;
    for (unsigned member = 0; member < num_members; ++member)
        solver->Solve(SampCont<complex_mp>(ShiftedSquareRoots::StartPoints()), roots.Start(), roots.ToS(9 + member, 1));
    BOOST_CHECK_EQUAL(NumFilesUnder(dir / "definitions" / "parameter_homotopies"), 1u);
    BOOST_CHECK_EQUAL(NumFilesUnder(dir / "definitions" / "systems"), 0u);
    BOOST_CHECK_EQUAL(NumFilesUnder(dir / "runs"), 2 * num_members);
}

BOOST_AUTO_TEST_CASE(the_runs_file_says_gamma_the_values_the_homotopy_and_the_path_table)
{
    auto const dir = FreshDir("run_file_one_target");
    SetGlobalSeed(14);
    ShiftedSquareRoots roots;
    auto solver = MakeSolver(MakeParameterHomotopyAsGiven(roots.family, Gamma::Random()), 1);
    solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const result_zd = solver->Solve(SampCont<complex_mp>(ShiftedSquareRoots::StartPoints()), roots.Start(), roots.ToS(9, 1));
    auto const run_file = records::RecordsDirectory(dir).RunFile(result_zd.RunId());

    BOOST_CHECK(!run_file.front().contains("tracked_target"));
    auto const gamma = LinesOfKind(run_file, "gamma");
    BOOST_REQUIRE_EQUAL(gamma.size(), 1u);
    BOOST_CHECK_EQUAL(std::string(gamma[0].at("as_stated").as_string()), "random");
    BOOST_CHECK(ExactNumber::FromCanonicalText(std::string(gamma[0].at("value").as_string()))
                    .IsIdenticalTo(result_zd.GammaUsed().StatedValue()));

    auto const values = LinesOfKind(run_file, "parameter_values");
    BOOST_REQUIRE_EQUAL(values.size(), 2u);
    BOOST_CHECK_EQUAL(std::string(values[0].at("digest").as_string()), result_zd.StartParameters().ContentDigest().Hex());
    BOOST_CHECK_EQUAL(ParameterValues::FromJson(values[1].at("values").as_object(), roots.family).ContentDigest().Hex(),
                      result_zd.Parameters().ContentDigest().Hex());

    auto const homotopies = LinesOfKind(run_file, "homotopy");
    BOOST_REQUIRE_EQUAL(homotopies.size(), 1u);
    BOOST_CHECK_EQUAL(homotopies[0].at("start_values").to_number<std::uint64_t>(), 0u);
    BOOST_CHECK_EQUAL(homotopies[0].at("target_values").to_number<std::uint64_t>(), 1u);
    BOOST_CHECK(homotopies[0].contains("adaptive_precision_bounds"));

    auto const table = LinesOfKind(run_file, "path_table");
    BOOST_REQUIRE_EQUAL(table.size(), 1u);
    BOOST_CHECK_EQUAL(boost::json::serialize(table[0].at("every_path")), R"({"start_point":"index","homotopy":0})");
    BOOST_CHECK(LinesOfKind(run_file, "path_table_piece").empty());
}

BOOST_AUTO_TEST_CASE(a_solve_with_a_target_for_each_path_is_recorded_and_asked_again_recalls_every_path)
{
    auto const dir = FreshDir("values_per_path_recalled");
    ThreeTargetsTwoPathsEach sweep;
    auto solve = [&]
    {
        SetGlobalSeed(15);
        auto solver = MakeSolver(MakeParameterHomotopyAsGiven(sweep.roots.family, Gamma::Random()), 2);
        solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
        return solver->Solve(sweep.points, sweep.starts, sweep.targets);
    };
    auto const computed = solve();
    auto const recalled = solve();
    BOOST_CHECK(computed.WasRecorded());
    BOOST_CHECK_EQUAL(computed.NumPathsRecalled(), 0u);
    BOOST_CHECK_EQUAL(recalled.NumPathsRecalled(), sweep.points.size());
    BOOST_CHECK_EQUAL(recalled.RunId(), computed.RunId());
    test::CheckRecalledEqualsComputed(computed, recalled);

    // one start and three targets; three homotopies; each path's homotopy in the table
    auto const run_file = records::RecordsDirectory(dir).RunFile(computed.RunId());
    BOOST_CHECK_EQUAL(LinesOfKind(run_file, "parameter_values").size(), 4u);
    BOOST_CHECK_EQUAL(LinesOfKind(run_file, "homotopy").size(), 3u);
    BOOST_CHECK(run_file.front().at("ask").as_object().contains("values_of_each_path"));
    auto const table = records::ReadPathTable(run_file);
    BOOST_CHECK_EQUAL(table.num_paths, 6u);
    BOOST_CHECK(table.is_of_a_parameter_homotopy);
    BOOST_CHECK((table.homotopy_of_path == std::vector<std::size_t>{0, 0, 1, 1, 2, 2}));
    BOOST_CHECK(table.random_stream_keys.empty());
    BOOST_CHECK_EQUAL(LinesOfKind(run_file, "path_table_piece").size(), 1u);
}

BOOST_AUTO_TEST_CASE(a_solve_with_a_target_for_each_path_stopped_partway_resumes)
{
    auto const dir = FreshDir("values_per_path_resumed");
    ThreeTargetsTwoPathsEach sweep;
    SetGlobalSeed(16);
    auto solver = MakeSolver(MakeParameterHomotopyAsGiven(sweep.roots.family, Gamma::Random()), 1);
    auto const uninterrupted = solver->Solve(sweep.points, sweep.starts, sweep.targets);   // not recorded

    SolverT::PathObserverOptions path_three_only;
    path_three_only.paths = [](std::size_t index){ return index == 3; };
    path_three_only.store = false;
    auto const has_asked = std::make_shared<bool>(false);
    solver->ObservePaths<RequestsAStopAtItsFirstStep>("stops",
        [has_asked](){ return std::make_shared<RequestsAStopAtItsFirstStep>(has_asked); }, path_three_only);
    solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));

    ScopedStopRequest const clears_the_request;
    auto const stopped = solver->Solve(sweep.points, sweep.starts, sweep.targets);
    BOOST_REQUIRE(stopped.WasStoppedEarly());
    BOOST_CHECK_EQUAL(stopped.RunId(), uninterrupted.RunId());
    ClearStopRequest();

    auto const asked_again = solver->Solve(sweep.points, sweep.starts, sweep.targets);
    BOOST_CHECK(!asked_again.WasStoppedEarly());
    BOOST_CHECK_EQUAL(asked_again.RunId(), stopped.RunId());
    BOOST_CHECK_EQUAL(asked_again.NumPathsRecalled(), 3u);   // paths 0 to 2 finished before the stop
    CheckTheSameBits(uninterrupted, asked_again);
}

BOOST_AUTO_TEST_CASE(recording_changes_nothing_a_parameter_homotopy_solve_computes)
{
    auto const dir = FreshDir("on_and_off");
    ThreeTargetsTwoPathsEach sweep;
    auto solve = [&](bool is_recorded, bool is_a_target_for_each_path)
    {
        SetGlobalSeed(17);
        auto solver = MakeSolver(MakeParameterHomotopyAsGiven(sweep.roots.family, Gamma::Random()), 2);
        if (is_recorded)
            solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
        return is_a_target_for_each_path
            ? solver->Solve(sweep.points, sweep.starts, sweep.targets)
            : solver->Solve(SampCont<complex_mp>(ShiftedSquareRoots::StartPoints()), sweep.roots.Start(), sweep.targets[0]);
    };
    for (bool const is_a_target_for_each_path : {false, true})
    {
        auto const off = solve(false, is_a_target_for_each_path);
        auto const on = solve(true, is_a_target_for_each_path);
        BOOST_CHECK(!off.WasRecorded());
        BOOST_CHECK(on.WasRecorded());
        BOOST_CHECK_EQUAL(on.RunId(), off.RunId());
        CheckTheSameBits(off, on);
    }
}

// Track a recorded run again from its records alone, as bertini.records.retrack does.
template<typename ResultT>
ResultT TrackedAgainFromTheRecords(fs::path const& dir, std::string const& run_id, unsigned num_threads)
{
    records::RecordsDirectory const records(dir);
    auto const run_file = records.RunFile(run_id);
    auto const recorded = records::ReadRecordedParameterHomotopy(records, run_file);
    auto const table = records::ReadPathTable(run_file);
    auto const start_points = records::LoadStartPointsOfARun(records, table, recorded.homotopy.PreparedFamily());
    auto solver = MakeSolver(recorded.homotopy, num_threads);
    ScopedSolveSeed const under_the_recorded_seed(
        static_cast<unsigned long>(boost::json::value_to<std::int64_t>(run_file.front().at("ask").as_object().at("seed"))));
    return algorithm::SolveAsRecorded(*solver, &recorded, table, *start_points);
}

BOOST_AUTO_TEST_CASE(a_recorded_run_is_tracked_again_from_its_records_to_the_same_bits)
{
    ThreeTargetsTwoPathsEach sweep;
    auto const gamma = ExactNumber(mpq_rational(3, 5), mpq_rational(4, 5));
    for (bool const is_a_target_for_each_path : {false, true})
        for (bool const is_gamma_random : {true, false})
        {
            BOOST_TEST_CONTEXT("a target for each path " << is_a_target_for_each_path << ", random gamma " << is_gamma_random)
            {
                auto const dir = FreshDir("tracked_again");
                SetGlobalSeed(18);
                auto solver = MakeSolver(MakeParameterHomotopyAsGiven(sweep.roots.family,
                                                                      is_gamma_random ? Gamma::Random() : Gamma::Value(gamma)), 2);
                solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
                auto const recorded = is_a_target_for_each_path
                    ? solver->Solve(sweep.points, sweep.starts, sweep.targets)
                    : solver->Solve(SampCont<complex_mp>(ShiftedSquareRoots::StartPoints()), sweep.roots.Start(), sweep.targets[2]);
                auto const again = TrackedAgainFromTheRecords<SolverT::ResultT>(dir, recorded.RunId(), 1);
                BOOST_CHECK(!again.WasRecorded());
                BOOST_CHECK(again.KnowsItsStart());
                BOOST_CHECK(again.KnowsItsGamma());
                BOOST_CHECK(again.GammaUsed().StatedValue().IsIdenticalTo(recorded.GammaUsed().StatedValue()));
                CheckTheSameBits(recorded, again);
            }
        }
}

BOOST_AUTO_TEST_CASE(the_path_table_holds_the_keys_a_solve_was_given)
{
    auto const dir = FreshDir("keys");
    SetGlobalSeed(19);
    ShiftedSquareRoots roots;
    auto solver = MakeSolver(MakeParameterHomotopyAsGiven(roots.family, Gamma::Random()), 1);
    solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    algorithm::StartSet<complex_mp> start{ShiftedSquareRoots::StartPoints(), {}, {}, roots.Start(), {5, 3}};
    auto const recorded = solver->Solve(start, roots.ToS(9, 1));
    auto const run_file = records::RecordsDirectory(dir).RunFile(recorded.RunId());
    auto const table = records::ReadPathTable(run_file);
    BOOST_CHECK((table.random_stream_keys == std::vector<std::uint64_t>{5, 3}));
    BOOST_CHECK_EQUAL(LinesOfKind(run_file, "path_table_piece").size(), 1u);
    CheckTheSameBits(recorded, TrackedAgainFromTheRecords<SolverT::ResultT>(dir, recorded.RunId(), 1));
}

BOOST_AUTO_TEST_CASE(a_solve_of_one_target_asked_again_takes_its_solutions_from_the_answers)
{
    auto const dir = FreshDir("answers_one_target");
    ShiftedSquareRoots roots;
    auto solve = [&]
    {
        SetGlobalSeed(20);
        auto solver = MakeSolver(MakeParameterHomotopyAsGiven(roots.family, Gamma::Random()), 1);
        solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
        return solver->Solve(SampCont<complex_mp>(ShiftedSquareRoots::StartPoints()), roots.Start(), roots.ToS(9, 1));
    };
    auto const computed = solve();
    auto const recalled = solve();
    BOOST_CHECK_EQUAL(recalled.NumPathsRecalled(), 2u);
    test::CheckRecalledEqualsComputed(computed, recalled);

    // one answers line and one target line, which names the target's values by their place
    auto const run_file = records::RecordsDirectory(dir).RunFile(computed.RunId());
    BOOST_CHECK_EQUAL(LinesOfKind(run_file, "answers").size(), 1u);
    auto const targets = LinesOfKind(run_file, "target");
    BOOST_REQUIRE_EQUAL(targets.size(), 1u);
    BOOST_CHECK_EQUAL(boost::json::value_to<std::uint64_t>(targets[0].at("parameter_values")), 1u);
    BOOST_CHECK_EQUAL(targets[0].at("solutions").as_array().size(), 2u);
    auto const answers = records::LastAnswers(run_file);
    BOOST_REQUIRE(answers);
    BOOST_CHECK(answers->header.at("is_complete").as_bool());
    BOOST_CHECK_EQUAL(boost::json::value_to<std::uint64_t>(answers->header.at("paths_by_ending").as_object().at("solution")), 2u);
}

BOOST_AUTO_TEST_CASE(a_solve_with_a_target_for_each_path_writes_a_line_for_each_target)
{
    auto const dir = FreshDir("answers_each_target");
    ThreeTargetsTwoPathsEach sweep;
    SetGlobalSeed(21);
    auto solver = MakeSolver(MakeParameterHomotopyAsGiven(sweep.roots.family, Gamma::Random()), 2);
    solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const result_zd = solver->Solve(sweep.points, sweep.starts, sweep.targets);
    auto const run_file = records::RecordsDirectory(dir).RunFile(result_zd.RunId());
    auto const targets = LinesOfKind(run_file, "target");
    BOOST_REQUIRE_EQUAL(targets.size(), 3u);
    auto const values = LinesOfKind(run_file, "parameter_values");
    for (std::size_t target = 0; target < 3; ++target)
    {
        // the values its line names are the values of the paths that ended there
        auto const place = boost::json::value_to<std::size_t>(targets[target].at("parameter_values"));
        BOOST_CHECK_EQUAL(std::string(values.at(place).at("digest").as_string()),
                          result_zd.Paths()[2 * target].Parameters().ContentDigest().Hex());
        std::vector<std::uint64_t> paths;
        for (auto const& solution : targets[target].at("solutions").as_array())
            for (auto const& path : solution.at("paths").as_array())
                paths.push_back(boost::json::value_to<std::uint64_t>(path));
        BOOST_CHECK((paths == std::vector<std::uint64_t>{2 * target, 2 * target + 1}));
    }
}

// Rewrite a run's file with one line replaced.
void ReplaceLineOfTheRunsFile(fs::path const& dir, std::string const& run_id, std::size_t line_number, boost::json::object const& line)
{
    auto lines = records::RecordsDirectory(dir).RunFile(run_id);
    lines.at(line_number) = line;
    std::ofstream out(dir / records::RecordsDirectory::RunFileName(run_id), std::ios::trunc);
    for (auto const& l : lines)
        out << boost::json::serialize(l) << '\n';
}

BOOST_AUTO_TEST_CASE(the_answers_are_what_a_recall_reads)
{
    auto const dir = FreshDir("answers_edited");
    ShiftedSquareRoots roots;
    auto solve = [&](double same_point_tolerance_multiplier, algorithm::RecallPolicy recall)
    {
        SetGlobalSeed(22);
        auto solver = MakeSolver(MakeParameterHomotopyAsGiven(roots.family, Gamma::Random()), 1);
        auto thresholds = solver->Get<algorithm::PostProcessingConfig>();
        thresholds.same_point_tolerance_multiplier = same_point_tolerance_multiplier;
        solver->Set(thresholds);
        solver->Set(algorithm::RecordsConfig{recall});
        solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
        return solver->Solve(SampCont<complex_mp>(ShiftedSquareRoots::StartPoints()), roots.Start(), roots.ToS(9, 1));
    };
    auto const computed = solve(10, algorithm::RecallPolicy::Completed);
    BOOST_REQUIRE_EQUAL(computed.Solutions().size(), 2u);

    // the answers now say what a fresh grouping would not: the two solutions are one, of multiplicity two
    auto const run_file = records::RecordsDirectory(dir).RunFile(computed.RunId());
    std::size_t target_line = 0;
    for (std::size_t ii = 0; ii < run_file.size(); ++ii)
        if (run_file[ii].at("kind").as_string() == "target")
            target_line = ii;
    auto edited = run_file[target_line];
    auto merged = edited.at("solutions").as_array().at(0).as_object();
    merged["multiplicity"] = 2;
    merged["is_singular"] = true;
    merged["paths"] = boost::json::array{0, 1};
    edited["solutions"] = boost::json::array{merged};
    ReplaceLineOfTheRunsFile(dir, computed.RunId(), target_line, edited);

    auto const recalled = solve(10, algorithm::RecallPolicy::Completed);
    BOOST_CHECK_EQUAL(recalled.RunId(), computed.RunId());
    BOOST_CHECK_EQUAL(recalled.NumPathsRecalled(), 2u);
    BOOST_REQUIRE_EQUAL(recalled.Solutions().size(), 1u);
    BOOST_CHECK_EQUAL(recalled.Solutions()[0].Multiplicity(), 2);
    BOOST_CHECK(recalled.Solutions()[0].IsSingular());
    BOOST_CHECK_EQUAL(recalled.Solutions()[0].Paths().size(), 2u);
    BOOST_CHECK_EQUAL(recalled.Paths()[1].Metadata().solution.is_solution_representative, false);

    // another threshold is another ask: its solutions are grouped afresh, and written in its own answers
    auto const other_threshold = solve(20, algorithm::RecallPolicy::Completed);
    BOOST_CHECK_NE(other_threshold.RunId(), computed.RunId());
    BOOST_CHECK_EQUAL(other_threshold.Solutions().size(), 2u);
    BOOST_CHECK_EQUAL(LinesOfKind(records::RecordsDirectory(dir).RunFile(other_threshold.RunId()), "answers").size(), 1u);

    // tracking every path of the run again groups afresh, and appends answers, which count
    auto const tracked_again = solve(10, algorithm::RecallPolicy::Nothing);
    BOOST_CHECK_EQUAL(tracked_again.RunId(), computed.RunId());
    BOOST_CHECK_EQUAL(tracked_again.NumPathsRecalled(), 0u);
    BOOST_CHECK_EQUAL(tracked_again.Solutions().size(), 2u);
    auto const after = records::RecordsDirectory(dir).RunFile(computed.RunId());
    BOOST_CHECK_EQUAL(LinesOfKind(after, "answers").size(), 2u);
    auto const last = records::LastAnswers(after);
    BOOST_REQUIRE(last);
    BOOST_CHECK_EQUAL(last->targets.at(0).at("solutions").as_array().size(), 2u);
    auto const recalled_again = solve(10, algorithm::RecallPolicy::Completed);
    BOOST_CHECK_EQUAL(recalled_again.Solutions().size(), 2u);
    test::CheckRecalledEqualsComputed(tracked_again, recalled_again);
}

BOOST_AUTO_TEST_CASE(a_solve_of_many_targets_from_one_start_point_files_one_point)
{
    auto const dir = FreshDir("one_start_point");
    ShiftedSquareRoots roots;
    SampCont<complex_mp> points;
    ParameterValuesPerPath starts, targets;
    for (int target = 0; target < 5; ++target)
    {
        points.push_back(ShiftedSquareRoots::StartPoints().front());
        starts.push_back(roots.Start());
        targets.push_back(roots.ToS(9 + target, 1));
    }
    SetGlobalSeed(23);
    auto solver = MakeSolver(MakeParameterHomotopyAsGiven(roots.family, Gamma::Random()), 1);
    solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const result_zd = solver->Solve(points, starts, targets);
    BOOST_CHECK_EQUAL(NumFilesUnder(dir / "definitions" / "start_points"), 1u);
    auto const run_file = records::RecordsDirectory(dir).RunFile(result_zd.RunId());
    auto const table = records::ReadPathTable(run_file);
    BOOST_CHECK((table.start_point_of_path == std::vector<std::size_t>(5, 0)));
    auto const start_points = records::LoadStartPointsOfARun(records::RecordsDirectory(dir), table, roots.family);
    BOOST_CHECK_EQUAL(start_points->NumStartPoints(), 1u);
    CheckTheSameBits(result_zd, TrackedAgainFromTheRecords<SolverT::ResultT>(dir, result_zd.RunId(), 1));
}

BOOST_AUTO_TEST_CASE(a_solve_from_a_recorded_runs_solutions_names_them_in_its_answers_and_files_no_points)
{
    auto const dir = FreshDir("start_points_in_answers");
    ShiftedSquareRoots roots;
    SetGlobalSeed(24);
    auto solver = MakeSolver(MakeParameterHomotopyAsGiven(roots.family, Gamma::Random()), 1);
    solver->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const first = solver->Solve(SampCont<complex_mp>(ShiftedSquareRoots::StartPoints()), roots.Start(), roots.ToS(9, 1));
    BOOST_CHECK_EQUAL(NumFilesUnder(dir / "definitions" / "start_points"), 1u);

    auto const second = solver->Solve(algorithm::MakeStartSet(first), roots.ToS(16, 2));
    BOOST_CHECK_EQUAL(NumFilesUnder(dir / "definitions" / "start_points"), 1u);   // the first run's alone
    auto const run_file = records::RecordsDirectory(dir).RunFile(second.RunId());
    auto const table_line = LinesOfKind(run_file, "path_table").at(0);
    BOOST_CHECK(!table_line.contains("start_points"));
    BOOST_CHECK_EQUAL(std::string(table_line.at("start_points_came_from").as_object().at("kind").as_string()), "solutions_of_a_run");
    BOOST_CHECK_EQUAL(std::string(table_line.at("start_points_came_from").as_object().at("run").as_string()), first.RunId());

    // tracked again from the records, the points read from the first run's answers
    auto const again = TrackedAgainFromTheRecords<SolverT::ResultT>(dir, second.RunId(), 1);
    CheckTheSameBits(second, again);
    BOOST_CHECK_EQUAL(again.RunId(), second.RunId());

    // without the first run's file, it cannot be, and says which run is missing.  The recording
    // solver holds the directory, which keeps the run files it wrote open while it is attached, and
    // Windows removes no open file: the solver ends first.
    solver.reset();
    fs::remove(dir / records::RecordsDirectory::RunFileName(first.RunId()));
    try
    {
        TrackedAgainFromTheRecords<SolverT::ResultT>(dir, second.RunId(), 1);
        BOOST_ERROR("a run whose start points are in a missing run's answers was tracked again");
    }
    catch (InvalidArgument const& e)
    {
        BOOST_CHECK(std::string(e.what()).find(first.RunId()) != std::string::npos);
    }
}

BOOST_AUTO_TEST_CASE(a_path_table_longer_than_a_piece_is_written_in_pieces)
{
    records::PathTable table;
    table.num_paths = records::PathTableRowsInAPiece + 5;
    table.start_points = "a definition";
    table.start_points_came_from = {{"kind", "start_label"}};
    table.is_of_a_parameter_homotopy = true;
    for (std::size_t path = 0; path < table.num_paths; ++path)
        table.homotopy_of_path.push_back(path % 3);
    auto const lines = records::PathTableLines(table);
    BOOST_REQUIRE_EQUAL(lines.size(), 3u);
    BOOST_CHECK_EQUAL(lines[0].at("num_pieces").as_uint64(), 2u);
    auto const read_back = records::ReadPathTable(lines);
    BOOST_CHECK(read_back.homotopy_of_path == table.homotopy_of_path);
    BOOST_CHECK(read_back.start_point_of_path.empty());
    BOOST_CHECK_THROW(records::ReadPathTable({lines[0], lines[1]}), ParseError);   // a piece is missing
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace parameter_homotopy_records_tests
