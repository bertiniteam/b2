//This file is part of Bertini 2.
//
//zero_dim_records.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//zero_dim_records.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with zero_dim_records.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file The records seam (ADR-0046): solve() is ensure-answered.  A recording solve emits
a run header into history/ and one path record per completed path into the run's
results/ file (data + metadata together; history holds only what was asked, when); an
identical ask against the same directory recalls instead of computing; a PARTIAL
directory (the kill-and-rerun case) recalls what exists and computes only the rest;
BERTINI_RECORDS_DIR attaches ambient records with zero API calls.  Seed-rooted randomness (ADR-0044) is what makes the rebuilt
homotopy identical, so recalled and computed results are directly comparable.
*/

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <mutex>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include <boost/test/unit_test.hpp>
#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/system/start_systems.hpp"
#include "bertini2/records/records_directory.hpp"
#include "bertini2/records/load_system.hpp"
#include "bertini2/records/producer.hpp"
#include "bertini2/records/solver_recording.hpp"
#include "bertini2/records/config_encoding.hpp"
#include "bertini2/records/path_metadata_json.hpp"
#include <cmath>

#include <boost/mpl/vector.hpp>

#include "test/utility/encoding_registry.hpp"
#include "test/utility/recalled_equals_computed.hpp"
#include "test/utility/scratch_dir.hpp"
#include "test/utility/select_endgame.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace zero_dim_records_tests {

using namespace bertini;
using Variable = node::Variable;
using TrackerT = tracking::DoublePrecisionTracker;

using ZD = algorithm::ZeroDimSolver<TrackerT, System>;
namespace fs = std::filesystem;


fs::path FreshDir(std::string const& name)
{
    auto path = bertini::test::ScratchRoot() / ("b2_records_seam_" + name);
    fs::remove_all(path);
    return path;
}

// {x^2 - 1, y^2 - 1}: four well-separated roots; 4 total-degree paths
System TwoQuadrics()
{
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) - 1);
    sys.AddFunction(pow(y, 2) - 1);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}


BOOST_AUTO_TEST_SUITE(zero_dim_records, * boost::unit_test::label("ambient_threads"))

BOOST_AUTO_TEST_CASE(recording_solve_then_full_recall)
{
    auto const dir = FreshDir("recall");

    // first solve: records everything
    SetGlobalSeed(42);
    auto sys_a = TwoQuadrics();
    ZD a(sys_a);
    testing::SelectTheEndgame(a, algorithm::Endgame::Cauchy);
    a.DefaultSetup();
    a.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const fresh_result = a.Solve();
    BOOST_CHECK_EQUAL(fresh_result.NumPathsRecalled(), 0u);

    unsigned runs = 0;
    for (auto const& rec : a.Records()->Scan())
    {
        auto const kind = std::string(rec.at("kind").as_string());
        BOOST_CHECK(kind != "track");   // history holds NO per-path lines: what was asked, when
        BOOST_CHECK(kind != "path");
        if (kind == "run")
        {
            ++runs;
            // the archive says which software wrote it (descriptive, not identity)
            auto const& producer = rec.at("producer").as_object();
            BOOST_CHECK_EQUAL(std::string(producer.at("name").as_string()), "bertini2");
            BOOST_CHECK(!producer.at("version").as_string().empty());
            BOOST_CHECK(!producer.at("commit").as_string().empty());
            // the archived system is a JSON document embedding the canonical encoding
            // (the digest PREIMAGE): the definition id EQUALS the identity digest,
            // the embedded digest matches, and hashing the encoding reproduces both
            // (a copied-out file verifies itself)
            // one field: the digest; dereferencing to definitions/ is the reader's job
            BOOST_CHECK(!rec.contains("target_object"));
            auto const target_id = std::string(rec.at("target_digest").as_string());
            auto const stored = boost::json::parse(a.Records()->GetDefinition(target_id)).as_object();
            BOOST_CHECK_EQUAL(std::string(stored.at("digest").as_string()), target_id);
            auto const encoding = std::string(stored.at("encoding").as_string());
            BOOST_CHECK_EQUAL(bertini::detail::Sha256(encoding).Hex(), target_id);
            BOOST_CHECK_EQUAL(encoding.rfind("b2sysenc/", 0), 0u);
            BOOST_CHECK_EQUAL(std::string(stored.at("schema").as_string()),
                              encoding.substr(0, encoding.find_first_of(" \n")));
            // the structured parts view rides inside: fields for the system's parts,
            // machine-parseable (classic syntax appears nowhere -- it is an input
            // format, and cannot express block structure)
            auto const& parts = stored.at("system").as_object();
            BOOST_CHECK(!parts.at("functions").as_array().empty());
            BOOST_CHECK(parts.contains("variable_groups"));
            BOOST_CHECK(parts.contains("path_variable"));
            // the ask's target is the system the USER asked about -- pristine, never
            // the homogenized/patched preparation (whose per-solve random patch would
            // make two asks about the same system look like different targets)
            BOOST_CHECK_EQUAL(parts.at("functions").as_array().size(), 2u);
            BOOST_CHECK_EQUAL(parts.at("is_patched").as_bool(), false);
            // the homotopy the solver built from the seed is named in the ask, and not filed: the
            // target, the kind of start system and the seed build it again (ADR-0131)
            auto const& ask = rec.at("ask").as_object();
            auto const homotopy_id = std::string(ask.at("homotopy").as_string());
            BOOST_CHECK(homotopy_id != target_id);   // the blend is its own system
            BOOST_CHECK(!a.Records()->HasDefinition(homotopy_id, "systems"));
            BOOST_CHECK_EQUAL(std::string(ask.at("start_system").as_string()), "total_degree_binomial");
            BOOST_CHECK_EQUAL(std::string(rec.at("start_system").as_string()), "total_degree_binomial");
            BOOST_CHECK(!rec.contains("tracked_target"));
            BOOST_CHECK(!rec.contains("start_points"));
            // history REFERS to the run's two files; the paths live there
            auto const run_id = std::string(rec.at("run").as_string());
            BOOST_CHECK_EQUAL(std::string(rec.at("run_file").as_string()),
                              "runs/" + run_id.substr(0, 2) + "/" + run_id + ".jsonl");
            BOOST_CHECK_EQUAL(std::string(rec.at("paths_file").as_string()),
                              "runs/" + run_id.substr(0, 2) + "/" + run_id + ".paths.jsonl");
            BOOST_CHECK(fs::exists(dir / std::string(rec.at("run_file").as_string())));
            BOOST_CHECK(fs::exists(dir / std::string(rec.at("paths_file").as_string())));
            BOOST_CHECK(!rec.contains("results_file"));
        }
    }
    BOOST_CHECK_EQUAL(runs, 1u);
    BOOST_CHECK(!fs::exists(dir / "results"));

    // the run's file: line 1 is its header (a wandering file says what it is), then the path
    // table, then the outcome of the midpath check, then the answers: their header and one target
    auto const run_file = a.Records()->RunFile(fresh_result.RunId());
    BOOST_REQUIRE_EQUAL(run_file.size(), 5u);
    auto const& header = run_file.front();
    BOOST_CHECK_EQUAL(std::string(header.at("kind").as_string()), "header");
    BOOST_CHECK_EQUAL(std::string(header.at("schema").as_string()), "b2rec/2");
    BOOST_CHECK_EQUAL(std::string(header.at("run").as_string()), fresh_result.RunId());
    BOOST_CHECK(header.at("ask").as_object().contains("seed"));
    BOOST_CHECK_EQUAL(std::string(header.at("producer").as_object().at("name").as_string()), "bertini2");
    BOOST_CHECK_EQUAL(header.at("variables_user").as_array().size(), 2u);
    BOOST_CHECK_EQUAL(header.at("variables").as_array().size(), 3u);   // homogenized
    BOOST_CHECK(!header.contains("tracked_target"));
    BOOST_CHECK_EQUAL(std::string(header.at("start_system").as_string()), "total_degree_binomial");
    // a ZeroDimSolver's path i starts at its start system's point i, which is made again and not
    // filed: the table is one line, and names no start points
    auto const& table = run_file[1];
    BOOST_CHECK_EQUAL(std::string(table.at("kind").as_string()), "path_table");
    BOOST_CHECK_EQUAL(std::string(table.at("start_points_came_from").as_object().at("kind").as_string()), "start_system");
    BOOST_CHECK(!table.contains("start_points"));
    // the definitions hold the target and the settings, and nothing else
    BOOST_CHECK(!fs::exists(dir / "definitions" / "start_points"));
    BOOST_CHECK_EQUAL(boost::json::serialize(table.at("every_path")), R"({"start_point":"index"})");
    BOOST_CHECK_EQUAL(std::string(run_file[2].at("kind").as_string()), "midpath");
    BOOST_CHECK_EQUAL(std::string(run_file[3].at("kind").as_string()), "answers");
    BOOST_CHECK_EQUAL(std::string(run_file[4].at("kind").as_string()), "target");
    // what every line means is said once for the directory, in the file the header names
    BOOST_CHECK(!header.contains("lines"));
    BOOST_CHECK_EQUAL(std::string(header.at("lines_described_in").as_string()), records::LinesDescriptionFileName);
    BOOST_CHECK(fs::exists(dir / records::LinesDescriptionFileName));
    BOOST_CHECK_EQUAL(boost::json::value_to<std::size_t>(run_file[3].at("num_solutions")), fresh_result.Solutions().size());
    BOOST_CHECK(!run_file[4].contains("parameter_values"));   // a system with no parameters

    // the paths file: one row per completed path, what the path computed stage by stage
    auto const rows = a.Records()->PathRows(fresh_result.RunId());
    BOOST_CHECK_EQUAL(rows.size(), 4u);
    for (auto const& row : rows)
    {
        BOOST_CHECK_EQUAL(std::string(row.at("status").as_string()), "success");
        BOOST_CHECK_EQUAL(std::string(row.at("endgame.success_code").as_string()), "Success");
        BOOST_CHECK(!row.at("endpoint").as_array().empty());
        BOOST_CHECK(!row.contains("endpoint_user"));
    }

    // a fresh solve narrates via its run header alone: no recall event yet
    for (auto const& rec : a.Records()->Scan())
        BOOST_CHECK(std::string(rec.at("kind").as_string()) != "recall");

    // identical ask (same seed => same homotopy, ADR-0044): recalls, computes nothing
    SetGlobalSeed(42);
    auto sys_b = TwoQuadrics();
    ZD b(sys_b);
    testing::SelectTheEndgame(b, algorithm::Endgame::Cauchy);
    b.DefaultSetup();
    b.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const recalled_result = b.Solve();
    BOOST_CHECK_EQUAL(recalled_result.NumPathsRecalled(), 4u);
    // the solutions were taken from the answers, and no answers were written again
    BOOST_CHECK_EQUAL(b.Records()->RunFile(recalled_result.RunId()).size(), 5u);
    test::CheckRecalledEqualsComputed(fresh_result, recalled_result);

    // the narrative stays complete: the re-ask left exactly one recall event
    unsigned recall_events = 0;
    for (auto const& rec : b.Records()->Scan())
        if (std::string(rec.at("kind").as_string()) == "recall")
        {
            ++recall_events;
            BOOST_CHECK_EQUAL(std::string(rec.at("run").as_string()), recalled_result.RunId());
            BOOST_CHECK_EQUAL(rec.at("num_recalled").as_int64(), 4);
            BOOST_CHECK_EQUAL(rec.at("num_computed").as_int64(), 0);
            BOOST_CHECK(rec.contains("when"));
            BOOST_CHECK(rec.contains("producer"));
        }
    BOOST_CHECK_EQUAL(recall_events, 1u);

    // recalled state is identical to computed state (same installer, same records)
    auto const first = fresh_result.Paths();
    auto const again = recalled_result.Paths();
    BOOST_REQUIRE_EQUAL(first.size(), again.size());
    for (std::size_t ii = 0; ii < first.size(); ++ii)
        BOOST_CHECK_SMALL((first[ii].EndpointInternalCoordinates() - again[ii].EndpointInternalCoordinates()).norm(), 1e-14);
}

// ZeroDimConfig::recall == false forces a fresh re-track of an identical ask that would otherwise be
// recalled -- the escape hatch for path observers / benchmarking / re-verification.
BOOST_AUTO_TEST_CASE(recall_false_forces_a_fresh_retrack)
{
    auto const dir = FreshDir("norecall");

    // first solve records all four paths (nothing to recall yet)
    SetGlobalSeed(42);
    auto sys_a = TwoQuadrics();
    ZD a(sys_a);
    testing::SelectTheEndgame(a, algorithm::Endgame::Cauchy);
    a.DefaultSetup();
    a.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const fresh_result = a.Solve();
    BOOST_CHECK_EQUAL(fresh_result.NumPathsRecalled(), 0u);

    // identical ask, recall = true (the default): recalls all four, tracks nothing
    SetGlobalSeed(42);
    auto sys_b = TwoQuadrics();
    ZD b(sys_b);
    testing::SelectTheEndgame(b, algorithm::Endgame::Cauchy);
    b.DefaultSetup();
    b.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const recalled_result = b.Solve();
    BOOST_CHECK_EQUAL(recalled_result.NumPathsRecalled(), 4u);

    // identical ask, recall = false: re-tracks everything (recalls nothing) and still finds the roots
    SetGlobalSeed(42);
    auto sys_c = TwoQuadrics();
    ZD c(sys_c);
    testing::SelectTheEndgame(c, algorithm::Endgame::Cauchy);
    c.DefaultSetup();
    auto cfg = c.Get<algorithm::RecordsConfig>();
    cfg.recall = algorithm::RecallPolicy::Nothing;
    c.Set(cfg);
    c.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const retracked_result = c.Solve();
    BOOST_CHECK_EQUAL(retracked_result.NumPathsRecalled(), 0u);
    BOOST_CHECK_EQUAL(retracked_result.Report().num_finite_solutions, 4u);
}

BOOST_AUTO_TEST_CASE(partial_directory_resumes_computing_only_the_missing)
{
    auto const full_dir = FreshDir("resume_full");
    auto const partial_dir = FreshDir("resume_partial");

    SetGlobalSeed(42);
    auto sys_full = TwoQuadrics();
    ZD full(sys_full);
    testing::SelectTheEndgame(full, algorithm::Endgame::Cauchy);
    full.DefaultSetup();
    full.RecordTo(std::make_shared<records::RecordsDirectory>(full_dir));
    auto const uninterrupted_result = full.Solve();

    // build the partial directory: the run header + only the rows of paths 0 and 2 (a crash
    // after two of four paths, in effect)
    {
        records::RecordsDirectory partial(partial_dir);
        auto const run_id = uninterrupted_result.RunId();
        for (auto const& rec : full.Records()->Scan())
            if (std::string(rec.at("kind").as_string()) == "run")
                partial.Append(rec);
        partial.EnsureRunFile(run_id, full.Records()->RunFile(run_id).front());
        partial.EnsurePathsFile(run_id, {{"kind", "fields"}, {"schema", records::RecordSchemaVersion}, {"run", run_id},
                                         {"rows", "path"}, {"fields", records::PathRowFields<complex_dbl>()}});
        for (auto const& row : full.Records()->PathRows(run_id))
        {
            auto const idx = row.at("path_index").to_number<std::int64_t>();
            if (idx == 0 || idx == 2)
            {
                boost::json::array values;
                for (auto const& field : row)
                    values.push_back(field.value());
                partial.AppendPathRow(run_id, values);
            }
        }
        // the target definition rides along too
        auto const header = [&full]{
            for (auto const& rec : full.Records()->Scan())
                if (std::string(rec.at("kind").as_string()) == "run")
                    return rec;
            return boost::json::object{};
        }();
        auto const target_id = std::string(header.at("target_digest").as_string());
        partial.PutDefinition(full.Records()->GetDefinition(target_id), "systems", target_id);
    }

    // the rerun: recalls 2, computes 2, and the answers match the uninterrupted solve
    SetGlobalSeed(42);
    auto sys_resumed = TwoQuadrics();
    ZD resumed(sys_resumed);
    testing::SelectTheEndgame(resumed, algorithm::Endgame::Cauchy);
    resumed.DefaultSetup();
    resumed.RecordTo(std::make_shared<records::RecordsDirectory>(partial_dir));
    auto const resumed_result = resumed.Solve();
    BOOST_CHECK_EQUAL(resumed_result.NumPathsRecalled(), 2u);

    // the kill-and-rerun story, in the record: 2 from the store, 2 computed now
    {
        bool found = false;
        for (auto const& rec : resumed.Records()->Scan())
            if (std::string(rec.at("kind").as_string()) == "recall")
            {
                found = true;
                BOOST_CHECK_EQUAL(rec.at("num_recalled").as_int64(), 2);
                BOOST_CHECK_EQUAL(rec.at("num_computed").as_int64(), 2);
            }
        BOOST_CHECK(found);
    }

    auto const expected = uninterrupted_result.Paths();
    auto const actual = resumed_result.Paths();
    BOOST_REQUIRE_EQUAL(expected.size(), actual.size());
    for (std::size_t ii = 0; ii < expected.size(); ++ii)
        BOOST_CHECK_SMALL((expected[ii].EndpointInternalCoordinates() - actual[ii].EndpointInternalCoordinates()).norm(), 1e-14);

    // and the partial directory is now complete: a further rerun recalls everything
    SetGlobalSeed(42);
    auto sys_again = TwoQuadrics();
    ZD again(sys_again);
    testing::SelectTheEndgame(again, algorithm::Endgame::Cauchy);
    again.DefaultSetup();
    again.RecordTo(std::make_shared<records::RecordsDirectory>(partial_dir));
    auto const fully_recalled_result = again.Solve();
    BOOST_CHECK_EQUAL(fully_recalled_result.NumPathsRecalled(), 4u);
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

// A recorded solve that was stopped partway, asked again in the same session without setting the
// master seed again, is the same run (ADR-0130): it resumes, recalls what finished and computes
// only what is missing, and gives what an uninterrupted solve gives.
BOOST_AUTO_TEST_CASE(a_solve_stopped_partway_and_asked_again_resumes)
{
    auto const dir = FreshDir("stopped_and_asked_again");
    SetGlobalSeed(43);
    auto sys = TwoQuadrics();
    ZD zd(sys);
    testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto zero_dim = zd.Get<algorithm::ZeroDimConfig>();
    zero_dim.num_threads = 1;
    zd.Set(zero_dim);
    auto const uninterrupted = zd.Solve();   // not recorded

    ZD::PathObserverOptions path_two_only;
    path_two_only.paths = [](std::size_t index){ return index == 2; };
    path_two_only.store = false;
    auto const has_asked = std::make_shared<bool>(false);
    zd.ObservePaths<RequestsAStopAtItsFirstStep>("stops",
        [has_asked](){ return std::make_shared<RequestsAStopAtItsFirstStep>(has_asked); }, path_two_only);
    zd.RecordTo(std::make_shared<records::RecordsDirectory>(dir));

    ScopedStopRequest const clears_the_request;
    auto const stopped = zd.Solve();
    BOOST_REQUIRE(stopped.WasStoppedEarly());
    BOOST_CHECK_EQUAL(stopped.RunId(), uninterrupted.RunId());
    ClearStopRequest();

    auto const asked_again = zd.Solve();
    BOOST_CHECK(!asked_again.WasStoppedEarly());
    BOOST_CHECK_EQUAL(asked_again.RunId(), stopped.RunId());
    BOOST_CHECK_EQUAL(asked_again.NumPathsRecalled(), 2u);   // paths 0 and 1 finished before the stop
    BOOST_REQUIRE_EQUAL(asked_again.Paths().size(), uninterrupted.Paths().size());
    for (std::size_t ii = 0; ii < uninterrupted.Paths().size(); ++ii)
        BOOST_CHECK(asked_again.Paths()[ii].EndpointInternalCoordinates() == uninterrupted.Paths()[ii].EndpointInternalCoordinates());
}

// A path the solve was told not to track has nothing recorded, so the next solve of the same ask
// tracks it, and recalls only the path that was tracked.
BOOST_AUTO_TEST_CASE(a_path_that_was_not_selected_is_not_recorded_and_is_tracked_by_a_later_solve)
{
    auto const dir = FreshDir("not_selected");

    SetGlobalSeed(42);
    auto sys_restricted = TwoQuadrics();
    ZD restricted(sys_restricted);
    testing::SelectTheEndgame(restricted, algorithm::Endgame::Cauchy);
    restricted.DefaultSetup();
    restricted.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    restricted.SetPathsToTrack({1});
    auto const restricted_result = restricted.Solve();
    BOOST_CHECK_EQUAL(restricted_result.NumPathsRecalled(), 0u);
    BOOST_CHECK(restricted_result.Paths()[0].Metadata().pre_endgame.success_code == SuccessCode::NotSelected);

    BOOST_CHECK_EQUAL(restricted.Records()->PathRows(restricted_result.RunId()).size(), 1u);

    SetGlobalSeed(42);
    auto sys_full = TwoQuadrics();
    ZD full(sys_full);
    testing::SelectTheEndgame(full, algorithm::Endgame::Cauchy);
    full.DefaultSetup();
    full.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const full_result = full.Solve();
    BOOST_CHECK_EQUAL(full_result.NumPathsRecalled(), 1u);
    for (auto const& path : full_result.Paths())
        BOOST_CHECK(path.Metadata().pre_endgame.success_code == SuccessCode::Success);
}

/// Hears the recall announcement and the paths that complete, in the order they come.
struct RecallAndCompletionListener : public Observer<algorithm::AnyZeroDim>
{
    std::vector<unsigned long long> num_recalled_announced;   ///< The count each PathsRecalled event carried.
    std::string order;                                         ///< 'R' for each PathsRecalled event and 'C' for each PathComplete, in the order heard.
    std::mutex heard;                                          ///< Guards the two above: a threaded solve completes paths on worker threads.

    ObserveResult Observe(AnyEvent const& e) override
    {
        std::lock_guard<std::mutex> lock(heard);
        if (auto const* recalled = dynamic_cast<algorithm::PathsRecalled<algorithm::AnyZeroDim> const*>(&e))
        {
            num_recalled_announced.push_back(recalled->NumRecalled());
            order += 'R';
        }
        else if (dynamic_cast<algorithm::PathComplete<algorithm::AnyZeroDim> const*>(&e))
            order += 'C';
        return ObserveResult::KeepObserving;
    }
};

// A solve that recalls some paths says how many, once, before it tracks any; one that recalls
// none says nothing.
BOOST_AUTO_TEST_CASE(a_solve_that_recalls_paths_announces_how_many_before_it_tracks_any)
{
    auto const dir = FreshDir("announce_recall");

    SetGlobalSeed(42);
    auto sys_restricted = TwoQuadrics();
    ZD restricted(sys_restricted);
    testing::SelectTheEndgame(restricted, algorithm::Endgame::Cauchy);
    restricted.DefaultSetup();
    restricted.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    restricted.SetPathsToTrack({1});                  // records one path of the four
    RecallAndCompletionListener nothing_recalled;
    restricted.AddObserver(nothing_recalled);
    restricted.Solve();
    BOOST_CHECK(nothing_recalled.num_recalled_announced.empty());
    BOOST_CHECK_EQUAL(nothing_recalled.order, "C");

    SetGlobalSeed(42);
    auto sys_full = TwoQuadrics();
    ZD full(sys_full);
    testing::SelectTheEndgame(full, algorithm::Endgame::Cauchy);
    full.DefaultSetup();
    full.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    RecallAndCompletionListener partly_recalled;
    full.AddObserver(partly_recalled);
    auto const result = full.Solve();
    BOOST_CHECK_EQUAL(result.NumPathsRecalled(), 1u);
    BOOST_REQUIRE_EQUAL(partly_recalled.num_recalled_announced.size(), 1u);
    BOOST_CHECK_EQUAL(partly_recalled.num_recalled_announced.front(), 1u);
    BOOST_CHECK_EQUAL(partly_recalled.order, "RCCC");   // once, before the three tracked paths complete
}

BOOST_AUTO_TEST_CASE(different_seed_is_a_different_ask)
{
    auto const dir = FreshDir("seedsplit");

    SetGlobalSeed(42);
    auto sys_a = TwoQuadrics();
    ZD a(sys_a);
    testing::SelectTheEndgame(a, algorithm::Endgame::Cauchy);
    a.DefaultSetup();
    a.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    a.Solve();

    SetGlobalSeed(43);   // different homotopy instance: nothing to recall
    auto sys_b = TwoQuadrics();
    ZD b(sys_b);
    testing::SelectTheEndgame(b, algorithm::Endgame::Cauchy);
    b.DefaultSetup();
    b.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const result = b.Solve();
    BOOST_CHECK_EQUAL(result.NumPathsRecalled(), 0u);

    unsigned runs = 0;
    for (auto const& rec : b.Records()->Scan())
        if (std::string(rec.at("kind").as_string()) == "run")
            ++runs;
    BOOST_CHECK_EQUAL(runs, 2u);   // two asks, two run headers, one directory
}

// The coarse status VOCABULARY, pinned directly (independent of which paths a solve
// happens to truncate): a path is `success` (converged -- to a finite root OR to an
// infinite endpoint), `diverged` (went to infinity -- a clean GoingToInfinity verdict
// or a security truncation near infinity), or `failed` (the tracker gave up).  A
// truncated path must be `diverged`, never `failed` (regression: a cyclic5 audit once
// showed 50 phantom failures from mis-bucketing truncations).
BOOST_AUTO_TEST_CASE(path_status_vocabulary_is_success_diverged_failed)
{
    using records::CoarsePathStatus;
    BOOST_CHECK_EQUAL(CoarsePathStatus(SuccessCode::Success), "success");
    BOOST_CHECK_EQUAL(CoarsePathStatus(SuccessCode::GoingToInfinity), "diverged");
    BOOST_CHECK_EQUAL(CoarsePathStatus(SuccessCode::SecurityMaxNormReached), "diverged");
    // anything else the tracker/endgame reports is a failure to converge
    BOOST_CHECK_EQUAL(CoarsePathStatus(SuccessCode::FailedToConverge), "failed");
    BOOST_CHECK_EQUAL(CoarsePathStatus(SuccessCode::HigherPrecisionNecessary), "failed");
}

// Named regression (user, 2026-07-03..07): every tracked path near infinity is an
// ANSWER, never a `failed`.  At security level 0, an at-infinity path may EITHER
// truncate (`diverged`) OR converge to an infinite endpoint (`success`, classified
// infinite) -- both outcomes are valid and which happens depends on the endgame's
// exact convergence.  So the invariant is robust: no path is lost or `failed`, every
// path is success-or-diverged, and every path recalls.
BOOST_AUTO_TEST_CASE(at_infinity_paths_are_success_or_diverged_never_failed)
{
    auto const dir = FreshDir("at_infinity");

    // {x*y - 1, x^2 - 1}: total degree 4 paths, exactly 2 finite solutions
    // ((1,1) and (-1,-1)) -- the other 2 head to infinity (each either truncates as
    // diverged, or converges to an infinite endpoint recorded as success)
    SetGlobalSeed(42);
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System sys;
    sys.AddFunction(x * y - 1);
    sys.AddFunction(pow(x, 2) - 1);
    sys.AddVariableGroup(VariableGroup{x, y});

    ZD zd(sys);
    testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    zd.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const fresh_result = zd.Solve();

    unsigned paths = 0, successes = 0, diverged = 0, failed = 0;
    for (auto const& row : zd.Records()->PathRows(fresh_result.RunId()))
    {
        ++paths;
        auto const status = std::string(row.at("status").as_string());
        if (status == "success") ++successes;
        if (status == "diverged") ++diverged;
        if (status == "failed") ++failed;
        // the durable rendering: code NAMES beside the integers
        for (auto const* stage : {"pre_endgame", "endgame"})
        {
            auto const name = std::string(row.at(std::string(stage) + ".success_code").as_string());
            auto const number = row.at(std::string(stage) + ".success_code_number").to_number<std::int64_t>();
            BOOST_CHECK_EQUAL(name, records::CanonicalName(static_cast<SuccessCode>(number)));
        }
    }
    BOOST_CHECK_EQUAL(paths, 4u);            // every total-degree path is recorded
    BOOST_CHECK_EQUAL(failed, 0u);           // none FAILED -- the load-bearing invariant
    BOOST_CHECK_EQUAL(successes + diverged, 4u);   // each is an answer: converged or diverged
    BOOST_CHECK_GE(successes, 2u);           // at least the two finite roots converge

    // every path is an answer in the store: a rerun recalls ALL of them, computing none
    SetGlobalSeed(42);
    auto x2 = Variable::Make("x");
    auto y2 = Variable::Make("y");
    System sys_again;
    sys_again.AddFunction(x2 * y2 - 1);
    sys_again.AddFunction(pow(x2, 2) - 1);
    sys_again.AddVariableGroup(VariableGroup{x2, y2});
    ZD again(sys_again);
    testing::SelectTheEndgame(again, algorithm::Endgame::Cauchy);
    again.DefaultSetup();
    again.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const recalled_result = again.Solve();
    BOOST_CHECK_EQUAL(recalled_result.NumPathsRecalled(), 4u);
}

// A path that did not succeed is recorded WITH where it got to -- the last point beside the
// time, and the steps it took -- so a re-read or resumed run can say where each abandoned path
// was instead of just that it is missing.  Same ask, same budget: the abandonment is reusable
// (asking no more of the path than the run that produced it), and it comes back stamped.
BOOST_AUTO_TEST_CASE(an_abandoned_path_is_recorded_with_where_it_got_to_and_recalls_it)
{
    using std::abs;
    auto const dir = FreshDir("abandoned_stamp");

    SetGlobalSeed(42);
    auto sys_a = TwoQuadrics();
    ZD a(sys_a);
    testing::SelectTheEndgame(a, algorithm::Endgame::Cauchy);
    a.DefaultSetup();
    auto stepping = a.template Get<tracking::SteppingConfig>();
    // every path runs out of steps long before the boundary: three steps of at most 1/2 could
    // cover the 9/10 to it, so the solve is not refused (ADR-0125), but steps begin at 1/10 and
    // grow only after five successes in a row
    stepping.max_num_steps = 3;
    stepping.max_step_size = mpq_rational(1, 2);
    a.template Set<tracking::SteppingConfig>(stepping);
    a.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const fresh_result = a.Solve();

    auto const num_vars = static_cast<std::size_t>(a.Homotopy().NumVariables());
    unsigned paths = 0;
    for (auto const& row : a.Records()->PathRows(fresh_result.RunId()))
    {
        ++paths;
        BOOST_CHECK_EQUAL(std::string(row.at("status").as_string()), "failed");
        // the steps and the point are the track's: the path never reached the endgame
        BOOST_CHECK_EQUAL(row.at("pre_endgame.num_successful_steps").to_number<std::int64_t>()
                          + row.at("pre_endgame.num_failed_steps").to_number<std::int64_t>(), 3);
        BOOST_CHECK_EQUAL(row.at("pre_endgame.latest_path_point").as_array().size(), num_vars);
        BOOST_CHECK(row.at("endgame.latest_path_point").as_array().empty());
        BOOST_CHECK(row.at("endpoint").as_array().empty());   // no solution, and not a stale one
    }
    BOOST_CHECK_EQUAL(paths, 4u);

    SetGlobalSeed(42);
    auto sys_b = TwoQuadrics();
    ZD b(sys_b);
    testing::SelectTheEndgame(b, algorithm::Endgame::Cauchy);
    b.DefaultSetup();
    b.template Set<tracking::SteppingConfig>(stepping);
    b.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const recalled_result = b.Solve();
    BOOST_CHECK_EQUAL(recalled_result.NumPathsRecalled(), 4u);

    auto const first_paths = fresh_result.Paths();
    auto const again_paths = recalled_result.Paths();
    BOOST_REQUIRE_EQUAL(first_paths.size(), again_paths.size());
    for (std::size_t ii = 0; ii < first_paths.size(); ++ii)
    {
        auto const& first = first_paths[ii].Metadata();
        auto const& again = again_paths[ii].Metadata();
        BOOST_CHECK(again.pre_endgame.success_code == SuccessCode::MaxNumStepsTaken);
        BOOST_CHECK_EQUAL(first.NumSuccessfulSteps(), again.NumSuccessfulSteps());
        BOOST_CHECK_EQUAL(first.NumFailedSteps(), again.NumFailedSteps());
        BOOST_REQUIRE_EQUAL(first.LatestPathPoint().size(), again.LatestPathPoint().size());
        BOOST_CHECK_SMALL((first.LatestPathPoint() - again.LatestPathPoint()).norm(), 1e-15);
        BOOST_CHECK_SMALL(abs(first.LatestTimeUsed() - again.LatestTimeUsed()), 1e-15);
    }
}

// The recall policy, walked through: a run under a wall-clock budget no path can meet records
// four abandonments carrying that budget.  The same budget again reuses them (asking no more
// patience than before).  Everything reuses them even under a larger budget.  The default,
// under a larger budget, re-tracks them -- paying again is the point -- and they complete.
// Nothing tracks fresh whatever is on record.
BOOST_AUTO_TEST_CASE(recall_policy_decides_whether_an_abandonment_stands_in_for_tracking)
{
    auto const dir = FreshDir("recall_policy");

    struct Solved
    {
        std::unique_ptr<ZD> solver;   ///< The solver that ran.
        ZD::ResultT result;           ///< What its solve returned.
    };

    auto solve = [&](double limit, algorithm::RecallPolicy policy) {
        SetGlobalSeed(42);
        auto sys = TwoQuadrics();
        auto zd = std::make_unique<ZD>(sys);
        testing::SelectTheEndgame(*zd, algorithm::Endgame::Cauchy);
        zd->DefaultSetup();
        auto cfg = zd->Get<tracking::TrackerConfig>();
        cfg.max_path_wall_clock_duration = limit;
        zd->Set(cfg);
        auto rc = zd->Get<algorithm::RecordsConfig>();
        rc.recall = policy;
        zd->Set(rc);
        zd->RecordTo(std::make_shared<records::RecordsDirectory>(dir));
        auto result = zd->Solve();
        return Solved{ std::move(zd), std::move(result) };
    };
    auto abandoned = [](ZD::ResultT const& result) {
        unsigned n = 0;
        for (auto const& path : result.Paths())
            if (path.Metadata().pre_endgame.success_code == SuccessCode::WallClockLimitReached) ++n;
        return n;
    };

    auto a = solve(1e-9, algorithm::RecallPolicy::Completed);
    BOOST_CHECK_EQUAL(a.result.NumPathsRecalled(), 0u);
    BOOST_CHECK_EQUAL(abandoned(a.result), 4u);
    for (auto const& row : a.solver->Records()->PathRows(a.result.RunId()))
    {
        BOOST_CHECK_EQUAL(std::string(row.at("pre_endgame.success_code").as_string()), "WallClockLimitReached");
        BOOST_CHECK_EQUAL(records::DoubleFromText(std::string(row.at("pre_endgame.wall_clock_limit_seconds").as_string())), 1e-9);
        BOOST_CHECK(!row.at("pre_endgame.latest_path_point").as_array().empty());
    }

    auto b = solve(1e-9, algorithm::RecallPolicy::Completed);   // same patience: reused
    BOOST_CHECK_EQUAL(b.result.NumPathsRecalled(), 4u);
    BOOST_CHECK_EQUAL(abandoned(b.result), 4u);

    auto c = solve(3600, algorithm::RecallPolicy::Everything);  // more patience, but told to reuse anyway
    BOOST_CHECK_EQUAL(c.result.NumPathsRecalled(), 4u);
    BOOST_CHECK_EQUAL(abandoned(c.result), 4u);

    auto d = solve(3600, algorithm::RecallPolicy::Completed);   // more patience: re-tracked, and they finish
    BOOST_CHECK_EQUAL(d.result.NumPathsRecalled(), 0u);
    BOOST_CHECK_EQUAL(abandoned(d.result), 0u);
    BOOST_CHECK_EQUAL(d.result.Report().num_finite_solutions, 4u);

    auto e = solve(3600, algorithm::RecallPolicy::Completed);   // now they are completed paths: reused
    BOOST_CHECK_EQUAL(e.result.NumPathsRecalled(), 4u);

    auto f = solve(3600, algorithm::RecallPolicy::Nothing);
    BOOST_CHECK_EQUAL(f.result.NumPathsRecalled(), 0u);
    BOOST_CHECK_EQUAL(f.result.Report().num_finite_solutions, 4u);

    // and with no budget at all, an abandonment under a budget is not reusable either: the
    // ceiling moved to infinity
    auto g = solve(1e-9, algorithm::RecallPolicy::Nothing);     // put four abandonments back on top
    BOOST_CHECK_EQUAL(abandoned(g.result), 4u);
    auto h = solve(0, algorithm::RecallPolicy::Completed);
    BOOST_CHECK_EQUAL(h.result.NumPathsRecalled(), 0u);
    BOOST_CHECK_EQUAL(h.result.Report().num_finite_solutions, 4u);
}

/**
Every config the solve reads is in the settings text, and the order is the contract.

The golden digest fixture and the version registry both watch the ENCODERS -- what one config
struct turns into.  Neither watches the COMPOSITION: which configs a solver folds into its
settings text.  That gap is how MidpathConfig stayed out of the ask for so long, letting two
solves that disagreed about path-crossing detection recall each other's results.  This closes
it: add, remove or reorder a config in CanonicalSettingsText and this test names the change.

Extended by APPENDING only (ADR-0043), and any change here is a b2cfgenc bump.
*/
BOOST_AUTO_TEST_CASE(the_settings_text_lists_every_config_the_solve_reads)
{
    SetGlobalSeed(42);
    auto sys = TwoQuadrics();
    ZD zd(sys);
    testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
    zd.DefaultSetup();

    // the leading token of each line: the version, then one per config
    std::vector<std::string> names;
    {
        std::istringstream text(zd.CanonicalSettingsText());
        std::string line;
        while (std::getline(text, line))
        {
            auto const open = line.find('(');
            if (open == std::string::npos)      // the version header line
            {
                names.push_back(line);
                continue;
            }
            auto const first = line.find(' ', open);
            auto const second = line.find(' ', first + 1);
            // "(cfg Name ..." -> "cfg Name"; anything else -> its first token
            names.push_back(line.substr(open + 1,
                (second == std::string::npos ? line.size() : second) - open - 1));
        }
    }

    std::vector<std::string> const expected{
        "b2cfgenc/5",
        "cfg ZeroDim",
        "cfg Tolerances",
        "cfg AutoRetrack",
        "cfg PostProcessing",
        "cfg Stepping",
        "cfg Newton",
        "cfg Predictor",
        "cfg FixedPrecision",
        "cfg Cauchy",
        "cfg Endgame",
        "cfg Security",
        "cfg MidPath",
        "cfg PathTruncation",
        "cfg SettingsDuringEndgame",
    };

    for (auto const& n : names)
        BOOST_TEST_MESSAGE("settings line: " << n);
    BOOST_CHECK_EQUAL_COLLECTIONS(names.begin(), names.end(), expected.begin(), expected.end());

    // The composition is also a column of the version registry, so the registry stops claiming
    // nothing changed across a composition-only bump: b2cfgenc/3 and /4 share a keyspace hash,
    // because /4 WAS the composition changing and no encoder moved.  The keyspace column is
    // owned by config_digest_test, which cannot build a solver; this column is owned here,
    // where one can be built.  Same registry, two owners, one line per release.
    std::string composition;
    for (auto const& n : names)
        composition += n + "\n";
    auto const composition_hash = detail::Sha256(composition).Hex();

    auto const registry_path = std::filesystem::path(__FILE__).parent_path()
        / ".." / "data" / "config_encoding_versions.txt";
    auto const registry = testing::ReadEncodingRegistry(registry_path, 2);
    testing::CheckEncodingRegistryShape(registry, "b2cfgenc/", records::ConfigEncodingVersion,
                                        registry_path);

    BOOST_CHECK_MESSAGE(registry.back().hashes[1] == composition_hash,
        "the set of configs folded into the settings text changed under existing version token "
        << records::ConfigEncodingVersion << " (registered composition "
        << registry.back().hashes[1] << ", current " << composition_hash << ") -- "
        << testing::AdviceForMovedHash(registry, "b2cfgenc/", "composition hash", composition_hash));
}


// How a few solves went, in numbers that do not depend on how any one of them is rounded: per path,
// the steps taken and rejected, the cycle number, and the outcome.  Fixed multiple precision,
// because MPFR rounds alike on every platform and hardware double arithmetic does not.
void DescribeBehavior(std::ostream& out, std::string const& name, System const& sys, algorithm::Endgame which_endgame)
{
    using MP = tracking::MultiplePrecisionTracker;
    SetGlobalSeed(42);
    algorithm::ZeroDimSolver<MP, System> zd(sys);
    testing::SelectTheEndgame(zd, which_endgame);
    zd.DefaultSetup();
    auto const result = zd.Solve();
    out << name;
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        out << " | " << m.NumSuccessfulSteps() << ' ' << m.NumFailedSteps() << ' '
            << m.endgame.cycle_number.value_or(0) << ' '    // 0: the endgame estimated none
            << records::CanonicalName(m.endgame.success_code);
    }
    out << '\n';
}


// #420: recall promises what this build would compute, so a change in what it computes must be a
// change in the ask.  Forgetting to raise BehaviorNumber is the hazard; this is the reminder.
BOOST_AUTO_TEST_CASE(the_behavior_number_moves_with_the_behavior)
{
    auto const precision_before = DefaultPrecision();
    DefaultPrecision(30);
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System singular;       // a double root at (1, 1), and roots at infinity
    singular.AddFunction(pow(x - 1, 2) * (x + 2));
    singular.AddFunction(x * y - 1);
    singular.AddVariableGroup(VariableGroup{x, y});

    std::ostringstream actual;
    actual << "behavior " << records::BehaviorNumber << '\n';
    DescribeBehavior(actual, "regular, cauchy", TwoQuadrics(), algorithm::Endgame::Cauchy);
    DescribeBehavior(actual, "regular, power series", TwoQuadrics(), algorithm::Endgame::PowerSeries);
    DescribeBehavior(actual, "singular, cauchy", singular, algorithm::Endgame::Cauchy);
    DescribeBehavior(actual, "singular, power series", singular, algorithm::Endgame::PowerSeries);
    DefaultPrecision(precision_before);

    auto const path = std::filesystem::path(__FILE__).parent_path() / "data" / "behavior.txt";
    std::ifstream in(path);
    std::string const expected((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    BOOST_CHECK_MESSAGE(actual.str() == expected,
        "Reference solves went differently from " << path << ".\n"
        "If this commit was not meant to change any result, it has a bug.  If it was, raise "
        "BehaviorNumber in core/include/bertini2/records/producer.hpp and replace the file with:\n"
        << actual.str());
}

BOOST_AUTO_TEST_CASE(what_computed_an_answer_is_part_of_the_ask)
{
    SetGlobalSeed(42);
    auto sys = TwoQuadrics();
    ZD zd(sys);
    testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    BOOST_CHECK_EQUAL(std::string(zd.RecordsAsk().at("computed_by").as_string()),
                      records::ReleaseLine() + "/" + std::to_string(records::BehaviorNumber));
    // the release being worked toward, with no dev part: no build has the VERSION file's dev number
    BOOST_CHECK_MESSAGE(std::regex_match(records::ReleaseLine(), std::regex("[0-9]+\\.[0-9]+\\.[0-9]+")),
                        "the release line is " << records::ReleaseLine());
    BOOST_CHECK_EQUAL(records::ProducerVersion().rfind(records::ReleaseLine(), 0), 0u);
}

BOOST_AUTO_TEST_CASE(the_path_truncation_threshold_is_part_of_the_ask)
{
    SetGlobalSeed(42);
    auto sys = TwoQuadrics();
    ZD zd(sys);
    testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const before = zd.SettingsDigestHex();
    auto tracker_config = zd.Get<tracking::TrackerConfig>();
    tracker_config.path_truncation_threshold = 123.0;
    zd.Set(tracker_config);
    BOOST_CHECK(zd.SettingsDigestHex() != before);
    tracker_config.path_truncation_threshold = 1e5;
    zd.Set(tracker_config);
    BOOST_CHECK_EQUAL(zd.SettingsDigestHex(), before);
    zd.Solve();                        // solving is not a change of settings
    BOOST_CHECK_EQUAL(zd.SettingsDigestHex(), before);
}

BOOST_AUTO_TEST_CASE(ambient_records_attach_from_the_environment)
{
    auto const dir = FreshDir("ambient");
#ifdef _WIN32
    _putenv_s("BERTINI_RECORDS_DIR", dir.string().c_str());
#else
    setenv("BERTINI_RECORDS_DIR", dir.string().c_str(), 1);
#endif

    SetGlobalSeed(7);
    auto sys = TwoQuadrics();
    ZD zd(sys);
    testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    auto const result = zd.Solve();   // no RecordTo: the environment supplies the directory

    // restore the module's hermeticity sentinel: later tests must stay recordless
#ifdef _WIN32
    _putenv_s("BERTINI_RECORDS_DIR", "none");
#else
    setenv("BERTINI_RECORDS_DIR", "none", 1);
#endif

    BOOST_REQUIRE(zd.Records() != nullptr);
    BOOST_CHECK(fs::exists(dir / "README.txt"));
    BOOST_CHECK_EQUAL(zd.Records()->Scan().size(), 1u);   // history: the run, and nothing for its paths
    // the run's file holds its header, the crossing check's verdict and the answers, counted by kind
    // rather than in total, so a new kind of line does not read as a broken solve; the paths file, a
    // row for each of the 4 paths
    std::map<std::string, unsigned> by_kind;
    for (auto const& line : zd.Records()->RunFile(result.RunId()))
        ++by_kind[std::string(line.at("kind").as_string())];
    BOOST_CHECK_EQUAL(by_kind["header"], 1u);
    BOOST_CHECK_EQUAL(by_kind["midpath"], 1u);
    BOOST_CHECK_EQUAL(by_kind["answers"], 1u);
    BOOST_CHECK_EQUAL(by_kind["target"], 1u);
    BOOST_CHECK_EQUAL(zd.Records()->PathRows(result.RunId()).size(), 4u);
}

// A solve leaves the session as it found it: the ambient default precision and the
// calling thread's RNG streams are restored at solve exit, whether the solve computed
// or recalled.  Without this, what a LATER solve computes (its config identity, its
// drawn coefficients) depends on whether an EARLIER solve computed or recalled --
// which cascades into phantom new asks on rerun (found live: the eigenvalue tutorial
// grew new records on every rerun of a fully seeded script).
BOOST_AUTO_TEST_CASE(a_solve_leaves_the_session_as_it_found_it)
{
    auto const dir = FreshDir("session_state");

    // the RNG leg: the draw AFTER a solve must equal the draw after merely
    // constructing (serial tracking rekeys the calling thread's stream per path;
    // the guard restores it)
    SetGlobalSeed(11);
    auto sys_a = TwoQuadrics();
    ZD a(sys_a);
    testing::SelectTheEndgame(a, algorithm::Endgame::Cauchy);
    a.DefaultSetup();
    auto const draw_without_solving = RandomRational();

    SetGlobalSeed(11);
    auto sys_b = TwoQuadrics();
    ZD b(sys_b);
    testing::SelectTheEndgame(b, algorithm::Endgame::Cauchy);
    b.DefaultSetup();
    b.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const precision_before = DefaultPrecision();
    b.Solve();
    BOOST_CHECK_EQUAL(DefaultPrecision(), precision_before);
    BOOST_CHECK_EQUAL(RandomRational(), draw_without_solving);

    // and a RECALLING solve perturbs exactly as little as a computing one
    SetGlobalSeed(11);
    auto sys_c = TwoQuadrics();
    ZD c(sys_c);
    testing::SelectTheEndgame(c, algorithm::Endgame::Cauchy);
    c.DefaultSetup();
    c.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    auto const result = c.Solve();
    BOOST_CHECK_EQUAL(result.NumPathsRecalled(), 4u);
    BOOST_CHECK_EQUAL(DefaultPrecision(), precision_before);
    BOOST_CHECK_EQUAL(RandomRational(), draw_without_solving);
}

// Recording is OPT-IN: with BERTINI_RECORDS_DIR unset, a bare solver writes nothing (ADR-0091).
BOOST_AUTO_TEST_CASE(bare_solvers_record_nothing_when_env_unset)
{
    auto const sandbox = FreshDir("default_off");
    fs::create_directories(sandbox);

    // the module's hermeticity sentinel comes back before the checks, and however this test ends
    struct RecordsOffAgain
    {
        void Restore() const
        {
#ifdef _WIN32
            _putenv_s("BERTINI_RECORDS_DIR", "none");
#else
            setenv("BERTINI_RECORDS_DIR", "none", 1);
#endif
        }
        ~RecordsOffAgain() { Restore(); }
    } records_off_again;
#ifdef _WIN32
    _putenv("BERTINI_RECORDS_DIR=");   // assigning empty DELETES the variable on Windows
#else
    unsetenv("BERTINI_RECORDS_DIR");
#endif

    {
        bertini::test::ScopedCurrentPath in_sandbox(sandbox);
        SetGlobalSeed(11);
        auto sys = TwoQuadrics();
        ZD zd(sys);
        testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
        zd.DefaultSetup();
        auto const result = zd.Solve();

        // restore the module's hermeticity sentinel and the cwd before asserting
        records_off_again.Restore();
        in_sandbox.Restore();

        BOOST_CHECK(zd.Records() == nullptr);
        BOOST_CHECK(!result.WasRecorded());
    }
    BOOST_CHECK(fs::is_empty(sandbox));
}

// What a new solve costs must not depend on what the directory already holds.  Checked without a
// clock: a history file nothing can read is planted, and a solve that read it would throw.
BOOST_AUTO_TEST_CASE(a_new_solve_does_not_read_the_history_or_build_the_index)
{
    auto const dir = FreshDir("unread_history");
    fs::create_directories(dir / "history");
    std::ofstream(dir / "history" / "20200101_000000-pid1.jsonl") << "{\"run\": not json\n{\"run\": nor this\n";

    auto solve = [&](int seed) {
        SetGlobalSeed(seed);
        auto sys = TwoQuadrics();
        ZD zd(sys);
        testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
        zd.DefaultSetup();
        zd.RecordTo(records::RecordsDirectory::Shared(dir));
        auto const result = zd.Solve();
        return result.NumPathsRecalled();
    };
    BOOST_CHECK_NO_THROW(solve(1));
    BOOST_CHECK_NO_THROW(solve(2));
    BOOST_CHECK(!fs::exists(dir / "INDEX.txt"));

    // the plant works: asking the same thing again has to look in the history
    BOOST_CHECK_THROW(solve(1), std::runtime_error);
}

// A kill between creating a run's results file and writing its run header leaves the file alone;
// the rerun owes the header.
BOOST_AUTO_TEST_CASE(a_run_killed_before_its_header_gets_one_on_rerun)
{
    auto const dir = FreshDir("owed_header");
    auto solve = [&] {
        SetGlobalSeed(5);
        auto sys = TwoQuadrics();
        ZD zd(sys);
        testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
        zd.DefaultSetup();
        zd.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
        auto const result = zd.Solve();
        return result.NumPathsRecalled();
    };
    solve();
    for (auto const& entry : fs::directory_iterator(dir / "history"))
        fs::remove(entry.path());
    BOOST_CHECK_EQUAL(solve(), 4u);
    unsigned headers = 0;
    for (auto const& rec : records::RecordsDirectory(dir).Scan())
        headers += rec.at("kind").as_string() == "run";
    BOOST_CHECK_EQUAL(headers, 1u);
}

// finds the run header in a directory's records
boost::json::object RunHeader(records::RecordsDirectory const& out)
{
    for (auto const& rec : out.Scan())
        if (std::string(rec.at("kind").as_string()) == "run")
            return rec;
    return {};
}

BOOST_AUTO_TEST_CASE(randomized_system_records_and_recalls)
{
    // an overdetermined system squared by Randomize(): the records must carry the
    // randomization (the drawn matrix is identity!), archive it faithfully, and
    // recall it on rerun exactly like a plain polynomial system
    auto const dir = FreshDir("randomized");

    auto build = [] {
        auto x = Variable::Make("x");
        auto y = Variable::Make("y");
        System sys;
        sys.AddFunction(pow(x, 2) - 1);
        sys.AddFunction(pow(y, 2) - 1);
        sys.AddFunction(pow(x, 2) + pow(y, 2) - 2);   // dependent third equation
        sys.AddVariableGroup(VariableGroup{x, y});
        return sys;
    };

    SetGlobalSeed(42);
    auto squared_a = build().Randomize();
    ZD a(squared_a);
    testing::SelectTheEndgame(a, algorithm::Endgame::Cauchy);
    a.DefaultSetup();
    a.RecordTo(records::RecordsDirectory::Shared(dir));
    auto const fresh_result = a.Solve();
    BOOST_CHECK_EQUAL(fresh_result.NumPathsRecalled(), 0u);

    // the archived definition: id == content digest, encoding hashes to it, and the
    // parts view SAYS the system is randomized
    auto const header = RunHeader(*a.Records());
    BOOST_REQUIRE(header.contains("target_digest"));
    auto const target_id = std::string(header.at("target_digest").as_string());
    auto const stored = boost::json::parse(a.Records()->GetDefinition(target_id)).as_object();
    BOOST_CHECK_EQUAL(bertini::detail::Sha256(
        std::string(stored.at("encoding").as_string())).Hex(), target_id);
    bool randomization_declared = false;
    for (auto const& b : stored.at("system").as_object().at("blocks").as_array())
        if (std::string(b.as_object().at("kind").as_string()) == "randomization")
            randomization_declared = true;
    BOOST_CHECK(randomization_declared);

    // same seed => same randomization matrix => identical ask: pure recall
    SetGlobalSeed(42);
    auto squared_b = build().Randomize();
    ZD b(squared_b);
    testing::SelectTheEndgame(b, algorithm::Endgame::Cauchy);
    b.DefaultSetup();
    b.RecordTo(records::RecordsDirectory::Shared(dir));
    auto const recalled_result = b.Solve();
    BOOST_CHECK_EQUAL(recalled_result.NumPathsRecalled(), 4u);   // randomized square: degrees {2,2}
    BOOST_CHECK_EQUAL(recalled_result.RunId(), fresh_result.RunId());

    // a DIFFERENT seed draws a different randomization: a different ask, no recall
    SetGlobalSeed(43);
    auto squared_c = build().Randomize();
    ZD c(squared_c);
    testing::SelectTheEndgame(c, algorithm::Endgame::Cauchy);
    c.DefaultSetup();
    c.RecordTo(records::RecordsDirectory::Shared(dir));
    auto const other_seed_result = c.Solve();
    BOOST_CHECK_EQUAL(other_seed_result.NumPathsRecalled(), 0u);
    BOOST_CHECK_NE(other_seed_result.RunId(), fresh_result.RunId());
}

BOOST_AUTO_TEST_CASE(sliced_system_records_and_recalls)
{
    // a positive-dimensional system squared by a linear slice block: the records
    // must archive the slice (exact coefficients live in the encoding), declare it
    // in the parts view, and recall on rerun
    auto const dir = FreshDir("sliced");

    auto build = [] {
        auto x = Variable::Make("x");
        auto y = Variable::Make("y");
        auto z = Variable::Make("z");
        System sys;
        sys.AddFunction(pow(x, 2) + pow(y, 2) + pow(z, 2) - 1);   // a surface
        sys.AddVariableGroup(VariableGroup{x, y, z});
        // slice with two exact linear forms (columns: x, y, z, constant)
        Mat<complex_mp> forms(2, 4);
        forms << complex_mp(1), complex_mp(2), complex_mp(3), complex_mp("0.25"),
                 complex_mp(5), complex_mp(-1), complex_mp(1), complex_mp("0.125");
        sys.AddBlock(blocks::LinearFormsBlock(3, forms));
        return sys;
    };

    SetGlobalSeed(42);
    auto sliced_a = build();
    ZD a(sliced_a);
    testing::SelectTheEndgame(a, algorithm::Endgame::Cauchy);
    a.DefaultSetup();
    a.RecordTo(records::RecordsDirectory::Shared(dir));
    auto const fresh_result = a.Solve();
    BOOST_CHECK_EQUAL(fresh_result.NumPathsRecalled(), 0u);

    auto const header = RunHeader(*a.Records());
    BOOST_REQUIRE(header.contains("target_digest"));
    auto const target_id = std::string(header.at("target_digest").as_string());
    auto const stored = boost::json::parse(a.Records()->GetDefinition(target_id)).as_object();
    BOOST_CHECK_EQUAL(bertini::detail::Sha256(
        std::string(stored.at("encoding").as_string())).Hex(), target_id);
    bool slice_declared = false;
    for (auto const& b : stored.at("system").as_object().at("blocks").as_array())
        if (std::string(b.as_object().at("kind").as_string()) == "linear_forms")
            slice_declared = true;
    BOOST_CHECK(slice_declared);

    // identical build + seed: pure recall
    SetGlobalSeed(42);
    auto sliced_b = build();
    ZD b(sliced_b);
    testing::SelectTheEndgame(b, algorithm::Endgame::Cauchy);
    b.DefaultSetup();
    b.RecordTo(records::RecordsDirectory::Shared(dir));
    auto const recalled_result = b.Solve();
    BOOST_CHECK_EQUAL(recalled_result.NumPathsRecalled(), 2u);   // degrees {2,1,1}: two paths
    BOOST_CHECK_EQUAL(recalled_result.RunId(), fresh_result.RunId());
}

// The archive is reloadable: the system a solve recorded comes back from the directory by digest,
// with the digest itself as the proof it is the archived object, and the homotopy, which is not
// filed, is built again from it under the ask's seed with the digest the ask holds.
BOOST_AUTO_TEST_CASE(archived_target_reloads_by_digest_and_the_homotopy_is_built_again_from_it)
{
    auto const dir = FreshDir("reload");

    SetGlobalSeed(7);
    auto sys = TwoQuadrics();
    ZD zd(sys);
    testing::SelectTheEndgame(zd, algorithm::Endgame::Cauchy);
    zd.DefaultSetup();
    zd.RecordTo(std::make_shared<records::RecordsDirectory>(dir));
    zd.Solve();

    std::string target_id, homotopy_id;
    unsigned long seed = 0;
    for (auto const& rec : zd.Records()->Scan())
        if (std::string(rec.at("kind").as_string()) == "run")
        {
            target_id = std::string(rec.at("target_digest").as_string());
            homotopy_id = std::string(rec.at("ask").as_object().at("homotopy").as_string());
            seed = boost::json::value_to<unsigned long>(rec.at("ask").as_object().at("seed"));
        }
    BOOST_REQUIRE(!target_id.empty());
    BOOST_REQUIRE(!homotopy_id.empty());

    auto target = records::LoadSystem(*zd.Records(), target_id);
    BOOST_CHECK(target->IsSame(sys));
    BOOST_CHECK_EQUAL(target->ContentDigest().Hex(), target_id);
    BOOST_CHECK_EQUAL(target->NumNaturalFunctions(), 2u);

    // the homotopy came from the seed, and is not filed: a solver of the filed target with the same
    // start system and settings builds it again under the ask's seed
    BOOST_CHECK(!zd.Records()->HasDefinition(homotopy_id, "systems"));
    {
        ZD again(*target);
        testing::SelectTheEndgame(again, algorithm::Endgame::Cauchy);
        again.DefaultSetup();
        ScopedSolveSeed const under_the_asks_seed(seed);
        BOOST_CHECK_EQUAL(again.Homotopy().ContentDigest().Hex(), homotopy_id);
        BOOST_CHECK(again.Homotopy().HavePathVariable());
        BOOST_CHECK_EQUAL(again.Homotopy().NumTotalFunctions(), again.Homotopy().NumVariables());   // square: it is tracked
    }

    // loading is interning: the same digest twice is one object
    BOOST_CHECK(records::LoadSystem(*zd.Records(), target_id) == target);

    // a document filed under a digest it does not reproduce is refused
    auto const forged = zd.Records()->PutDefinition(zd.Records()->GetDefinition(target_id), "systems",
                                                     "00000000000000000000000000000000000000000000000000000000deadbeef");
    BOOST_CHECK_THROW(records::LoadSystem(*zd.Records(), forged), std::runtime_error);
    BOOST_CHECK_THROW(records::LoadSystem(*zd.Records(), "no-such-definition"), std::runtime_error);
}


/**
A recall that throws leaves the solver recording (b2#699).  A row that cannot be read ends the
recall with an error, and the flag that tells the recording seam not to write the rows it is
replaying stayed set.  No solve read it so far, since every recorded solve recalls first and
the recall sets the flag afresh; the recall now clears it however it ends, and this checks that
a later solve of the solver records its paths.
*/
BOOST_AUTO_TEST_CASE(a_recall_that_throws_does_not_stop_the_recording_of_later_solves)
{
    auto const full_dir = FreshDir("recall_that_throws_full");
    auto const broken_dir = FreshDir("recall_that_throws_broken");

    SetGlobalSeed(42);
    auto sys_full = TwoQuadrics();
    ZD full(sys_full);
    testing::SelectTheEndgame(full, algorithm::Endgame::Cauchy);
    full.DefaultSetup();
    full.RecordTo(std::make_shared<records::RecordsDirectory>(full_dir));
    auto const full_result = full.Solve();
    auto const run_id = full_result.RunId();

    // the same run in another directory, with one row that cannot be read: a number where a
    // field holds a name
    {
        records::RecordsDirectory broken(broken_dir);
        for (auto const& rec : full.Records()->Scan())
            if (std::string(rec.at("kind").as_string()) == "run")
                broken.Append(rec);
        broken.EnsureRunFile(run_id, full.Records()->RunFile(run_id).front());
        broken.EnsurePathsFile(run_id, {{"kind", "fields"}, {"schema", records::RecordSchemaVersion}, {"run", run_id},
                                        {"rows", "path"}, {"fields", records::PathRowFields<complex_dbl>()}});
        for (auto const& row : full.Records()->PathRows(run_id))
        {
            boost::json::array values;
            for (auto const& field : row)
                values.push_back(field.key() == "endgame.success_code" && row.at("path_index").to_number<std::int64_t>() == 1
                                     ? boost::json::value(17) : field.value());
            broken.AppendPathRow(run_id, values);
        }
    }

    SetGlobalSeed(42);
    auto sys = TwoQuadrics();
    ZD solver(sys);
    testing::SelectTheEndgame(solver, algorithm::Endgame::Cauchy);
    solver.DefaultSetup();
    solver.RecordTo(std::make_shared<records::RecordsDirectory>(broken_dir));
    BOOST_REQUIRE_THROW(solver.Solve(), ParseError);

    // another ask of the same solver: its paths are recorded
    auto tracker_settings = solver.Get<tracking::TrackerConfig>();
    tracker_settings.path_truncation_threshold = 1e6;
    solver.Set(tracker_settings);
    auto const later = solver.Solve();
    BOOST_REQUIRE_NE(later.RunId(), run_id);
    BOOST_CHECK_EQUAL(solver.Records()->PathRows(later.RunId()).size(), 4u);
}

/**
The start provenance declared for one solve is recorded for that solve alone, and a count other
than the number of paths is refused (b2#699).  It was kept on the solver, so every later solve
recorded the references declared for the first.
*/
BOOST_AUTO_TEST_CASE(start_provenance_is_recorded_for_the_solve_it_was_declared_for_alone)
{
    auto const dir = FreshDir("start_provenance_for_one_solve");
    SetGlobalSeed(42);
    auto sys = TwoQuadrics();
    ZD solver(sys);
    testing::SelectTheEndgame(solver, algorithm::Endgame::Cauchy);
    solver.DefaultSetup();
    solver.RecordTo(std::make_shared<records::RecordsDirectory>(dir));

    auto CameFrom = [&solver](std::string const& run_id)
    {
        for (auto const& line : solver.Records()->RunFile(run_id))
            if (std::string(line.at("kind").as_string()) == "path_table")
                return std::string(line.at("start_points_came_from").as_object().at("kind").as_string());
        return std::string("no path table");
    };

    std::vector<boost::json::object> refs;
    for (std::int64_t ii = 0; ii < 4; ++ii)
        refs.push_back({{"kind", "point_ref"}, {"run", "an earlier run"}, {"index", ii}});
    solver.SetRecordedStartProvenance(refs);
    auto const declared = solver.Solve();
    BOOST_CHECK_EQUAL(CameFrom(declared.RunId()), "point_refs");

    // a later solve, of another ask, declared nothing
    auto tracker_settings = solver.Get<tracking::TrackerConfig>();
    tracker_settings.path_truncation_threshold = 1e6;
    solver.Set(tracker_settings);
    auto const later = solver.Solve();
    BOOST_REQUIRE_NE(later.RunId(), declared.RunId());
    BOOST_CHECK_EQUAL(CameFrom(later.RunId()), "start_system");

    // one reference short of the paths
    refs.pop_back();
    solver.SetRecordedStartProvenance(refs);
    BOOST_CHECK_THROW(solver.Solve(), InvalidArgument);
}


// A path's row, as the paths file holds it: the names its first line gives, zipped with the values.
boost::json::object RowAsTheFileHoldsIt(algorithm::ZeroDimMetaData<complex_dbl> const& m)
{
    auto const names = records::PathRowFields<complex_dbl>();
    Vec<complex_dbl> const point = Vec<complex_dbl>::Zero(1);
    auto const values = records::EncodePathRow(m, point, point);
    BOOST_REQUIRE_EQUAL(names.size(), values.size());
    boost::json::object row;
    for (std::size_t ii = 0; ii < names.size(); ++ii)
        row[names[ii].as_string()] = values[ii];
    return row;
}

// A path's row holds what the path computed by itself, each field named by its stage, and nothing
// that needs the other paths or is worked out from the row: the midpath check's findings are in the
// run's file, and the endpoint's verdicts, the grouping into solutions and the endpoint in the user's
// coordinates are found again as a computed path's are.
BOOST_AUTO_TEST_CASE(a_path_row_holds_the_stages_the_path_computed_by_itself)
{
    std::set<std::string> names;
    for (auto const& name : records::PathRowFields<complex_dbl>())
        names.insert(std::string(name.as_string()));
    for (auto const* field : {"path_index", "status", "boundary_point", "endpoint", "time_seconds", "error_message",
                              "pre_endgame.success_code", "pre_endgame.success_code_number",
                              "pre_endgame.num_successful_steps", "pre_endgame.final_precision",
                              "pre_endgame.last_used_stepsize", "pre_endgame.latest_path_point",
                              "endgame.success_code", "endgame.cycle_number", "endgame.time_seconds"})
        BOOST_CHECK_MESSAGE(names.count(field) == 1, "a row has no field " << field);
    // what a stage passed through is an observer's matter, not a row's
    BOOST_CHECK_EQUAL(names.count("endgame.samples"), 0u);
    BOOST_CHECK_EQUAL(names.count("endgame.sample_times"), 0u);
    for (auto const& name : names)
    {
        BOOST_CHECK_MESSAGE(name.rfind("midpath.", 0) != 0 && name.rfind("endpoint.", 0) != 0
                            && name.rfind("solution.", 0) != 0, "a row has the field " << name);
        BOOST_CHECK_NE(name, "endpoint_user");
        BOOST_CHECK_NE(name, "final_time_used");
        BOOST_CHECK_NE(name, "crossing_unresolved");
    }
    // the same names for either number type
    BOOST_CHECK(records::PathRowFields<complex_dbl>() == records::PathRowFields<complex_mp>());
}

// A value that was not computed is NaN, and it reads back from a row as exactly
// std::numeric_limits<double>::quiet_NaN(), whatever the platform's C library prints for a NaN; an
// infinity keeps its sign, and so does a zero.  Every double field of a row that may hold one, in
// the metadata of either number type, and for doubles the complex fields and the points too.
template <typename ComplexT>
void CheckARowOfNaNsReadsBackBitForBit()
{
    double const nan = std::numeric_limits<double>::quiet_NaN();
    double const inf = std::numeric_limits<double>::infinity();
    algorithm::ZeroDimMetaData<ComplexT> m;
    m.path_index = 5;
    m.time_seconds = -0.0;
    m.pre_endgame.time_seconds = nan;
    m.pre_endgame.wall_clock_limit_seconds = -0.0;
    m.endgame.time_seconds = inf;
    m.endgame.condition_number_internal_coords = nan;
    m.endgame.condition_number_user_coords = nan;
    m.endgame.newton_residual = nan;
    m.endgame.function_residual = -inf;
    m.endgame.accuracy_estimate_internal_coords = nan;
    m.endgame.accuracy_estimate_user_coords = -0.0;
    m.endgame.singular_values_user_coords = Vec<NumErrorT>(3);
    m.endgame.singular_values_user_coords << nan, -0.0, inf;
    m.endgame.singular_values_internal_coords = Vec<NumErrorT>(2);
    m.endgame.singular_values_internal_coords << nan, nan;
    Vec<ComplexT> point = Vec<ComplexT>::Zero(2);
    if constexpr (std::is_same<ComplexT, complex_dbl>::value)
    {
        m.pre_endgame.last_used_stepsize = nan;
        m.pre_endgame.latest_time_used = complex_dbl(nan, -0.0);
        m.pre_endgame.time_of_first_prec_increase = complex_dbl(-0.0, nan);
        m.endgame.latest_time_used = complex_dbl(inf, nan);
        m.endgame.latest_path_point = Vec<complex_dbl>(2);
        m.endgame.latest_path_point << complex_dbl(nan, nan), complex_dbl(-0.0, -inf);
        point << complex_dbl(nan, -0.0), complex_dbl(-0.0, nan);
    }

    auto const names = records::PathRowFields<ComplexT>();
    auto const values = records::EncodePathRow(m, point, point);
    BOOST_REQUIRE_EQUAL(names.size(), values.size());
    boost::json::object row;
    for (std::size_t ii = 0; ii < names.size(); ++ii)
        row[names[ii].as_string()] = values[ii];
    BOOST_CHECK_EQUAL(std::string(row.at("endgame.condition_number_user_coords").as_string()), "nan");
    BOOST_CHECK_EQUAL(std::string(row.at("endgame.function_residual").as_string()), "-inf");
    BOOST_CHECK_EQUAL(std::string(row.at("endgame.accuracy_estimate_user_coords").as_string()), "-0");

    // through the text of the file, as a recall reads it
    auto const read_back = records::DecodePathRow<ComplexT>(boost::json::parse(boost::json::serialize(row)).as_object());
    test::CheckSameInEveryField("the row of NaNs", m.pre_endgame, read_back.metadata.pre_endgame);
    test::CheckSameInEveryField("the row of NaNs", m.endgame, read_back.metadata.endgame);
    BOOST_CHECK(test::IsSameBitForBit(m.time_seconds, read_back.metadata.time_seconds));
    if constexpr (std::is_same<ComplexT, complex_dbl>::value)
    {
        BOOST_CHECK(test::IsSameBitForBit(point, read_back.boundary_point));
        BOOST_CHECK(test::IsSameBitForBit(point, read_back.endpoint));
    }
}

BOOST_AUTO_TEST_CASE(a_row_of_nans_infinities_and_negative_zeros_reads_back_bit_for_bit)
{
    DefaultPrecision(30);
    CheckARowOfNaNsReadsBackBitForBit<complex_dbl>();
    CheckARowOfNaNsReadsBackBitForBit<complex_mp>();
}

// ADR-0069: each accuracy estimate is recorded under a name that says its coordinates.
BOOST_AUTO_TEST_CASE(the_accuracy_estimates_are_recorded_under_names_that_say_their_coordinates)
{
    algorithm::ZeroDimMetaData<complex_dbl> m;
    m.path_index = 3;
    m.endgame.accuracy_estimate_internal_coords = 3.5e-12;
    m.endgame.accuracy_estimate_user_coords = 7.25e-8;

    auto const row = RowAsTheFileHoldsIt(m);
    BOOST_REQUIRE(row.if_contains("endgame.accuracy_estimate_internal_coords"));
    BOOST_REQUIRE(row.if_contains("endgame.accuracy_estimate_user_coords"));
    BOOST_CHECK(!row.if_contains("endgame.accuracy_estimate"));         // the bare name is not written

    auto const decoded = records::DecodePathRow<complex_dbl>(row).metadata;
    BOOST_CHECK_EQUAL(decoded.endgame.accuracy_estimate_internal_coords, 3.5e-12);
    BOOST_CHECK_EQUAL(decoded.endgame.accuracy_estimate_user_coords, 7.25e-8);
}

// b2#536: a path's row holds a cycle number only when the endgame estimated one.
BOOST_AUTO_TEST_CASE(a_path_row_holds_a_cycle_number_only_when_the_endgame_estimated_one)
{
    algorithm::ZeroDimMetaData<complex_dbl> m;
    m.path_index = 3;

    m.endgame.cycle_number = 3;
    auto const with_one = RowAsTheFileHoldsIt(m);
    BOOST_CHECK_EQUAL(with_one.at("endgame.cycle_number").to_number<std::int64_t>(), 3);
    BOOST_CHECK(records::DecodePathRow<complex_dbl>(with_one).metadata.endgame.cycle_number == 3u);

    m.endgame.cycle_number = std::nullopt;
    auto const with_none = RowAsTheFileHoldsIt(m);
    BOOST_CHECK(with_none.at("endgame.cycle_number").is_null());
    BOOST_CHECK(!records::DecodePathRow<complex_dbl>(with_none).metadata.endgame.cycle_number);
}

// A row that lacks a field is refused, with a message that names it.
BOOST_AUTO_TEST_CASE(a_path_row_that_lacks_a_field_is_refused)
{
    auto row = RowAsTheFileHoldsIt(algorithm::ZeroDimMetaData<complex_dbl>{});
    row.erase("endgame.cycle_number");
    BOOST_CHECK_EXCEPTION(records::DecodePathRow<complex_dbl>(row), ParseError,
                          [](ParseError const& e){ return std::string(e.what()).find("cycle_number") != std::string::npos; });
}

// The same result travels between ranks of a distributed solve; its cycle number, or the absence
// of one, arrives as it left.
BOOST_AUTO_TEST_CASE(a_path_result_carries_its_cycle_number_or_its_absence_between_ranks)
{
    for (std::optional<unsigned> const sent : {std::optional<unsigned>(4), std::optional<unsigned>()})
    {
        parallel::FullPathResult<complex_dbl> result;
        result.path_index = 5;
        result.cycle_number = sent;

        std::stringstream wire;
        {
            boost::archive::text_oarchive out(wire);
            out << result;
        }
        parallel::FullPathResult<complex_dbl> received;
        received.cycle_number = 9;                  // overwritten, whether a value arrives or not
        {
            boost::archive::text_iarchive in(wire);
            in >> received;
        }
        BOOST_CHECK(received.cycle_number == sent);
    }
}

BOOST_AUTO_TEST_SUITE_END()


// ---- a recalled solve gives back what was computed, bit for bit ----

BOOST_AUTO_TEST_SUITE(a_recalled_solve_equals_the_computed_one, * boost::unit_test::label("ambient_threads"))

// {x*y - 1, x^2 - 1}: two finite roots, and two paths that go to infinity
System TwoFiniteRootsAndTwoAtInfinity()
{
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System sys;
    sys.AddFunction(x * y - 1);
    sys.AddFunction(pow(x, 2) - 1);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}

/**
A solve asked twice of one records directory: the first computes every path, the second recalls
every one.  Its paths succeed, diverge and fail: the endgames abandon a path whose size passes 100,
which the two paths to infinity do, and path 0 is given three steps, too few to reach the endgame
boundary.
*/
template <typename TrackerT>
struct SolvedAndRecalled
{
    using SolverT = algorithm::ZeroDimSolver<TrackerT, System>;   ///< The solver.

    typename SolverT::ResultT computed;   ///< What the first solve returned.
    typename SolverT::ResultT recalled;   ///< What the second returned.

    SolvedAndRecalled(fs::path const& dir, algorithm::Endgame endgame)
    {
        auto solve = [&]
        {
            SetGlobalSeed(2027);   // the same script again: the same seed, so the same ask (ADR-0130)
            auto sys = TwoFiniteRootsAndTwoAtInfinity();
            SolverT zd(sys);
            testing::SelectTheEndgame(zd, endgame);
            zd.DefaultSetup();
            auto security = zd.template Get<endgame::SecurityConfig>();
            security.max_norm = 100;
            zd.Set(security);
            zd.RecordTo(std::make_shared<records::RecordsDirectory>(dir));

            algorithm::SettingsForSomePaths too_few_steps;
            too_few_steps.paths = {0};
            auto stepping = zd.template Get<tracking::SteppingConfig>();
            stepping.max_num_steps = 3;
            stepping.max_step_size = mpq_rational(1, 2);
            too_few_steps.stepping = stepping;
            return zd.Solve({too_few_steps});
        };
        computed = solve();
        recalled = solve();
    }
};

using TrackersToRecord = boost::mpl::vector<tracking::DoublePrecisionTracker, tracking::AMPTracker>;

BOOST_AUTO_TEST_CASE_TEMPLATE(every_field_of_every_path_reads_back_as_it_was_computed, TrackerT, TrackersToRecord)
{
    for (auto const endgame : {algorithm::Endgame::PowerSeries, algorithm::Endgame::Cauchy, algorithm::Endgame::None})
    {
        BOOST_TEST_CONTEXT("endgame " << static_cast<int>(endgame))
        {
            auto const dir = FreshDir(std::string("recalled_equals_computed_")
                                      + (tracking::TrackerTraits<TrackerT>::IsAdaptivePrec ? "adaptive_" : "double_")
                                      + std::to_string(static_cast<int>(endgame)));
            SolvedAndRecalled<TrackerT> solved(dir, endgame);
            BOOST_REQUIRE_EQUAL(solved.computed.NumPathsRecalled(), 0u);
            BOOST_REQUIRE_EQUAL(solved.recalled.NumPathsRecalled(), 4u);
            BOOST_REQUIRE_EQUAL(solved.recalled.RunId(), solved.computed.RunId());

            // the paths end each of the three ways
            std::map<std::string, unsigned> by_status;
            for (auto const& metadata : solved.computed.PathMetadata())
                ++by_status[records::CoarsePathStatus(metadata.endgame.success_code)];
            BOOST_CHECK_GE(by_status["success"], 1u);
            BOOST_CHECK_GE(by_status["failed"], 1u);
            if (endgame != algorithm::Endgame::None)   // the endgame that is off watches no size
                BOOST_CHECK_GE(by_status["diverged"], 1u);

            test::CheckRecalledEqualsComputed(solved.computed, solved.recalled);
        }
    }
}

BOOST_AUTO_TEST_SUITE_END()


// ---- a path's metadata as exact JSON, and back (bertiniteam/b2#521) ----

BOOST_AUTO_TEST_SUITE(path_metadata_json, * boost::unit_test::label("ambient_threads"))

BOOST_AUTO_TEST_CASE(a_solves_metadata_reads_back_equal_in_every_field)
{
    SetGlobalSeed(42);
    auto sys = TwoQuadrics();
    ZD solver(sys);
    testing::SelectTheEndgame(solver, algorithm::Endgame::Cauchy);
    solver.DefaultSetup();
    auto const result = solver.Solve();

    BOOST_REQUIRE_EQUAL(result.NumPaths(), 4u);
    for (auto const& path : result.Paths())
    {
        auto m = path.Metadata();   // a copy: operator== is not const
        auto const text = records::ZeroDimMetaDataToJson(m);
        auto metadata_loaded = records::ZeroDimMetaDataFromJson<complex_dbl>(text);
        BOOST_CHECK(metadata_loaded == m);
        // the times in seconds are not part of ==
        BOOST_CHECK_EQUAL(metadata_loaded.time_seconds, m.time_seconds);
        BOOST_CHECK_EQUAL(metadata_loaded.pre_endgame.time_seconds, m.pre_endgame.time_seconds);
        BOOST_CHECK_EQUAL(metadata_loaded.endgame.time_seconds, m.endgame.time_seconds);
        BOOST_CHECK_EQUAL(records::ZeroDimMetaDataToJson(metadata_loaded), text);
    }
}

BOOST_AUTO_TEST_CASE(the_metadata_text_holds_each_stage_under_its_name)
{
    algorithm::ZeroDimMetaData<complex_dbl> m{};
    m.path_index = 5;
    m.pre_endgame.success_code = SuccessCode::Success;
    m.endgame.success_code = SuccessCode::Success;
    m.endpoint.is_real = true;
    m.solution.multiplicity = 2;
    auto const object = records::EncodeZeroDimMetaData(m);

    BOOST_CHECK_EQUAL(object.at("format").as_string(), "b2meta/2");
    for (auto const* stage : {"pre_endgame", "midpath", "endgame", "endpoint", "solution"})
        BOOST_CHECK_MESSAGE(object.at(stage).is_object(), stage << " is not an object");
    BOOST_CHECK_EQUAL(object.at("pre_endgame").at("success_code").as_string(), "Success");
    BOOST_CHECK(object.at("endpoint").at("is_real").as_bool());
    BOOST_CHECK(!object.at("endpoint").at("is_finite").as_bool());
    BOOST_CHECK_EQUAL(object.at("solution").at("multiplicity").as_int64(), 2);
    BOOST_CHECK(!object.at("solution").at("is_singular").as_bool());

    // what an endpoint says about itself is in the endpoint's object, and only there
    for (auto const* fact : {"is_finite", "is_real", "is_nonsolution"})
        BOOST_CHECK_MESSAGE(!object.at("solution").as_object().if_contains(fact), fact << " is in the solution's object");
}

BOOST_AUTO_TEST_CASE(multiprecision_metadata_reads_back_at_its_own_precision)
{
    DefaultPrecision(30);
    auto at_60 = [](char const* re, char const* im)
    {
        complex_mp z(real_mp(re, 60), real_mp(im, 60));
        z.precision(60);
        return z;
    };

    algorithm::ZeroDimMetaData<complex_mp> m;
    m.path_index = 7;
    m.time_seconds = 0.013671875;

    m.pre_endgame.success_code = SuccessCode::Success;
    m.pre_endgame.num_successful_steps = 17;
    m.pre_endgame.num_failed_steps = 2;
    m.pre_endgame.precision_changed = true;
    m.pre_endgame.time_of_first_prec_increase = at_60("0.123456789012345678901234567890123456789012345678901234567", "-0.25");
    m.pre_endgame.max_precision_used = 40;
    m.pre_endgame.final_precision = 40;
    m.pre_endgame.last_used_stepsize = real_mp("0.0123456789012345678901234567890123456789012345678901", 60);
    m.pre_endgame.last_used_stepsize.precision(60);
    m.pre_endgame.latest_time_used = at_60("0.1", "0");
    m.pre_endgame.time_seconds = 0.0078125;
    m.pre_endgame.wall_clock_limit_seconds = 2.5;

    m.midpath.crossing_detected = true;
    m.midpath.num_times_tracked_again = 2;
    m.midpath.crossing_unresolved = true;

    m.endgame.success_code = SuccessCode::CycleNumTooHigh;
    m.endgame.condition_number_internal_coords = 144181.98972868928;
    m.endgame.condition_number_user_coords = 37518.546875;
    m.endgame.singular_values_user_coords = Vec<double>(2);
    m.endgame.singular_values_user_coords << 600.25, 0.015998840332031250;
    m.endgame.singular_values_internal_coords = Vec<double>(2);
    m.endgame.singular_values_internal_coords << 3.25, 1.5e-9;
    m.endgame.newton_residual = 2.5e-31;
    m.endgame.function_residual = 6.5e-29;
    m.endgame.accuracy_estimate_internal_coords = 1.990268618987469e-12;
    m.endgame.accuracy_estimate_user_coords = 7.25e-8;
    m.endgame.cycle_number = 2;
    m.endgame.precision_digits = 60;
    m.endgame.accuracy_digits = 11;
    m.endgame.latest_time_used = at_60("0.0625", "0");
    m.endgame.latest_path_point = Vec<complex_mp>(2);
    m.endgame.latest_path_point(0) = m.pre_endgame.time_of_first_prec_increase;
    m.endgame.latest_path_point(1) = at_60("1.75", "3.0e-41");
    m.endgame.num_successful_steps = 4;
    m.endgame.num_failed_steps = 1;
    m.endgame.precision_changed = true;
    m.endgame.time_of_first_prec_increase = at_60("0.05", "0.0125");
    m.endgame.max_precision_used = 60;
    m.endgame.time_seconds = 0.005859375;

    m.endpoint.is_finite = true;
    m.endpoint.is_real = true;
    m.endpoint.is_nonsolution = true;

    m.solution.multiplicity = 3;
    m.solution.is_solution_representative = false;
    m.solution.is_singular = true;

    auto metadata_loaded =
        records::ZeroDimMetaDataFromJson<complex_mp>(records::ZeroDimMetaDataToJson(m));
    BOOST_CHECK(metadata_loaded == m);
    BOOST_CHECK_EQUAL(metadata_loaded.time_seconds, m.time_seconds);
    BOOST_CHECK_EQUAL(metadata_loaded.pre_endgame.time_seconds, m.pre_endgame.time_seconds);
    BOOST_CHECK_EQUAL(metadata_loaded.endgame.time_seconds, m.endgame.time_seconds);
    BOOST_CHECK_EQUAL(metadata_loaded.pre_endgame.time_of_first_prec_increase.precision(), 60u);
    BOOST_CHECK_EQUAL(metadata_loaded.pre_endgame.last_used_stepsize.precision(), 60u);
    BOOST_CHECK_EQUAL(metadata_loaded.pre_endgame.last_used_stepsize.str(0, std::ios::scientific),
                      m.pre_endgame.last_used_stepsize.str(0, std::ios::scientific));
    BOOST_CHECK_EQUAL(metadata_loaded.endgame.latest_path_point(0).real().str(0, std::ios::scientific),
                      m.endgame.latest_path_point(0).real().str(0, std::ios::scientific));
    BOOST_CHECK_EQUAL(metadata_loaded.endgame.latest_path_point(1).precision(), 60u);
}

BOOST_AUTO_TEST_CASE(metadata_without_a_cycle_number_reads_back_without_one)
{
    algorithm::ZeroDimMetaData<complex_dbl> m{};
    m.path_index = 2;
    m.endgame.success_code = SuccessCode::SecurityMaxNormReached;
    auto const object = records::EncodeZeroDimMetaData(m);
    BOOST_REQUIRE(object.at("endgame").as_object().if_contains("cycle_number"));
    BOOST_CHECK(object.at("endgame").at("cycle_number").is_null());
    BOOST_CHECK(!object.if_contains("solution_index"));
    auto const loaded = records::ZeroDimMetaDataFromJson<complex_dbl>(records::ZeroDimMetaDataToJson(m));
    BOOST_CHECK(!loaded.endgame.cycle_number);
    // nor a condition number in the user's coordinates (b2#653): NaN, written and read back as NaN
    BOOST_CHECK(std::isnan(loaded.endgame.condition_number_user_coords));
    BOOST_CHECK(m == loaded);
}

BOOST_AUTO_TEST_CASE(text_that_is_not_such_metadata_is_refused)
{
    algorithm::ZeroDimMetaData<complex_dbl> m{};
    m.path_index = 1;
    m.endgame.time_of_first_prec_increase = complex_dbl(0.5, 0);
    m.endgame.condition_number_internal_coords = 4.5;
    m.endgame.newton_residual = 1.5e-15;
    m.endgame.latest_time_used = complex_dbl(0, 0);
    m.endgame.accuracy_estimate_internal_coords = 2.5e-13;
    m.endgame.accuracy_estimate_user_coords = 2.5e-13;
    m.endgame.cycle_number = 1;
    m.endgame.function_residual = 3.5e-16;
    auto const object = records::EncodeZeroDimMetaData(m);

    auto with = [&object](char const* key, boost::json::value value) {
        auto changed = object;
        changed[key] = std::move(value);
        return boost::json::serialize(changed);
    };
    auto without = [&object](char const* key) {
        auto changed = object;
        changed.erase(key);
        return boost::json::serialize(changed);
    };
    auto with_in = [&object](char const* stage, char const* key, boost::json::value value) {
        auto changed = object;
        changed[stage].as_object()[key] = std::move(value);
        return boost::json::serialize(changed);
    };
    auto without_in = [&object](char const* stage, char const* key) {
        auto changed = object;
        changed[stage].as_object().erase(key);
        return boost::json::serialize(changed);
    };

    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>("not json"), bertini::ParseError);
    // the format of the metadata before it was split by stage is not read, nor one not yet written
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>(with("format", "b2meta/1")),
                      bertini::ParseError);
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>(with("format", "b2meta/3")),
                      bertini::ParseError);
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_mp>(boost::json::serialize(object)),
                      bertini::ParseError);
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>(without("endgame")),
                      bertini::ParseError);
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>(with("midpath", "none")),
                      bertini::ParseError);
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>(without_in("endgame", "cycle_number")),
                      bertini::ParseError);
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>(with_in("endgame", "cycle_number", "two")),
                      bertini::ParseError);
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>(with_in("endpoint", "is_real", "yes")),
                      bertini::ParseError);
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>(without("endpoint")),
                      bertini::ParseError);
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>(without_in("endpoint", "is_finite")),
                      bertini::ParseError);
    BOOST_CHECK_THROW(records::ZeroDimMetaDataFromJson<complex_dbl>(
                          with_in("endgame", "success_code", "Succeeded")),
                      bertini::ParseError);
}


// Checks that every real field of a path's metadata that was not computed is NaN.
template <typename ComplexT>
void CheckNothingIsComputed(algorithm::ZeroDimMetaData<ComplexT> const& m)
{
    using std::isnan;
    BOOST_CHECK(isnan(m.pre_endgame.last_used_stepsize));
    BOOST_CHECK(isnan(m.endgame.condition_number_internal_coords));
    BOOST_CHECK(isnan(m.endgame.condition_number_user_coords));
    BOOST_CHECK(isnan(m.endgame.newton_residual));
    BOOST_CHECK(isnan(m.endgame.function_residual));
    BOOST_CHECK(isnan(m.endgame.accuracy_estimate_internal_coords));
    BOOST_CHECK(isnan(m.endgame.accuracy_estimate_user_coords));
}

// Metadata no path wrote reads back from its text, from a path's row and from what a rank sends,
// NaN for NaN and equal to itself.
template <typename ComplexT>
void CheckNotComputedReadsBack(std::string const& which)
{
    BOOST_TEST_CONTEXT(which)
    {
        algorithm::ZeroDimMetaData<ComplexT> m;
        m.path_index = 2;
        CheckNothingIsComputed(m);
        BOOST_CHECK(m == m);

        auto const from_text = records::ZeroDimMetaDataFromJson<ComplexT>(records::ZeroDimMetaDataToJson(m));
        CheckNothingIsComputed(from_text);
        BOOST_CHECK(from_text == m);

        auto const names = records::PathRowFields<ComplexT>();
        Vec<ComplexT> const point = Vec<ComplexT>::Zero(1);
        auto const values = records::EncodePathRow(m, point, point);
        BOOST_REQUIRE_EQUAL(names.size(), values.size());
        boost::json::object row;
        for (std::size_t ii = 0; ii < names.size(); ++ii)
            row[names[ii].as_string()] = values[ii];
        auto const from_row = records::DecodePathRow<ComplexT>(row).metadata;
        CheckNothingIsComputed(from_row);
        BOOST_CHECK(from_row == m);
        BOOST_CHECK_EQUAL(bertini::Precision(from_row.pre_endgame.last_used_stepsize),
                          bertini::Precision(m.pre_endgame.last_used_stepsize));

        parallel::FullPathResult<ComplexT> sent;
        std::stringstream wire;
        {
            boost::archive::text_oarchive out(wire);
            out << sent;
        }
        parallel::FullPathResult<ComplexT> received;
        received.function_residual = received.newton_residual = received.condition_number_internal_coords = 1;
        received.accuracy_estimate_internal_coords = received.accuracy_estimate_user_coords = 1;
        received.boundary_stepsize = 1;
        {
            boost::archive::text_iarchive in(wire);
            in >> received;
        }
        using std::isnan;
        BOOST_CHECK(isnan(received.boundary_stepsize));
        BOOST_CHECK(isnan(received.function_residual));
        BOOST_CHECK(isnan(received.condition_number_internal_coords));
        BOOST_CHECK(isnan(received.newton_residual));
        BOOST_CHECK(isnan(received.accuracy_estimate_internal_coords));
        BOOST_CHECK(isnan(received.accuracy_estimate_user_coords));
    }
}

/**
A value a path's metadata holds that was not computed is NaN, never 0, and it reads back as NaN:
from the metadata's text, from a path's row, in double and in multiple precision, and from what a
rank of a solve on a group sends; and two metadata that computed nothing are equal (b2#699).
*/
BOOST_AUTO_TEST_CASE(a_value_that_was_not_computed_is_nan_and_reads_back_as_nan)
{
    CheckNotComputedReadsBack<complex_dbl>("double precision");
    DefaultPrecision(30);
    CheckNotComputedReadsBack<complex_mp>("multiple precision");
}

/**
A path whose endgame did not succeed reports NaN for its residuals, its accuracy estimates and its
condition numbers, which it did not compute (b2#699).  It reported 0 for all but the condition
number in the user's coordinates, and a residual of 0 reads as a perfect one.
*/
BOOST_AUTO_TEST_CASE(a_path_whose_endgame_failed_reports_nan_for_what_it_did_not_compute)
{
    DefaultPrecision(30);
    SetGlobalSeed(42);
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System singular;       // a double root at (1, 1), and roots at infinity
    singular.AddFunction(pow(x - 1, 2) * (x + 2));
    singular.AddFunction(x * y - 1);
    singular.AddVariableGroup(VariableGroup{x, y});
    ZD solver(singular);
    testing::SelectTheEndgame(solver, algorithm::Endgame::PowerSeries);
    solver.DefaultSetup();
    auto const result = solver.Solve();

    unsigned num_failed = 0;
    for (auto const& path : result.Paths())
    {
        auto const& m = path.Metadata();
        if (m.endgame.success_code == SuccessCode::Success)
            continue;
        ++num_failed;
        BOOST_TEST_CONTEXT("path " << path.Index())
        {
            using std::isnan;
            BOOST_CHECK(isnan(m.endgame.condition_number_internal_coords));
            BOOST_CHECK(isnan(m.endgame.condition_number_user_coords));
            BOOST_CHECK(isnan(m.endgame.newton_residual));
            BOOST_CHECK(isnan(m.endgame.function_residual));
            BOOST_CHECK(isnan(m.endgame.accuracy_estimate_internal_coords));
            BOOST_CHECK(isnan(m.endgame.accuracy_estimate_user_coords));
        }
    }
    BOOST_CHECK_GT(num_failed, 0u);   // the premise
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace zero_dim_records_tests
