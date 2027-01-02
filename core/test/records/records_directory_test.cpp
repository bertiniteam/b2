//This file is part of Bertini 2.
//
//records_directory_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//records_directory_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with records_directory_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file Tests for the C++ structured records directory (b2rec/2, ADR-0045): ports of
the Python pilot's ledger tests, plus the cross-implementation bridge — this suite
WRITES an example directory (into the ctest working directory) that the Python
prototype's cross-impl test reads, and READS one the prototype writes when present.
*/

#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <string>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>

#include <boost/test/unit_test.hpp>
#include <boost/json.hpp>

#include "bertini2/common/error.hpp"
#include "bertini2/records/records_directory.hpp"
#include "bertini2/detail/sha256.hpp"
#include "bertini2/io/json_writer.hpp"

#include "test/utility/scratch_dir.hpp"

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace records_directory_test_tests {

using bertini::records::RecordsDirectory;
namespace json = boost::json;
namespace fs = std::filesystem;


fs::path FreshDir(std::string const& name)
{
    auto path = bertini::test::ScratchRoot() / ("b2_outdir_test_" + name);
    fs::remove_all(path);
    return path;
}


BOOST_AUTO_TEST_SUITE(records_directory)

BOOST_AUTO_TEST_CASE(construction_writes_the_self_documenting_readme)
{
    auto dir = FreshDir("readme");
    RecordsDirectory out(dir);
    BOOST_CHECK(fs::exists(dir / "README.txt"));
    std::ifstream readme(dir / "README.txt");
    std::string text((std::istreambuf_iterator<char>(readme)), std::istreambuf_iterator<char>());
    BOOST_CHECK(text.find("record schema b2rec/2") != std::string::npos);
    BOOST_CHECK(text.find("free to delete") != std::string::npos);
    BOOST_CHECK(fs::is_directory(dir / "runs"));
    BOOST_CHECK(!fs::exists(dir / "results"));
    BOOST_CHECK(text.find(bertini::records::LinesDescriptionFileName) != std::string::npos);

    // what every line of a run's file says, once for the directory, in plain JSON
    std::ifstream lines_file(dir / bertini::records::LinesDescriptionFileName);
    std::string const lines_text((std::istreambuf_iterator<char>(lines_file)), std::istreambuf_iterator<char>());
    auto const lines = json::parse(lines_text).as_object();
    BOOST_CHECK_EQUAL(std::string(lines.at("schema").as_string()), "b2rec/2");
    for (char const* kind : {"header", "path_table", "midpath", "answers", "target", "fields", "paths_file_row"})
        BOOST_CHECK_MESSAGE(lines.contains(kind), "the description has no " << kind);
    BOOST_CHECK(lines.at("header").as_object().at("fields").as_object().contains("lines_described_in"));
}

BOOST_AUTO_TEST_CASE(definitions_are_idempotent_and_self_verifying)
{
    auto const dir = FreshDir("defs");
    RecordsDirectory out(dir);
    auto const id1 = out.PutDefinition("hello records", "givens");
    auto const id2 = out.PutDefinition("hello records", "givens");
    BOOST_CHECK_EQUAL(id1, id2);
    BOOST_CHECK_EQUAL(out.GetDefinition(id1), "hello records");
    BOOST_CHECK_EQUAL(id1, bertini::detail::Sha256("hello records").Hex());

    auto const ext = out.PutDefinition("a rendering", "systems", std::string(64, 'a'));
    BOOST_CHECK_EQUAL(ext, std::string(64, 'a'));
    BOOST_CHECK(out.HasDefinition(ext));

    // layout: kind folder for the human, two-hex shard for scale, and the filename
    // carries kind + FULL digest + an honest extension (no concatenation to recover
    // the digest, and the file says what it is even away from its folder)
    BOOST_CHECK(fs::exists(dir / "definitions" / "givens" / id1.substr(0, 2)
                           / ("given-" + id1 + ".txt")));
    BOOST_CHECK(fs::exists(dir / "definitions" / "systems" / "aa"
                           / ("system-" + std::string(64, 'a') + ".txt")));
    auto const jid = out.PutDefinition("{\"kind\":\"probe\"}", "givens");
    BOOST_CHECK(fs::exists(dir / "definitions" / "givens" / jid.substr(0, 2)
                           / ("given-" + jid + ".json")));
    // a role label weaves into the filename (presentation only; same resolution)
    auto const lid = out.PutDefinition("my input file", "givens", std::nullopt, "cli_input");
    BOOST_CHECK(fs::exists(dir / "definitions" / "givens" / lid.substr(0, 2)
                           / ("given-cli_input-" + lid + ".txt")));
    BOOST_CHECK_EQUAL(out.GetDefinition(lid), "my input file");
    // a file of start points holds a run's whole set of them, and its name says so
    auto const sid = out.PutDefinition("{\"points\":[]}", "start_points");
    BOOST_CHECK(fs::exists(dir / "definitions" / "start_points" / sid.substr(0, 2)
                           / ("start_points-" + sid + ".json")));
    auto const hid = out.PutDefinition("{\"family\":{}}", "parameter_homotopies");
    BOOST_CHECK(fs::exists(dir / "definitions" / "parameter_homotopies" / hid.substr(0, 2)
                           / ("parameter_homotopy-" + hid + ".json")));
    // ids resolve without the kind: readers follow bare ids from the records
    BOOST_CHECK_EQUAL(out.GetDefinition(ext), "a rendering");
}

BOOST_AUTO_TEST_CASE(append_scan_round_trips_in_one_date_named_session_file)
{
    auto dir = FreshDir("journal");
    RecordsDirectory out(dir);
    out.Append({{"kind", "run"}, {"run", "runA"}, {"num_paths", 1}});
    out.Append({{"kind", "track"}, {"run", "runA"}, {"index", 0}, {"status", "success"}});

    auto const records = out.Scan();
    BOOST_REQUIRE_EQUAL(records.size(), 2u);
    BOOST_CHECK_EQUAL(std::string(records[0].at("kind").as_string()), "run");
    BOOST_CHECK_EQUAL(std::string(records[1].at("kind").as_string()), "track");

    unsigned journal_count = 0;
    std::string name;
    for (auto const& entry : fs::directory_iterator(dir / "history"))
        if (entry.path().extension() == ".jsonl")
        {
            ++journal_count;
            name = entry.path().filename().string();
        }
    BOOST_CHECK_EQUAL(journal_count, 1u);
    BOOST_CHECK(name.size() > 8 && std::isdigit(name[0]));   // YYYYMMDD prefix
}

BOOST_AUTO_TEST_CASE(torn_final_line_is_tolerated_torn_interior_is_not)
{
    auto dir = FreshDir("torn");
    RecordsDirectory out(dir);
    out.Append({{"kind", "run"}, {"run", "runB"}});
    // simulate a kill mid-append
    fs::path journal;
    for (auto const& entry : fs::directory_iterator(dir / "history"))
        if (entry.path().extension() == ".jsonl")
            journal = entry.path();
    {
        std::ofstream torn(journal, std::ios::app);
        torn << "{\"kind\": \"track\", \"ind";
    }
    BOOST_CHECK_EQUAL(out.Scan().size(), 1u);   // torn tail invisible to replay

    // a torn INTERIOR line is real corruption
    auto dir2 = FreshDir("torn_interior");
    RecordsDirectory out2(dir2);
    {
        std::ofstream bad(dir2 / "history" / "20200101_000000-pid1.jsonl");
        bad << "{\"kind\": \"run\"\n{\"kind\": \"track\", \"index\": 0}\n";
    }
    BOOST_CHECK_THROW(out2.Scan(), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(unknown_record_kinds_are_preserved)
{
    RecordsDirectory out(FreshDir("openvocab"));
    out.Append({{"kind", "regen_start"}, {"level", 3}, {"whatever", "future"}});
    auto const records = out.Scan();
    BOOST_REQUIRE_EQUAL(records.size(), 1u);
    BOOST_CHECK_EQUAL(std::string(records[0].at("kind").as_string()), "regen_start");
    BOOST_CHECK_EQUAL(records[0].at("level").as_int64(), 3);
}

// The line that begins a paths file in these tests: rows of two fields.
json::object TwoFields(std::string const& run)
{
    return {{"kind", "fields"}, {"run", run}, {"rows", "path"}, {"fields", json::array{"path_index", "status"}}};
}

// The three truth stores separate concerns: history says what was asked, runs/ holds
// each run's record (the run's file, header first, and the paths file, the names of its
// fields first), definitions/ holds the inputs.  This exercises the runs store's whole contract.
BOOST_AUTO_TEST_CASE(a_run_is_two_self_describing_torn_tolerant_files)
{
    auto const dir = FreshDir("runs_store");
    RecordsDirectory out(dir);

    BOOST_CHECK(out.EnsureRunFile("abc123", {{"kind", "header"}, {"run", "abc123"}}));
    BOOST_CHECK(!out.EnsureRunFile("abc123", {{"kind", "header"}, {"run", "DUPLICATE"}}));  // idempotent
    out.AppendToRunFile("abc123", {{"kind", "midpath"}, {"run", "abc123"}, {"passed", true}});
    out.EnsurePathsFile("abc123", TwoFields("abc123"));
    out.EnsurePathsFile("abc123", {{"kind", "fields"}, {"fields", json::array{"other"}}});  // idempotent
    out.AppendPathRow("abc123", json::array{0, "success"});
    out.AppendPathRow("abc123", json::array{1, "diverged"});

    // sharded like definitions/: runs/<2 hex>/<run id>.jsonl and .paths.jsonl, named in one place
    BOOST_CHECK_EQUAL(RecordsDirectory::RunFileName("abc123"), "runs/ab/abc123.jsonl");
    BOOST_CHECK_EQUAL(RecordsDirectory::PathsFileName("abc123"), "runs/ab/abc123.paths.jsonl");
    auto const run_path = dir / "runs" / "ab" / "abc123.jsonl";
    auto const paths_path = dir / "runs" / "ab" / "abc123.paths.jsonl";
    BOOST_REQUIRE(fs::exists(run_path));
    BOOST_REQUIRE(fs::exists(paths_path));
    BOOST_CHECK(!fs::exists(dir / "results"));

    auto const lines = out.RunFile("abc123");
    BOOST_REQUIRE_EQUAL(lines.size(), 2u);
    BOOST_CHECK_EQUAL(std::string(lines[0].at("kind").as_string()), "header");
    BOOST_CHECK_EQUAL(std::string(lines[0].at("run").as_string()), "abc123");  // first header won
    BOOST_CHECK_EQUAL(std::string(lines[1].at("kind").as_string()), "midpath");

    // a row is the values alone, read back under the names the first line gives
    auto const rows = out.PathRows("abc123");
    BOOST_REQUIRE_EQUAL(rows.size(), 2u);
    BOOST_CHECK_EQUAL(rows[0].at("path_index").as_int64(), 0);
    BOOST_CHECK_EQUAL(std::string(rows[1].at("status").as_string()), "diverged");
    {
        std::ifstream in(paths_path);
        std::string first, second;
        std::getline(in, first);
        std::getline(in, second);
        BOOST_CHECK_EQUAL(second, "[0,\"success\"]");
    }

    // a torn final line (kill mid-append) in either file is invisible to replay
    {
        std::ofstream torn(run_path, std::ios::app);
        torn << "{\"kind\": \"midpath\", \"pas";
    }
    {
        std::ofstream torn(paths_path, std::ios::app);
        torn << "[2, \"succ";
    }
    BOOST_CHECK_EQUAL(out.RunFile("abc123").size(), 2u);
    BOOST_CHECK_EQUAL(out.PathRows("abc123").size(), 2u);

    // nothing recorded for a run reads as empty, not an error
    BOOST_CHECK(out.RunFile("beef00").empty());
    BOOST_CHECK(out.PathRows("beef00").empty());

    // hostile run ids are refused outright: they become filesystem paths
    BOOST_CHECK_THROW(out.AppendToRunFile("../../evil", {{"kind", "midpath"}}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(out.AppendPathRow("../../evil", json::array{0}), bertini::InvalidArgument);
    BOOST_CHECK_THROW(out.EnsureRunFile("ABC123", {}), bertini::InvalidArgument);  // not lowercase hex
    BOOST_CHECK_THROW(out.EnsurePathsFile("ABC123", {}), bertini::InvalidArgument);
    BOOST_CHECK(out.RunFile("../../../etc/passwd").empty());
    BOOST_CHECK(out.PathRows("../../../etc/passwd").empty());
}

// A row that does not hold one value for each field, or a paths file that does not begin with
// its fields, is refused: the names and the values would not match.
BOOST_AUTO_TEST_CASE(a_paths_file_whose_rows_do_not_match_its_fields_is_refused)
{
    RecordsDirectory out(FreshDir("rows_that_do_not_match"));
    out.EnsurePathsFile("abc123", TwoFields("abc123"));
    out.AppendPathRow("abc123", json::array{0, "success", "and one more"});
    out.AppendPathRow("abc123", json::array{1, "success"});
    BOOST_CHECK_THROW(out.PathRows("abc123"), bertini::ParseError);

    out.EnsurePathsFile("abc124", {{"kind", "fields"}});
    out.AppendPathRow("abc124", json::array{0, "success"});
    BOOST_CHECK_THROW(out.PathRows("abc124"), bertini::ParseError);
}

// A directory written in the record format b2rec/1 is refused, for writing and for reading, with a
// sentence that names the versions that read it; one that says nothing of its format is new.
BOOST_AUTO_TEST_CASE(a_directory_of_another_record_format_is_refused)
{
    auto const by_its_readme = FreshDir("b2rec1_readme");
    fs::create_directories(by_its_readme);
    std::ofstream(by_its_readme / "README.txt")
        << "This directory is a structured records directory: the durable, self-contained\n"
           "record of numerical algebraic geometry computations (polynomial-system solves by\n"
           "homotopy continuation).  Written by bertini2 (record schema b2rec/1; full spec:\n";
    BOOST_CHECK_EXCEPTION(RecordsDirectory{by_its_readme}, bertini::InvalidArgument,
        [](bertini::InvalidArgument const& e){
            std::string const what = e.what();
            return what.find("b2rec/1") != std::string::npos && what.find("3.x and 4.x") != std::string::npos;
        });
    BOOST_CHECK_THROW(RecordsDirectory::Shared(by_its_readme), bertini::InvalidArgument);
    BOOST_CHECK(!fs::exists(by_its_readme / "runs"));   // nothing was written into it

    // a b2rec/1 directory whose README was deleted still has its results/ folder
    auto const by_its_results = FreshDir("b2rec1_results");
    fs::create_directories(by_its_results / "results");
    BOOST_CHECK_THROW(RecordsDirectory{by_its_results}, bertini::InvalidArgument);

    // a format this build does not know is refused too
    auto const newer = FreshDir("b2rec9");
    fs::create_directories(newer);
    std::ofstream(newer / "README.txt") << "a structured records directory (record schema b2rec/9): ...\n";
    BOOST_CHECK_THROW(RecordsDirectory{newer}, bertini::InvalidArgument);

    // an existing folder that says nothing of its format is new, and becomes b2rec/2
    auto const plain = FreshDir("plain_folder");
    fs::create_directories(plain / "definitions");
    BOOST_CHECK_NO_THROW(RecordsDirectory{plain});
    BOOST_CHECK_NO_THROW(RecordsDirectory{plain});   // and opens again
    std::ifstream readme(plain / "README.txt");
    std::string first_line;
    std::getline(readme, first_line);
    BOOST_CHECK(first_line.find("record schema b2rec/2") != std::string::npos);
}

BOOST_AUTO_TEST_CASE(index_renders_from_history_and_runs)
{
    auto dir = FreshDir("views");
    RecordsDirectory out(dir);
    auto const target_id = out.PutDefinition(
        "function f;\nvariable_group x, y;\nf = x^2+4*y^2-4;\n", "systems");

    out.EnsureRunFile("abc123", {{"kind", "header"}, {"run", "abc123"}});
    out.EnsurePathsFile("abc123", TwoFields("abc123"));
    out.AppendPathRow("abc123", json::array{0, "success"});
    out.AppendPathRow("abc123", json::array{1, "failed"});
    out.Append({{"kind", "run"}, {"schema", "b2rec/2"}, {"when", "2026-07-03 10:00"},
                {"run", "abc123"}, {"op", "solve"}, {"target_digest", target_id},
                {"target_rendering", "function f;\nvariable_group x, y;\nf = x^2+4*y^2-4;\n"},
                {"num_paths", 2}});

    // recording a run does not build the view; asking for it does (ADR-0091)
    BOOST_CHECK(!fs::exists(dir / "INDEX.txt"));
    out.RefreshIndex();

    std::ifstream index(dir / "INDEX.txt");
    std::string index_text((std::istreambuf_iterator<char>(index)), std::istreambuf_iterator<char>());
    BOOST_CHECK(index_text.find("x^2+4*y^2-4") != std::string::npos);
    BOOST_CHECK(index_text.find("abc123") != std::string::npos);
    BOOST_CHECK(index_text.find("2/2 paths done (1 failed)") != std::string::npos);  // counted from the paths file

    // the retired monolith views never come back
    BOOST_CHECK(!fs::exists(dir / "results.json"));
    BOOST_CHECK(!fs::exists(dir / "RESULTS.txt"));
}

BOOST_AUTO_TEST_CASE(shared_is_one_instance_per_path_per_process)
{
    // a sweep attaching the ambient records to thousands of solvers must share ONE
    // writer (one session history file), not exhaust the per-second claim namespace
    auto dir = FreshDir("shared");
    auto a = RecordsDirectory::Shared(dir);
    auto b = RecordsDirectory::Shared(dir);
    BOOST_CHECK_EQUAL(a.get(), b.get());

    auto other = RecordsDirectory::Shared(FreshDir("shared_other"));
    BOOST_CHECK(a.get() != other.get());

    // many attaches, one session file
    for (int i = 0; i < 100; ++i)
        RecordsDirectory::Shared(dir)->Append({{"kind", "probe"}, {"i", i}});
    std::size_t session_files = 0;
    for (auto const& entry : fs::directory_iterator(dir / "history"))
        if (entry.path().extension() == ".jsonl")
            ++session_files;
    BOOST_CHECK_EQUAL(session_files, 1u);

    // held for the life of the process: releasing every reference keeps the instance
    auto const* const held = a.get();
    a.reset(); b.reset();
    BOOST_CHECK_EQUAL(RecordsDirectory::Shared(dir).get(), held);
}


std::size_t SessionFileCount(fs::path const& dir)
{
    std::size_t count = 0;
    for (auto const& entry : fs::directory_iterator(dir / "history"))
        if (entry.path().extension() == ".jsonl")
            ++count;
    return count;
}


BOOST_AUTO_TEST_CASE(a_sweep_that_releases_between_solves_keeps_one_session)
{
    // the parameter sweep case: each solve attaches, records, and lets go before the
    // next starts.  A weakly held instance died between solves, so every solve claimed
    // its own session file, and the 26th within one second found the claim namespace
    // exhausted ("could not claim a session history file").  30 > 25 names per second.
    auto const dir = FreshDir("sweep_releases");
    for (int solve = 0; solve < 30; ++solve)
    {
        auto records = RecordsDirectory::Shared(dir);
        records->Append({{"kind", "probe"}, {"solve", solve}});
    }
    BOOST_CHECK_EQUAL(SessionFileCount(dir), 1u);
    BOOST_CHECK_EQUAL(RecordsDirectory::Shared(dir)->Scan().size(), 30u);
}

BOOST_AUTO_TEST_CASE(a_relative_directory_is_one_session_from_its_first_solve)
{
    // the default ambient directory is the RELATIVE path "bertini_records", which does not
    // exist until the first solve creates it.  weakly_canonical leaves such a path as it
    // is, so the first attach was keyed "bertini_records" and every later one by the
    // absolute path: the first solve of every process got a session file to itself.
    auto const cwd = FreshDir("relative_cwd");
    fs::create_directories(cwd);
    bertini::test::ScopedCurrentPath in_cwd(cwd);
    auto const restore = in_cwd.Previous();

    RecordsDirectory::Shared("relative_records")->Append({{"kind", "probe"}, {"n", 1}});
    RecordsDirectory::Shared("relative_records")->Append({{"kind", "probe"}, {"n", 2}});
    BOOST_CHECK_EQUAL(SessionFileCount(cwd / "relative_records"), 1u);
    BOOST_CHECK(RecordsDirectory::Shared("relative_records")->Root().is_absolute());

    // the instance keeps its absolute path: a later chdir does not move its writes
    auto const held = RecordsDirectory::Shared("relative_records");
    in_cwd.Restore();
    held->Append({{"kind", "probe"}, {"n", 3}});
    BOOST_CHECK_EQUAL(RecordsDirectory::Shared(cwd / "relative_records").get(), held.get());
    BOOST_CHECK_EQUAL(held->Scan().size(), 3u);
    BOOST_CHECK(!fs::exists(restore / "relative_records"));
}

BOOST_AUTO_TEST_CASE(many_directories_hold_no_idle_file_handles)
{
    // instances live as long as the process, and a process may record into thousands of
    // directories (the python suite gives every test its own); once nobody is using an
    // instance, it must not keep its session and results files open
    auto const run = std::string("abcdef");
    int const dirs = 300;   // past macOS's default limit of 256 open files
    for (int i = 0; i < dirs; ++i)
    {
        auto out = RecordsDirectory::Shared(FreshDir("many_dirs_" + std::to_string(i)));
        out->Append({{"kind", "probe"}, {"i", i}});
        out->EnsureRunFile(run, {{"kind", "header"}, {"run", run}});
        out->EnsurePathsFile(run, TwoFields(run));
        out->AppendPathRow(run, json::array{0, "success"});
    }   // each lease ends here, closing that directory's files

#ifdef __linux__
    std::size_t open = 0;
    for (auto const& fd : fs::directory_iterator("/proc/self/fd"))
    {
        std::error_code ec;
        auto const target = fs::read_symlink(fd.path(), ec);
        if (!ec && target.string().find("b2_outdir_test_many_dirs_") != std::string::npos)
            ++open;
    }
    BOOST_CHECK_EQUAL(open, 0u);
#endif

    // and each directory still got exactly its own records
    {
        auto const out = RecordsDirectory::Shared(bertini::test::ScratchRoot() / "b2_outdir_test_many_dirs_7");
        BOOST_CHECK_EQUAL(out->Scan().size(), 1u);
        BOOST_CHECK_EQUAL(out->RunFile(run).size(), 1u);
        BOOST_CHECK_EQUAL(out->PathRows(run).size(), 1u);
    }
    for (int i = 0; i < dirs; ++i)
        fs::remove_all(bertini::test::ScratchRoot() / ("b2_outdir_test_many_dirs_" + std::to_string(i)));
}

BOOST_AUTO_TEST_CASE(a_finished_directory_can_be_deleted_while_the_process_lives)
{
    // Windows refuses to delete an open file.  Once the last solver using a directory lets
    // go, its files must be closed -- not at the next attach, which may never come -- or a
    // user cannot delete bertini_records until the process exits
    auto const dir = FreshDir("finished");
    auto const run = std::string("abc123");
    {
        auto const out = RecordsDirectory::Shared(dir);
        out->Append({{"kind", "probe"}, {"n", 1}});
        out->EnsureRunFile(run, {{"kind", "header"}, {"run", run}});
        out->AppendToRunFile(run, {{"kind", "midpath"}, {"run", run}});
        out->EnsurePathsFile(run, TwoFields(run));
        out->AppendPathRow(run, json::array{0, "success"});
    }
#ifdef __linux__
    // POSIX would delete open files anyway, so here the proof is that none are open
    std::size_t open = 0;
    for (auto const& fd : fs::directory_iterator("/proc/self/fd"))
    {
        std::error_code link_ec;
        auto const target = fs::read_symlink(fd.path(), link_ec);
        if (!link_ec && target.string().find("b2_outdir_test_finished") != std::string::npos)
            ++open;
    }
    BOOST_CHECK_EQUAL(open, 0u);
#endif
    std::error_code ec;
    fs::remove_all(dir, ec);
    BOOST_CHECK_MESSAGE(!ec, "could not delete a finished records directory: " << ec.message());
    BOOST_CHECK(!fs::exists(dir));
}

BOOST_AUTO_TEST_CASE(shared_replaces_an_instance_whose_directory_was_deleted)
{
    // the directory is deleted between solves (as FreshDir does, and as a user clearing
    // bertini_records does): the next attach must start over in a fresh skeleton
    auto const dir = FreshDir("deleted_dir");
    RecordsDirectory::Shared(dir)->Append({{"kind", "probe"}, {"n", 1}});

    fs::remove_all(dir);
    auto const second = RecordsDirectory::Shared(dir);
    BOOST_CHECK(fs::exists(dir / "README.txt"));
    second->Append({{"kind", "probe"}, {"n", 2}});

    auto const records = second->Scan();
    BOOST_REQUIRE_EQUAL(records.size(), 1u);
    BOOST_CHECK_EQUAL(records[0].at("n").as_int64(), 2);
}

BOOST_AUTO_TEST_CASE(a_deleted_session_file_is_claimed_afresh)
{
    // a live instance must not keep writing into a file somebody deleted: every line
    // after the deletion would be lost.  Only POSIX lets anyone delete a file that is open;
    // on Windows the situation cannot arise, and the deletion below would fail
#ifndef _WIN32
    auto const dir = FreshDir("deleted_session");
    auto const out = RecordsDirectory::Shared(dir);
    out->Append({{"kind", "probe"}, {"n", 1}});
    for (auto const& entry : fs::directory_iterator(dir / "history"))
        fs::remove(entry.path());

    out->Append({{"kind", "probe"}, {"n", 2}});
    auto const records = out->Scan();
    BOOST_REQUIRE_EQUAL(records.size(), 1u);
    BOOST_CHECK_EQUAL(records[0].at("n").as_int64(), 2);
#else
    BOOST_TEST_MESSAGE("not applicable on Windows: an open file cannot be deleted there");
#endif
}

BOOST_AUTO_TEST_CASE(files_of_runs_stay_correct_past_the_open_file_cap)
{
    // a process-lifetime instance writes many runs; it keeps a bounded number of files of
    // runs open and reopens on demand, so every run's files must stay whole
    auto const dir = FreshDir("many_runs");
    auto const out = RecordsDirectory::Shared(dir);
    auto const run_id = [](int i) {
        char buf[16];
        std::snprintf(buf, sizeof buf, "%06x", i);
        return std::string(buf);
    };
    int const runs = 40;
    for (int i = 0; i < runs; ++i)
    {
        out->EnsureRunFile(run_id(i), {{"kind", "header"}, {"run", run_id(i)}});
        out->EnsurePathsFile(run_id(i), TwoFields(run_id(i)));
        out->AppendPathRow(run_id(i), json::array{0, "success"});
        out->AppendToRunFile(run_id(i), {{"kind", "midpath"}, {"run", run_id(i)}});
    }
    // back to the first run, long since closed by the cap
    out->AppendPathRow(run_id(0), json::array{1, "success"});

    BOOST_CHECK_EQUAL(out->PathRows(run_id(0)).size(), 2u);
    for (int i = 0; i < runs; ++i)
        BOOST_CHECK_EQUAL(out->RunFile(run_id(i)).size(), 2u);
    for (int i = 1; i < runs; ++i)
        BOOST_CHECK_EQUAL(out->PathRows(run_id(i)).size(), 1u);

#ifdef __linux__
    // and it really does not hold one handle per run
    std::size_t open_results = 0;
    for (auto const& fd : fs::directory_iterator("/proc/self/fd"))
    {
        std::error_code ec;
        auto const target = fs::read_symlink(fd.path(), ec);
        if (!ec && target.string().find("b2_outdir_test_many_runs") != std::string::npos)
            ++open_results;
    }
    BOOST_CHECK_LE(open_results, 17u);   // the capped files of runs, plus the session file
#endif
}

BOOST_AUTO_TEST_CASE(hostile_ids_kinds_and_labels_are_refused)
{
    // these strings become filesystem paths: a hostile or buggy caller must not be
    // able to write outside definitions/ or smuggle separators into filenames
    auto const dir = FreshDir("hostile");
    RecordsDirectory out(dir);
    BOOST_CHECK_THROW(out.PutDefinition("x", "systems", "../../evil"), bertini::InvalidArgument);
    BOOST_CHECK_THROW(out.PutDefinition("x", "systems", std::string(64, 'Z')), bertini::InvalidArgument);
    BOOST_CHECK_THROW(out.PutDefinition("x", "../escape"), bertini::InvalidArgument);
    BOOST_CHECK_THROW(out.PutDefinition("x", "systems", std::nullopt, "a/b"), bertini::InvalidArgument);
    BOOST_CHECK_THROW(out.PutDefinition("x", ""), bertini::InvalidArgument);
    // and a hostile directory's RECORDS cannot point resolution outside definitions/
    BOOST_CHECK(!out.HasDefinition("../../../etc/passwd"));
    BOOST_CHECK(!out.HasDefinition(".."));
    BOOST_CHECK(!out.HasDefinition(""));
    BOOST_CHECK_THROW(out.GetDefinition("../../../etc/passwd"), std::runtime_error);
    // nothing escaped
    BOOST_CHECK(!fs::exists(dir.parent_path() / "evil"));
}

BOOST_AUTO_TEST_CASE(doubles_render_consistently_everywhere)
{
    // annotation values, the files of runs, and history lines all use the same shortest
    // round-trip decimal form as the config views -- never uppercase-scientific
    auto dir = FreshDir("doubles");
    RecordsDirectory out(dir);
    out.Append({{"kind", "run"}, {"run", "aa11"}, {"num_paths", 1}});
    out.EnsureRunFile("aa11", {{"kind", "header"}, {"run", "aa11"}});
    out.AppendToRunFile("aa11", {{"kind", "midpath"}, {"run", "aa11"}, {"residual", 1e-05},
                                 {"endpoint", json::array{json::array{"0.5", "0"}}}});
    out.Annotate("aa11", 0, "projection", json::value(0.5));
    out.Annotate("aa11", 0, "tolerance", json::value(1e-05));

    auto read = [](fs::path const& p) {
        std::ifstream in(p);
        return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    };
    auto const results_text = read(dir / RecordsDirectory::RunFileName("aa11"));
    BOOST_CHECK(results_text.find("0.5") != std::string::npos);
    BOOST_CHECK(results_text.find("1e-05") != std::string::npos);
    BOOST_CHECK(results_text.find("5E-1") == std::string::npos);
    for (auto const& entry : fs::directory_iterator(dir / "history"))
        if (entry.path().extension() == ".jsonl")
        {
            auto const line_text = read(entry.path());
            BOOST_CHECK(line_text.find("5E-1") == std::string::npos);
            if (line_text.find("projection") != std::string::npos)
                BOOST_CHECK(line_text.find("0.5") != std::string::npos);
        }
    // round trip: the values come back as the same doubles
    for (auto const& rec : out.Scan())
        if (rec.if_contains("key") && rec.at("key").as_string() == "tolerance")
            BOOST_CHECK_EQUAL(rec.at("value").as_double(), 1e-05);
    for (auto const& rec : out.RunFile("aa11"))
        if (rec.if_contains("residual"))
            BOOST_CHECK_EQUAL(rec.at("residual").as_double(), 1e-05);
}

BOOST_AUTO_TEST_CASE(concurrent_appends_from_many_threads_all_land)
{
    // a Shared() instance may be written from several threads (ambient recording in
    // a threaded sweep): every record lands, none torn, one session file
    auto dir = FreshDir("threads");
    auto out = RecordsDirectory::Shared(dir);
    constexpr int kThreads = 8, kEach = 50;
    std::vector<std::thread> workers;
    for (int t = 0; t < kThreads; ++t)
        workers.emplace_back([&out, t] {
            for (int i = 0; i < kEach; ++i)
                out->Append({{"kind", "probe"}, {"thread", t}, {"i", i}});
        });
    for (auto& w : workers)
        w.join();
    BOOST_CHECK_EQUAL(out->Scan().size(), static_cast<std::size_t>(kThreads * kEach));
    std::size_t session_files = 0;
    for (auto const& entry : fs::directory_iterator(dir / "history"))
        if (entry.path().extension() == ".jsonl")
            ++session_files;
    BOOST_CHECK_EQUAL(session_files, 1u);
}

BOOST_AUTO_TEST_CASE(views_survive_dangling_and_garbage_references)
{
    // a run whose definition is MISSING, a result pointing at a nonexistent track,
    // and an annotation on a point that was never recorded: views must render
    // something, never throw, never crash
    auto dir = FreshDir("dangling");
    RecordsDirectory out(dir);
    out.Append({{"kind", "run"}, {"run", "r1"}, {"num_paths", 1},
                {"target_digest", std::string(64, '0')}});   // no such definition
    out.Append({{"kind", "result"}, {"name", "ghost"}, {"when", "now"},
                {"points", json::array{json::object{{"run", "nope"}, {"index", 99}}}}});
    out.Annotate("never_ran", 7, "note", json::value("orphan"));
    BOOST_CHECK_NO_THROW(out.RefreshIndex());
    std::ifstream in(dir / "INDEX.txt");
    std::string index_text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    BOOST_CHECK(index_text.find("(unknown target)") != std::string::npos);
}

// The ONE place the BERTINI_RECORDS_DIR semantics live: recording is opt-in (ADR-0091), so
// unset, `none` and the empty string are all off, and a value is the directory to record into.
BOOST_AUTO_TEST_CASE(ambient_records_path_resolution)
{
    auto set_env = [](char const* value) {
#ifdef _WIN32
        _putenv_s("BERTINI_RECORDS_DIR", value);
#else
        setenv("BERTINI_RECORDS_DIR", value, 1);
#endif
    };

#ifdef _WIN32
    _putenv("BERTINI_RECORDS_DIR=");   // assigning empty DELETES the variable on Windows
#else
    unsetenv("BERTINI_RECORDS_DIR");
#endif
    BOOST_CHECK(!bertini::records::AmbientRecordsPath().has_value());

    set_env("my_records");
    auto const chosen = bertini::records::AmbientRecordsPath();
    BOOST_REQUIRE(chosen.has_value());
    BOOST_CHECK_EQUAL(*chosen, "my_records");

    set_env("none");
    BOOST_CHECK(!bertini::records::AmbientRecordsPath().has_value());

#ifndef _WIN32
    setenv("BERTINI_RECORDS_DIR", "", 1);   // exists on POSIX only
    BOOST_CHECK(!bertini::records::AmbientRecordsPath().has_value());
    unsetenv("BERTINI_RECORDS_DIR");        // leave the environment as we found it
#else
    _putenv("BERTINI_RECORDS_DIR=");
#endif
}

BOOST_AUTO_TEST_CASE(has_run_follows_the_history_as_it_changes)
{
    auto const dir = FreshDir("has_run");
    RecordsDirectory out(dir);
    BOOST_CHECK(!out.HasRun("aa11"));
    out.Append({{"kind", "run"}, {"run", "aa11"}});
    BOOST_CHECK(out.HasRun("aa11"));
    out.Append({{"kind", "recall"}, {"run", "bb22"}});   // only a run HEADER counts
    BOOST_CHECK(!out.HasRun("bb22"));

    // another session's file, whose last line is still being written
    auto const other = dir / "history" / "20200101_000000-pid1.jsonl";
    {
        std::ofstream f(other, std::ios::binary);
        f << R"({"kind":"run","run":"cc33"})" << "\n" << R"({"kind":"run","run":"dd)";
    }
    BOOST_CHECK(out.HasRun("cc33"));
    BOOST_CHECK(!out.HasRun("dd44"));
    {
        std::ofstream f(other, std::ios::binary | std::ios::app);
        f << R"(44"})" << "\n";                          // ... and now it is finished
    }
    BOOST_CHECK(out.HasRun("dd44"));

    fs::remove(other);                                   // its runs go with it
    BOOST_CHECK(!out.HasRun("cc33"));
    BOOST_CHECK(out.HasRun("aa11"));
}

// Two writers of one definition shared a temporary file, and the one that renamed second found
// it gone and threw.  Separate instances, because one instance per process never races itself.
// On Windows one pair in a few hundred still failed (#596), so the race runs long enough to
// show a rare failure, and the first one says where it happened.
BOOST_AUTO_TEST_CASE(writers_of_the_same_definition_do_not_collide)
{
    auto const dir = FreshDir("same_definition");
    RecordsDirectory(dir).Describe();                     // the skeleton exists before the race
    std::atomic<int> failures{0};
    std::mutex first_mutex;
    std::string first;                                   // where the first failure happened
    auto const fail = [&](std::string const& what) {
        ++failures;
        std::lock_guard<std::mutex> lock(first_mutex);
        if (first.empty())
            first = what;
    };
    for (int round = 0; round < 250; ++round)
    {
        auto const content = "definition " + std::to_string(round) + std::string(20000, 'x');
        std::vector<std::thread> writers;
        for (int w = 0; w < 4; ++w)
            writers.emplace_back([&]{
                char const* stage = "opening the directory";
                try
                {
                    RecordsDirectory out(dir);
                    stage = "storing";
                    auto const id = out.PutDefinition(content, "givens");
                    stage = "reading back";
                    if (out.GetDefinition(id) != content)
                        fail("reading back: the content differs");
                }
                catch (std::exception const& e) { fail(std::string(stage) + ": " + e.what()); }
            });
        for (auto& w : writers)
            w.join();
    }
    BOOST_CHECK_MESSAGE(failures.load() == 0,
                        failures.load() << " of 1000 failed; the first, " << first);
    for (auto const& entry : fs::recursive_directory_iterator(dir))
        BOOST_CHECK_MESSAGE(entry.path().filename().string().find(".tmp") == std::string::npos,
                            "left behind: " << entry.path());
}

#ifdef _WIN32

// The one file a directory holding a single definition stores it in.
fs::path OnlyDefinitionFile(fs::path const& dir, std::string const& id)
{
    for (auto const& entry : fs::recursive_directory_iterator(dir / "definitions"))
        if (entry.is_regular_file() && entry.path().filename().string().find(id) != std::string::npos)
            return entry.path();
    BOOST_FAIL("no file for definition " << id);
    return {};
}


BOOST_AUTO_TEST_CASE(a_definition_reads_while_a_renamer_holds_it)
{
    // #596: a writer of the same definition renames its copy onto the name through a handle
    // opened for DELETE, and for a moment after the name appears that handle is still open.
    // A read in that moment must succeed: here the moment is held open on purpose.
    auto const dir = FreshDir("held_by_renamer");
    RecordsDirectory out(dir);
    std::string const content = "definition held by a renamer";
    auto const id = out.PutDefinition(content, "givens");
    auto const path = OnlyDefinitionFile(dir, id);
    HANDLE const held = ::CreateFileW(path.c_str(), DELETE | SYNCHRONIZE,
                                      FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
                                      nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
    BOOST_REQUIRE(held != INVALID_HANDLE_VALUE);
    // what the reader did before the fix, reported rather than checked: it is the platform's
    BOOST_TEST_MESSAGE("std::ifstream opens a file held for DELETE: "
                       << (std::ifstream(path, std::ios::binary) ? "yes" : "no"));
    std::string read;
    BOOST_CHECK_NO_THROW(read = out.GetDefinition(id));
    BOOST_CHECK_EQUAL(read, content);
    ::CloseHandle(held);
}

BOOST_AUTO_TEST_CASE(a_definition_read_waits_out_a_program_holding_it)
{
    // a scanner may open a new file with no sharing at all, for a moment; the reader waits
    auto const dir = FreshDir("held_exclusively");
    RecordsDirectory out(dir);
    std::string const content = "definition held exclusively";
    auto const id = out.PutDefinition(content, "givens");
    HANDLE const held = ::CreateFileW(OnlyDefinitionFile(dir, id).c_str(), GENERIC_READ, 0,
                                      nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
    BOOST_REQUIRE(held != INVALID_HANDLE_VALUE);
    std::thread release([held]{
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
        ::CloseHandle(held);
    });
    std::string read;
    BOOST_CHECK_NO_THROW(read = out.GetDefinition(id));
    release.join();
    BOOST_CHECK_EQUAL(read, content);
}
#endif

BOOST_AUTO_TEST_CASE(a_nested_product_renders_in_bounded_text)
{
    // written out in full this expression has more than 2^60 terms, so the test finishing at
    // all is the point: printing has to stop, not only the text be cut afterwards
    auto const x = bertini::node::Variable::Make("x");
    auto const y = bertini::node::Variable::Make("y");
    std::shared_ptr<bertini::node::Node> e = x + y;
    for (int i = 0; i < 60; ++i)
        e = (e + (i + 2) * x) * (e - (i + 3) * y);
    auto const text = bertini::io::BoundedExpressionText(*e, 500);
    BOOST_CHECK_EQUAL(text.size(), 504u);
    BOOST_CHECK_EQUAL(text.substr(500), " ...");

    auto const brief = bertini::io::BoundedExpressionText(*(x + y), 500);
    BOOST_CHECK(brief.find("...") == std::string::npos);
    BOOST_CHECK(brief.find("x") != std::string::npos);
}

BOOST_AUTO_TEST_CASE(annotate_convenience_appends_annotation_records)
{
    RecordsDirectory out(FreshDir("annotate"));
    out.Annotate("abc123", 0, "projection", json::value(1.5));
    out.Annotate("abc123", 0, "projection", json::value(2.5));   // newest wins downstream
    auto const records = out.Scan();
    BOOST_REQUIRE_EQUAL(records.size(), 2u);
    BOOST_CHECK_EQUAL(std::string(records[1].at("kind").as_string()), "annotation");
    BOOST_CHECK_EQUAL(records[1].at("point").as_object().at("index").as_int64(), 0);
    BOOST_CHECK_EQUAL(records[1].at("value").as_double(), 2.5);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace records_directory_test_tests
