//This file is part of Bertini 2.
//
//test/parallel/process_groups.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/parallel/process_groups.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/parallel/process_groups.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
\file test/parallel/process_groups.cpp

\brief Solves on process groups (#620): on the whole world and on each part of a split one.

Built only with MPI (it links `bertini2_mpi`), and run by ctest under `mpirun -n 4`.  The contract
is ADR-0071's: a path's result depends on the systems, the settings, the seed and its index, so a
solve on any group of processes is bit-identical, path by path, to the same solve on one process.
And a solve asks only its own group who is in charge: the half of a split world that does not
contain world rank 0 has a manager too (before #620 it had none, and hung).
*/

#include <boost/test/unit_test.hpp>

// The solver first: Eigen's serialization plugin must be defined before anything includes Eigen.
#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/random.hpp"
#include "bertini2/system/start_systems.hpp"
#include "bertini2/parallel/mpi_process_group.hpp"
#include "bertini2/parallel/initialize_finalize.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace process_groups_tests {


// MPI for the whole test program: started before the first test, ended after the last.
struct MpiForTheTests
{
    MpiForTheTests()
    {
        bertini::parallel::mpi::Register();
        bertini::parallel::Initialize();
    }
    ~MpiForTheTests()
    {
        bertini::parallel::Finalize();
    }
};

using Variable = bertini::node::Variable;
using Amp = bertini::tracking::AMPTracker;
using Solver = bertini::algorithm::ZeroDimSolver<Amp, bertini::System>;

// {x^2 - 1, y^2 - 4}: 4 paths.
bertini::System TwoQuadrics()
{
    using namespace bertini;
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) - 1);
    sys.AddFunction(pow(y, 2) - 4);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}

// {x^3 - x, y^3 - y + x}: 9 paths, more than the processes of a group.
bertini::System TwoCubics()
{
    using namespace bertini;
    auto x = Variable::Make("x");
    auto y = Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 3) - x);
    sys.AddFunction(pow(y, 3) - y + x);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}

// Every path's endpoint and metadata, as a group's manager holds them after its solve.
struct PathByPath
{
    std::vector<bertini::Vec<bertini::complex_mp>> endpoints;
    std::vector<bertini::algorithm::ZeroDimMetaData<bertini::complex_mp>> metadata;
};

// Copy each path's endpoint in internal coordinates and its metadata out of a result.
PathByPath ReadPathByPath(Solver::ResultT const& result_zd)
{
    PathByPath read;
    for (auto const& path : result_zd.Paths())
    {
        read.endpoints.push_back(path.EndpointInternalCoordinates());
        read.metadata.push_back(path.Metadata());
    }
    return read;
}

// The solve of \p make_system with \p seed: on \p group if given, else on this process alone.
template<typename MakeSystem>
PathByPath Solve(MakeSystem make_system, unsigned long seed, bertini::parallel::ProcessGroup* group,
                 std::filesystem::path const& records = {})
{
    bertini::SetGlobalSeed(seed);
    auto sys = make_system();
    Solver zd(sys);
    zd.DefaultSetup();
    if (!records.empty() && (!group || group->IsManager()))
        zd.RecordTo(bertini::records::RecordsDirectory::Shared(records));
    auto const result = group ? zd.RunParallel(*group) : zd.Solve();   // a worker's is empty
    return ReadPathByPath(result);
}

// Only BOOST_CHECK here, never REQUIRE: this runs on a group's manager alone, and a REQUIRE would
// leave the test case on that rank while the others go on to the next collective, which then never
// matches and hangs until ctest's timeout instead of failing.
void CheckBitIdentical(PathByPath const& expected, PathByPath const& actual)
{
    BOOST_CHECK_EQUAL(actual.endpoints.size(), expected.endpoints.size());
    BOOST_CHECK_EQUAL(actual.metadata.size(), expected.metadata.size());
    auto const n = std::min({expected.endpoints.size(), actual.endpoints.size(),
                             expected.metadata.size(), actual.metadata.size()});
    for (std::size_t i = 0; i < n; ++i)
    {
        BOOST_TEST_CONTEXT("path " << i)
        {
            auto const& a = expected.endpoints[i];
            auto const& b = actual.endpoints[i];
            BOOST_CHECK_EQUAL(a.size(), b.size());
            for (Eigen::Index j = 0; j < std::min(a.size(), b.size()); ++j)
            {
                BOOST_CHECK_EQUAL(a(j).precision(), b(j).precision());
                BOOST_CHECK(a(j) == b(j));
            }
            BOOST_CHECK_MESSAGE(expected.metadata[i] == actual.metadata[i],
                                "metadata differs:\n" << expected.metadata[i] << "\nversus\n" << actual.metadata[i]);
        }
    }
}

// The world split in two halves, ranks {0, 1} and {2, 3} of four; the half this process is in.
struct Halves
{
    MPI_Comm comm = MPI_COMM_NULL;
    int color = 0;

    Halves()
    {
        int world_rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
        color = world_rank / 2;
        MPI_Comm_split(MPI_COMM_WORLD, color, world_rank, &comm);
    }
    ~Halves() { MPI_Comm_free(&comm); }
};


BOOST_TEST_GLOBAL_FIXTURE(MpiForTheTests);


BOOST_AUTO_TEST_CASE(the_test_runs_on_four_processes)
{
    BOOST_REQUIRE_EQUAL(bertini::parallel::World().Size(), 4);
}

/// A solve on the whole world is bit-identical to the solve on one process.
BOOST_AUTO_TEST_CASE(a_solve_on_the_world_matches_its_serial_solve)
{
    auto& world = bertini::parallel::World();
    auto const serial = Solve(TwoCubics, 20261224, nullptr);
    auto const parallel = Solve(TwoCubics, 20261224, &world);
    if (world.IsManager())
        CheckBitIdentical(serial, parallel);
}

/**
A solve on a group of processes reads no deadline an earlier solve of the same solver left (b2#699).
After a serial solve whose whole-solve budget ran out before its first path, the same solver, with
no budget, solves on the world and begins every path.  The deadline was set only by the serial
solve and cleared by nothing, so every path of the solve on the world was never started.
*/
BOOST_AUTO_TEST_CASE(a_solve_on_the_world_reads_no_deadline_an_earlier_solve_left)
{
    auto& world = bertini::parallel::World();
    bertini::SetGlobalSeed(20270101);
    auto sys = TwoCubics();
    Solver zd(sys);
    zd.DefaultSetup();

    auto settings = zd.Get<bertini::algorithm::ZeroDimConfig>();
    settings.max_solve_wall_clock_duration = 1e-9;
    zd.Set(settings);
    auto const out_of_time = zd.Solve();
    BOOST_CHECK_EQUAL(out_of_time.NumPathsNeverStarted(), out_of_time.Paths().size());

    settings.max_solve_wall_clock_duration = 0;
    zd.Set(settings);
    auto const on_the_world = zd.RunParallel(world);
    if (world.IsManager())
    {
        BOOST_CHECK_EQUAL(on_the_world.NumPathsNeverStarted(), 0u);
        BOOST_CHECK(!on_the_world.WasStoppedEarly());
    }
}

/**
A solve on the whole world in which some paths have settings of their own (another endgame for
two of them, smaller steps for a third) is bit-identical to that solve on one process.  Every rank
is given the same settings.
*/
BOOST_AUTO_TEST_CASE(a_solve_with_settings_per_path_on_the_world_matches_its_serial_solve)
{
    auto& world = bertini::parallel::World();
    bertini::algorithm::SettingsForSomePaths with_cauchy, with_small_steps;
    with_cauchy.paths = {1, 6};
    with_cauchy.endgame = bertini::algorithm::Endgame::Cauchy;
    with_small_steps.paths = {4};
    with_small_steps.stepping = bertini::tracking::SteppingConfig{};
    with_small_steps.stepping->initial_step_size = bertini::mpq_rational(1, 200);
    with_small_steps.stepping->max_step_size = bertini::mpq_rational(1, 200);
    bertini::algorithm::SettingsPerPath const settings_per_path{with_cauchy, with_small_steps};

    auto const solve = [&settings_per_path](bertini::parallel::ProcessGroup* group)
    {
        bertini::SetGlobalSeed(20261231);
        auto sys = TwoCubics();
        Solver zd(sys);
        zd.DefaultSetup();
        return ReadPathByPath(group ? zd.RunParallel(*group, settings_per_path) : zd.Solve(settings_per_path));
    };
    auto const serial = solve(nullptr);
    auto const parallel = solve(&world);
    if (world.IsManager())
    {
        CheckBitIdentical(serial, parallel);
        BOOST_CHECK(parallel.metadata.size() == 9
                    && parallel.metadata[4].pre_endgame.num_successful_steps >= 180u);
    }
}

/// Settings per path that differ between the ranks end the solve on every rank.
BOOST_AUTO_TEST_CASE(settings_per_path_that_differ_between_ranks_end_the_solve_on_every_rank)
{
    auto& world = bertini::parallel::World();
    bertini::algorithm::SettingsForSomePaths for_one_path;
    for_one_path.paths = {world.IsManager() ? std::size_t(1) : std::size_t(2)};
    for_one_path.newton = bertini::tracking::NewtonConfig{3, 1};

    bertini::SetGlobalSeed(20261231);
    auto sys = TwoCubics();
    Solver zd(sys);
    zd.DefaultSetup();
    BOOST_CHECK_THROW(zd.RunParallel(world, {for_one_path}), bertini::InvalidArgument);
    BOOST_CHECK(world.AllTrue(true));   // every rank got here
}

/**
Each half of a split world solves a different system at the same time, and each matches its solve
on one process.  The half {2, 3} has no world rank 0 in it: it has a manager anyway, its own rank 0.
*/
BOOST_AUTO_TEST_CASE(each_half_of_a_split_world_solves_its_own_system)
{
    Halves halves;
    bertini::parallel::MpiProcessGroup half(halves.comm);
    BOOST_REQUIRE_EQUAL(half.Size(), 2);   // the same on every rank, so every rank leaves together

    auto const make = [&]{ return halves.color == 0 ? TwoQuadrics() : TwoCubics(); };
    auto const serial = Solve(make, 7 + halves.color, nullptr);
    auto const parallel = Solve(make, 7 + halves.color, &half);
    if (half.IsManager())
    {
        BOOST_TEST_CONTEXT("half " << halves.color)
        {
            BOOST_CHECK_EQUAL(parallel.endpoints.size(), halves.color == 0 ? 4u : 9u);
            CheckBitIdentical(serial, parallel);
        }
    }
    BOOST_CHECK(bertini::parallel::World().AllTrue(true));   // every half has finished
}

/// Both halves record into one directory at once, each through its own manager, and both runs are there.
BOOST_AUTO_TEST_CASE(two_groups_record_into_one_directory)
{
    auto& world = bertini::parallel::World();
    std::string dir_name;
    if (world.IsManager())
        dir_name = (std::filesystem::temp_directory_path()
                    / ("b2-process-groups-" + std::to_string(bertini::GetGlobalSeed()) + "-"
                       + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()))).string();
    world.Broadcast(dir_name);
    std::filesystem::path const dir(dir_name);

    {
        Halves halves;
        bertini::parallel::MpiProcessGroup half(halves.comm);
        auto const make = [&]{ return halves.color == 0 ? TwoQuadrics() : TwoCubics(); };
        Solve(make, 11, &half, dir);
    }
    world.AllTrue(true);   // both halves have written

    if (world.IsManager())
    {
        unsigned runs = 0;
        for (auto const& rec : bertini::records::RecordsDirectory(dir).Scan())
            if (std::string(rec.at("kind").as_string()) == "run")
                ++runs;
        BOOST_CHECK_EQUAL(runs, 2u);
        std::filesystem::remove_all(dir);
    }
}

// x^2 - s: its solutions are the two square roots of s.
struct SquareRoots
{
    std::shared_ptr<Variable> x = Variable::Make("x");
    std::shared_ptr<Variable> s = Variable::Make("s");
    bertini::System family;

    SquareRoots()
    {
        family.AddVariableGroup(bertini::VariableGroup{x});
        family.AddParameter(s);
        family.AddFunction(x*x - s);
    }

    bertini::ParameterValues At(long value) const { return bertini::ParameterValues{{s, bertini::ExactNumber(value)}}; }
};

using ParameterSolver = bertini::algorithm::HomotopySolver<Amp, bertini::System>;

/**
A parameter homotopy solve on the whole world is bit-identical to its solve on one process, a
random gamma included.  The workers are given no start at all, as when their earlier result is
empty: the manager's is the solve's.
*/
BOOST_AUTO_TEST_CASE(a_parameter_homotopy_solve_on_the_world_matches_its_serial_solve)
{
    auto& world = bertini::parallel::World();
    SquareRoots roots;
    bertini::algorithm::StartSet<bertini::complex_mp> start;
    start.parameters = roots.At(4);
    for (int value : {2, -2})
        start.points.push_back(bertini::Vec<bertini::complex_mp>::Constant(1, bertini::complex_mp(value)));
    auto const nothing = bertini::algorithm::StartSet<bertini::complex_mp>{};

    bertini::SetGlobalSeed(20261230);
    ParameterSolver alone(bertini::MakeParameterHomotopyProjectivized(roots.family, bertini::Gamma::Random()));
    auto const serial = alone.Solve(start, roots.At(9));

    bertini::SetGlobalSeed(20261230);
    ParameterSolver together(bertini::MakeParameterHomotopyProjectivized(roots.family, bertini::Gamma::Random()));
    auto const parallel = together.RunParallel(world, world.IsManager() ? start : nothing, roots.At(9));

    if (world.IsManager())
    {
        CheckBitIdentical(ReadPathByPath(serial), ReadPathByPath(parallel));
        BOOST_CHECK(serial.GammaUsed().StatedValue().AtPrecision(40) == parallel.GammaUsed().StatedValue().AtPrecision(40));
    }
}

/**
A recorded parameter homotopy solve on the whole world: the manager files the homotopy with no
values and the run's file with gamma, the values and the path table, and the same solve asked again
recalls every path.
*/
BOOST_AUTO_TEST_CASE(a_recorded_parameter_homotopy_solve_on_the_world_is_recalled)
{
    auto& world = bertini::parallel::World();
    SquareRoots roots;
    bertini::algorithm::StartSet<bertini::complex_mp> start;
    start.parameters = roots.At(4);
    for (int value : {2, -2})
        start.points.push_back(bertini::Vec<bertini::complex_mp>::Constant(1, bertini::complex_mp(value)));
    auto const nothing = bertini::algorithm::StartSet<bertini::complex_mp>{};

    std::string dir_name;
    if (world.IsManager())
        dir_name = (std::filesystem::temp_directory_path()
                    / ("b2-process-groups-parameter-homotopy-"
                       + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()))).string();
    world.Broadcast(dir_name);
    std::filesystem::path const dir(dir_name);

    auto solve = [&]
    {
        bertini::SetGlobalSeed(20270101);
        ParameterSolver solver(bertini::MakeParameterHomotopyProjectivized(roots.family, bertini::Gamma::Random()));
        if (world.IsManager())
            solver.RecordTo(bertini::records::RecordsDirectory::Shared(dir));
        return solver.RunParallel(world, world.IsManager() ? start : nothing, roots.At(9));
    };
    auto const computed = solve();
    auto const recalled = solve();

    if (world.IsManager())
    {
        BOOST_CHECK(computed.WasRecorded());
        BOOST_CHECK_EQUAL(recalled.NumPathsRecalled(), 2u);
        CheckBitIdentical(ReadPathByPath(computed), ReadPathByPath(recalled));
        bertini::records::RecordsDirectory const records(dir);
        auto const run_file = records.RunFile(computed.RunId());
        auto const homotopy_digest = std::string(run_file.front().at("ask").as_object().at("parameter_homotopy").as_string());
        BOOST_CHECK(bertini::records::HasParameterHomotopy(records, homotopy_digest));
        BOOST_CHECK(!std::filesystem::exists(dir / "definitions" / "systems"));
        auto const table = bertini::records::ReadPathTable(run_file);
        BOOST_CHECK_EQUAL(table.num_paths, 2u);
        BOOST_CHECK(table.is_of_a_parameter_homotopy);
        std::filesystem::remove_all(dir);
    }
}

/// A start the manager refuses ends the solve on every rank, with the manager's reason.
BOOST_AUTO_TEST_CASE(a_start_the_manager_refuses_ends_the_solve_on_every_rank)
{
    auto& world = bertini::parallel::World();
    SquareRoots roots;
    bertini::algorithm::StartSet<bertini::complex_mp> no_values;   // the start gives no value for s
    no_values.points.push_back(bertini::Vec<bertini::complex_mp>::Constant(1, bertini::complex_mp(2)));
    ParameterSolver solver(bertini::MakeParameterHomotopyAsGiven(roots.family, bertini::Gamma::None()));
    try
    {
        solver.RunParallel(world, no_values, roots.At(9));
        BOOST_ERROR("a start with no value for s was not refused");
    }
    catch (bertini::InvalidArgument const& e)
    {
        BOOST_CHECK_MESSAGE(std::string(e.what()).find("has none for 's'") != std::string::npos, e.what());
    }
    BOOST_CHECK(world.AllTrue(true));   // every rank got here
}

/**
On a communicator that returns MPI's errors rather than aborting, as mpi4py's do, a failed MPI call
is an exception naming the call.  It once went unnoticed: a failed duplicate read as a group of one,
and that rank solved alone while the others waited for it (#635).
*/
BOOST_AUTO_TEST_CASE(a_failed_mpi_call_throws_where_mpi_returns_errors)
{
    MPI_Comm own = MPI_COMM_NULL;
    MPI_Comm_dup(MPI_COMM_SELF, &own);
    MPI_Comm_set_errhandler(own, MPI_ERRORS_RETURN);
    {
        bertini::parallel::MpiProcessGroup alone(own);
        BOOST_REQUIRE_EQUAL(alone.Size(), 1);
        try
        {
            alone.SendBytes(3, 0, "to a rank there is not");
            BOOST_ERROR("sending to a rank outside the group did not throw");
        }
        catch (bertini::Error const& e)
        {
            BOOST_CHECK_MESSAGE(std::string(e.what()).find("MPI_Send failed") != std::string::npos, e.what());
        }
    }
    MPI_Comm_free(&own);
}

} // namespace process_groups_tests
