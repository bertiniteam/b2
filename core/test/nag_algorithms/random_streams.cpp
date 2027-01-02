//This file is part of Bertini 2.
//
//test/nag_algorithms/random_streams.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/nag_algorithms/random_streams.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/nag_algorithms/random_streams.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2015 - 2027 by Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/random_streams.cpp  Tests that a random stream is named by what it is for
(ADR-0130): a solve's seed comes from the master seed and what is asked, and a path's streams from
that seed and the path's key, which its start point carries; and a ZeroDimSolver draws its patch,
start system and gamma when it solves, from streams of the solve's seed.
*/

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/system/parameter_homotopy.hpp"
#include "bertini2/records/records_directory.hpp"
#include "bertini2/system/start_systems.hpp"
#include <boost/test/unit_test.hpp>
#include <filesystem>
#include <memory>
#include <set>
#include <string>
#include <vector>
#include "test/utility/scratch_dir.hpp"
#include "test/utility/select_endgame.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace random_streams_tests {

using namespace bertini;
using algorithm::Endgame;

// (x^2 - s)(x^2 - 4s), y - x^2: the solutions are (r, r^2) for r = +-sqrt(s) and +-2 sqrt(s).  At
// s = 0 the four meet at the origin, each path with cycle number 2, so an endgame's random
// direction changes what it computes, and at s = 1 they are far apart.
struct TwoPairsOfSquareRoots
{
    std::shared_ptr<node::Variable> x = node::Variable::Make("x");
    std::shared_ptr<node::Variable> y = node::Variable::Make("y");
    std::shared_ptr<node::Variable> s = node::Variable::Make("s");
    System family;

    TwoPairsOfSquareRoots()
    {
        family.AddVariableGroup(VariableGroup{x, y});
        family.AddParameter(s);
        family.AddFunction((x*x - s)*(x*x - 4*s));
        family.AddFunction(y - x*x);
    }

    // The member with this value of s.
    ParameterValues At(long s_value) const { return ParameterValues{{s, ExactNumber(s_value)}}; }

    // The solution (root, root^2).
    static Vec<complex_mp> Point(long root)
    {
        Vec<complex_mp> point(2);
        point << complex_mp(root), complex_mp(root*root);
        return point;
    }

    // The four solutions at s = 1.
    static SampCont<complex_mp> FourPoints() { return { Point(1), Point(-1), Point(2), Point(-2) }; }
};

// A solver of the family's parameter homotopy over the coordinates as given, with a random gamma.
template<typename TrackerT>
std::unique_ptr<algorithm::HomotopySolver<TrackerT, System>>
MakeSolver(System const& family, Endgame endgame, unsigned num_threads)
{
    auto solver = std::make_unique<algorithm::HomotopySolver<TrackerT, System>>(
        MakeParameterHomotopyAsGiven(family, Gamma::Random()));
    testing::SelectTheEndgame(*solver, endgame);
    auto zero_dim = solver->template Get<algorithm::ZeroDimConfig>();
    zero_dim.num_threads = num_threads;
    solver->Set(zero_dim);
    return solver;
}

// Whether a path of one result is a path of another, to the last bit: the metadata of its two
// tracking stages, which leaves out the wall-clock times, and both endpoints.
template<typename ResultA, typename ResultB>
bool IsTheSamePath(ResultA const& one, std::size_t path_of_one, ResultB const& other, std::size_t path_of_other)
{
    auto const a = one.Paths()[path_of_one];
    auto const b = other.Paths()[path_of_other];
    return a.Metadata().pre_endgame == b.Metadata().pre_endgame
        && a.Metadata().endgame == b.Metadata().endgame
        && a.EndpointInternalCoordinates() == b.EndpointInternalCoordinates()
        && a.Tracks().PreEndgame().EndpointInternalCoordinates() == b.Tracks().PreEndgame().EndpointInternalCoordinates();
}

// Whether two results are the same, path by path, to the last bit.
template<typename ResultT>
bool AreTheSameResult(ResultT const& one, ResultT const& other)
{
    if (one.NumPaths() != other.NumPaths())
        return false;
    for (std::size_t path = 0; path < one.NumPaths(); ++path)
        if (!IsTheSamePath(one, path, other, path))
            return false;
    return true;
}

// A records directory of its own, emptied.
std::filesystem::path FreshRecords(std::string const& name)
{
    auto path = test::ScratchRoot() / ("b2_random_streams_" + name);
    std::filesystem::remove_all(path);
    return path;
}

// The seed in the ask of a recorded run, as its run's file's first line holds it.
unsigned long SeedInTheRecordedAsk(records::RecordsDirectory const& records, std::string const& run_id)
{
    for (auto const& line : records.RunFile(run_id))
        if (std::string(line.at("kind").as_string()) == "header")
            return static_cast<unsigned long>(line.at("ask").at("seed").as_int64());
    BOOST_FAIL("the run has no header");
    return 0;
}

using AMPSolverT = algorithm::HomotopySolver<tracking::AMPTracker, System>;


BOOST_AUTO_TEST_SUITE(the_seed_of_a_solve)

// A sweep of members from one solver, solved in one order and, after the same master seed, in
// another: each member's result is the same, bit for bit, since its seed comes from what it is
// asked and never from its place in the sweep.
BOOST_AUTO_TEST_CASE(a_sweep_in_another_order_gives_each_member_the_same_result)
{
    TwoPairsOfSquareRoots roots;
    auto const solver = MakeSolver<tracking::AMPTracker>(roots.family, Endgame::PowerSeries, 2);
    auto const start = TwoPairsOfSquareRoots::FourPoints();
    std::vector<long> const members{4, 9, 16};

    SetGlobalSeed(20270102);
    std::vector<AMPSolverT::ResultT> in_order;
    for (auto const s : members)
        in_order.push_back(solver->Solve(start, roots.At(1), roots.At(s)));

    SetGlobalSeed(20270102);
    std::vector<AMPSolverT::ResultT> backwards(members.size());
    for (std::size_t k = members.size(); k-- > 0;)
        backwards[k] = solver->Solve(start, roots.At(1), roots.At(members[k]));

    for (std::size_t k = 0; k < members.size(); ++k)
    {
        BOOST_TEST_CONTEXT("s = " << members[k])
        {
            BOOST_CHECK(AreTheSameResult(in_order[k], backwards[k]));
            BOOST_CHECK_EQUAL(in_order[k].RunId(), backwards[k].RunId());
            BOOST_CHECK(in_order[k].GammaUsed().StatedValue().CanonicalText()
                        == backwards[k].GammaUsed().StatedValue().CanonicalText());
        }
    }
    // each member has its own gamma
    BOOST_CHECK(in_order[0].GammaUsed().StatedValue().CanonicalText() != in_order[1].GammaUsed().StatedValue().CanonicalText());
}

// The same thing asked twice under one master seed is the same run, to the same bits.
BOOST_AUTO_TEST_CASE(the_same_solve_asked_twice_is_the_same_run)
{
    TwoPairsOfSquareRoots roots;
    auto const solver = MakeSolver<tracking::AMPTracker>(roots.family, Endgame::PowerSeries, 1);
    auto const start = TwoPairsOfSquareRoots::FourPoints();

    SetGlobalSeed(31);
    auto const first = solver->Solve(start, roots.At(1), roots.At(9));
    auto const second = solver->Solve(start, roots.At(1), roots.At(9));
    BOOST_CHECK_EQUAL(first.RunId(), second.RunId());
    BOOST_CHECK(first.GammaUsed().StatedValue().CanonicalText() == second.GammaUsed().StatedValue().CanonicalText());
    BOOST_CHECK(AreTheSameResult(first, second));
}

// Another master seed gives another run: an independent run of the same ask is had by setting one.
BOOST_AUTO_TEST_CASE(another_master_seed_gives_another_run)
{
    TwoPairsOfSquareRoots roots;
    auto const solver = MakeSolver<tracking::AMPTracker>(roots.family, Endgame::PowerSeries, 1);
    auto const start = TwoPairsOfSquareRoots::FourPoints();

    SetGlobalSeed(31);
    auto const under_one = solver->Solve(start, roots.At(1), roots.At(9));
    SetGlobalSeed(32);
    auto const under_another = solver->Solve(start, roots.At(1), roots.At(9));
    BOOST_CHECK_NE(under_one.RunId(), under_another.RunId());
    BOOST_CHECK(under_one.GammaUsed().StatedValue().CanonicalText() != under_another.GammaUsed().StatedValue().CanonicalText());
}

// Turning recording on does not change what a solve computes, nor its run id: the start points
// taken from a result are named by its run and their indices whether or not it was recorded.
BOOST_AUTO_TEST_CASE(recording_on_and_off_give_the_same_bits_and_the_same_run_ids)
{
    TwoPairsOfSquareRoots roots;
    auto const script = [&roots](std::shared_ptr<records::RecordsDirectory> records)
    {
        auto const solver = MakeSolver<tracking::AMPTracker>(roots.family, Endgame::Cauchy, 2);
        if (records)
            solver->RecordTo(records);
        SetGlobalSeed(47);
        auto generic = solver->Solve(TwoPairsOfSquareRoots::FourPoints(), roots.At(1), roots.At(2));
        auto from_it = solver->Solve(generic, roots.At(5));
        return std::make_pair(std::move(generic), std::move(from_it));
    };
    auto const off = script(nullptr);
    auto const on = script(std::make_shared<records::RecordsDirectory>(FreshRecords("on_and_off")));

    BOOST_CHECK(!off.second.WasRecorded());
    BOOST_CHECK(on.second.WasRecorded());
    BOOST_CHECK_EQUAL(on.first.RunId(), off.first.RunId());
    BOOST_CHECK_EQUAL(on.second.RunId(), off.second.RunId());
    BOOST_CHECK(AreTheSameResult(on.first, off.first));
    BOOST_CHECK(AreTheSameResult(on.second, off.second));
}

// Inside a ScopedSolveSeed a solve runs under exactly its seed, and afterwards the master seed and
// the random state are as they were.
BOOST_AUTO_TEST_CASE(a_solve_inside_a_scoped_solve_seed_runs_under_that_seed)
{
    TwoPairsOfSquareRoots roots;
    auto const records = std::make_shared<records::RecordsDirectory>(FreshRecords("scoped"));
    auto const solver = MakeSolver<tracking::AMPTracker>(roots.family, Endgame::PowerSeries, 1);
    solver->RecordTo(records);
    auto const start = TwoPairsOfSquareRoots::FourPoints();

    SetGlobalSeed(59);
    (void)solver->Solve(start, roots.At(1), roots.At(4));
    auto const before = GetRandomState();
    std::string run_inside, run_inside_again;
    {
        ScopedSolveSeed const scope(4242);
        run_inside = solver->Solve(start, roots.At(1), roots.At(9)).RunId();
        run_inside_again = solver->Solve(start, roots.At(1), roots.At(9)).RunId();
    }
    BOOST_CHECK_EQUAL(SeedInTheRecordedAsk(*records, run_inside), 4242ul);
    BOOST_CHECK_EQUAL(run_inside_again, run_inside);
    BOOST_CHECK(GetRandomState() == before);
    BOOST_CHECK_EQUAL(GetGlobalSeed(), 59ul);
}

// A random state saved between solves and set again, after another master seed, makes the solves
// after it repeat.
BOOST_AUTO_TEST_CASE(a_random_state_set_again_repeats_the_solves_after_it)
{
    TwoPairsOfSquareRoots roots;
    auto const solver = MakeSolver<tracking::AMPTracker>(roots.family, Endgame::PowerSeries, 1);
    auto const start = TwoPairsOfSquareRoots::FourPoints();

    SetGlobalSeed(61);
    (void)solver->Solve(start, roots.At(1), roots.At(9));
    auto const saved = RandomState::FromText(GetRandomState().ToText());
    auto const next = solver->Solve(start, roots.At(1), roots.At(9));
    SetGlobalSeed(62);
    BOOST_CHECK_NE(solver->Solve(start, roots.At(1), roots.At(9)).RunId(), next.RunId());

    SetRandomState(saved);
    auto const repeated = solver->Solve(start, roots.At(1), roots.At(9));
    BOOST_CHECK_EQUAL(repeated.RunId(), next.RunId());
    BOOST_CHECK(AreTheSameResult(repeated, next));
}

BOOST_AUTO_TEST_SUITE_END()


BOOST_AUTO_TEST_SUITE(random_stream_keys)

// Two paths traded, each with its key, are the same two paths relabelled, bit for bit.  The paths
// end at the singular endpoint of s = 0, where what the endgames draw matters; the endgame that is
// off ends them at s = 9.
template<typename TrackerType>
void CheckTradedPathsAreRelabelled(Endgame endgame, unsigned num_threads, long target_s)
{
    TwoPairsOfSquareRoots roots;
    auto const solver = MakeSolver<TrackerType>(roots.family, endgame, num_threads);
    auto const four = TwoPairsOfSquareRoots::FourPoints();
    algorithm::StartSet<complex_mp> as_given{ four, {}, {}, roots.At(1), {} };
    algorithm::StartSet<complex_mp> traded{ {four[2], four[1], four[0], four[3]}, {}, {}, roots.At(1), {2, 1, 0, 3} };

    SetGlobalSeed(20270103);
    auto const of_the_given = solver->Solve(as_given, roots.At(target_s));
    SetGlobalSeed(20270103);
    auto const of_the_traded = solver->Solve(traded, roots.At(target_s));

    BOOST_REQUIRE_EQUAL(of_the_given.MidpathReport().num_resolve_attempts, 0u);
    BOOST_CHECK(IsTheSamePath(of_the_given, 0, of_the_traded, 2));
    BOOST_CHECK(IsTheSamePath(of_the_given, 2, of_the_traded, 0));
    BOOST_CHECK(IsTheSamePath(of_the_given, 1, of_the_traded, 1));
    BOOST_CHECK_EQUAL(of_the_traded.Paths()[0].RandomStreamKey(), 2u);
    BOOST_CHECK_EQUAL(of_the_given.Paths()[0].RandomStreamKey(), 0u);
}

template<typename TrackerType>
void CheckForEveryEndgameAndThreadCount()
{
    struct EndgameAndTarget { Endgame endgame; std::string name; long target_s; };
    std::vector<EndgameAndTarget> const cases{
        {Endgame::PowerSeries, "power series", 0}, {Endgame::Cauchy, "Cauchy", 0}, {Endgame::None, "no endgame", 9}};
    for (auto const& each : cases)
        for (unsigned const num_threads : {1u, 4u})
            BOOST_TEST_CONTEXT(each.name << ", " << num_threads << " threads")
            {
                CheckTradedPathsAreRelabelled<TrackerType>(each.endgame, num_threads, each.target_s);
            }
}

BOOST_AUTO_TEST_CASE(two_paths_traded_with_their_keys_are_relabelled_at_adaptive_precision)
{
    CheckForEveryEndgameAndThreadCount<tracking::AMPTracker>();
}

BOOST_AUTO_TEST_CASE(two_paths_traded_with_their_keys_are_relabelled_in_double)
{
    CheckForEveryEndgameAndThreadCount<tracking::DoublePrecisionTracker>();
}

// A range of a solve's paths, run as a solve of its own with their keys, gives the same bits.
BOOST_AUTO_TEST_CASE(a_range_of_paths_run_alone_with_their_keys_gives_the_same_bits)
{
    TwoPairsOfSquareRoots roots;
    auto const four = TwoPairsOfSquareRoots::FourPoints();
    for (unsigned const num_threads : {1u, 3u})
    {
        auto const solver = MakeSolver<tracking::AMPTracker>(roots.family, Endgame::Cauchy, num_threads);
        SetGlobalSeed(71);
        auto const whole = solver->Solve(four, roots.At(1), roots.At(0));
        SetGlobalSeed(71);
        auto const last_two = solver->Solve(algorithm::StartSet<complex_mp>{ {four[2], four[3]}, {}, {}, roots.At(1), {2, 3} },
                                            roots.At(0));
        BOOST_TEST_CONTEXT(num_threads << " threads")
        {
            BOOST_REQUIRE_EQUAL(whole.MidpathReport().num_resolve_attempts, 0u);
            BOOST_CHECK(IsTheSamePath(whole, 2, last_two, 0));
            BOOST_CHECK(IsTheSamePath(whole, 3, last_two, 1));
            BOOST_CHECK_EQUAL(whole.GammaUsed().StatedValue().CanonicalText(), last_two.GammaUsed().StatedValue().CanonicalText());
        }
    }
}

// A solve from some of a result's solutions gives those paths the bits the solve from all of them
// gave: each point carries the key of its path in the result.
BOOST_AUTO_TEST_CASE(a_solve_from_some_of_a_results_solutions_gives_their_paths_the_same_bits)
{
    TwoPairsOfSquareRoots roots;
    auto const solver = MakeSolver<tracking::AMPTracker>(roots.family, Endgame::PowerSeries, 2);
    SetGlobalSeed(73);
    auto const generic = solver->Solve(TwoPairsOfSquareRoots::FourPoints(), roots.At(1), roots.At(2));
    BOOST_REQUIRE_EQUAL(generic.Solutions().size(), 4u);

    auto const all = algorithm::MakeStartSet(generic);
    BOOST_CHECK_EQUAL(all.random_stream_keys.size(), 4u);
    algorithm::StartSet<complex_mp> some{ {all.points[3], all.points[1]}, {all.indices[3], all.indices[1]}, all.run_id,
                                          all.parameters, {all.random_stream_keys[3], all.random_stream_keys[1]} };

    SetGlobalSeed(79);
    auto const from_all = solver->Solve(all, roots.At(0));
    SetGlobalSeed(79);
    auto const from_some = solver->Solve(some, roots.At(0));

    BOOST_REQUIRE_EQUAL(from_all.MidpathReport().num_resolve_attempts, 0u);
    BOOST_CHECK(IsTheSamePath(from_all, 3, from_some, 0));
    BOOST_CHECK(IsTheSamePath(from_all, 1, from_some, 1));
    BOOST_CHECK_EQUAL(from_some.Paths()[0].Start().index, all.indices[3]);
    BOOST_CHECK_EQUAL(from_some.Paths()[0].RandomStreamKey(), all.random_stream_keys[3]);
}

// Two paths of one solve may have the same key; keys that are not one for each point are refused
// when the solve starts, and so are the two largest keys, whose streams a random gamma and the
// adaptive-precision bounds draw from.
BOOST_AUTO_TEST_CASE(keys_may_repeat_and_a_wrong_number_of_keys_is_refused)
{
    TwoPairsOfSquareRoots roots;
    auto const solver = MakeSolver<tracking::AMPTracker>(roots.family, Endgame::PowerSeries, 1);
    auto const one = TwoPairsOfSquareRoots::Point(1);
    auto const minus_one = TwoPairsOfSquareRoots::Point(-1);

    auto const with_one_key = solver->Solve(algorithm::StartSet<complex_mp>{ {one, minus_one}, {}, {}, roots.At(1), {5, 5} },
                                            roots.At(4));
    BOOST_CHECK(with_one_key.Paths()[0].EndedAtASolution());
    BOOST_CHECK(with_one_key.Paths()[1].EndedAtASolution());
    BOOST_CHECK_EQUAL(with_one_key.Paths()[1].RandomStreamKey(), 5u);

    BOOST_CHECK_THROW(solver->Solve(algorithm::StartSet<complex_mp>{ {one, minus_one}, {}, {}, roots.At(1), {5} }, roots.At(4)),
                      InvalidArgument);
    BOOST_CHECK_THROW(solver->Solve(algorithm::StartSet<complex_mp>{ {one}, {}, {}, roots.At(1),
                                                                     {std::numeric_limits<std::uint64_t>::max()} }, roots.At(4)),
                      InvalidArgument);
}

BOOST_AUTO_TEST_SUITE_END()


// {x^2 + 3xy - 2y - 7, y^2 + xy - 4x - 11}, x and y in one variable group: four paths of a
// total-degree start system.
System TwoConicsInOneGroup()
{
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(pow(x, 2) + 3*x*y - 2*y - 7);
    sys.AddFunction(pow(y, 2) + x*y - 4*x - 11);
    sys.AddVariableGroup(VariableGroup{x, y});
    return sys;
}

// {xy - 2, x + y - 3}, x and y each in a group of its own: two paths of a multihomogeneous start system.
System ALineAndAHyperbolaInTwoGroups()
{
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddFunction(x*y - 2);
    sys.AddFunction(x + y - 3);
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddVariableGroup(VariableGroup{y});
    return sys;
}

// A kind of start system, with a system it builds for.
struct KindOfStartSystem
{
    std::string name;                                          ///< The kind, as the ask says it.
    start_system::StartSystemFactory<System> factory;         ///< Builds it.
    System target;                                             ///< A system it builds for.
};

std::vector<KindOfStartSystem> EveryKindOfStartSystem()
{
    return {{"total_degree_binomial", start_system::MakeStartFactory<start_system::TotalDegreeBinomial>(), TwoConicsInOneGroup()},
            {"total_degree_linear_product", start_system::MakeStartFactory<start_system::TotalDegreeLinearProduct>(), TwoConicsInOneGroup()},
            {"mhomogeneous", start_system::MakeStartFactory<start_system::MHomogeneous>(), ALineAndAHyperbolaInTwoGroups()}};
}

// A ZeroDimSolver of a kind of start system, with the power-series endgame, on two threads.
template<typename TrackerT>
std::unique_ptr<algorithm::ZeroDimSolver<TrackerT, System>> MakeZeroDimSolver(KindOfStartSystem const& kind)
{
    auto solver = std::make_unique<algorithm::ZeroDimSolver<TrackerT, System>>(kind.target, kind.factory);
    testing::SelectTheEndgame(*solver, Endgame::PowerSeries);
    auto zero_dim = solver->template Get<algorithm::ZeroDimConfig>();
    zero_dim.num_threads = 2;
    solver->Set(zero_dim);
    return solver;
}

// The homotopy digest in the ask of a recorded run.
std::string HomotopyInTheRecordedAsk(records::RecordsDirectory const& records, std::string const& run_id)
{
    for (auto const& line : records.RunFile(run_id))
        if (std::string(line.at("kind").as_string()) == "header")
            return std::string(line.at("ask").at("homotopy").as_string());
    BOOST_FAIL("the run has no header");
    return {};
}

// The number of files under a folder of a records directory, and 0 when it is not there.
std::size_t NumFilesUnder(std::filesystem::path const& folder)
{
    if (!std::filesystem::exists(folder))
        return 0;
    std::size_t count = 0;
    for (auto const& entry : std::filesystem::recursive_directory_iterator(folder))
        if (entry.is_regular_file())
            ++count;
    return count;
}


BOOST_AUTO_TEST_SUITE(a_zero_dim_solver_draws_when_it_solves)

// Constructing a ZeroDimSolver draws nothing: the thread's random state is where it was, for every
// kind of start system and precision.
BOOST_AUTO_TEST_CASE(constructing_a_zero_dim_solver_leaves_the_draw_stream_where_it_was)
{
    SetGlobalSeed(101);
    bertini::RandomUnit<bertini::complex_mp>();   // somewhere along the stream
    for (auto const& kind : EveryKindOfStartSystem())
        BOOST_TEST_CONTEXT(kind.name)
        {
            auto const before = GetRandomState();
            algorithm::ZeroDimSolver<tracking::DoublePrecisionTracker, System> in_double(kind.target, kind.factory);
            BOOST_CHECK(GetRandomState() == before);
            algorithm::ZeroDimSolver<tracking::AMPTracker, System> adaptive(kind.target, kind.factory);
            BOOST_CHECK(GetRandomState() == before);
            algorithm::ZeroDimSolver<tracking::MultiplePrecisionTracker, System> multiple(kind.target, kind.factory);
            BOOST_CHECK(GetRandomState() == before);
        }
}

// Two solvers of one system under one master seed are the same run with the same bits, in
// whichever order they are made and solved.
BOOST_AUTO_TEST_CASE(two_solvers_of_one_system_give_the_same_run_in_either_order)
{
    for (auto const& kind : EveryKindOfStartSystem())
        BOOST_TEST_CONTEXT(kind.name)
        {
            SetGlobalSeed(103);
            auto const first = MakeZeroDimSolver<tracking::AMPTracker>(kind);
            auto const second = MakeZeroDimSolver<tracking::AMPTracker>(kind);
            auto const of_the_first = first->Solve();
            auto const of_the_second = second->Solve();
            BOOST_CHECK_EQUAL(of_the_first.RunId(), of_the_second.RunId());
            BOOST_CHECK(AreTheSameResult(of_the_first, of_the_second));

            SetGlobalSeed(103);
            auto const made_later = MakeZeroDimSolver<tracking::AMPTracker>(kind);
            auto const made_sooner = MakeZeroDimSolver<tracking::AMPTracker>(kind);
            auto const of_the_later = made_later->Solve();
            auto const of_the_sooner = made_sooner->Solve();
            BOOST_CHECK_EQUAL(of_the_later.RunId(), of_the_first.RunId());
            BOOST_CHECK(AreTheSameResult(of_the_later, of_the_first));
            BOOST_CHECK(AreTheSameResult(of_the_sooner, of_the_first));
        }
}

// Ten solves of one system under ten master seeds file the system once and no start points.
BOOST_AUTO_TEST_CASE(ten_recorded_solves_of_one_system_file_it_once_and_no_start_points)
{
    auto const directory = FreshRecords("ten_solves_of_one_system");
    auto const records = std::make_shared<records::RecordsDirectory>(directory);
    auto const kind = EveryKindOfStartSystem().front();
    std::set<std::string> run_ids;
    for (unsigned long master_seed = 1; master_seed <= 10; ++master_seed)
    {
        SetGlobalSeed(master_seed);
        auto const solver = MakeZeroDimSolver<tracking::DoublePrecisionTracker>(kind);
        solver->RecordTo(records);
        run_ids.insert(solver->Solve().RunId());
    }
    BOOST_CHECK_EQUAL(run_ids.size(), 10u);
    BOOST_CHECK_EQUAL(NumFilesUnder(directory / "definitions" / "systems"), 1u);
    BOOST_CHECK_EQUAL(NumFilesUnder(directory / "definitions" / "start_points"), 0u);
}

// A solver that solves twice under one seed builds its systems once: the start system it solves
// from is the same object.  Under another seed it builds them again.
BOOST_AUTO_TEST_CASE(a_solver_that_solves_twice_under_one_seed_builds_its_systems_once)
{
    auto const solver = MakeZeroDimSolver<tracking::DoublePrecisionTracker>(EveryKindOfStartSystem().front());
    SetGlobalSeed(107);
    auto const first = solver->Solve();
    auto const* start_of_the_first = &solver->StartSystem();
    auto const second = solver->Solve();
    BOOST_CHECK_EQUAL(&solver->StartSystem(), start_of_the_first);
    BOOST_CHECK_EQUAL(first.RunId(), second.RunId());
    BOOST_CHECK(AreTheSameResult(first, second));

    SetGlobalSeed(109);
    auto const under_another = solver->Solve();
    BOOST_CHECK(&solver->StartSystem() != start_of_the_first);
    BOOST_CHECK_NE(under_another.RunId(), first.RunId());
    BOOST_CHECK(under_another.StartSystemDigest() != first.StartSystemDigest());
}

// Before a solve the accessors give the systems of the solve the solver would run now: the
// homotopy the solve then tracks and names in its ask, and the start system it starts from.
BOOST_AUTO_TEST_CASE(the_accessors_before_a_solve_give_the_systems_the_solve_uses)
{
    auto const records = std::make_shared<records::RecordsDirectory>(FreshRecords("accessors_before_a_solve"));
    for (auto const& kind : EveryKindOfStartSystem())
        BOOST_TEST_CONTEXT(kind.name)
        {
            SetGlobalSeed(113);
            auto const solver = MakeZeroDimSolver<tracking::AMPTracker>(kind);
            solver->RecordTo(records);
            auto const homotopy_before = solver->Homotopy().ContentDigest().Hex();
            auto const start_before = solver->StartSystem().ContentDigest().Hex();
            auto const num_paths_before = solver->NumPaths();
            auto const result = solver->Solve();
            BOOST_CHECK_EQUAL(HomotopyInTheRecordedAsk(*records, result.RunId()), homotopy_before);
            BOOST_CHECK_EQUAL(result.StartSystemDigest(), start_before);
            BOOST_CHECK_EQUAL(result.NumPaths(), num_paths_before);
            BOOST_CHECK_EQUAL(solver->Homotopy().ContentDigest().Hex(), homotopy_before);
        }
}

// A ZeroDimSolver made again from the target, the kind of start system and the settings, solving
// under the seed of a recorded run, builds the homotopy the ask names and gives the run's bits.
template<typename TrackerT>
void CheckASolverMadeAgainGivesTheRunAgain()
{
    auto const records = std::make_shared<records::RecordsDirectory>(FreshRecords("made_again"));
    for (auto const& kind : EveryKindOfStartSystem())
        BOOST_TEST_CONTEXT(kind.name)
        {
            SetGlobalSeed(127);
            auto const solver = MakeZeroDimSolver<TrackerT>(kind);
            solver->RecordTo(records);
            auto const recorded = solver->Solve();
            auto const seed = SeedInTheRecordedAsk(*records, recorded.RunId());

            SetGlobalSeed(131);
            auto const again = MakeZeroDimSolver<TrackerT>(kind);
            ScopedSolveSeed const under_the_recorded_seed(seed);
            auto const tracked_again = again->Solve();
            BOOST_CHECK_EQUAL(again->Homotopy().ContentDigest().Hex(), HomotopyInTheRecordedAsk(*records, recorded.RunId()));
            BOOST_CHECK_EQUAL(tracked_again.RunId(), recorded.RunId());
            BOOST_CHECK(AreTheSameResult(tracked_again, recorded));
        }
}

BOOST_AUTO_TEST_CASE(a_solver_made_again_under_a_recorded_seed_gives_the_run_again_in_double)
{
    CheckASolverMadeAgainGivesTheRunAgain<tracking::DoublePrecisionTracker>();
}

BOOST_AUTO_TEST_CASE(a_solver_made_again_under_a_recorded_seed_gives_the_run_again_at_adaptive_precision)
{
    CheckASolverMadeAgainGivesTheRunAgain<tracking::AMPTracker>();
}

// The patch, the start system's coefficients and gamma each come from a stream of their own, keyed by
// the seed, so what was drawn from the thread's stream before the build moves nothing it draws.
BOOST_AUTO_TEST_CASE(what_a_solver_builds_depends_on_the_seed_and_not_on_what_was_drawn_before)
{
    auto const kind = EveryKindOfStartSystem().front();
    auto const solver = MakeZeroDimSolver<tracking::DoublePrecisionTracker>(kind);
    std::string homotopy_one, homotopy_two;
    {
        ScopedSolveSeed const under(137);
        homotopy_one = solver->Homotopy().ContentDigest().Hex();
    }
    auto const other = MakeZeroDimSolver<tracking::DoublePrecisionTracker>(kind);
    {
        ScopedSolveSeed const under(137);
        for (int ii = 0; ii < 5; ++ii)
            bertini::RandomUnit<bertini::complex_mp>();   // draws before the build move nothing it draws
        homotopy_two = other->Homotopy().ContentDigest().Hex();
    }
    BOOST_CHECK_EQUAL(homotopy_one, homotopy_two);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace random_streams_tests
