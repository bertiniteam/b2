//This file is part of Bertini 2.
//
//test/nag_algorithms/parameter_homotopy_definition.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/nag_algorithms/parameter_homotopy_definition.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/nag_algorithms/parameter_homotopy_definition.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2015 - 2027 by Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/parameter_homotopy_definition.cpp  Tests that a system's encoding with no
parameter values reads back, and that a parameter homotopy filed with no values in a records directory
is made again as the homotopy it was: the same digest, the same homotopy given the same values, the
same paths to the last bit, and the same variables.
*/

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/records/load_system.hpp"
#include "bertini2/records/parameter_homotopy_definition.hpp"
#include "bertini2/system/parameter_homotopy.hpp"
#include <boost/test/unit_test.hpp>
#include <filesystem>
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include "test/utility/scratch_dir.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace parameter_homotopy_definition_tests {

using namespace bertini;

using TrackerT = tracking::AMPTracker;
using SolverT = algorithm::HomotopySolver<TrackerT, System>;
using MakeHomotopy = std::function<ParameterHomotopy(System const&, Gamma const&)>;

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

    ParameterValues Target() const
    {
        return ParameterValues{{s, ExactNumber(mpq_rational(9), mpq_rational(2))}, {b, ExactNumber(mpq_rational(1, 3))}};
    }

    ParameterValues AnotherTarget() const { return ParameterValues{{s, ExactNumber(mpq_rational(16), mpq_rational(-1))}}; }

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

// The unit circle x^2 + y^2 - 1 with a slice L of one linear form, which starts as the line y = 0.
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

    // The line a*x + b*y + c = 0.
    Slice Line(std::string const& a, std::string const& b, std::string const& c) const
    {
        Mat<complex_mp> coefficients(1, 3);
        coefficients << complex_mp(a), complex_mp(b), complex_mp(c);
        return Slice::FromCoefficients(variables, coefficients);
    }

    ParameterValues On(Slice const& line) const { return ParameterValues{{family.SliceNamed("L"), line}}; }

    ParameterValues Start() const { return On(Line("0", "1", "0")); }
    ParameterValues Target() const
    {
        Mat<complex_mp> coefficients(1, 3);
        coefficients << complex_mp("0.37", "0.21"), complex_mp("1.13", "-0.42"), complex_mp("-0.29", "0.66");
        return On(Slice::FromCoefficients(variables, coefficients));
    }
    ParameterValues AnotherTarget() const
    {
        Mat<complex_mp> coefficients(1, 3);
        coefficients << complex_mp("-0.58", "0.17"), complex_mp("0.91", "0.34"), complex_mp("0.23", "-0.47");
        return On(Slice::FromCoefficients(variables, coefficients));
    }

    static SampCont<complex_mp> StartPoints()
    {
        SampCont<complex_mp> points;
        for (int x : {1, -1})
        {
            Vec<complex_mp> p(2);
            p << complex_mp(x), complex_mp(0);
            points.push_back(p);
        }
        return points;
    }
};

// One family, with what a solve of it needs.
struct AFamily
{
    std::string name;
    System family;
    ParameterValues start, target, another_target;
    SampCont<complex_mp> start_points;
};

std::vector<AFamily> TheFamilies()
{
    ShiftedSquareRoots roots;
    CircleWithASlice circle;
    return { {"symbols", roots.family, roots.Start(), roots.Target(), roots.AnotherTarget(), ShiftedSquareRoots::StartPoints()},
             {"moving slice", circle.family, circle.Start(), circle.Target(), circle.AnotherTarget(), CircleWithASlice::StartPoints()} };
}

std::vector<std::pair<std::string, MakeHomotopy>> TheWaysToMakeOne()
{
    return { {"as given", [](System const& f, Gamma const& g) { return MakeParameterHomotopyAsGiven(f, g); }},
             {"projectivized", [](System const& f, Gamma const& g) { return MakeParameterHomotopyProjectivized(f, g); }} };
}

ExactNumber AGamma() { return ExactNumber(mpq_rational(3, 5), mpq_rational(4, 5)); }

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

// A solver on one thread of a parameter homotopy.
std::unique_ptr<SolverT> MakeSolver(ParameterHomotopy const& homotopy)
{
    auto solver = std::make_unique<SolverT>(homotopy);
    auto zero_dim = solver->Get<algorithm::ZeroDimConfig>();
    zero_dim.num_threads = 1;
    solver->Set(zero_dim);
    return solver;
}

// Solve with the homotopy to one target, and with a target for each path, under one seed, and
// check that the homotopy made again gives the same paths to the last bit.
void CheckTheSolvesAreTheSame(AFamily const& f, ParameterHomotopy const& original, ParameterHomotopy const& remade)
{
    auto const solve_to_one_target = [&f](ParameterHomotopy const& homotopy)
    {
        auto const solver = MakeSolver(homotopy);
        SetGlobalSeed(1202);
        return solver->Solve(f.start_points, f.start, f.target);
    };
    auto const solve_to_a_target_for_each_path = [&f](ParameterHomotopy const& homotopy)
    {
        auto const solver = MakeSolver(homotopy);
        SetGlobalSeed(1202);
        return solver->Solve(f.start_points, ParameterValuesPerPath{f.start, f.start},
                             ParameterValuesPerPath{f.target, f.another_target});
    };

    using SolveT = std::function<algorithm::ZeroDimResult<complex_mp>(ParameterHomotopy const&)>;
    for (auto const& solve : {SolveT(solve_to_one_target), SolveT(solve_to_a_target_for_each_path)})
    {
        auto const from_the_original = solve(original);
        auto const from_the_remade = solve(remade);
        BOOST_REQUIRE_EQUAL(from_the_original.NumPaths(), f.start_points.size());
        BOOST_REQUIRE_EQUAL(from_the_remade.NumPaths(), f.start_points.size());
        for (std::size_t path = 0; path < from_the_original.NumPaths(); ++path)
        {
            BOOST_CHECK(from_the_original.Paths()[path].EndedAtASolution());
            BOOST_CHECK_MESSAGE(IsTheSamePath(from_the_original, from_the_remade, path),
                                f.name << ": path " << path << " of the homotopy made again is not the original's");
        }
    }
}

// The homotopy made again and the original, given the same start, target and gamma, are the same
// System; and they and their families are over the same variables.
void CheckTheHomotopiesAreTheSame(ParameterHomotopy original, ParameterHomotopy remade, AFamily const& f)
{
    BOOST_CHECK(remade.ParameterizedHomotopyDigest() == original.ParameterizedHomotopyDigest());
    BOOST_CHECK_EQUAL(remade.IsProjectivized(), original.IsProjectivized());
    if (original.ChosenGamma().IsRandom())
    {
        original.SetGamma(AGamma());
        remade.SetGamma(AGamma());
    }
    original.SetStartAndTarget(f.start, f.target);
    remade.SetStartAndTarget(f.start, f.target);
    BOOST_CHECK(remade.AsSystem().ContentDigest() == original.AsSystem().ContentDigest());
    BOOST_CHECK(remade.TargetSystem().ContentDigest() == original.TargetSystem().ContentDigest());

    // variables are canonical by name: the homotopy made again combines with the systems it came from
    BOOST_CHECK_NO_THROW(CheckVariableStructuresMatch(remade.AsSystem(), original.AsSystem(), "a test", "remade", "original"));
    BOOST_CHECK_NO_THROW(CheckVariableStructuresMatch(remade.PreparedFamily(), original.PreparedFamily(), "a test", "remade", "original"));
    BOOST_CHECK_NO_THROW(CheckVariableStructuresMatch(remade.Family(), f.family, "a test", "remade", "original"));
    BOOST_CHECK_NO_THROW(CheckVariableStructuresMatch(remade.TargetSystem(), original.TargetSystem(), "a test", "remade", "original"));
    BOOST_CHECK(remade.Family().IsSameFamily(f.family));
    BOOST_CHECK(remade.Family().Parameters() == f.family.Parameters());
}


BOOST_AUTO_TEST_SUITE(a_system_s_encoding_with_no_values)

BOOST_AUTO_TEST_CASE(is_read_back_as_the_family_with_no_values)
{
    for (auto const& f : TheFamilies())
    {
        auto const member = f.family.Specialize(f.target);
        auto const text = member.ParameterizedSystemEncodingText();
        auto const family = System::FromParameterizedSystemEncoding(text);
        BOOST_CHECK_EQUAL(family.ParameterizedSystemEncodingText(), text);
        BOOST_CHECK(family.ParameterizedSystemDigest() == member.ParameterizedSystemDigest());
        BOOST_CHECK(family.IsSameFamily(f.family));
        // a value is given to it as to a family that never had one
        BOOST_CHECK(family.Specialize(f.target).ContentDigest() == member.ContentDigest());

        // a slice written as its shape alone is no system; symbols with no value are a family
        if (f.family.NumSlices() != 0)
            BOOST_CHECK_THROW(System::FromCanonicalEncoding(text), ParseError);
        BOOST_CHECK_THROW(System::FromParameterizedSystemEncoding(member.CanonicalEncodingText()), ParseError);
    }
}

BOOST_AUTO_TEST_CASE(of_a_homotopy_with_moving_slices_is_read_back_with_no_ends)
{
    CircleWithASlice circle;
    for (auto const& make : TheWaysToMakeOne())
    {
        auto const homotopy = make.second(circle.family, Gamma::Random());
        auto const text = homotopy.AsSystem().ParameterizedSystemEncodingText();
        auto const read_back = System::FromParameterizedSystemEncoding(text);
        BOOST_CHECK_EQUAL(read_back.ParameterizedSystemEncodingText(), text);
    }
}

BOOST_AUTO_TEST_SUITE_END()


BOOST_AUTO_TEST_SUITE(a_parameter_homotopy_definition)

BOOST_AUTO_TEST_CASE(a_parameter_homotopy_made_again_is_the_one_it_was_made_from)
{
    for (auto const& f : TheFamilies())
        for (auto const& make : TheWaysToMakeOne())
            for (auto const& gamma : {Gamma::None(), Gamma::Random(), Gamma::Value(AGamma())})
            {
                BOOST_TEST_CONTEXT(f.name << ", " << make.first)
                {
                    auto const original = make.second(f.family, gamma);
                    auto const text = original.ParameterizedHomotopyEncodingText();
                    BOOST_CHECK_EQUAL(text.rfind("b2phenc/1\n", 0), 0u);
                    auto const remade = ParameterHomotopy::FromParameterizedHomotopyEncoding(text, gamma);
                    BOOST_CHECK_EQUAL(remade.ParameterizedHomotopyEncodingText(), text);
                    CheckTheHomotopiesAreTheSame(original, remade, f);
                }
            }
}


BOOST_AUTO_TEST_CASE(a_solve_with_a_parameter_homotopy_made_again_has_the_same_paths_to_the_last_bit)
{
    for (auto const& f : TheFamilies())
        for (auto const& make : TheWaysToMakeOne())
        {
            BOOST_TEST_CONTEXT(f.name << ", " << make.first)
            {
                auto const original = make.second(f.family, Gamma::Random());
                auto const remade = ParameterHomotopy::FromParameterizedHomotopyEncoding(original.ParameterizedHomotopyEncodingText(), Gamma::Random());
                CheckTheSolvesAreTheSame(f, original, remade);
            }
        }
}


BOOST_AUTO_TEST_CASE(holds_no_value)
{
    ShiftedSquareRoots roots;
    auto const from_the_family = MakeParameterHomotopyAsGiven(roots.family, Gamma::Value(AGamma()));
    // a member given as the family, and another stated gamma, change nothing in the definition
    auto const from_a_member = MakeParameterHomotopyAsGiven(roots.family.Specialize(roots.Target()),
                                                            Gamma::Value(ExactNumber(mpq_rational(-5, 13), mpq_rational(12, 13))));
    auto with_values = MakeParameterHomotopyAsGiven(roots.family, Gamma::Value(AGamma()));
    with_values.SetStartAndTarget(roots.Start(), roots.Target());

    auto const definition = records::ParameterHomotopyDefinitionAsJson(from_the_family);
    BOOST_CHECK_EQUAL(records::ParameterHomotopyDefinitionAsJson(from_a_member), definition);
    BOOST_CHECK_EQUAL(records::ParameterHomotopyDefinitionAsJson(with_values), definition);
    BOOST_CHECK(from_a_member.ParameterizedHomotopyDigest() == from_the_family.ParameterizedHomotopyDigest());

    auto const document = boost::json::parse(definition).as_object();
    BOOST_CHECK_EQUAL(document.at("schema").as_string(), "b2phenc/1");
    BOOST_CHECK_EQUAL(document.at("digest").as_string(), from_the_family.ParameterizedHomotopyDigest().Hex());
    BOOST_CHECK_EQUAL(document.at("family_digest").as_string(), roots.family.ParameterizedSystemDigest().Hex());
    BOOST_CHECK_EQUAL(document.at("gamma").as_string(), "stated");
    BOOST_CHECK_EQUAL(document.at("is_projectivized").as_bool(), false);
    BOOST_CHECK(document.at("family").is_object());

    // the kinds of gamma are other homotopies, and the gamma given to make one again must be of its kind
    auto const with_a_random_gamma = MakeParameterHomotopyAsGiven(roots.family, Gamma::Random());
    BOOST_CHECK(with_a_random_gamma.ParameterizedHomotopyDigest() != from_the_family.ParameterizedHomotopyDigest());
    BOOST_CHECK_THROW(records::ParameterHomotopyFromDefinition(definition, Gamma::Random()), InvalidArgument);
    BOOST_CHECK_NO_THROW(records::ParameterHomotopyFromDefinition(definition, Gamma::Value(AGamma())));
}


BOOST_AUTO_TEST_CASE(is_filed_once_in_a_records_directory_and_loaded_from_it)
{
    auto const root = test::ScratchRoot() / "parameter_homotopy_definition_is_filed_once";
    std::filesystem::remove_all(root);
    for (auto const& f : TheFamilies())
        for (auto const& make : TheWaysToMakeOne())
        {
            BOOST_TEST_CONTEXT(f.name << ", " << make.first)
            {
                auto const original = make.second(f.family, Gamma::Random());
                std::string digest_hex;
                {
                    records::RecordsDirectory directory(root);
                    digest_hex = records::FileParameterHomotopy(directory, original);
                    BOOST_CHECK_EQUAL(digest_hex, original.ParameterizedHomotopyDigest().Hex());
                    BOOST_CHECK(records::HasParameterHomotopy(directory, digest_hex));
                    BOOST_CHECK_EQUAL(records::FileParameterHomotopy(directory, original), digest_hex);

                    auto const file = root / "definitions" / "parameter_homotopies" / digest_hex.substr(0, 2)
                                      / ("parameter_homotopy-" + digest_hex + ".json");
                    BOOST_CHECK(std::filesystem::exists(file));
                    std::size_t files_in_the_folder = 0;
                    for (auto const& entry : std::filesystem::directory_iterator(file.parent_path()))
                        files_in_the_folder += entry.path().filename().string().find(digest_hex) != std::string::npos;
                    BOOST_CHECK_EQUAL(files_in_the_folder, 1u);

                    // loaded in the same process, from the directory that filed it
                    auto const loaded = records::LoadParameterHomotopy(directory, digest_hex, Gamma::Random());
                    CheckTheHomotopiesAreTheSame(original, loaded, f);
                }
                // and from another RecordsDirectory on the same folder
                records::RecordsDirectory another(root);
                BOOST_CHECK(records::HasParameterHomotopy(another, digest_hex));
                auto const loaded = records::LoadParameterHomotopy(another, digest_hex, Gamma::Random());
                CheckTheHomotopiesAreTheSame(original, loaded, f);
                CheckTheSolvesAreTheSame(f, original, loaded);
            }
        }
    std::filesystem::remove_all(root);
}

BOOST_AUTO_TEST_SUITE_END()


// What a value computes depends on its value alone: values read back from their canonical text
// (which writes a literal as its exact rational) give the paths the values as given gave.
BOOST_AUTO_TEST_SUITE(values_read_back_from_their_canonical_text)

template<typename TrackerType>
void CheckValuesReadBackGiveTheSamePaths()
{
    ShiftedSquareRoots roots;
    ParameterValues target;
    {
        ScopedThreadPrecision const at_forty(40);
        target = ParameterValues{{roots.s, ExactNumber(complex_mp("8.9999999999999999999999999999999999999871", "0.3000000000000000166533453693773481063544"))},
                                 {roots.b, ExactNumber(mpq_rational(1, 3), mpq_rational(-1, 7))}};
    }
    auto const read_back = ParameterValues::FromCanonicalEncoding(target.CanonicalEncodingText(), roots.family);
    BOOST_REQUIRE(HaveTheSameValues(read_back, target));

    algorithm::HomotopySolver<TrackerType, System> solver(MakeParameterHomotopyAsGiven(roots.family, Gamma::Random()));
    auto zero_dim = solver.template Get<algorithm::ZeroDimConfig>();
    zero_dim.num_threads = 1;
    solver.Set(zero_dim);
    SetGlobalSeed(1203);
    auto const as_given = solver.Solve(ShiftedSquareRoots::StartPoints(), roots.Start(), target);
    SetGlobalSeed(1203);
    auto const from_the_text = solver.Solve(ShiftedSquareRoots::StartPoints(), roots.Start(), read_back);

    for (std::size_t path = 0; path < as_given.NumPaths(); ++path)
    {
        BOOST_CHECK(as_given.Paths()[path].EndedAtASolution());
        BOOST_CHECK_MESSAGE(IsTheSamePath(as_given, from_the_text, path),
                            "path " << path << " with the values read back is not the path with the values as given");
    }
}

BOOST_AUTO_TEST_CASE(give_the_same_paths_at_adaptive_precision)
{
    CheckValuesReadBackGiveTheSamePaths<tracking::AMPTracker>();
}

BOOST_AUTO_TEST_CASE(give_the_same_paths_in_double)
{
    CheckValuesReadBackGiveTheSamePaths<tracking::DoublePrecisionTracker>();
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace parameter_homotopy_definition_tests
