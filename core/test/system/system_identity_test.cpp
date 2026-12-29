//This file is part of Bertini 2.
//
//system_identity_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//system_identity_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with system_identity_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file Tests for System content identity (ADR-0042): ContentDigest / Hash / IsSame
semantics, what is and is not identity, and the CROSS-SESSION GOLDEN FIXTURE
(core/test/data/system_digest_fixture.txt).  If the golden digests change, the canonical
encoding drifted: that is a digest-breaking event -- bump `b2sysenc/<n>` and
regenerate the fixture in the same commit, never silently.
*/

#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <boost/test/unit_test.hpp>
#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>

#include "bertini2/system/system.hpp"
#include "bertini2/system/slice.hpp"
#include "bertini2/system/parameter_homotopy.hpp"
#include "bertini2/system/start_systems.hpp"
#include "bertini2/io/parsing/system_parsers.hpp"
#include "bertini2/function_tree/canonical.hpp"

#include "test/utility/encoding_registry.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace system_identity_test_tests {

using bertini::System;


System Parse(std::string const& str)
{
    System sys;
    [[maybe_unused]] bool success = bertini::parsing::classic::parse(str.begin(), str.end(), sys);
    return sys;
}

std::string const kCircleLine = "function f,g; variable_group x,y; f = x^2+y^2-1; g = x-y;";

// Operands that tie on multidegree -- f's four products are all (1,1), g's four terms all
// non-polynomial -- so their order in the encoding is the tie-break's (the content key,
// ADR-0073).  Without a recipe like this the fixture and the registry could not see a change to
// the tie-break; with four tied operands, two tie-breaks agree on their order by chance only
// once in 24.
std::string const kTiedTerms = "function f,g; variable_group x,y; "
    "f = (x+1)*(y+2) + (x+2)*(y+1) + (x+3)*(y+4) + (x+4)*(y+3); "
    "g = sin(x) + cos(x) + sin(y) + cos(y);";

// Pin the session canonicalization settings for the golden fixture (they are part of the
// encoding header, so unpinned settings would honestly change the digest -- the fixture
// pins one configuration).  RAII-restores the previous settings.
struct PinnedCanonicalization
{
    /// The monomial order in effect before pinning (restored at scope exit).
    bertini::node::MonomialOrder old_order;
    /// The canonicalize-by-default switch before pinning.
    bool old_canon;
    /// The power-fold-by-default switch before pinning.
    bool old_fold;

    PinnedCanonicalization()
        : old_order(bertini::node::CurrentMonomialOrder()),
          old_canon(bertini::node::CanonicalizeByDefault()),
          old_fold(bertini::node::PowerFoldByDefault())
    {
        bertini::node::SetMonomialOrder(bertini::node::MonomialOrder::GrevLex);
        bertini::node::SetCanonicalizeByDefault(true);
        bertini::node::SetPowerFoldByDefault(true);
    }
    ~PinnedCanonicalization()
    {
        bertini::node::SetMonomialOrder(old_order);
        bertini::node::SetCanonicalizeByDefault(old_canon);
        bertini::node::SetPowerFoldByDefault(old_fold);
    }
};


BOOST_AUTO_TEST_SUITE(system_identity)

// ---- IsSame / Hash semantics ----

BOOST_AUTO_TEST_CASE(is_same_is_reflexive_and_symmetric)
{
    auto a = Parse(kCircleLine);
    auto b = Parse(kCircleLine);   // independently built, equal content
    BOOST_CHECK(a.IsSame(a));
    BOOST_CHECK(a.IsSame(b));
    BOOST_CHECK(b.IsSame(a));
    BOOST_CHECK_EQUAL(a.Hash(), b.Hash());
    BOOST_CHECK_EQUAL(a.ContentDigest().Hex(), b.ContentDigest().Hex());
}

BOOST_AUTO_TEST_CASE(different_functions_differ)
{
    auto a = Parse(kCircleLine);
    auto b = Parse("function f,g; variable_group x,y; f = x^2+y^2-2; g = x-y;");
    BOOST_CHECK(!a.IsSame(b));
}

BOOST_AUTO_TEST_CASE(different_variable_grouping_differs)
{
    auto grouped_together = Parse("function f; variable_group x,y; f = x*y-1;");
    auto grouped_apart = Parse("function f; variable_group x; variable_group y; f = x*y-1;");
    BOOST_CHECK(!grouped_together.IsSame(grouped_apart));
}

BOOST_AUTO_TEST_CASE(variable_names_are_identity)
{
    auto x_system = Parse("function f; variable_group x; f = x^2-1;");
    auto z_system = Parse("function f; variable_group z; f = z^2-1;");
    BOOST_CHECK(!x_system.IsSame(z_system));
}

// ---- transient state is NOT identity ----

    /// Move a system's working precision the ONLY way there is now: evaluate it there.
    /// There is no setter -- a System carries no precision, it follows the point (ADR-0057).
    void EvaluateAt(bertini::System const& sys, unsigned digits)
    {
        auto const saved = bertini::DefaultPrecision();
        bertini::DefaultPrecision(digits);
        bertini::Vec<bertini::complex_mp> pt(sys.NumVariables());
        for (Eigen::Index i = 0; i < pt.size(); ++i)
            pt(i) = bertini::complex_mp(bertini::real_mp("1"), bertini::real_mp("0"));
        bertini::Precision(pt, digits);
        sys.Eval(pt);
        bertini::DefaultPrecision(saved);
    }

BOOST_AUTO_TEST_CASE(precision_and_differentiation_do_not_change_digest)
{
    auto sys = Parse(kCircleLine);
    auto const before = sys.ContentDigest();

    EvaluateAt(sys, 50);   // working at another precision must not change identity
    BOOST_CHECK(before == sys.ContentDigest());

    sys.Differentiate();
    BOOST_CHECK(before == sys.ContentDigest());
}

// ---- structural operations ARE identity ----

BOOST_AUTO_TEST_CASE(homogenize_changes_digest)
{
    auto sys = Parse(kCircleLine);
    auto const before = sys.ContentDigest();
    sys.Homogenize();
    BOOST_CHECK(!(before == sys.ContentDigest()));
}

BOOST_AUTO_TEST_CASE(autopatch_changes_digest_and_random_patches_differ)
{
    auto a = Parse(kCircleLine);
    auto b = Parse(kCircleLine);
    a.Homogenize(); b.Homogenize();
    BOOST_CHECK(a.IsSame(b));

    auto const unpatched = a.ContentDigest();
    a.AutoPatch(); b.AutoPatch();
    BOOST_CHECK(!(unpatched == a.ContentDigest()));  // patching is identity
    BOOST_CHECK(!a.IsSame(b));                        // two random patches differ
}

BOOST_AUTO_TEST_CASE(random_start_systems_differ_and_gamma_is_identity)
{
    auto sys = Parse(kCircleLine);
    sys.Homogenize();
    sys.AutoPatch();

    // two total-degree starts draw different random coefficients: different identity
    bertini::start_system::TotalDegreeBinomial start_a(sys), start_b(sys);
    BOOST_CHECK(!start_a.IsSame(start_b));

    // two homotopies over the SAME start differ only by gamma -- and gamma is identity
    auto t = bertini::node::Variable::Make("t");
    auto gamma_a = bertini::node::Rational::Make(3, 7, 1, 11);
    auto gamma_b = bertini::node::Rational::Make(5, 13, 2, 9);
    auto homotopy_a = (1-t)*sys + gamma_a*t*start_a;
    auto homotopy_b = (1-t)*sys + gamma_b*t*start_a;
    homotopy_a.AddPathVariable(t);
    homotopy_b.AddPathVariable(t);
    BOOST_CHECK(!homotopy_a.IsSame(homotopy_b));

    // same gamma, same start: same identity
    auto homotopy_c = (1-t)*sys + gamma_a*t*start_a;
    homotopy_c.AddPathVariable(t);
    BOOST_CHECK(homotopy_a.IsSame(homotopy_c));
}

BOOST_AUTO_TEST_CASE(serialization_round_trip_preserves_digest)
{
    auto original = Parse(kCircleLine);
    original.Homogenize();
    original.AutoPatch();

    std::stringstream archive_stream;
    {
        boost::archive::text_oarchive oa(archive_stream);
        oa << original;
    }
    System loaded;
    {
        boost::archive::text_iarchive ia(archive_stream);
        ia >> loaded;
    }
    BOOST_CHECK_EQUAL(original.ContentDigest().Hex(), loaded.ContentDigest().Hex());
    BOOST_CHECK(original.IsSame(loaded));
}

// ---- Seal(): hashcons-on-freeze ----

BOOST_AUTO_TEST_CASE(copy_is_same_as_original_including_prehom_snapshot)
{
    auto original = Parse(kCircleLine);
    original.Homogenize();   // populates the pre-homogenization snapshot
    System const copy(original);
    BOOST_CHECK(copy.IsSame(original));   // regression: copy ctor must carry prehom functions
}

BOOST_AUTO_TEST_CASE(seal_memoizes_and_is_idempotent)
{
    auto sys = Parse(kCircleLine);
    auto const fresh = sys.ContentDigest();
    BOOST_CHECK(!sys.IsSealed());

    sys.Seal();
    BOOST_CHECK(sys.IsSealed());
    BOOST_CHECK(fresh == sys.ContentDigest());   // memo agrees with fresh compute
    sys.Seal();                                  // idempotent
    BOOST_CHECK(fresh == sys.ContentDigest());
}

BOOST_AUTO_TEST_CASE(every_structural_mutator_throws_when_sealed)
{
    auto sys = Parse(kCircleLine);
    sys.Seal();

    auto x = bertini::node::Variable::Make("x");
    auto w = bertini::node::Variable::Make("w");
    auto other = Parse(kCircleLine);

    BOOST_CHECK_THROW(sys.AddFunction(x + 1), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.AddFunctions({x + 1}), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.AddVariableGroup({w}), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.AddHomVariableGroup({w}), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.AddUngroupedVariable(w), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.AddUngroupedVariables({w}), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.AddParameter(w), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.AddParameters({w}), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.AddPathVariable(w), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.Homogenize(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.AutoPatch(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.CopyPatches(other), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.CopyVariableStructure(other), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.ClearFunctions(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.ClearBlocks(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.ClearVariables(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.SimplifyFunctions(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.Simplify(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.ReorderFunctionsByDegreeDecreasing(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.ReorderFunctionsByDegreeIncreasing(), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys += other, bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys *= (x + 1), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.SetVariableGroups({{w}}), bertini::InvalidOperation);
    BOOST_CHECK_THROW(sys.AddBlock(bertini::blocks::PolynomialBlock{}), bertini::InvalidOperation);
}

BOOST_AUTO_TEST_CASE(transient_operations_work_on_a_sealed_system)
{
    auto sys = Parse(kCircleLine);
    sys.Seal();
    auto const digest = sys.ContentDigest();

    EvaluateAt(sys, 50);    // transient
    sys.Differentiate();    // derived cache

    // evaluation on a sealed system
    bertini::Vec<bertini::complex_dbl> values(2), point(2);
    point << bertini::complex_dbl(1.0, 0.0), bertini::complex_dbl(0.0, 1.0);
    sys.EvalInPlace(values, point);

    BOOST_CHECK(digest == sys.ContentDigest());
    BOOST_CHECK(sys.IsSealed());
}

BOOST_AUTO_TEST_CASE(copy_of_sealed_system_is_unsealed_and_mutable)
{
    auto sys = Parse(kCircleLine);
    sys.Seal();

    System copy(sys);
    BOOST_CHECK(!copy.IsSealed());
    BOOST_CHECK(copy.IsSame(sys));

    auto w = bertini::node::Variable::Make("w");
    BOOST_CHECK_NO_THROW(copy.AddUngroupedVariable(w));   // the copy-on-write escape hatch
    BOOST_CHECK(!copy.IsSame(sys));

    System assigned;
    assigned = sys;
    BOOST_CHECK(!assigned.IsSealed());
}

BOOST_AUTO_TEST_CASE(seal_flag_round_trips_serialization_and_digest_rememoizes)
{
    auto original = Parse(kCircleLine);
    original.Seal();

    std::stringstream archive_stream;
    {
        boost::archive::text_oarchive oa(archive_stream);
        oa << original;
    }
    System loaded;
    {
        boost::archive::text_iarchive ia(archive_stream);
        ia >> loaded;
    }
    BOOST_CHECK(loaded.IsSealed());
    BOOST_CHECK(loaded.IsSame(original));   // digest recomputed on demand, then memoized
    auto w = bertini::node::Variable::Make("w");
    BOOST_CHECK_THROW(loaded.AddUngroupedVariable(w), bertini::InvalidOperation);
}

// ---- InternSystem: the weak intern table ----

BOOST_AUTO_TEST_CASE(intern_hit_returns_the_live_representative)
{
    auto first = std::make_shared<System>(Parse(kCircleLine));
    auto second = std::make_shared<System>(Parse(kCircleLine));   // equal content, distinct object
    BOOST_REQUIRE(first != second);

    auto rep_a = bertini::InternSystem(first);
    BOOST_CHECK(rep_a == first);            // miss: candidate becomes representative
    BOOST_CHECK(first->IsSealed());         // interning seals

    auto rep_b = bertini::InternSystem(second);
    BOOST_CHECK(rep_b == rep_a);            // hit: the SAME shared object comes back
}

BOOST_AUTO_TEST_CASE(intern_distinguishes_different_content)
{
    auto a = std::make_shared<System>(Parse("function f; variable_group x; f = x^5-1;"));
    auto b = std::make_shared<System>(Parse("function f; variable_group x; f = x^5-2;"));
    BOOST_CHECK(bertini::InternSystem(a) != bertini::InternSystem(b));
}

BOOST_AUTO_TEST_CASE(intern_table_is_weak_and_self_cleans)
{
    std::string const recipe = "function f; variable_group x; f = x^7 - 42;";
    {
        auto ephemeral = std::make_shared<System>(Parse(recipe));
        auto rep = bertini::InternSystem(ephemeral);
        BOOST_CHECK(rep == ephemeral);
    }   // last owner drops; the table's weak_ptr is now expired

    // a fresh equal system becomes a NEW representative (no dangling resurrection)
    auto fresh = std::make_shared<System>(Parse(recipe));
    auto rep = bertini::InternSystem(fresh);
    BOOST_CHECK(rep == fresh);
}

// ---- re-intern-on-load: LoadSystemUnified ----

BOOST_AUTO_TEST_CASE(loaded_system_unifies_with_the_live_representative)
{
    auto live = std::make_shared<System>(Parse(kCircleLine));
    live->Homogenize();
    live->AutoPatch();

    std::stringstream archive_stream;
    {
        boost::archive::text_oarchive oa(archive_stream);
        oa << *live;
    }

    auto rep = bertini::InternSystem(live);
    BOOST_REQUIRE(rep == live);

    auto loaded = bertini::LoadSystemUnified(archive_stream);
    BOOST_CHECK(loaded == live);   // the loaded copy was discarded for the live one
}

BOOST_AUTO_TEST_CASE(reintern_nodes_preserves_digest_and_unifies_node_pointers)
{
    auto original = Parse(kCircleLine);
    original.Homogenize();

    std::stringstream archive_stream;
    {
        boost::archive::text_oarchive oa(archive_stream);
        oa << original;
    }
    System loaded;
    {
        boost::archive::text_iarchive ia(archive_stream);
        ia >> loaded;
    }

    // the load itself re-interns (ADR-0068): content-equal AND node-shared, with nothing asked
    // of the caller
    BOOST_REQUIRE(loaded.IsSame(original));
    auto const digest_before = loaded.ContentDigest();
    BOOST_CHECK(loaded.GetNaturalFunctions().front() == original.GetNaturalFunctions().front());
    BOOST_CHECK(loaded.VariableOrdering() == original.VariableOrdering());   // shared_ptr equality per entry

    // doing it again by hand changes nothing
    bertini::node::ReinternMemo memo;
    loaded.ReinternNodes(memo);

    BOOST_CHECK(digest_before == loaded.ContentDigest());
    BOOST_CHECK(loaded.GetNaturalFunctions().front() == original.GetNaturalFunctions().front());
    BOOST_CHECK(loaded.VariableOrdering() == original.VariableOrdering());
}

BOOST_AUTO_TEST_CASE(two_archives_of_one_system_load_to_one_object)
{
    auto source = Parse("function f; variable_group x,y; f = x^4 - y + 17;");

    auto archive_once = [&source]() {
        std::stringstream s;
        boost::archive::text_oarchive oa(s);
        oa << source;
        return s.str();
    };
    std::stringstream first(archive_once()), second(archive_once());

    auto a = bertini::LoadSystemUnified(first);
    auto b = bertini::LoadSystemUnified(second);
    BOOST_CHECK(a == b);   // one interned representative
    BOOST_CHECK(a->IsSealed());
}

BOOST_AUTO_TEST_CASE(loaded_blend_homotopy_unifies_recursively)
{
    // a homotopy with a blend block (operand systems + gamma coefficient nodes)
    auto target = Parse(kCircleLine);
    target.Homogenize();
    target.AutoPatch();
    bertini::start_system::TotalDegreeBinomial start(target);
    auto t = bertini::node::Variable::Make("t");
    auto homotopy = (1-t)*target + bertini::node::Rational::Make(3, 7, 1, 11)*t*start;
    homotopy.AddPathVariable(t);

    std::stringstream archive_stream;
    {
        boost::archive::text_oarchive oa(archive_stream);
        oa << homotopy;
    }
    System loaded;
    {
        boost::archive::text_iarchive ia(archive_stream);
        ia >> loaded;
    }

    auto const digest_before = loaded.ContentDigest();
    bertini::node::ReinternMemo memo;
    loaded.ReinternNodes(memo);

    BOOST_CHECK(digest_before == loaded.ContentDigest());   // recursion changed nothing
    BOOST_CHECK(loaded.IsSame(homotopy));
    BOOST_CHECK(loaded.GetPathVariable() == homotopy.GetPathVariable());

    // evaluation still works after the remap (blocks recompiled against reinterned nodes)
    // no precision setup needed: evaluation aligns the system to its point (#377)
    bertini::Vec<bertini::complex_dbl> values(loaded.NumTotalFunctions()), point(loaded.NumVariables());
    for (Eigen::Index ii = 0; ii < point.size(); ++ii)
        point(ii) = bertini::complex_dbl(0.5, 0.25);
    loaded.EvalInPlace(values, point, bertini::complex_dbl(0.7, 0.0));
    BOOST_CHECK(values.allFinite());
}

// ---- combining systems compares the VARIABLES (ADR-0068) ----
//
// Every operation that combines systems -- Concatenate, MakeStraightLineHomotopy, += --
// asks one question: are these over the same variables, in the same groups, in the same order?
// The homotopy builders used to count instead, and blended (x, y) with (y, x) by position.


/// A system over the given variables, in the given groups, with the given functions.
System Over(std::vector<bertini::VariableGroup> const& groups,
            std::vector<std::shared_ptr<bertini::node::Node>> const& functions)
{
    System s;
    for (auto const& g : groups)
        s.AddVariableGroup(g);
    for (auto const& f : functions)
        s.AddFunction(f);
    return s;
}

/// The system after a round trip through a text archive.
System ThroughAnArchive(System const& original)
{
    std::stringstream archive_stream;
    {
        boost::archive::text_oarchive oa(archive_stream);
        oa << original;
    }
    System loaded;
    {
        boost::archive::text_iarchive ia(archive_stream);
        ia >> loaded;
    }
    return loaded;
}

/// The message a callable throws, or the empty string if it does not throw.
template <typename F>
std::string Refusal(F&& f)
{
    try { f(); }
    catch (std::runtime_error const& e) { return e.what(); }
    return "";
}


BOOST_AUTO_TEST_CASE(a_loaded_system_recombines_with_its_original)
{
    using bertini::node::Variable;
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto circle = Over({{x, y}}, {x*x + y*y - 1});
    auto line = Over({{x, y}}, {x - y});

    auto loaded = ThroughAnArchive(line);
    BOOST_CHECK(loaded.VariableOrdering() == line.VariableOrdering());   // THE x, THE y

    auto both = bertini::Concatenate(circle, loaded);
    BOOST_CHECK_EQUAL(both.NumTotalFunctions(), 2u);

    bertini::Vec<bertini::complex_dbl> point(2), values(2);
    point << bertini::complex_dbl(2.0, 0.0), bertini::complex_dbl(5.0, 0.0);
    both.EvalInPlace(values, point);
    BOOST_CHECK_SMALL(abs(values(0) - bertini::complex_dbl(28.0, 0.0)), 1e-12);   // 4 + 25 - 1
    BOOST_CHECK_SMALL(abs(values(1) - bertini::complex_dbl(-3.0, 0.0)), 1e-12);   // 2 - 5
}

BOOST_AUTO_TEST_CASE(a_loaded_homogenized_system_recombines_with_its_original)
{
    // the cellular port's case: three copies homogenized one by one, the fixed one patched
    using bertini::node::Variable;
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto fixed = ThroughAnArchive(Over({{x, y}}, {x*x + y*y - 1}));
    auto start = ThroughAnArchive(Over({{x, y}}, {x - 2}));
    auto end   = ThroughAnArchive(Over({{x, y}}, {y - 3}));
    fixed.Homogenize();
    fixed.AutoPatch();
    start.Homogenize();
    end.Homogenize();

    BOOST_CHECK(fixed.VariableOrdering() == start.VariableOrdering());
    BOOST_CHECK_NO_THROW(bertini::MakeStraightLineHomotopy(end, start, fixed, bertini::Gamma::None(), "t"));
    BOOST_CHECK_NO_THROW(bertini::Concatenate(fixed, end));
}

BOOST_AUTO_TEST_CASE(a_different_order_is_refused_by_every_combining_operation)
{
    using bertini::node::Variable;
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto xy = Over({{x, y}}, {x - 2});
    auto yx = Over({{y, x}}, {y - 3});
    auto fixed = Over({{x, y}}, {x + y - 5});

    auto const gamma = bertini::Gamma::None();
    for (auto const& said : {
            Refusal([&]{ bertini::Concatenate(xy, yx); }),
            Refusal([&]{ bertini::MakeStraightLineHomotopy(xy, yx, gamma, "t"); }),
            Refusal([&]{ bertini::MakeStraightLineHomotopy(yx, xy, fixed, gamma, "t"); }),
            Refusal([&]{ auto sum = xy; sum += yx; }) })
    {
        BOOST_CHECK_MESSAGE(said.find("same variables in a different order") != std::string::npos,
                            "expected a refusal naming the order, got: '" << said << "'");
        BOOST_CHECK(said.find("(x, y)") != std::string::npos);
        BOOST_CHECK(said.find("(y, x)") != std::string::npos);
    }
}

BOOST_AUTO_TEST_CASE(the_same_order_blends_the_rows_it_was_given)
{
    // the measured defect: end rows over (y, x), blended by position, evaluated y - 3 at
    // (x, y) = (7, 11) as 7 - 3.  Over (x, y) the row is what it says.
    using bertini::node::Variable;
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto fixed = Over({{x, y}}, {x + y - 5});
    auto start = Over({{x, y}}, {x - 2});
    auto end   = Over({{x, y}}, {y - 3});
    auto homotopy = bertini::MakeStraightLineHomotopy(end, start, fixed, bertini::Gamma::None(), "t");

    bertini::Vec<bertini::complex_dbl> point(2), values(2);
    point << bertini::complex_dbl(7.0, 0.0), bertini::complex_dbl(11.0, 0.0);
    homotopy.EvalInPlace(values, point, bertini::complex_dbl(0.0, 0.0));
    BOOST_CHECK_SMALL(abs(values(0) - bertini::complex_dbl(13.0, 0.0)), 1e-12);   // 7 + 11 - 5
    BOOST_CHECK_SMALL(abs(values(1) - bertini::complex_dbl(8.0, 0.0)), 1e-12);    // 11 - 3
}

BOOST_AUTO_TEST_CASE(a_different_grouping_is_refused)
{
    using bertini::node::Variable;
    auto x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    auto one_group = Over({{x, y, z}}, {x - 1});
    auto two_groups = Over({{x, y}, {z}}, {z - 1});

    BOOST_CHECK(one_group.VariableOrdering() == two_groups.VariableOrdering());   // same order...
    auto const said = Refusal([&]{ bertini::Concatenate(one_group, two_groups); });
    BOOST_CHECK_MESSAGE(said.find("the grouping does not") != std::string::npos, said);   // ...but
    BOOST_CHECK(!Refusal([&]{ bertini::MakeStraightLineHomotopy(one_group, two_groups,
                                                                bertini::Gamma::None(), "t"); }).empty());
}

BOOST_AUTO_TEST_CASE(different_variables_are_refused)
{
    using bertini::node::Variable;
    auto x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    auto xy = Over({{x, y}}, {x - 1});
    auto xz = Over({{x, z}}, {z - 1});       // overlapping
    auto just_z = Over({{z}}, {z - 1});      // disjoint, and a different count

    BOOST_CHECK(Refusal([&]{ bertini::Concatenate(xy, xz); }).find("different variables") != std::string::npos);
    BOOST_CHECK(Refusal([&]{ bertini::Concatenate(xy, just_z); }).find("different variables") != std::string::npos);
    BOOST_CHECK(!Refusal([&]{ bertini::MakeStraightLineHomotopy(xy, xz, bertini::Gamma::None(), "t"); }).empty());
}

BOOST_AUTO_TEST_CASE(a_projective_system_and_an_affine_one_are_refused_with_the_useful_diagnosis)
{
    using bertini::node::Variable;
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto affine = Over({{x, y}}, {x - 1});
    auto projective = Over({{x, y}}, {y - 1});
    projective.Homogenize();

    auto const said = Refusal([&]{ bertini::Concatenate(affine, projective); });
    BOOST_CHECK_MESSAGE(said.find("One of them is projective and the other is affine") != std::string::npos, said);
}

BOOST_AUTO_TEST_CASE(a_system_that_declares_no_variables_takes_the_others)
{
    using bertini::node::Variable;
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto declared = Over({{x, y}}, {x*x + y*y - 1});
    auto bare = Over({}, {x - y});                       // functions, and nothing said of variables
    BOOST_REQUIRE_EQUAL(bare.NumVariables(), 0u);

    // either way round
    auto first = bertini::Concatenate(declared, bare);
    auto second = bertini::Concatenate(bare, declared);
    BOOST_CHECK(first.VariableOrdering() == declared.VariableOrdering());
    BOOST_CHECK(second.VariableOrdering() == declared.VariableOrdering());
    BOOST_CHECK_EQUAL(first.NumTotalFunctions(), 2u);
    BOOST_CHECK_EQUAL(second.NumTotalFunctions(), 2u);

    bertini::Vec<bertini::complex_dbl> point(2), values(2);
    point << bertini::complex_dbl(2.0, 0.0), bertini::complex_dbl(5.0, 0.0);
    second.EvalInPlace(values, point);
    BOOST_CHECK_SMALL(abs(values(0) - bertini::complex_dbl(-3.0, 0.0)), 1e-12);   // bare came first
    BOOST_CHECK_SMALL(abs(values(1) - bertini::complex_dbl(28.0, 0.0)), 1e-12);

    // the homotopy builders too: moving rows given as bare functions are over the fixed system's
    auto start = Over({}, {x - 2});
    auto end = Over({}, {y - 3});
    auto homotopy = bertini::MakeStraightLineHomotopy(end, start, declared, bertini::Gamma::None(), "t");
    BOOST_CHECK(homotopy.VariableOrdering() == declared.VariableOrdering());
    homotopy.EvalInPlace(values, point, bertini::complex_dbl(0.0, 0.0));
    BOOST_CHECK_SMALL(abs(values(1) - bertini::complex_dbl(2.0, 0.0)), 1e-12);    // 5 - 3
}

BOOST_AUTO_TEST_CASE(adopting_is_refused_when_there_is_a_structure_to_compare)
{
    using bertini::node::Variable;
    auto x = Variable::Make("x"), y = Variable::Make("y");
    auto xy = Over({{x, y}}, {x - 1});
    auto yx = Over({{y, x}}, {y - 1});
    BOOST_CHECK_THROW(bertini::AdoptVariableStructure(xy, yx), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(a_loaded_slice_is_over_the_same_variables)
{
    using bertini::node::Variable;
    bertini::VariableGroup vars{Variable::Make("x"), Variable::Make("y")};
    auto slice = bertini::Slice::RandomComplex(vars, 1);

    std::stringstream archive_stream;
    {
        boost::archive::text_oarchive oa(archive_stream);
        oa << slice;
    }
    bertini::Slice loaded;
    {
        boost::archive::text_iarchive ia(archive_stream);
        ia >> loaded;
    }
    BOOST_CHECK(loaded.Variables() == vars);      // shared_ptr equality per entry
}

// A circle with linear forms added four ways: as a slice with no name, as a slice with a name, as
// a slice that has no value yet, and as equations of the problem.  They put a structured block's
// encoding (its name, whether it is a slice, its coefficients or its lack of them) under the
// fixture and the registry, which the parsed systems, all polynomial, do not reach.
void AddSystemsWithLinearForms(std::map<std::string, System>& systems_by_name)
{
    const bertini::ScopedDefaultPrecision precision_of_the_coefficients(30);
    bertini::VariableGroup const variables{bertini::node::Variable::Make("x"), bertini::node::Variable::Make("y")};
    bertini::Mat<bertini::complex_mp> coefficients(1, 3);
    coefficients << bertini::complex_mp(2, -1), bertini::complex_mp(-3, 5), bertini::complex_mp(7, 4);
    auto const slice = bertini::Slice::FromCoefficients(variables, coefficients);
    auto const circle = [](){ return Parse("function f; variable_group x,y; f = x^2 + y^2 - 1;"); };

    auto with_slice = circle();
    with_slice.AddSlice(slice);
    systems_by_name.emplace("circle_slice", std::move(with_slice));

    auto with_named_slice = circle();
    with_named_slice.AddSlice(slice, "L");
    systems_by_name.emplace("circle_slice_named", std::move(with_named_slice));

    auto with_slice_of_no_value = circle();
    with_slice_of_no_value.AddSliceOfDimension(1, "L");
    systems_by_name.emplace("circle_slice_with_no_value", std::move(with_slice_of_no_value));

    auto with_linear_forms = circle();
    with_linear_forms.AddBlock(slice.AsLinearFormsBlock());
    systems_by_name.emplace("circle_linear_forms", std::move(with_linear_forms));

    // the parameter homotopy of the circle with a slice of two forms, of which one moves: with
    // its start and target and a stated gamma, and with a gamma to be drawn and no start and target yet
    bertini::Mat<bertini::complex_mp> two_forms(2, 3);
    two_forms << bertini::complex_mp(2, -1), bertini::complex_mp(-3, 5), bertini::complex_mp(7, 4),
                 bertini::complex_mp(1, 6), bertini::complex_mp(4, -2), bertini::complex_mp(-5, 3);
    bertini::Mat<bertini::complex_mp> second_form_moved = two_forms;
    second_form_moved.row(1) << bertini::complex_mp(-8, 1), bertini::complex_mp(3, 3), bertini::complex_mp(2, -7);
    auto with_two_forms = circle();
    with_two_forms.AddSlice(bertini::Slice::FromCoefficients(variables, two_forms), "L");
    auto const L = with_two_forms.SliceNamed("L");
    auto const stated_gamma = bertini::Gamma::Value(bertini::ExactNumber(bertini::mpq_rational(3, 5), bertini::mpq_rational(4, 5)));
    systems_by_name.emplace("circle_slice_moving",
        bertini::MakeParameterHomotopyAsGiven(with_two_forms, stated_gamma)
            .Specialize(bertini::ParameterValues{{L, bertini::Slice::FromCoefficients(variables, two_forms)}},
                        bertini::ParameterValues{{L, bertini::Slice::FromCoefficients(variables, second_form_moved)}})
            .AsSystem());
    systems_by_name.emplace("circle_slice_moving_with_no_start_and_target",
        bertini::MakeParameterHomotopyAsGiven(with_two_forms, bertini::Gamma::Random()).AsSystem());
}

// ---- the golden fixture: cross-session digest stability ----

BOOST_AUTO_TEST_CASE(golden_digests_match_committed_fixture)
{
    PinnedCanonicalization const pin;

    // deterministic recipes only (no randomness), so the digests are reproducible forever
    std::map<std::string, System> recipes;
    recipes.emplace("single_var", Parse("function f; variable_group x; f = x+1;"));
    recipes.emplace("circle_line", Parse(kCircleLine));
    recipes.emplace("rational_coeffs", Parse("function f; variable_group x,y; f = (1/3)*x^3 - y + 2;"));
    recipes.emplace("transcendental", Parse("function f; variable_group x; f = sin(x) + 3*exp(x);"));
    recipes.emplace("tied_terms", Parse(kTiedTerms));
    {
        auto homogenized = Parse(kCircleLine);
        homogenized.Homogenize();   // deterministic: no random coefficients involved
        recipes.emplace("circle_line_homogenized", std::move(homogenized));
    }
    AddSystemsWithLinearForms(recipes);

    auto const fixture_path =
        std::filesystem::path(__FILE__).parent_path() / ".." / "data" / "system_digest_fixture.txt";

    std::map<std::string, std::string> expected;
    {
        std::ifstream fixture(fixture_path);
        BOOST_REQUIRE_MESSAGE(fixture.good(), "golden fixture missing: " << fixture_path);
        std::string name, hex;
        while (fixture >> name >> hex)
            expected[name] = hex;
    }

    for (auto const& [name, sys] : recipes)
    {
        auto const it = expected.find(name);
        if (it == expected.end())
        {
            BOOST_ERROR("fixture is missing recipe '" << name << "'; its current digest is "
                << sys.ContentDigest().Hex());
            continue;
        }
        BOOST_CHECK_MESSAGE(sys.ContentDigest().Hex() == it->second,
            "DIGEST DRIFT for '" << name << "': expected " << it->second
            << " got " << sys.ContentDigest().Hex()
            << " -- if intentional, bump b2sysenc/<n> and the fixture in the same commit");
    }
}

// ---- the version registry: the bump itself is under test ----

// The golden fixture above catches encoding DRIFT, but a wholesale fixture regeneration
// could silently skip the version bump (digests include the version token, so regenerated
// digests always "match" whatever token is compiled in).  This registry closes that gap:
// core/test/data/system_encoding_versions.txt maps every b2sysenc version ever used to the hash of
// the encoding FUNCTION itself -- the fixture recipes' canonical texts with the version
// token (the first whitespace-delimited word) stripped.  If the encoder's output changes,
// the keyspace hash moves, and the only honest fix is to bump the b2sysenc version and
// APPEND a new registry line (never edit an existing line; line k must carry version
// suffix k, so rewriting history is loud).
BOOST_AUTO_TEST_CASE(encoding_version_is_bumped_when_the_encoding_changes)
{
    PinnedCanonicalization const pin;

    std::map<std::string, System> recipes;
    recipes.emplace("single_var", Parse("function f; variable_group x; f = x+1;"));
    recipes.emplace("circle_line", Parse(kCircleLine));
    recipes.emplace("rational_coeffs", Parse("function f; variable_group x,y; f = (1/3)*x^3 - y + 2;"));
    recipes.emplace("transcendental", Parse("function f; variable_group x; f = sin(x) + 3*exp(x);"));
    recipes.emplace("tied_terms", Parse(kTiedTerms));
    {
        auto homogenized = Parse(kCircleLine);
        homogenized.Homogenize();
        recipes.emplace("circle_line_homogenized", std::move(homogenized));
    }
    AddSystemsWithLinearForms(recipes);

    std::string current_version;
    std::string all;
    for (auto const& [name, sys] : recipes)
    {
        auto const text = sys.CanonicalEncodingText();
        auto const space = text.find(' ');
        BOOST_REQUIRE_MESSAGE(space != std::string::npos, "encoding of '" << name << "' has no version token");
        current_version = text.substr(0, space);
        all += name + "\n" + text.substr(space + 1) + "\n";
    }
    auto const keyspace = bertini::detail::Sha256(all).Hex();

    auto const registry_path =
        std::filesystem::path(__FILE__).parent_path() / ".." / "data" / "system_encoding_versions.txt";
    auto const registry = bertini::testing::ReadEncodingRegistry(registry_path, 1);   // keyspace only
    bertini::testing::CheckEncodingRegistryShape(registry, "b2sysenc/", current_version, registry_path);

    BOOST_CHECK_MESSAGE(registry.back().hashes[0] == keyspace,
        "the system ENCODING changed under existing version token " << current_version
        << " (registered keyspace " << registry.back().hashes[0] << ", current " << keyspace
        << ") -- " << bertini::testing::AdviceForMovedHash(registry, "b2sysenc/", "keyspace hash", keyspace));
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace system_identity_test_tests
