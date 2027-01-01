//This file is part of Bertini 2.
//
//archive_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//archive_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with archive_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file Tests that text archives of systems read back whatever doubles they hold, and that the
holders of coefficients archive their masters alone (#708, ADR-0132).

An archive written before #708 holds each holder's double and multiprecision working copies
too; `core/test/data/archives_v0/` has four, written by `make_v0_archives.py` with a build from
before the change, with the systems' values at a point.
*/

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include <boost/test/unit_test.hpp>
#include <boost/archive/text_oarchive.hpp>

#include "bertini2/text_archive.hpp"
#include "bertini2/system/slice.hpp"
#include "bertini2/system/system.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace archive_test_tests {

using bertini::System;
using bertini::Slice;
using bertini::VariableGroup;
using bertini::complex_dbl;
using bertini::complex_mp;
template <typename T> using Vec = bertini::Vec<T>;
template <typename T> using Mat = bertini::Mat<T>;
using bertini::node::Variable;

std::filesystem::path ArchivesV0()
{
    return std::filesystem::path(__FILE__).parent_path() / ".." / "data" / "archives_v0";
}

std::string ReadFile(std::filesystem::path const& path)
{
    std::ifstream in(path);
    BOOST_REQUIRE_MESSAGE(in, "cannot open " << path.string());
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

template <typename T>
std::string Written(T const& t)
{
    std::ostringstream out;
    {
        boost::archive::text_oarchive oa(out);
        oa << t;
    }
    return out.str();
}

template <typename T>
T Read(std::string const& text)
{
    T t;
    std::istringstream in(text);
    {
        bertini::TextIArchive ia(in);
        ia >> t;
    }
    return t;
}

// The expected values of the fixtures: name -> values, from values.txt.
std::vector<complex_dbl> ExpectedValues(std::string const& name)
{
    std::istringstream lines(ReadFile(ArchivesV0() / "values.txt"));
    std::string line;
    while (std::getline(lines, line))
    {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream words(line);
        std::string first;
        words >> first;
        if (first != name)
            continue;
        std::vector<complex_dbl> values;
        std::string re, im;
        while (words >> re >> im)
            values.emplace_back(std::stod(re), std::stod(im));
        return values;
    }
    BOOST_FAIL("no values for " << name);
    return {};
}

Vec<complex_dbl> FixturePoint(System const& sys)
{
    Vec<complex_dbl> p(static_cast<Eigen::Index>(sys.NumVariables()));
    const complex_dbl coordinates[4] = {{0.3, 0.2}, {-0.7, 0.1}, {1.1, -0.4}, {0.9, 0.05}};
    for (Eigen::Index ii = 0; ii < p.size(); ++ii)
        p(ii) = coordinates[ii];
    return p;
}

void CheckValues(System const& sys, std::string const& name)
{
    auto expected = ExpectedValues(name);
    Vec<complex_dbl> v = sys.Eval(FixturePoint(sys));
    BOOST_REQUIRE_EQUAL(static_cast<size_t>(v.size()), expected.size());
    for (size_t ii = 0; ii < expected.size(); ++ii)
        BOOST_CHECK_SMALL(std::abs(v(static_cast<Eigen::Index>(ii)) - expected[ii]), 1e-12 * std::max(1.0, std::abs(expected[ii])));
}

const std::vector<std::string> fixtures{"linear_forms_subnormal", "randomization", "products_of_linears", "patch"};


BOOST_AUTO_TEST_SUITE(archives)

BOOST_AUTO_TEST_CASE(subnormal_doubles_read_back_as_written)
{
    const double smallest_normal = std::numeric_limits<double>::min();
    const std::vector<double> doubles{6.9e-312, -4.2e-315, std::numeric_limits<double>::denorm_min(),
                                      -std::numeric_limits<double>::denorm_min(), smallest_normal / 2,
                                      smallest_normal, 0.0, -0.0, 1.0 / 3, -2.5e300,
                                      std::numeric_limits<double>::max()};
    auto back = Read<std::vector<double>>(Written(doubles));
    BOOST_REQUIRE_EQUAL(back.size(), doubles.size());
    for (size_t ii = 0; ii < doubles.size(); ++ii)
    {
        BOOST_CHECK_EQUAL(back[ii], doubles[ii]);
        BOOST_CHECK_EQUAL(std::signbit(back[ii]), std::signbit(doubles[ii]));
    }

    const std::vector<float> floats{1e-40f, -std::numeric_limits<float>::denorm_min(), 0.5f};
    auto floats_back = Read<std::vector<float>>(Written(floats));
    for (size_t ii = 0; ii < floats.size(); ++ii)
        BOOST_CHECK_EQUAL(floats_back[ii], floats[ii]);

    // and the numbers around them, integers included, are read as they were
    const std::vector<int> ints{-3, 0, 7};
    BOOST_CHECK(Read<std::vector<int>>(Written(ints)) == ints);
}

BOOST_AUTO_TEST_CASE(a_double_too_large_or_malformed_is_still_refused)
{
    // Checked on a stream imbued with the facet, not through an archive: a test that made the
    // archive throw died on Windows with an access violation in the exception's handling (the
    // first CI run of #709), for a reason not established.  A failed read is what makes the
    // archive throw, and that is the facet's part.
    auto failed_read = [](std::string const& text, double& d) {
        std::istringstream in(text);
        in.imbue(std::locale(in.getloc(), new bertini::SubnormalReadingNumGet));
        d = 1;
        in >> d;
        return in.fail();
    };
    double d;
    BOOST_CHECK(failed_read("1e999", d));
    BOOST_CHECK_EQUAL(d, std::numeric_limits<double>::max());
    BOOST_CHECK(failed_read("-1e999", d));
    BOOST_CHECK_EQUAL(d, -std::numeric_limits<double>::max());
    BOOST_CHECK(failed_read("1e", d));
    BOOST_CHECK(failed_read("-", d));
    BOOST_CHECK(failed_read("x", d));
    BOOST_CHECK(!failed_read("6.9e-312", d));
    BOOST_CHECK_EQUAL(d, 6.9e-312);
}

BOOST_AUTO_TEST_CASE(the_archive_gives_the_stream_its_locale_back)
{
    std::istringstream in(Written(2.0));
    const auto before = in.getloc();
    {
        bertini::TextIArchive ia(in);
        double d;
        ia >> d;
        BOOST_CHECK_EQUAL(d, 2.0);
    }
    BOOST_CHECK(in.getloc() == before);
}

BOOST_AUTO_TEST_CASE(a_system_with_subnormal_coefficients_round_trips)
{
    auto x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
    VariableGroup vars{x, y, z};
    Mat<complex_mp> M(2, 4);
    M << complex_mp(1), complex_mp(-1), complex_mp(-5), complex_mp("6.9e-312"),
         complex_mp(2), complex_mp(1) / 3, complex_mp(1), complex_mp("-4.2e-315");
    System original = Slice::FromCoefficients(vars, M).AsSystem();

    System back = Read<System>(Written(original));
    Vec<complex_dbl> p(3);
    p << complex_dbl(0.3, 0.2), complex_dbl(-0.7, 0.1), complex_dbl(1.1, -0.4);
    Vec<complex_dbl> v0 = original.Eval(p), v1 = back.Eval(p);
    BOOST_REQUIRE_EQUAL(v0.size(), v1.size());
    for (Eigen::Index ii = 0; ii < v0.size(); ++ii)
        BOOST_CHECK_EQUAL(v0(ii), v1(ii));

    // and it evaluates at the origin to the constant terms themselves, subnormal in double
    Vec<complex_dbl> at_origin = back.Eval(Vec<complex_dbl>(Vec<complex_dbl>::Zero(3)));
    BOOST_CHECK_EQUAL(at_origin(0).real(), 6.9e-312);
    BOOST_CHECK_EQUAL(at_origin(1).real(), -4.2e-315);
}

BOOST_AUTO_TEST_CASE(the_working_copies_are_not_archived)
{
    // The double working copy of the constant 6.9e-312 is the double nearest it; an archive of
    // the double would write it at the archive's 17 digits.  The master is written at its own
    // precision, with different digits, so the double's rendering must not appear.
    auto x = Variable::Make("x");
    VariableGroup vars{x};
    Mat<complex_mp> M(1, 2);
    M << complex_mp(1), complex_mp("6.9e-312");
    std::ostringstream as_double;
    as_double << std::setprecision(std::numeric_limits<double>::digits10 + 2) << std::scientific << 6.9e-312;
    const std::string text = Written(Slice::FromCoefficients(vars, M).AsSystem());
    BOOST_CHECK_MESSAGE(text.find(as_double.str()) == std::string::npos,
                        "the archive holds the double working copy " << as_double.str());
}

BOOST_AUTO_TEST_CASE(an_archive_written_before_708_still_loads)
{
    for (auto const& name : fixtures)
    {
        BOOST_TEST_CONTEXT(name)
        {
            System sys = Read<System>(ReadFile(ArchivesV0() / (name + ".txt")));
            CheckValues(sys, name);
        }
    }
}

BOOST_AUTO_TEST_CASE(every_holder_round_trips_without_its_working_copies)
{
    // the four fixtures hold a linear-forms, a randomization and a products-of-linears block and a
    // patch: written again in the current format and read, each evaluates as before, in double
    // and in multiprecision
    for (auto const& name : fixtures)
    {
        BOOST_TEST_CONTEXT(name)
        {
            System first = Read<System>(ReadFile(ArchivesV0() / (name + ".txt")));
            System again = Read<System>(Written(first));
            CheckValues(again, name);

            bertini::ScopedDefaultPrecision at_fifty(50);
            Vec<complex_dbl> p = FixturePoint(first);
            Vec<complex_mp> pm(p.size());
            for (Eigen::Index ii = 0; ii < p.size(); ++ii)
                pm(ii) = complex_mp(p(ii).real(), p(ii).imag());
            Vec<complex_mp> v0 = first.Eval(pm), v1 = again.Eval(pm);
            for (Eigen::Index ii = 0; ii < v0.size(); ++ii)
                BOOST_CHECK(v0(ii) == v1(ii));
        }
    }
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace archive_test_tests
