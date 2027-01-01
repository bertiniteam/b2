//This file is part of Bertini 2.
//
//random_draws_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//random_draws_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with random_draws_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


// The draws of random.hpp (#519): each type gives what it says, at the precision it says, from
// the distribution it says; and a unit draw covers the whole circle at every precision (#713).

#include <boost/test/unit_test.hpp>

#include <cmath>
#include <complex>
#include <string>
#include <type_traits>
#include <vector>

#include "bertini2/random.hpp"
#include "bertini2/num_traits.hpp"

namespace random_draws_test_tests {

using bertini::real_mp;
using bertini::complex_mp;
using complex_dbl = std::complex<double>;

BOOST_AUTO_TEST_SUITE(random_draws)

// the type a draw gives is the one it names: a real type gives a real number
static_assert(std::is_same<decltype(bertini::RandomBoundedModulus<real_mp>()), real_mp>::value, "a real draw is real");
static_assert(std::is_same<decltype(bertini::RandomBox<double>()), double>::value, "a real draw is real");
static_assert(std::is_same<decltype(bertini::RandomUnit<real_mp>()), real_mp>::value, "a real draw is real");
static_assert(std::is_same<decltype(bertini::RandomUnit<complex_mp>()), complex_mp>::value, "a complex draw is complex");

BOOST_AUTO_TEST_CASE(multiprecision_draws_are_at_the_threads_precision)
{
    bertini::SetGlobalSeed(519);
    bertini::DefaultPrecision(30);
    BOOST_CHECK_EQUAL(bertini::RandomBox<real_mp>().precision(), 30);
    BOOST_CHECK_EQUAL(bertini::Precision(bertini::RandomBox<complex_mp>()), 30);
    BOOST_CHECK_EQUAL(bertini::RandomBoundedModulus<real_mp>().precision(), 30);
    BOOST_CHECK_EQUAL(bertini::Precision(bertini::RandomBoundedModulus<complex_mp>()), 30);
    BOOST_CHECK_EQUAL(bertini::Precision(bertini::RandomUnit<complex_mp>()), 30);
    {
        bertini::ScopedThreadPrecision const at_1000(1000);
        BOOST_CHECK_EQUAL(bertini::RandomBox<real_mp>().precision(), 1000);
        BOOST_CHECK_EQUAL(bertini::Precision(bertini::RandomUnit<complex_mp>()), 1000);
        BOOST_CHECK_EQUAL(bertini::Precision(bertini::RandomBoundedModulus<complex_mp>()), 1000);
    }
    BOOST_CHECK_EQUAL(bertini::DefaultPrecision(), 30);
}

BOOST_AUTO_TEST_CASE(each_draw_lies_where_its_distribution_says)
{
    using std::abs;
    bertini::SetGlobalSeed(519);
    bertini::DefaultPrecision(30);
    real_mp const quarter_root_of_two = pow(real_mp(2), real_mp(1) / 4);
    for (int ii = 0; ii < 200; ++ii)
    {
        real_mp const x = bertini::RandomBox<real_mp>();
        BOOST_CHECK(-1 <= x && x <= 1);
        complex_mp const z = bertini::RandomBox<complex_mp>();
        BOOST_CHECK(abs(real(z)) <= 1 && abs(imag(z)) <= 1);

        real_mp const b = bertini::RandomBoundedModulus<real_mp>();
        BOOST_CHECK(b != 0 && abs(b) <= 1);
        complex_mp const c = bertini::RandomBoundedModulus<complex_mp>();
        BOOST_CHECK(abs(c) > 0 && abs(c) <= quarter_root_of_two);

        real_mp const s = bertini::RandomUnit<real_mp>();
        BOOST_CHECK(s == 1 || s == -1);
        BOOST_CHECK_SMALL(static_cast<double>(abs(bertini::RandomUnit<complex_mp>()) - 1), 1e-25);

        double const d = bertini::RandomBoundedModulus<double>();
        BOOST_CHECK(d != 0 && std::abs(d) <= 1);
        BOOST_CHECK_SMALL(std::abs(bertini::RandomUnit<complex_dbl>()) - 1, 1e-14);
        double const u = bertini::RandomUnit<double>();
        BOOST_CHECK(u == 1 || u == -1);
    }
}

// #713: a unit drawn at a precision other than the default came only from the first quadrant,
// because its components were drawn from [0, 1); gamma was drawn that way.  Now a draw at a
// precision is the plain draw inside a ScopedThreadPrecision, and it reaches all four quadrants.
BOOST_AUTO_TEST_CASE(a_unit_drawn_at_the_ceiling_reaches_every_quadrant)
{
    bertini::SetGlobalSeed(713);
    bertini::DefaultPrecision(30);
    bool quadrant_seen[4] = {false, false, false, false};
    bertini::ScopedThreadPrecision const at_the_ceiling(bertini::MaxPrecisionAllowed());
    for (int ii = 0; ii < 64; ++ii)
    {
        complex_mp const z = bertini::RandomUnit<complex_mp>();
        int const quadrant = (real(z) >= 0 ? 0 : 1) + (imag(z) >= 0 ? 0 : 2);
        quadrant_seen[quadrant] = true;
    }
    for (int q = 0; q < 4; ++q)
        BOOST_CHECK_MESSAGE(quadrant_seen[q], "no unit drawn in quadrant " << q);
}

BOOST_AUTO_TEST_CASE(a_seed_reproduces_every_draw)
{
    auto draw_all = [] {
        std::vector<std::string> v;
        v.push_back(bertini::RandomBox<real_mp>().str());
        v.push_back(bertini::RandomBoundedModulus<complex_mp>().str());
        v.push_back(bertini::RandomUnit<complex_mp>().str());
        v.push_back(std::to_string(bertini::RandomBox<double>()));
        v.push_back(bertini::RandomRational(16).str());
        v.push_back(bertini::RandomInteger(16).str());
        return v;
    };
    bertini::DefaultPrecision(30);
    bertini::SetGlobalSeed(519);
    auto const first = draw_all();
    bertini::SetGlobalSeed(519);
    BOOST_CHECK(draw_all() == first);
    bertini::SetGlobalSeed(520);
    BOOST_CHECK(draw_all() != first);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace random_draws_test_tests
