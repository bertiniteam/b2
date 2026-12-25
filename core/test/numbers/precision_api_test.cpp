//This file is part of Bertini 2.
//
//test/numbers/precision_api_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/numbers/precision_api_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/numbers/precision_api_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team

// The precision interface of numbers (#119): Precision(x) reads, Precision(x, n) rounds x in place,
// AtPrecision(x, n) returns a rounded copy; DefaultPrecision and ThreadPrecision are the same pair
// for the precision new numbers get; the Scoped* guards put it back.

#include <boost/test/unit_test.hpp>

#include <stdexcept>

#include "bertini2/mpfr_complex.hpp"
#include "bertini2/mpfr_extensions.hpp"
#include "bertini2/num_traits.hpp"
#include "bertini2/eigen_extensions.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace precision_api_test_tests {

using namespace bertini;
namespace bmp = boost::multiprecision;

BOOST_AUTO_TEST_SUITE(precision_api)

BOOST_AUTO_TEST_CASE(the_setter_rounds_in_place_and_at_precision_returns_a_rounded_copy)
{
    DefaultPrecision(50);
    real_mp x = real_mp(1) / real_mp(3);
    real_mp rounded = x;
    Precision(rounded, 20);

    const real_mp copy = AtPrecision(x, 20);
    BOOST_CHECK_EQUAL(Precision(x), 50u);              // the original is untouched
    BOOST_CHECK_EQUAL(Precision(copy), 20u);
    BOOST_CHECK(copy == rounded);                      // rounded once, as the setter rounds
    BOOST_CHECK(copy != x);

    const complex_mp z(real_mp(1) / real_mp(3), real_mp(-2) / real_mp(7));
    const complex_mp z20 = AtPrecision(z, 20);
    BOOST_CHECK_EQUAL(Precision(z), 50u);
    BOOST_CHECK_EQUAL(Precision(z20), 20u);
    complex_mp z_rounded = z;
    Precision(z_rounded, 20);
    BOOST_CHECK(z20 == z_rounded);

    Vec<complex_mp> v(2);
    v << z, complex_mp(x);
    const Vec<complex_mp> v20 = AtPrecision(v, 20);
    BOOST_CHECK_EQUAL(Precision(v), 50u);
    BOOST_CHECK_EQUAL(PrecisionRequireUniform(v20), 20u);
    BOOST_CHECK(v20(0) == z_rounded);
}

BOOST_AUTO_TEST_CASE(a_double_has_one_precision)
{
    BOOST_CHECK_EQUAL(AtPrecision(1.5, DoublePrecision()), 1.5);
    BOOST_CHECK(AtPrecision(complex_dbl(1.5, -2), DoublePrecision()) == complex_dbl(1.5, -2));
    BOOST_CHECK_THROW(AtPrecision(1.5, 30), std::exception);
    double d = 1.5;
    BOOST_CHECK_THROW(Precision(d, 30), std::exception);
}

BOOST_AUTO_TEST_CASE(the_default_precision_is_the_global_one_and_this_threads)
{
    DefaultPrecision(40);
    BOOST_CHECK_EQUAL(DefaultPrecision(), 40u);
    BOOST_CHECK_EQUAL(ThreadPrecision(), 40u);
    BOOST_CHECK_EQUAL(complex_mp::default_precision(), 40u);
    BOOST_CHECK_EQUAL(complex_mp::thread_default_precision(), 40u);

    ThreadPrecision(60);                               // this thread only
    BOOST_CHECK_EQUAL(ThreadPrecision(), 60u);
    BOOST_CHECK_EQUAL(complex_mp::thread_default_precision(), 60u);
    BOOST_CHECK_EQUAL(DefaultPrecision(), 40u);
    BOOST_CHECK_EQUAL(Precision(real_mp(1)), 60u);     // what this thread makes follows its own
}

BOOST_AUTO_TEST_CASE(a_thread_guard_works_at_its_precision_and_restores_on_exit)
{
    DefaultPrecision(30);
    {
        const ScopedThreadPrecision at_seventy(70);
        BOOST_CHECK_EQUAL(ThreadPrecision(), 70u);
        BOOST_CHECK_EQUAL(Precision(complex_mp(1)), 70u);
        BOOST_CHECK_EQUAL(DefaultPrecision(), 30u);    // the global default is not touched
        {
            const ScopedThreadPrecision nested(45);
            BOOST_CHECK_EQUAL(ThreadPrecision(), 45u);
        }
        BOOST_CHECK_EQUAL(ThreadPrecision(), 70u);
    }
    BOOST_CHECK_EQUAL(ThreadPrecision(), 30u);
}

BOOST_AUTO_TEST_CASE(a_thread_guard_restores_when_the_scope_throws)
{
    DefaultPrecision(30);
    try
    {
        const ScopedThreadPrecision at_seventy(70);
        throw std::runtime_error("leaving by exception");
    }
    catch (std::runtime_error const&) {}
    BOOST_CHECK_EQUAL(ThreadPrecision(), 30u);
}

BOOST_AUTO_TEST_CASE(a_restore_only_thread_guard_lets_the_scope_change_the_precision)
{
    DefaultPrecision(30);
    {
        const ScopedThreadPrecision restore;
        BOOST_CHECK_EQUAL(ThreadPrecision(), 30u);
        ThreadPrecision(50);
        ThreadPrecision(90);                           // an escalating algorithm, say
    }
    BOOST_CHECK_EQUAL(ThreadPrecision(), 30u);
}

BOOST_AUTO_TEST_CASE(a_default_guard_restores_the_global_default_and_this_threads)
{
    DefaultPrecision(30);
    ThreadPrecision(35);
    {
        const ScopedDefaultPrecision at_eighty(80);
        BOOST_CHECK_EQUAL(DefaultPrecision(), 80u);
        BOOST_CHECK_EQUAL(ThreadPrecision(), 80u);
    }
    BOOST_CHECK_EQUAL(DefaultPrecision(), 30u);
    BOOST_CHECK_EQUAL(ThreadPrecision(), 35u);         // each put back to its own value

    {
        const ScopedDefaultPrecision restore;
        DefaultPrecision(99);
    }
    BOOST_CHECK_EQUAL(DefaultPrecision(), 30u);
    BOOST_CHECK_EQUAL(ThreadPrecision(), 35u);
}

BOOST_AUTO_TEST_CASE(the_policy_guards_set_both_number_types_and_restore_them)
{
    DefaultPrecision(30);
    const auto real_thread = real_mp::thread_default_variable_precision_options();
    const auto complex_thread = complex_mp::thread_default_variable_precision_options();
    const auto real_global = real_mp::default_variable_precision_options();
    const auto complex_global = complex_mp::default_variable_precision_options();
    const auto target = bmp::variable_precision_options::preserve_target_precision;

    {
        const ScopedThreadPrecisionOptions options(target);
        BOOST_CHECK(real_mp::thread_default_variable_precision_options() == target);
        BOOST_CHECK(complex_mp::thread_default_variable_precision_options() == target);
        BOOST_CHECK(real_mp::default_variable_precision_options() == real_global);
    }
    BOOST_CHECK(real_mp::thread_default_variable_precision_options() == real_thread);
    BOOST_CHECK(complex_mp::thread_default_variable_precision_options() == complex_thread);

    {
        const ScopedPrecisionOptions options(target);
        BOOST_CHECK(real_mp::default_variable_precision_options() == target);
        BOOST_CHECK(complex_mp::default_variable_precision_options() == target);
        BOOST_CHECK(real_mp::thread_default_variable_precision_options() == target);
        BOOST_CHECK(complex_mp::thread_default_variable_precision_options() == target);
    }
    BOOST_CHECK(real_mp::default_variable_precision_options() == real_global);
    BOOST_CHECK(complex_mp::default_variable_precision_options() == complex_global);
    BOOST_CHECK(real_mp::thread_default_variable_precision_options() == real_thread);   // not the global one (a bug until #119)
    BOOST_CHECK(complex_mp::thread_default_variable_precision_options() == complex_thread);
}

BOOST_AUTO_TEST_CASE(the_uniform_guard_sets_and_restores_the_precision_and_the_policy)
{
    DefaultPrecision(30);
    const auto real_thread = real_mp::thread_default_variable_precision_options();
    {
        const ScopedUniformThreadPrecision uniform(55);
        BOOST_CHECK_EQUAL(ThreadPrecision(), 55u);
        BOOST_CHECK(real_mp::thread_default_variable_precision_options() == bmp::variable_precision_options::assume_uniform_precision);
        BOOST_CHECK(complex_mp::thread_default_variable_precision_options() == bmp::variable_precision_options::assume_uniform_precision);
    }
    BOOST_CHECK_EQUAL(ThreadPrecision(), 30u);
    BOOST_CHECK(real_mp::thread_default_variable_precision_options() == real_thread);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace precision_api_test_tests
