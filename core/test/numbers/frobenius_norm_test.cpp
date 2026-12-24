// Tests that bertini::linalg::FrobeniusNorm agrees with Eigen's .norm() and, in multiple
// precision, allocates nothing once its scratch has the entries' precision.

#include <boost/test/unit_test.hpp>

#include "bertini2/linalg/frobenius_norm.hpp"
#include "bertini2/mpfr_complex.hpp"

#include <gmp.h>
#include <atomic>
#include <cmath>
#include <cstdlib>

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace frobenius_norm_test_tests {

using complex_dbl = bertini::complex_dbl;
using complex_mp  = bertini::complex_mp;
template<typename T> using Vec = bertini::Vec<T>;
template<typename T> using Mat = bertini::Mat<T>;

namespace {
    // deterministic n x m matrix with entries of differing magnitudes and both signs.
    template<typename NumT>
    Mat<NumT> MakeNormMatrix(unsigned rows, unsigned cols)
    {
        Mat<NumT> A(rows, cols);
        for (unsigned i = 0; i < rows; ++i)
            for (unsigned j = 0; j < cols; ++j)
                A(i, j) = NumT(-0.7 + 0.13 * double((i * 7 + j * 3) % 17), 0.4 - 0.09 * double((i * 5 + j * 11) % 13));
        return A;
    }

    std::atomic<long> g_norm_allocations{0};
    void* norm_counting_alloc(size_t n)                          { ++g_norm_allocations; return std::malloc(n); }
    void* norm_counting_realloc(void* p, size_t /*o*/, size_t n) { ++g_norm_allocations; return std::realloc(p, n); }
    void  norm_counting_free(void* p, size_t /*n*/)              { std::free(p); }
}

BOOST_AUTO_TEST_SUITE(frobenius_norm)

BOOST_AUTO_TEST_CASE(agrees_with_eigen_double)
{
    bertini::linalg::FrobeniusNorm<complex_dbl> norm;
    auto A = MakeNormMatrix<complex_dbl>(37, 23);
    Vec<complex_dbl> v = A.col(4);
    BOOST_CHECK_EQUAL(norm(A), A.norm());
    BOOST_CHECK_EQUAL(norm(v), v.norm());
}

BOOST_AUTO_TEST_CASE(agrees_with_eigen_multiprecision)
{
    auto saved = bertini::DefaultPrecision();
    for (unsigned digits : {20u, 40u})
    {
        bertini::DefaultPrecision(digits);
        bertini::linalg::FrobeniusNorm<complex_mp> norm;
        auto A = MakeNormMatrix<complex_mp>(37, 23);
        Vec<complex_mp> v = A.col(4);
        // The sum is taken in a different order than Eigen's, so the multiprecision values can differ
        // in their last bits; rounded to double they agree to within one unit in the last place.
        const double eigen_A = static_cast<double>(A.norm());
        const double eigen_v = static_cast<double>(v.norm());
        BOOST_CHECK_LE(std::abs(norm(A) - eigen_A), 2.3e-16 * eigen_A);
        BOOST_CHECK_LE(std::abs(norm(v) - eigen_v), 2.3e-16 * eigen_v);
    }
    bertini::DefaultPrecision(saved);
}

// Eigen's .norm() of a complex_mp matrix makes 8 allocations per entry; this makes none.
BOOST_AUTO_TEST_CASE(multiprecision_norm_allocates_nothing)
{
    auto saved = bertini::DefaultPrecision();
    bertini::DefaultPrecision(40);
    bertini::linalg::FrobeniusNorm<complex_mp> norm;
    auto A = MakeNormMatrix<complex_mp>(60, 60);
    Vec<complex_mp> v = A.col(7);
    double sink = norm(A) + norm(v);   // warmup: the scratch takes the entries' precision

    void* (*oa)(size_t); void* (*ora)(void*, size_t, size_t); void (*ofr)(void*, size_t);
    mp_get_memory_functions(&oa, &ora, &ofr);
    mp_set_memory_functions(norm_counting_alloc, norm_counting_realloc, norm_counting_free);
    g_norm_allocations = 0;
    for (int m = 0; m < 3; ++m)
        sink += norm(A) + norm(v);
    mp_set_memory_functions(oa, ora, ofr);

    BOOST_TEST_MESSAGE("allocations in 3 norms of a 60 x 60 matrix and a 60-vector: " << g_norm_allocations);
    BOOST_CHECK_EQUAL(long(g_norm_allocations), 0L);
    BOOST_CHECK(std::isfinite(sink));
    bertini::DefaultPrecision(saved);
}

BOOST_AUTO_TEST_CASE(empty_matrix_has_norm_zero)
{
    bertini::linalg::FrobeniusNorm<complex_mp> norm;
    Mat<complex_mp> A(0, 0);
    BOOST_CHECK_EQUAL(norm(A), 0.0);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace frobenius_norm_test_tests
