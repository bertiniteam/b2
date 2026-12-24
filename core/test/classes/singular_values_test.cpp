// Tests that bertini::linalg::SingularValues (one-sided Jacobi in multiple precision, on a workspace
// kept across calls) computes the singular values to working precision, agrees with Eigen's
// JacobiSVD, and allocates nothing once its workspace exists.

#include <boost/test/unit_test.hpp>

#include "bertini2/linalg/singular_values.hpp"
#include "bertini2/mpfr_complex.hpp"

#include <Eigen/QR>
#include <Eigen/SVD>
#include <gmp.h>
#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <vector>

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace singular_values_test_tests {

using complex_dbl = bertini::complex_dbl;
using complex_mp  = bertini::complex_mp;
using real_mp     = bertini::real_mp;
template<typename T> using Vec = bertini::Vec<T>;
template<typename T> using Mat = bertini::Mat<T>;

namespace {
    // A deterministic m x n matrix with entries spread over [-1, 1] + [-1, 1] i, no structure to exploit.
    template<typename NumT>
    Mat<NumT> MakeMatrix(unsigned m, unsigned n)
    {
        Mat<NumT> A(m, n);
        for (unsigned i = 0; i < m; ++i)
            for (unsigned j = 0; j < n; ++j)
            {
                const double re = double((i * 37 + j * 101 + 13) % 199) / 99.0 - 1.0;
                const double im = double((i * 59 + j * 23 + 7) % 191) / 95.0 - 1.0;
                A(i, j) = NumT(re, im);
            }
        return A;
    }

    // The largest |a_k - b_k| over two lists of singular values of the same length.
    double LargestDifference(Vec<real_mp> const& a, Vec<real_mp> const& b)
    {
        BOOST_REQUIRE_EQUAL(a.size(), b.size());
        real_mp largest = 0;
        for (Eigen::Index k = 0; k < a.size(); ++k)
            largest = std::max(largest, real_mp(abs(a(k) - b(k))));
        return static_cast<double>(largest);
    }

    // The Householder reflector I - 2 v v^H / (v^H v): unitary, to working precision.
    Mat<complex_mp> Reflector(Vec<complex_mp> const& v)
    {
        const auto n = v.size();
        complex_mp vhv = 0;
        for (Eigen::Index i = 0; i < n; ++i)
            vhv += conj(v(i)) * v(i);
        Mat<complex_mp> H(n, n);
        for (Eigen::Index i = 0; i < n; ++i)
            for (Eigen::Index j = 0; j < n; ++j)
                H(i, j) = complex_mp(i == j ? 1 : 0) - complex_mp(2) * v(i) * conj(v(j)) / vhv;
        return H;
    }

    // A counting GMP allocator, as in lu_bench_test.cpp.
    std::atomic<long> g_svd_allocations{0};
    void* svd_counting_alloc(size_t n)                          { ++g_svd_allocations; return std::malloc(n); }
    void* svd_counting_realloc(void* p, size_t /*o*/, size_t n) { ++g_svd_allocations; return std::realloc(p, n); }
    void  svd_counting_free(void* p, size_t /*n*/)              { std::free(p); }

    // GMP/MPFR heap allocations (malloc + realloc) per call of f.
    template<typename F>
    double AllocationsPerCall(F&& f, std::size_t calls)
    {
        void* (*oa)(size_t); void* (*ora)(void*, size_t, size_t); void (*ofr)(void*, size_t);
        mp_get_memory_functions(&oa, &ora, &ofr);
        mp_set_memory_functions(svd_counting_alloc, svd_counting_realloc, svd_counting_free);
        g_svd_allocations = 0;
        for (std::size_t m = 0; m < calls; ++m)
            f();
        mp_set_memory_functions(oa, ora, ofr);
        return double(g_svd_allocations) / double(calls);
    }
}

BOOST_AUTO_TEST_SUITE(singular_values)

// Square and rectangular, both ways: the singular values agree with Eigen's JacobiSVD's to within a
// small multiple of the unit roundoff times the largest.
BOOST_AUTO_TEST_CASE(agrees_with_eigen_in_multiple_precision)
{
    auto saved = bertini::DefaultPrecision();
    bertini::DefaultPrecision(30);

    bertini::linalg::SingularValues<complex_mp> svd;   // one object, reused across shapes
    for (auto [m, n] : std::vector<std::pair<unsigned, unsigned>>{{1, 1}, {2, 2}, {5, 5}, {20, 20}, {12, 7}, {7, 12}, {40, 40}})
    {
        auto A = MakeMatrix<complex_mp>(m, n);
        Vec<real_mp> ours = svd.Compute(A);
        Vec<real_mp> eigens = Eigen::JacobiSVD<Mat<complex_mp>>(A).singularValues();
        BOOST_TEST_MESSAGE(m << " x " << n << ": sigma_max " << ours(0) << ", sweeps " << svd.NumSweeps());
        BOOST_CHECK_EQUAL(ours.size(), std::min(m, n));
        BOOST_CHECK_SMALL(LargestDifference(ours, eigens), 1e-26 * static_cast<double>(eigens(0)));
        for (Eigen::Index k = 1; k < ours.size(); ++k)
            BOOST_CHECK(ours(k) <= ours(k - 1));
    }
    bertini::DefaultPrecision(saved);
}

// A matrix of rank 6 in 10 x 10: four singular values are zero to working precision, and the other six
// agree with Eigen's.
BOOST_AUTO_TEST_CASE(rank_deficient_matrix)
{
    auto saved = bertini::DefaultPrecision();
    bertini::DefaultPrecision(40);

    Mat<complex_mp> A = MakeMatrix<complex_mp>(10, 6) * MakeMatrix<complex_mp>(6, 10);
    bertini::linalg::SingularValues<complex_mp> svd;
    Vec<real_mp> ours = svd.Compute(A);
    Vec<real_mp> eigens = Eigen::JacobiSVD<Mat<complex_mp>>(A).singularValues();
    const double largest = static_cast<double>(ours(0));
    for (Eigen::Index k = 6; k < 10; ++k)
        BOOST_CHECK_SMALL(static_cast<double>(ours(k)), 1e-36 * largest);
    BOOST_CHECK_SMALL(LargestDifference(ours, eigens), 1e-36 * largest);
    bertini::DefaultPrecision(saved);
}

// Known singular values, recovered to 50 digits: A = H1 diag(d) H2 with H1, H2 Householder reflectors.
// Computed in double this would be off by about 1e-16, so it proves the work is done at the matrix's
// precision.  The spread of d (1e-12 to 7) also checks that the small values keep their accuracy
// relative to the largest.
BOOST_AUTO_TEST_CASE(known_singular_values_to_working_precision)
{
    auto saved = bertini::DefaultPrecision();
    bertini::DefaultPrecision(50);

    const unsigned n = 8;
    std::vector<real_mp> d = {real_mp(7), real_mp(3), real_mp(1), real_mp(1) / 3, real_mp(1) / 7,
                              real_mp("1e-4"), real_mp("1e-9"), real_mp("1e-12")};
    Mat<complex_mp> D = Mat<complex_mp>::Zero(n, n);
    for (unsigned k = 0; k < n; ++k)
        D(k, k) = complex_mp(d[k]);
    Vec<complex_mp> v1 = MakeMatrix<complex_mp>(n, 1).col(0);
    Vec<complex_mp> v2 = MakeMatrix<complex_mp>(1, n).row(0).transpose();
    Mat<complex_mp> A = Reflector(v1) * D * Reflector(v2);

    bertini::linalg::SingularValues<complex_mp> svd;
    Vec<real_mp> ours = svd.Compute(A);
    for (unsigned k = 0; k < n; ++k)
        BOOST_CHECK_SMALL(static_cast<double>(abs(ours(k) - d[k])), 1e-45);
    bertini::DefaultPrecision(saved);
}

// The empty matrix has no singular values; the zero matrix's are all zero; a 1 x 1 matrix's is |a|.
BOOST_AUTO_TEST_CASE(small_and_degenerate_matrices)
{
    auto saved = bertini::DefaultPrecision();
    bertini::DefaultPrecision(30);

    bertini::linalg::SingularValues<complex_mp> svd;
    BOOST_CHECK_EQUAL(svd.Compute(Mat<complex_mp>(0, 0)).size(), 0);

    Mat<complex_mp> Z = Mat<complex_mp>::Zero(3, 4);
    Vec<real_mp> zero = svd.Compute(Z);
    BOOST_CHECK_EQUAL(zero.size(), 3);
    for (Eigen::Index k = 0; k < zero.size(); ++k)
        BOOST_CHECK(zero(k) == 0);

    Mat<complex_mp> one(1, 1);
    one(0, 0) = complex_mp(3, -4);
    BOOST_CHECK_SMALL(static_cast<double>(abs(svd.Compute(one)(0) - 5)), 1e-28);
    bertini::DefaultPrecision(saved);
}

// Double precision is Eigen's JacobiSVD under the same interface.
BOOST_AUTO_TEST_CASE(double_precision_is_eigens)
{
    auto A = MakeMatrix<complex_dbl>(9, 6);
    bertini::linalg::SingularValues<complex_dbl> svd;
    Vec<double> ours = svd.Compute(A);
    Vec<double> eigens = Eigen::JacobiSVD<Mat<complex_dbl>>(A).singularValues();
    BOOST_CHECK_EQUAL(ours.size(), 6);
    BOOST_CHECK_SMALL((ours - eigens).norm(), 1e-14);
}

// Once the workspace has the matrix's size and precision, computing the singular values allocates
// nothing.  Eigen's JacobiSVD allocates a multiprecision temporary for nearly every scalar operation.
BOOST_AUTO_TEST_CASE(computing_allocates_nothing)
{
    auto saved = bertini::DefaultPrecision();
    bertini::DefaultPrecision(40);

    const unsigned n = 30;
    auto A = MakeMatrix<complex_mp>(n, n);
    bertini::linalg::SingularValues<complex_mp> svd;
    svd.Compute(A);   // warmup: sizing the workspace allocates

    const double ours = AllocationsPerCall([&]{ svd.Compute(A); }, 3);
    const double eigens = AllocationsPerCall([&]{ Eigen::JacobiSVD<Mat<complex_mp>> e(A); }, 1);
    BOOST_TEST_MESSAGE("allocations per call at N = " << n << ": ours " << ours << ", Eigen's JacobiSVD " << eigens);
    BOOST_CHECK_EQUAL(ours, 0.0);

    bertini::DefaultPrecision(saved);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace singular_values_test_tests
