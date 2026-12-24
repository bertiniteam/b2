// Tests that bertini::linalg::PartialPivLU (the stateful, allocation-lean multiprecision LU)
// agrees with Eigen::PartialPivLU and allocates nothing, plus an A/B benchmark against Eigen.  The
// agreement and allocation tests run in the normal test run; the timing case is skipped unless
// BERTINI2_BENCH is set in the environment, and prints a markdown table between LU_BENCH_BEGIN
// and LU_BENCH_END.

#include <boost/test/unit_test.hpp>

#include "bertini2/linalg/lu_solver.hpp"
#include "bertini2/mpfr_complex.hpp"

#include <Eigen/LU>
#include <gmp.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <string>
#include <type_traits>
#include <vector>

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace lu_bench_test_tests {

using complex_dbl = bertini::complex_dbl;
using complex_mp  = bertini::complex_mp;
template<typename T> using Vec = bertini::Vec<T>;
template<typename T> using Mat = bertini::Mat<T>;

namespace {
    using Clock = std::chrono::steady_clock;

    // deterministic, well-conditioned (diagonally dominant) n x n matrix.
    template<typename NumT>
    Mat<NumT> MakeMatrix(unsigned n)
    {
        Mat<NumT> A(n, n);
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = 0; j < n; ++j)
            {
                double re = 0.3 + 0.017 * double((i * 7 + j * 3) % 11);
                double im = -0.2 + 0.011 * double((i * 5 + j * 13) % 9);
                A(i, j) = NumT(re, im);
            }
        for (unsigned i = 0; i < n; ++i)
            A(i, i) += NumT(double(n), 0.0);   // diagonal dominance -> well conditioned
        return A;
    }

    template<typename NumT>
    Vec<NumT> MakeRHS(unsigned n)
    {
        Vec<NumT> b(n);
        for (unsigned i = 0; i < n; ++i)
            b(i) = NumT(0.5 + 0.1 * double(i), 0.3 - 0.05 * double(i));
        return b;
    }

    // Well-conditioned but pivot-heavy: a diagonally dominant matrix with its rows cyclically
    // shifted, so the dominant entries sit OFF the diagonal and partial pivoting must swap every
    // row.  Same singular values as MakeMatrix (a row permutation), so still well conditioned.
    template<typename NumT>
    Mat<NumT> MakePivotMatrix(unsigned n)
    {
        Mat<NumT> D = MakeMatrix<NumT>(n);
        Mat<NumT> A(n, n);
        for (unsigned i = 0; i < n; ++i)
            A.row(i) = D.row((i + 1) % n);
        return A;
    }

    // Mostly exact zeros, like the Jacobian of a homotopy: MakePivotMatrix with every entry set to
    // zero except its dominant one per row and about one in five of the others.  The dominant
    // entries still outweigh the rest of each row, so the matrix stays well conditioned and every
    // row still pivots, and elimination fills in some of the zeros.
    template<typename NumT>
    Mat<NumT> MakeMostlyZeroMatrix(unsigned n)
    {
        Mat<NumT> A = MakePivotMatrix<NumT>(n);
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = 0; j < n; ++j)
                if (j != (i + 1) % n && (i * 3 + j * 7) % 5 != 0)
                    A(i, j) = NumT(0);
        return A;
    }

    // The number of entries of A that are exactly zero.
    template<typename NumT>
    unsigned CountExactZeros(Mat<NumT> const& A)
    {
        unsigned zeros = 0;
        for (unsigned i = 0; i < A.rows(); ++i)
            for (unsigned j = 0; j < A.cols(); ++j)
                if (A(i, j) == NumT(0))
                    ++zeros;
        return zeros;
    }
}

BOOST_AUTO_TEST_SUITE(LU_solver)

// Custom solver must agree with Eigen's PartialPivLU (small residual, matching solution).  164 is
// the size of a real system tracked with this solver (164 variables), beyond the 100 first tested.
BOOST_AUTO_TEST_CASE(agrees_with_eigen_double)
{
    for (unsigned n : {3u, 5u, 20u, 50u, 100u, 164u})
    {
        auto A = MakeMatrix<complex_dbl>(n);
        auto b = MakeRHS<complex_dbl>(n);

        Eigen::PartialPivLU<Mat<complex_dbl>> elu(A);
        Vec<complex_dbl> xe = elu.solve(b);

        bertini::linalg::PartialPivLU<complex_dbl> blu;
        blu.ChangeSize(n);
        BOOST_CHECK(blu.Factor(A) == bertini::MatrixSuccessCode::Success);
        Vec<complex_dbl> xc(n);
        blu.Solve(b, xc);

        double resid = (A * xc - b).norm();
        double diff  = (xc - xe).norm();
        BOOST_CHECK_SMALL(resid, 1e-12);
        BOOST_CHECK_SMALL(diff,  1e-12);
    }
}

BOOST_AUTO_TEST_CASE(agrees_with_eigen_multiprecision)
{
    auto saved = bertini::DefaultPrecision();
    bertini::DefaultPrecision(40);

    for (unsigned n : {3u, 5u, 20u, 50u, 100u, 164u})
    {
        auto A = MakeMatrix<complex_mp>(n);
        auto b = MakeRHS<complex_mp>(n);

        Eigen::PartialPivLU<Mat<complex_mp>> elu(A);
        Vec<complex_mp> xe = elu.solve(b);

        bertini::linalg::PartialPivLU<complex_mp> blu;
        blu.ChangeSize(n);
        blu.ChangePrecision(40);
        BOOST_CHECK(blu.Factor(A) == bertini::MatrixSuccessCode::Success);
        Vec<complex_mp> xc(n);
        blu.Solve(b, xc);

        double resid = static_cast<double>((A * xc - b).norm());
        double diff  = static_cast<double>((xc - xe).norm());
        BOOST_CHECK_SMALL(resid, 1e-30);
        BOOST_CHECK_SMALL(diff,  1e-30);
    }

    bertini::DefaultPrecision(saved);
}

// Pivot-heavy: dominant entries off the diagonal, so partial pivoting must swap every row.
// Exercises the pivot-selection + row-swap path against Eigen on both scalar types.
BOOST_AUTO_TEST_CASE(agrees_with_eigen_when_every_row_pivots)
{
    for (unsigned n : {5u, 20u, 60u})
    {
        auto Ad = MakePivotMatrix<complex_dbl>(n);
        auto bd = MakeRHS<complex_dbl>(n);
        Eigen::PartialPivLU<Mat<complex_dbl>> eld(Ad);
        Vec<complex_dbl> xed = eld.solve(bd);
        bertini::linalg::PartialPivLU<complex_dbl> bld;
        bld.ChangeSize(n);
        BOOST_CHECK(bld.Factor(Ad) == bertini::MatrixSuccessCode::Success);
        Vec<complex_dbl> xcd(n);
        bld.Solve(bd, xcd);
        BOOST_CHECK_SMALL((Ad * xcd - bd).norm(), 1e-12);
        BOOST_CHECK_SMALL((xcd - xed).norm(),      1e-12);
    }

    auto saved = bertini::DefaultPrecision();
    bertini::DefaultPrecision(40);
    for (unsigned n : {5u, 20u, 60u})
    {
        auto A = MakePivotMatrix<complex_mp>(n);
        auto b = MakeRHS<complex_mp>(n);
        Eigen::PartialPivLU<Mat<complex_mp>> elu(A);
        Vec<complex_mp> xe = elu.solve(b);
        bertini::linalg::PartialPivLU<complex_mp> blu;
        blu.ChangeSize(n);
        blu.ChangePrecision(40);
        BOOST_CHECK(blu.Factor(A) == bertini::MatrixSuccessCode::Success);
        Vec<complex_mp> xc(n);
        blu.Solve(b, xc);
        BOOST_CHECK_SMALL(static_cast<double>((A * xc - b).norm()), 1e-30);
        BOOST_CHECK_SMALL(static_cast<double>((xc - xe).norm()),    1e-30);
    }
    bertini::DefaultPrecision(saved);
}

// The elimination skips products with an exactly zero factor.  On a matrix that is mostly zeros,
// with pivoting in every row and fill-in, it must still agree with Eigen, whose LU skips nothing.
BOOST_AUTO_TEST_CASE(agrees_with_eigen_on_a_mostly_zero_matrix)
{
    auto saved = bertini::DefaultPrecision();
    bertini::DefaultPrecision(40);
    for (unsigned n : {5u, 20u, 60u, 164u})
    {
        auto A = MakeMostlyZeroMatrix<complex_mp>(n);
        BOOST_CHECK_GT(CountExactZeros(A), n * n / 2);
        auto b = MakeRHS<complex_mp>(n);
        Eigen::PartialPivLU<Mat<complex_mp>> elu(A);
        Vec<complex_mp> xe = elu.solve(b);
        bertini::linalg::PartialPivLU<complex_mp> blu;
        blu.ChangeSize(n);
        blu.ChangePrecision(40);
        BOOST_CHECK(blu.Factor(A) == bertini::MatrixSuccessCode::Success);
        BOOST_CHECK_LT(CountExactZeros(blu.Factors()), CountExactZeros(A));   // the elimination filled in
        Vec<complex_mp> xc(n);
        blu.Solve(b, xc);
        BOOST_CHECK_SMALL(static_cast<double>((A * xc - b).norm()), 1e-30);
        BOOST_CHECK_SMALL(static_cast<double>((xc - xe).norm()),    1e-30);
    }
    bertini::DefaultPrecision(saved);
}

// A right-hand side at another precision than the factors is solved by Solve's general path, and a
// right-hand side at the factors' precision by its substitution on scratch.  The same values (thirds,
// rounded to 30 digits, then raised exactly to 40) solved both ways agree, on a matrix that is
// mostly zeros, so both skip and do not skip products.
BOOST_AUTO_TEST_CASE(a_right_hand_side_at_another_precision_solves_the_same)
{
    auto saved = bertini::DefaultPrecision();
    for (unsigned n : {5u, 20u, 60u})
    {
        bertini::DefaultPrecision(30);
        Vec<complex_mp> b30(n);
        for (unsigned i = 0; i < n; ++i)
            b30(i) = complex_mp(i + 1, 2 * i + 1) / 3;
        BOOST_REQUIRE_EQUAL(bertini::Precision(b30(0)), 30u);

        bertini::DefaultPrecision(40);
        Vec<complex_mp> b40(n);
        for (unsigned i = 0; i < n; ++i)
        {
            b40(i) = b30(i);
            bertini::Precision(b40(i), 40);   // raising a precision is exact
        }
        auto A = MakeMostlyZeroMatrix<complex_mp>(n);
        bertini::linalg::PartialPivLU<complex_mp> blu;
        blu.ChangeSize(n);
        blu.ChangePrecision(40);
        BOOST_REQUIRE(blu.Factor(A) == bertini::MatrixSuccessCode::Success);

        Vec<complex_mp> x_general(n), x_scratch(n);
        blu.Solve(b30, x_general);
        blu.Solve(b40, x_scratch);
        BOOST_CHECK_EQUAL(bertini::Precision(x_scratch(0)), 40u);
        BOOST_CHECK_SMALL(static_cast<double>((x_general - x_scratch).norm()), 1e-35);
        BOOST_CHECK_SMALL(static_cast<double>((A * x_scratch - b40).norm()), 1e-35);
    }
    bertini::DefaultPrecision(saved);
}

namespace {
    // A counting GMP allocator: delegates to std malloc/realloc/free (so blocks stay interchangeable
    // with the default GMP allocator) while tallying allocations, as in slp_test.cpp's churn probes.
    std::atomic<long> g_lu_allocations{0};
    void* lu_counting_alloc(size_t n)                          { ++g_lu_allocations; return std::malloc(n); }
    void* lu_counting_realloc(void* p, size_t /*o*/, size_t n) { ++g_lu_allocations; return std::realloc(p, n); }
    void  lu_counting_free(void* p, size_t /*n*/)              { std::free(p); }

    // GMP/MPFR heap allocations (malloc + realloc) per call of f.
    template<typename F>
    double AllocationsPerCall(F&& f, std::size_t calls)
    {
        void* (*oa)(size_t); void* (*ora)(void*, size_t, size_t); void (*ofr)(void*, size_t);
        mp_get_memory_functions(&oa, &ora, &ofr);
        mp_set_memory_functions(lu_counting_alloc, lu_counting_realloc, lu_counting_free);
        g_lu_allocations = 0;
        for (std::size_t m = 0; m < calls; ++m)
            f();
        mp_set_memory_functions(oa, ora, ofr);
        return double(g_lu_allocations) / double(calls);
    }

    template<typename F>
    double NanosecondsPerCall(F&& f, std::size_t calls)
    {
        auto t0 = Clock::now();
        for (std::size_t m = 0; m < calls; ++m)
            f();
        auto t1 = Clock::now();
        return std::chrono::duration<double, std::nano>(t1 - t0).count() / double(calls);
    }

    // One row of the timing table: factor+solve by Eigen and by the custom solver, and the
    // Frobenius norm of the matrix (the tracker takes ||J|| that way on every Newton iteration),
    // with GMP/MPFR allocations per call for the multiprecision rows.  `budget` / n^3 calls each,
    // clamped, so every row takes roughly the same time.
    template<typename NumT>
    void TimeOneSize(std::string const& scalar, unsigned n, unsigned digits, double budget)
    {
        constexpr bool is_mp = !std::is_same<NumT, complex_dbl>::value;
        const std::size_t calls = std::clamp<std::size_t>(
            static_cast<std::size_t>(budget / (double(n) * n * n)), 3, 200000);

        auto A = MakeMatrix<NumT>(n);
        auto b = MakeRHS<NumT>(n);
        Vec<NumT> x(n);

        Eigen::PartialPivLU<Mat<NumT>> elu(n);
        bertini::linalg::PartialPivLU<NumT> blu;
        blu.ChangeSize(n);
        blu.ChangePrecision(digits);
        double sink = 0;

        auto eigen_call  = [&]{ elu.compute(A); x = elu.solve(b); };
        auto custom_call = [&]{ blu.Factor(A); blu.Solve(b, x); };
        auto norm_call   = [&]{ sink += static_cast<double>(A.norm()); };
        eigen_call(); custom_call(); norm_call();   // warmup

        const double eigen_ns  = NanosecondsPerCall(eigen_call, calls);
        const double custom_ns = NanosecondsPerCall(custom_call, calls);
        const double norm_ns   = NanosecondsPerCall(norm_call, 10 * calls);

        std::cout << "| " << scalar << " | " << n
                  << " | " << std::fixed << std::setprecision(0) << eigen_ns
                  << " | " << custom_ns
                  << " | " << std::setprecision(2) << (eigen_ns / custom_ns) << "x"
                  << " | " << std::setprecision(0) << norm_ns;
        if constexpr (is_mp)
            std::cout << " | " << AllocationsPerCall(eigen_call, 3)
                      << " | " << AllocationsPerCall(custom_call, 3)
                      << " | " << AllocationsPerCall(norm_call, 3) << " |\n";
        else
            std::cout << " | - | - | - |\n";
        BOOST_CHECK(std::isfinite(sink));
    }
}

// A multiprecision factor+solve allocates nothing, once its workspace exists.  What used to
// allocate, per call: a product formed in place (t_ = a; t_ *= b, 2), abs() in the pivot search
// (12), and mpc_div for the pivots' reciprocals (12).  At this size the first made 175,395
// allocations per factor+solve, growing like N^3; the other two about 7 N^2.
BOOST_AUTO_TEST_CASE(factor_and_solve_allocate_nothing)
{
    auto saved = bertini::DefaultPrecision();
    bertini::DefaultPrecision(40);

    const unsigned n = 60;
    auto A = MakeMatrix<complex_mp>(n);
    auto b = MakeRHS<complex_mp>(n);
    Vec<complex_mp> x(n);
    bertini::linalg::PartialPivLU<complex_mp> blu;
    blu.ChangeSize(n);
    blu.ChangePrecision(40);
    blu.Factor(A); blu.Solve(b, x);   // warmup: first-use allocations are not the steady state

    const double allocations = AllocationsPerCall([&]{ blu.Factor(A); blu.Solve(b, x); }, 3);
    BOOST_TEST_MESSAGE("allocations per factor+solve at N = " << n << ": " << allocations);
    BOOST_CHECK_EQUAL(allocations, 0.0);

    bertini::DefaultPrecision(saved);
}

// A/B timing: Eigen vs custom factor+solve, and the Frobenius norm, in double and in
// multiprecision at 20 and 40 digits, ns/call and GMP/MPFR allocations/call.  164 is the size of
// a real system tracked with this solver.  Skipped unless BERTINI2_BENCH is set.
BOOST_AUTO_TEST_CASE(ab_timing)
{
    if (!std::getenv("BERTINI2_BENCH")) return;

    auto saved = bertini::DefaultPrecision();
    const std::vector<unsigned> sizes{5, 20, 50, 100, 164};

    std::cout << "\nLU_BENCH_BEGIN  (factor+solve and ||A||_F; ns/call and mp allocations/call, lower=better)\n";
    std::cout << "| scalar | N | eigen ns | custom ns | speedup | norm ns | eigen allocs | custom allocs | norm allocs |\n"
              << "|---|---:|---:|---:|---:|---:|---:|---:|---:|\n";

    for (unsigned n : sizes)
        TimeOneSize<complex_dbl>("double", n, 16, 2e9);
    for (unsigned digits : {20u, 40u})
    {
        bertini::DefaultPrecision(digits);
        for (unsigned n : sizes)
            TimeOneSize<complex_mp>("mp " + std::to_string(digits), n, digits, 2e7);
    }
    std::cout << "LU_BENCH_END\n";

    bertini::DefaultPrecision(saved);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace lu_bench_test_tests
