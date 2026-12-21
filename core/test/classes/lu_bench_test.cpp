// Tests that bertini::linalg::PartialPivLU (the stateful, allocation-lean multiprecision LU)
// agrees with Eigen::PartialPivLU and allocates O(N^2), plus an A/B benchmark against Eigen.  The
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

// A multiprecision factor+solve must make O(N^2) allocations, not O(N^3): its O(N^3)
// multiply-subtracts must not allocate.  It is not allocation-free; measured 7.75 N^2 at
// N = 60, and the bound is 16 N^2.
// Forming a product in place (t_ = a; t_ *= b) makes MPC allocate a temporary for every
// multiply: 175,395 allocations, 48.7 N^2, at this size and growing like N^3, which fails this.
BOOST_AUTO_TEST_CASE(allocations_grow_like_n_squared)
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
    BOOST_CHECK_LE(allocations, 16.0 * n * n);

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
