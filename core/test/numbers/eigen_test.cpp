//This file is part of Bertini 2.
//
//eigen_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//eigen_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with eigen_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include <boost/test/unit_test.hpp>





#include "bertini2/eigen_extensions.hpp"
#include "bertini2/linalg/exact_orthonormal.hpp"
#include <chrono>
#include <utility>

#include <Eigen/Dense>
#include <Eigen/LU>

#include <algorithm>

#include "test/utility/class_globals.hpp"

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace eigen_test_tests {




BOOST_AUTO_TEST_SUITE(num_traits_checking)

using real_mp = bertini::real_mp;

// this test assures that the Eigen::NumTraits defined in eigen_extensions.hpp is correctly found during template instantiation, and that the Real type it defines is actually real_mp.  If it were not, then we would be unable to make an expression of ::Real type in variable q, because it would be an expression, not a populatable number of type real_mp.
BOOST_AUTO_TEST_CASE(expressions_of_mpfr_floats)
{
    using NumT = bertini::real_mp;

    NumT a {1}, b{2}, c{3};

    Eigen::NumTraits<decltype(a*a + b*b/ c)>::Real q{0};

}

BOOST_AUTO_TEST_CASE(size_object_sensible_vec)
{
    bertini::Vec<bertini::complex_dbl> v(3);
    BOOST_CHECK_EQUAL(v.rows(),3);
    BOOST_CHECK_EQUAL(v.cols(),1);

    BOOST_CHECK(!bertini::IsEmpty(v));
}


BOOST_AUTO_TEST_CASE(size_object_sensible_mat)
{
    bertini::Mat<bertini::complex_dbl> v(3,4);
    BOOST_CHECK_EQUAL(v.rows(),3);
    BOOST_CHECK_EQUAL(v.cols(),4);

    BOOST_CHECK(!bertini::IsEmpty(v));
}

BOOST_AUTO_TEST_SUITE_END()


BOOST_AUTO_TEST_SUITE(kahan_matrix_solving_LU)

using real_mp = bertini::real_mp;
using bertini::KahanMatrix;

    BOOST_AUTO_TEST_CASE(solve_100x100_kahan_matrix_double) {
        unsigned int size = 10;
        srand(2);  rand();

        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> A = KahanMatrix(size, 0.285), B(size,size), C;

        for (unsigned int ii=0; ii<size; ii++)
            for (unsigned int jj=0; jj<size; jj++)
                jj!=ii? B(ii,jj) = -1.0/(ii+1) + double(rand()) /  RAND_MAX : B(ii,jj) = 0;

        C = A.lu().solve(B);
        //add statement on the value of C to actually test

    }



    BOOST_AUTO_TEST_CASE(solve_100x100_kahan_matrix_mpfr_float_16)
    {

        unsigned int size = 10;
        bertini::DefaultPrecision(16);

        srand(2);  rand();

        Eigen::Matrix<bertini::real_mp, Eigen::Dynamic, Eigen::Dynamic> A =
            KahanMatrix(size, bertini::real_mp(0.285)), B(size,size), C;


        for (unsigned int ii=0; ii<size; ii++)
            for (unsigned int jj=0; jj<size; jj++)
                jj!=ii? B(ii,jj) = -bertini::real_mp(1)/(ii+1) + bertini::real_mp(rand()) /  bertini::real_mp(RAND_MAX) : B(ii,jj) = 0;

        C = A.lu().solve(B);
    }




    BOOST_AUTO_TEST_CASE(solve_100x100_kahan_matrix_mpfr_float_100)
    {
        unsigned int size = 10;
        srand(2);  rand();

        using mpfr = bertini::real_mp;
        using mpfr_matrix = Eigen::Matrix<mpfr, Eigen::Dynamic, Eigen::Dynamic>;

        bertini::DefaultPrecision(100);

        mpfr_matrix A = KahanMatrix(size, mpfr(0.285)), B(size,size), C;

        for (unsigned int ii=0; ii<size; ii++){
            for (unsigned int jj=0; jj<size; jj++){
                (jj!=ii) ? B(ii,jj) = -mpfr(1)/(ii+1) + mpfr(rand()) /  mpfr(RAND_MAX) : B(ii,jj) = mpfr(0.0);
            }
        }
        C = A.lu().solve(B);

    }






    BOOST_AUTO_TEST_CASE(solve_100x100_kahan_matrix_standardcomplex)
    {
        unsigned int size = 10;
        srand(2);  rand();

        Eigen::Matrix<std::complex<double>, Eigen::Dynamic, Eigen::Dynamic> A =
        KahanMatrix(size, std::complex<double>(0.285)), B(size,size), C;

        for (unsigned int ii=0; ii<size; ii++)
            for (unsigned int jj=0; jj<size; jj++)
                jj!=ii? B(ii,jj) = -1.0/(ii+1) + double(rand()) / double(RAND_MAX) : B(ii,jj) = 0;


        C = A.lu().solve(B);
    }


    BOOST_AUTO_TEST_CASE(solve_100x100_kahan_matrix_bertinicomplex_100)
    {

        unsigned int size = 10;
        bertini::DefaultPrecision(100);

        srand(2);  rand();

        Eigen::Matrix<bertini::complex_mp, Eigen::Dynamic, Eigen::Dynamic> A =
        KahanMatrix(size, bertini::complex_mp("0.285","0.0")), B(size,size), C;

        for (unsigned int ii=0; ii<size; ii++)
            for (unsigned int jj=0; jj<size; jj++)
                jj!=ii? B(ii,jj) = bertini::complex_mp( bertini::complex_mp(-1)/bertini::complex_mp(ii+1) + bertini::complex_mp(rand()) / bertini::complex_mp(RAND_MAX)) : B(ii,jj) = bertini::complex_mp(0);

        C = A.lu().solve(B);
    }





//      BOOST_AUTO_TEST_CASE(mpfr_float_num_traits){
//
//          std::cout << Eigen::NumTraits<bertini::real_mp>::highest() << std::endl;
//          std::cout << Eigen::NumTraits<bertini::real_mp>::lowest() << std::endl;
//          std::cout << Eigen::NumTraits<bertini::real_mp>::dummy_precision() << std::endl;
//          std::cout << Eigen::NumTraits<bertini::real_mp>::epsilon() << std::endl;
//
//      }


    BOOST_AUTO_TEST_CASE(eigen_partial_pivot_solve_singular_matrix)
    {

        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> A(2,2), B(2,1);

        A << 1, 1, 0, 0;

        B << 0.5, 1;

        auto LU = A.lu();


        [[maybe_unused]] auto C = LU.solve(B);

    }


    BOOST_AUTO_TEST_CASE(eigen_partial_pivot_solve_near_singular_matrix_double)
    {

        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> A(2,2), B(2,1);

        A << 1, 1, 1e-20, 0;

        B << 0.5, 1;

        auto LU = A.lu();
        [[maybe_unused]] auto C = LU.solve(B);

        BOOST_CHECK(bertini::LUPartialPivotDecompositionSuccessful(LU.matrixLU())!=bertini::MatrixSuccessCode::Success);

    }

    BOOST_AUTO_TEST_CASE(small_value_double)
    {
        BOOST_CHECK( bertini::IsSmallValue(std::complex<double>(1e-15,0)));
        BOOST_CHECK( bertini::IsSmallValue(std::complex<double>(1e-14,0)));

        BOOST_CHECK( bertini::IsSmallValue(std::complex<double>(-1e-15,0)));
        BOOST_CHECK( bertini::IsSmallValue(std::complex<double>(-1e-14,0)));

        BOOST_CHECK(!bertini::IsSmallValue(std::complex<double>(1e-10,0)));
        BOOST_CHECK(!bertini::IsSmallValue(std::complex<double>(1e2,0)));

        BOOST_CHECK(!bertini::IsSmallValue(std::complex<double>(-1e-10,0)));
        BOOST_CHECK(!bertini::IsSmallValue(std::complex<double>(-1e2,0)));
    }

    BOOST_AUTO_TEST_CASE(large_change_double)
    {
        BOOST_CHECK(bertini::IsLargeChange(1.0,1e-12));
        BOOST_CHECK(bertini::IsLargeChange(1e5,1e-7));
        BOOST_CHECK(!bertini::IsLargeChange(1e3,1e-4));
        BOOST_CHECK(!bertini::IsLargeChange(1e-15,1e-18));
    }


    BOOST_AUTO_TEST_CASE(small_value_multiprecision)
    {

        bertini::DefaultPrecision(30);

        bertini::real_mp p = pow(real_mp(10),-real_mp(30));

        BOOST_CHECK( bertini::IsSmallValue(bertini::complex_mp(p,real_mp(0))));
        BOOST_CHECK( bertini::IsSmallValue(bertini::complex_mp(-p,real_mp(0))));
        BOOST_CHECK(!bertini::IsSmallValue(bertini::complex_mp(1e-15,0.0)));
        BOOST_CHECK(!bertini::IsSmallValue(bertini::complex_mp(1e-14,0.0)));
        BOOST_CHECK(!bertini::IsSmallValue(bertini::complex_mp(1e-10,0.0)));
        BOOST_CHECK(!bertini::IsSmallValue(bertini::complex_mp(1e2,0.0)));

        BOOST_CHECK(!bertini::IsSmallValue(bertini::complex_mp(-1e-15,0.0)));
        BOOST_CHECK(!bertini::IsSmallValue(bertini::complex_mp(-1e-14,0.0)));
        BOOST_CHECK(!bertini::IsSmallValue(bertini::complex_mp(-1e-10,0.0)));
        BOOST_CHECK(!bertini::IsSmallValue(bertini::complex_mp(-1e2,0.0)));
    }

    BOOST_AUTO_TEST_CASE(large_change_multiprecision)
    {
        bertini::DefaultPrecision(30);

        bertini::real_mp p = pow(real_mp(10),-real_mp(30));

        BOOST_CHECK( bertini::IsLargeChange(real_mp(1.0),p));

        BOOST_CHECK( bertini::IsLargeChange(real_mp(1e16),real_mp(p*real_mp(1e16))));

        BOOST_CHECK( bertini::IsLargeChange(real_mp(-1e16),real_mp(p*real_mp(1e16))));
        BOOST_CHECK( bertini::IsLargeChange(real_mp(1e16),real_mp(-p*real_mp(1e16))));

        BOOST_CHECK(!bertini::IsLargeChange(real_mp(1.0),real_mp(1e-12)));
        BOOST_CHECK(!bertini::IsLargeChange(real_mp(-1.0),real_mp(1e-12)));
        BOOST_CHECK(!bertini::IsLargeChange(real_mp(1e5),real_mp(1e-7)));
        BOOST_CHECK(!bertini::IsLargeChange(real_mp(1e3),real_mp(1e-4)));
        BOOST_CHECK(!bertini::IsLargeChange(real_mp(1e-15),real_mp(1e-18)));
    }

    BOOST_AUTO_TEST_CASE(eigen_LU_partial_pivot_3x3)
    {
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> A(3,3);

        A << 0.000000010000000, 1.000000000000000,   1.000000000000000,
             0 ,                1.000000000000000 ,  1.000000000000000,
             1.000000000000000 ,1.000000000000000 ,  0;

        auto LU = A.lu();

        BOOST_CHECK(bertini::LUPartialPivotDecompositionSuccessful(LU.matrixLU())==bertini::MatrixSuccessCode::Success);
    }


    BOOST_AUTO_TEST_CASE(eigen_norm_of_vector)
    {
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> A(1,3);
        A << 1, 2, 3;
        [[maybe_unused]] double n = A.norm();
    }

    BOOST_AUTO_TEST_CASE(dot_product_with_mpfr_type)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using data_type = bertini::complex_mp;

        Eigen::Matrix<data_type, 3, 1> v(data_type(2),data_type(4),data_type(3));
        Eigen::Matrix<data_type, 3, 1> w(data_type(1),data_type(2),data_type(-1));

        data_type result = v.dot(w);
        data_type exact(7);

        BOOST_CHECK_EQUAL(result, exact);

    }


    BOOST_AUTO_TEST_CASE(svd_with_mpfr_type)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using data_type = bertini::complex_mp;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);

        // this breaks with boost multiprecision et_on with eigen 3.2.7.
        Eigen::JacobiSVD<Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic>> svd(A, Eigen::ComputeThinU | Eigen::ComputeThinV);


    }


    // scalar multiplication with various types

    BOOST_AUTO_TEST_CASE(scalar_multiplication_mpfr_mpfr)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using data_type = bertini::complex_mp;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);

        data_type a(1);
        // this breaks with boost multiprecision et_on with eigen 3.2.7.
        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> B = a*A;
        B = A*a;
    }


    BOOST_AUTO_TEST_CASE(scalar_multiplication_mpfr_int)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using data_type = bertini::complex_mp;

        data_type q(1);
        int a(1);

        [[maybe_unused]] auto b = a*q;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);



        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> B = a*A;
        B = A*a;
    }


    BOOST_AUTO_TEST_CASE(scalar_multiplication_mpfr_long)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using data_type = bertini::complex_mp;

        data_type q(1);
        long a(1);

        [[maybe_unused]] auto b = a*q;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);



        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> B = a*A;
        B = A*a;
    }

    BOOST_AUTO_TEST_CASE(scalar_multiplication_mpfr_mpz_int)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using data_type = bertini::complex_mp;

        data_type q(1);
        bertini::mpz_int a(1);

        [[maybe_unused]] auto b = a*q;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);



        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> B = a*A;
        B = A*a;
    }



    // self multiplication


    BOOST_AUTO_TEST_CASE(self_multiplication_dbl_int)
    {

        using data_type = bertini::complex_dbl;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);

        int a(1);

        A*=a;
    }


    BOOST_AUTO_TEST_CASE(self_multiplication_mpfr_mpfr)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using data_type = bertini::complex_mp;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);

        data_type a(1);

        A*=a;
    }


    BOOST_AUTO_TEST_CASE(self_multiplication_mpfr_int)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using data_type = bertini::complex_mp;

        data_type q(1);
        int a(1);

        [[maybe_unused]] auto b = a*q;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);

        A*=a;
    }


    BOOST_AUTO_TEST_CASE(self_multiplication_mpfr_long)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using data_type = bertini::complex_mp;

        data_type q(1);
        long a(1);

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);

        A*=a;
    }

    BOOST_AUTO_TEST_CASE(self_multiplication_mpfr_mpz_int)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using data_type = bertini::complex_mp;

        data_type q(1);
        bertini::mpz_int a(1);

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);

        A*=a;
    }

    BOOST_AUTO_TEST_CASE(change_precision_mpfr_float)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using bertini::Precision;
        using data_type = bertini::real_mp;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);

        Precision(A,100);
        BOOST_CHECK_EQUAL(A(0,0).precision(),100);
    }

    BOOST_AUTO_TEST_CASE(change_precision_mpfr_complex)
    {
        bertini::DefaultPrecision(CLASS_TEST_MPFR_DEFAULT_DIGITS);

        using bertini::Precision;
        using data_type = bertini::complex_mp;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);

        Precision(A,100);
        BOOST_CHECK_EQUAL(A(0,0).precision(),100);
    }



    BOOST_AUTO_TEST_CASE(change_precision_mpfr_complex2)
    {
        bertini::DefaultPrecision(50);

        using bertini::Precision;
        using data_type = bertini::complex_mp;

        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> A(2,2);
        A << data_type(2), data_type(1), data_type(1), data_type(2);

        Precision(A,100);
        BOOST_CHECK_EQUAL(A(0,0).precision(),100);

        auto new_prec = 50-10;

        bertini::DefaultPrecision(static_cast<unsigned int>(new_prec));
        Eigen::Matrix<data_type, Eigen::Dynamic, Eigen::Dynamic> B(2,2);

        B = A; // assignment preserves precision of source
        BOOST_CHECK((A-B).norm() < 1e-38);
        BOOST_CHECK_EQUAL(Precision(B),100);

    }

    BOOST_AUTO_TEST_CASE(copy_matrix)
    {
        bertini::DefaultPrecision(50);

        using bertini::Precision;
        using data_type = bertini::complex_mp;

        Eigen::Matrix<data_type, Eigen::Dynamic, 1> A(4);
        A << data_type(2), data_type(1), data_type(1), data_type(2);
        Precision(A,100);
        BOOST_CHECK_EQUAL(A(0).precision(),100);

        auto new_prec = 50-10;

        bertini::DefaultPrecision(static_cast<unsigned int>(new_prec));
        Eigen::Matrix<data_type, Eigen::Dynamic, 1> B(4);

        B = A;
        BOOST_CHECK((A-B).norm() < 1e-38);
        BOOST_CHECK_EQUAL(Precision(B),100);

    }

BOOST_AUTO_TEST_SUITE_END()


// issues #304 and #670: IsDistinct / IsSamePoint -- the point comparison, relative to the points'
// size since #670 -- and the measures under it, InfinityNorm and RelativeDistance.
BOOST_AUTO_TEST_SUITE(point_distinctness)

BOOST_AUTO_TEST_CASE(is_distinct_infinity_norm)
{
    using namespace bertini;

    Vec<complex_mp> a(2), b(2), c(2);
    a << complex_mp(1), complex_mp(2);
    b << complex_mp(1), complex_mp(2) + complex_mp("1e-9");   // 1e-9 away in one coordinate
    c << complex_mp(1), complex_mp(3);                        // 1 away

    BOOST_CHECK(!IsDistinct(a, b, 1e-6));    // within tol -> same point
    BOOST_CHECK( IsSamePoint(a, b, 1e-6));
    BOOST_CHECK( IsDistinct(a, c, 1e-6));    // far apart -> distinct
    BOOST_CHECK( IsDistinct(a, b, 1e-12));   // tighter tol -> distinct

    Vec<complex_mp> shorter(1);
    shorter << complex_mp(1);
    BOOST_CHECK(IsDistinct(a, shorter, 1e-6));   // different length -> distinct, never same

    // the same predicate works on plain doubles (so callers need not think about the number type)
    Vec<double> da(2), db(2);
    da << 1.0, 2.0;
    db << 1.0, 2.0 + 1e-9;
    BOOST_CHECK(!IsDistinct(da, db, 1e-6));
    BOOST_CHECK( IsDistinct(da, db, 1e-12));
}

BOOST_AUTO_TEST_CASE(a_tolerance_is_relative_to_the_size_of_the_points)
{
    // The same tolerance means the same number of correct digits at every size: 1e8 and 1e8 + 1 agree
    // to 8 digits, and 1e-3 and 2e-3 differ by 1e-3, which against size 1 is 1e-3 (b2#670).
    using namespace bertini;

    Vec<complex_dbl> big_a(1), big_b(1), small_a(1), small_b(1);
    big_a << complex_dbl(1e8, 0);
    big_b << complex_dbl(1e8 + 1, 0);
    small_a << complex_dbl(1e-3, 0);
    small_b << complex_dbl(2e-3, 0);

    BOOST_CHECK(!IsDistinct(big_a, big_b, 1e-6));
    BOOST_CHECK( IsDistinct(big_a, big_b, 1e-9));
    BOOST_CHECK( IsDistinct(small_a, small_b, 1e-6));
    BOOST_CHECK(!IsDistinct(small_a, small_b, 1e-2));

    BOOST_CHECK_CLOSE(RelativeDistance(big_a, big_b), 1 / (1e8 + 1), 1e-10);
    BOOST_CHECK_CLOSE(RelativeDistance(small_a, small_b), 1e-3, 1e-10);
    BOOST_CHECK_EQUAL(RelativeDistance(big_a, big_b), RelativeDistance(big_b, big_a));   // symmetric
}

BOOST_AUTO_TEST_CASE(infinity_norm_and_relative_distance_of_each_number_type)
{
    using namespace bertini;
    DefaultPrecision(30);

    Vec<complex_mp> a(3), b(3);
    a << complex_mp(3, 4), complex_mp(-1), complex_mp(0, 2);
    b << complex_mp(3, 4), complex_mp(-1), complex_mp(0, "2.5");
    BOOST_CHECK_EQUAL(InfinityNorm(a), 5.0);
    BOOST_CHECK_EQUAL(RelativeDistance(a, b), 0.5 / 5.0);

    Vec<real_mp> ra(2), rb(2);
    ra << real_mp(-7), real_mp(2);
    rb << real_mp(-7), real_mp(3);
    BOOST_CHECK_EQUAL(InfinityNorm(ra), 7.0);
    BOOST_CHECK_EQUAL(RelativeDistance(ra, rb), 1.0 / 7.0);

    Vec<double> da(2), db(2);
    da << 0.25, -0.5;
    db << 0.25, 0.0;
    BOOST_CHECK_EQUAL(InfinityNorm(da), 0.5);
    BOOST_CHECK_EQUAL(RelativeDistance(da, db), 0.5);      // size below 1: absolute

    Vec<complex_mp> empty(0);
    BOOST_CHECK_EQUAL(InfinityNorm(empty), 0.0);
    BOOST_CHECK_EQUAL(RelativeDistance(empty, empty), 0.0);
    BOOST_CHECK_THROW(RelativeDistance(a, Vec<complex_mp>(2)), InvalidArgument);
}

BOOST_AUTO_TEST_CASE(a_distance_is_taken_at_the_points_precision_not_the_default)
{
    // Two points 1e-45 apart, one held to 60 digits and the other exact: at the default precision,
    // 20 digits, the difference would round away.  The subtraction is at 60 digits, whichever
    // argument holds them (b2#670).
    using namespace bertini;

    DefaultPrecision(60);
    Vec<complex_mp> near(1), one(1);
    near << complex_mp(real_mp("1") + real_mp("1e-45"), real_mp(0));
    DefaultPrecision(30);
    one << complex_mp(1);
    BOOST_REQUIRE_EQUAL(Precision(near(0)), 60u);
    BOOST_REQUIRE_EQUAL(Precision(one(0)), 30u);

    DefaultPrecision(20);
    BOOST_CHECK_CLOSE(RelativeDistance(near, one), 1e-45, 1e-6);
    BOOST_CHECK_CLOSE(RelativeDistance(one, near), 1e-45, 1e-6);
    BOOST_CHECK(IsDistinct(near, one, 1e-50));
    BOOST_CHECK(!IsDistinct(near, one, 1e-40));
}

BOOST_AUTO_TEST_SUITE_END()



// b2#401: the random conjugate-orthonormal matrix comes from a factorization sized to the shape
// requested, not from a square one of the larger dimension truncated afterwards.
BOOST_AUTO_TEST_SUITE(random_conjugate_orthonormal)

BOOST_AUTO_TEST_CASE(shape_and_orthonormality_both_ways)
{
    using namespace bertini;
    DefaultPrecision(30);

    auto check = [](unsigned rows, unsigned cols)
    {
        Mat<complex_mp> M = RandomConjugateOrthonormalMatrix<complex_mp>(rows, cols);
        BOOST_REQUIRE_EQUAL(M.rows(), static_cast<Eigen::Index>(rows));
        BOOST_REQUIRE_EQUAL(M.cols(), static_cast<Eigen::Index>(cols));
        auto const k = static_cast<Eigen::Index>(std::min(rows, cols));
        Mat<complex_mp> const I = Mat<complex_mp>::Identity(k, k);
        // wide: orthonormal rows (M M^H = I); tall or square: orthonormal columns (M^H M = I)
        Mat<complex_mp> const G = (rows <= cols) ? Mat<complex_mp>(M * M.adjoint())
                                                 : Mat<complex_mp>(M.adjoint() * M);
        BOOST_CHECK_SMALL((G - I).norm(), real_mp("1e-25"));
    };
    check(3, 7);
    check(7, 3);
    check(5, 5);
    check(1, 6);
    check(6, 1);

    Mat<complex_dbl> Md = RandomConjugateOrthonormalMatrix<complex_dbl>(2, 9);
    BOOST_CHECK_SMALL((Md * Md.adjoint() - Mat<complex_dbl>::Identity(2, 2)).norm(), 1e-13);
}

BOOST_AUTO_TEST_CASE(a_very_wide_draw_is_orthonormal)
{
    // The factorization is sized to the request.  The old recipe built a square matrix of the
    // long side and truncated it, which for this shape would be a 2000 x 2000 multiprecision
    // factorization; that defect is documented in the pull request that fixed it.  What is
    // tested here is the answer, not how long it took to arrive.
    using namespace bertini;
    DefaultPrecision(30);

    Mat<complex_mp> const M = RandomConjugateOrthonormalMatrix<complex_mp>(4, 2000);
    BOOST_REQUIRE_EQUAL(M.rows(), 4);
    BOOST_REQUIRE_EQUAL(M.cols(), 2000);
    BOOST_CHECK_SMALL((M * M.adjoint() - Mat<complex_mp>::Identity(4, 4)).norm(), real_mp("1e-25"));
}

// b2#670, b2#519: a product of rational Householder reflections has orthonormal rows (or columns)
// exactly, at the shape asked for.
BOOST_AUTO_TEST_CASE(an_exact_orthonormal_matrix_is_orthonormal_exactly)
{
    using namespace bertini;
    using bertini::linalg::GaussianRational;

    for (bool real : {true, false})
        for (auto shape : {std::pair<unsigned, unsigned>{1, 1}, {2, 2}, {5, 5}, {2, 7}, {7, 2}, {1, 4}, {4, 1}})
        {
            unsigned const rows = shape.first, cols = shape.second;
            BOOST_TEST_CONTEXT((real ? "real " : "complex ") << rows << " x " << cols)
            {
                SetGlobalSeed(17);
                auto const Q = linalg::RandomExactOrthonormal(rows, cols, real);
                BOOST_REQUIRE_EQUAL(Q.size(), static_cast<size_t>(rows) * cols);
                auto at = [&](unsigned i, unsigned j) -> GaussianRational const& { return Q[static_cast<size_t>(i) * cols + j]; };

                // the rows are orthonormal when rows <= cols, the columns otherwise:
                // sum_k vec_a(k) conj(vec_b(k)) = delta_ab, in exact rationals
                bool const by_rows = rows <= cols;
                unsigned const count = by_rows ? rows : cols, length = by_rows ? cols : rows;
                auto entry = [&](unsigned a, unsigned k) -> GaussianRational const& { return by_rows ? at(a, k) : at(k, a); };
                for (unsigned a = 0; a < count; ++a)
                    for (unsigned b = 0; b < count; ++b)
                    {
                        mpq_rational re(0), im(0);
                        for (unsigned k = 0; k < length; ++k)
                        {
                            auto const& u = entry(a, k);
                            auto const& v = entry(b, k);
                            re += u.real * v.real + u.imag * v.imag;
                            im += u.imag * v.real - u.real * v.imag;
                        }
                        BOOST_CHECK(re == mpq_rational(a == b ? 1 : 0));
                        BOOST_CHECK(im == 0);
                    }

                if (real)
                    for (auto const& q : Q)
                        BOOST_CHECK(q.imag == 0);

                // the same seed draws the same matrix, another seed another
                SetGlobalSeed(17);
                auto const again = linalg::RandomExactOrthonormal(rows, cols, real);
                bool same = true;
                for (size_t k = 0; k < Q.size(); ++k)
                    same = same && again[k].real == Q[k].real && again[k].imag == Q[k].imag;
                BOOST_CHECK(same);
                bool differs = false;
                for (unsigned long seed = 18; seed < 26 && !differs; ++seed)   // a 1 x 1 real one is +-1
                {
                    SetGlobalSeed(seed);
                    auto const other = linalg::RandomExactOrthonormal(rows, cols, real);
                    for (size_t k = 0; k < Q.size(); ++k)
                        differs = differs || other[k].real != Q[k].real || other[k].imag != Q[k].imag;
                }
                BOOST_CHECK(differs);

                DefaultPrecision(50);
                Mat<complex_mp> const M = linalg::RoundExactOrthonormal<complex_mp>(Q, rows, cols);
                Mat<complex_mp> const gram = by_rows ? Mat<complex_mp>(M * M.adjoint()) : Mat<complex_mp>(M.adjoint() * M);
                BOOST_CHECK_SMALL((gram - Mat<complex_mp>::Identity(count, count)).norm(), real_mp("1e-48"));
            }
        }
}

// b2#401: a rectangular random orthonormal matrix is built at its own shape, never cut out of a
// square of its longer side, so doubling the long side about doubles the work (the square recipe
// would multiply it by eight, or by sixteen in exact arithmetic).
BOOST_AUTO_TEST_CASE(an_exact_orthonormal_matrix_costs_what_its_shape_asks)
{
    using namespace bertini;
    auto seconds = [](unsigned rows, unsigned cols) {
        SetGlobalSeed(3);
        auto const start = std::chrono::steady_clock::now();
        auto const Q = linalg::RandomExactOrthonormal(rows, cols, true);
        BOOST_REQUIRE_EQUAL(Q.size(), static_cast<size_t>(rows) * cols);
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    };
    (void)seconds(4, 500);                                   // warm up
    double const short_side = seconds(4, 2000);
    double const long_side = seconds(4, 4000);
    BOOST_CHECK_LT(long_side, 4 * short_side + 0.05);
    BOOST_CHECK_LT(seconds(8, 4908), 30.0);                  // the deflation-sized request of #401
}

BOOST_AUTO_TEST_CASE(a_wide_real_draw_has_distinct_columns)
{
    // A real unit is a sign, and a tall seed matrix of signs has only 2^thin distinct rows, so
    // the Q factored from it had that many distinct rows and the wide real result repeated
    // its columns (3 x 5: three distinct; 8 x 4908: 256).  Randomizing a deflated system with
    // such a matrix gave a singular square at a point of full rank.  The real seed is a
    // continuous draw now, so no two columns coincide, or are opposite, and the rows are still
    // orthonormal.
    using namespace bertini;
    DefaultPrecision(30);

    auto check = [](unsigned rows, unsigned cols)
    {
        Mat<real_mp> const M = RandomConjugateOrthonormalMatrix<real_mp>(rows, cols);
        BOOST_REQUIRE_EQUAL(M.rows(), static_cast<Eigen::Index>(rows));
        BOOST_REQUIRE_EQUAL(M.cols(), static_cast<Eigen::Index>(cols));
        BOOST_CHECK_SMALL((M * M.transpose() - Mat<real_mp>::Identity(rows, rows)).norm(),
                          real_mp("1e-25"));
        for (Eigen::Index j = 0; j < M.cols(); ++j)
            for (Eigen::Index k = j + 1; k < M.cols(); ++k)
            {
                BOOST_CHECK_GT((M.col(j) - M.col(k)).norm(), real_mp("1e-6"));
                BOOST_CHECK_GT((M.col(j) + M.col(k)).norm(), real_mp("1e-6"));
            }
    };
    check(3, 5);
    check(2, 6);
    check(8, 300);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace eigen_test_tests
