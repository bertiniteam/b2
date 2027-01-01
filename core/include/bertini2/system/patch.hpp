//This file is part of Bertini 2.
//
//include/bertini2/system/patch.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//include/bertini2/system/patch.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with include/bertini2/system/patch.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/patch.hpp

\brief Provides the bertini::Patch class.
*/

#ifndef BERTINI_PATCH_HPP
#define BERTINI_PATCH_HPP

#include <boost/serialization/version.hpp>
#include "bertini2/mpfr_complex.hpp"
#include "bertini2/common/error.hpp"

#include "bertini2/mpfr_extensions.hpp"
#include "bertini2/num_traits.hpp"
#include "bertini2/eigen_extensions.hpp"
#include "bertini2/interval_mp.hpp"
#include "bertini2/interval_dbl.hpp"

#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>

#include <boost/serialization/vector.hpp>

namespace bertini {




    /**
    \class Patch

    \brief An affine chart on a product of projective spaces.

    This class provides an adjustable-precision patch on a working space for solving a polynomial system using homotopy continuation.

    The constant values for the patch are unity.

    ## Example code, not using a bertini::System to generate the patch.
    \code

    std::vector<unsigned> s{2,3};

    Patch p(s);

    Vec<complex_mp> v(5);
    v << complex_mp(1),  complex_mp(1),  complex_mp(1),  complex_mp(1),  complex_mp(1);

    auto v_rescaled = p.RescalePoint(v);

    auto f = p.Eval(v_rescaled);

    \endcode

    At the end of the above example, the patch evaluates to 0 in the container \f$f\f$.

    ## Other ways of patching

    Patches can also be applied to a system, which should first be homogenized.
    */
    class Patch
    {

    public:

        /**
        \brief Default constructor.

        Makes an empty patch.
        */
        Patch() : precision_(DefaultPrecision())
        {}


        /**
        Copy constructor and copy assignment: memberwise.  The copy holds what the original holds,
        its precision and its working coefficients included, which are always the highest-precision
        coefficients rounded once to that precision.  (The copy constructor used to take the current
        default precision as its own and copy the working coefficients unrounded, at the precision of
        the highest-precision ones, so a copy evaluated differently from its original until its first
        change of precision; #673.)
        */
        Patch(Patch const& other) = default;

        /// \copydoc Patch(Patch const&)
        Patch& operator=(Patch const& other) = default;


        /**
        \brief Constructor making a random complex patch on a space whose structure is described by the input argument.

        The sizes input give the number of total variables, including homogenizing variables, for the product of spaces forming the total space to be patched.  The patch has no idea whether the underlying space is projective or affine -- that is handled somewhere else, likely in a bertini::System.

        The initial precision of the patch is set to current default precision, and the precision of the highest precision coefficients are set to the current default as well.

        \param sizes The sizes of the variable groups, including homogenizing variables if present.
        */
        Patch(std::vector<unsigned> const& sizes) : coefficients_highest_precision_(sizes.size()), variable_group_sizes_(sizes), precision_(DefaultPrecision())
        {
            using bertini::Precision;
            using bertini::multiprecision::RandomComplex;

            std::vector<Vec<complex_mp> >& coefficients_mpfr = std::get<std::vector<Vec<complex_mp> > >(coefficients_working_);
            std::vector<Vec<complex_dbl> >& coefficients_dbl = std::get<std::vector<Vec<complex_dbl> > >(coefficients_working_);

            coefficients_highest_precision_.resize(sizes.size());
            coefficients_dbl.resize(sizes.size());
            coefficients_mpfr.resize(sizes.size());

            for (size_t ii=0; ii<sizes.size(); ++ii)
            {
                // this produces coefficients at maximum precision.
                coefficients_highest_precision_[ii].resize(sizes[ii]);
                for (unsigned jj=0; jj<sizes[ii]; ++jj)
                {
                    // bounded-modulus draw (away from 0 and infinity), matching the linear-product /
                    // mhom / binomial start-system coefficients -- a heavy-tailed coefficient here scales
                    // the patch equation badly and feeds the same near-t=0 conditioning trouble.
                    multiprecision::RandomComplexBoundedModulusAssign(coefficients_highest_precision_[ii](jj), MaxPrecisionAllowed());
                }

                coefficients_dbl[ii].resize(sizes[ii]);
                for (unsigned jj=0; jj<sizes[ii]; ++jj)
                {
                    coefficients_dbl[ii](jj) = complex_dbl(coefficients_highest_precision_[ii](jj));
                }

                // assignment preserves precision of source.
                // https://github.com/boostorg/multiprecision/issues/75
                coefficients_mpfr[ii].resize(sizes[ii]);
                for (unsigned jj=0; jj<sizes[ii]; ++jj)
                {
                    coefficients_mpfr[ii](jj) = coefficients_highest_precision_[ii](jj);
                    coefficients_mpfr[ii](jj).precision(precision_);
                }

                assert(Precision(coefficients_mpfr[ii](0))==precision_);
            }
        }


        /**
        \brief The conjugate patch at a point: each group's coefficients are the conjugates of the
        point's coordinates in that group, divided by their 2-norm.

        For a group's coordinates X, the patch is `conj(X / |X|) . x = 1`, which the unit
        representative `X / |X|` satisfies.  Among all patches it is the one best conditioned at X:
        the patch's row is orthogonal to the rest of the patched Jacobian there (Euler's relation
        puts X in the null space of a homogeneous system's Jacobian), so it contributes exactly one
        singular value 1 per group and changes nothing else.  The endgame tracks on it, so that a
        random patch nearly degenerate at the root cannot put a pole of the internal path inside the
        endgame (b2#605, b2#651).

        A real point has a real conjugate patch, so a real path stays real on it.

        \tparam T The point's number type.
        \param sizes The sizes of the variable groups, including homogenizing variables, as the
               system's patch has them.
        \param x The point, as long as the groups together.  Multiprecision coordinates give
               coefficients at their own precision; double ones at the current precision.
        \return The patch.
        \throws InvalidArgument If the point's length differs from the groups', or a group's
                coordinates are all zero (no point of projective space).
        */
        template<typename T>
        static Patch ConjugateAt(std::vector<unsigned> const& sizes, Vec<T> const& x)
        {
            Eigen::Index total = 0;
            for (auto s : sizes)
                total += s;
            if (x.size() != total)
                throw InvalidArgument("Patch::ConjugateAt: a point of " + std::to_string(x.size())
                    + " coordinates for variable groups of " + std::to_string(total));

            std::vector<Vec<complex_mp>> coefficients(sizes.size());
            Eigen::Index offset = 0;
            for (size_t ii = 0; ii < sizes.size(); ++ii)
            {
                Vec<complex_mp> group(sizes[ii]);
                for (unsigned jj = 0; jj < sizes[ii]; ++jj)
                {
                    if constexpr (std::is_same<T, complex_mp>::value)
                        group(jj) = x(offset + jj);     // keeps its precision
                    else
                        group(jj) = complex_mp(std::real(x(offset + jj)), std::imag(x(offset + jj)));
                }

                real_mp squared_norm = real(group(0)) * real(group(0)) + imag(group(0)) * imag(group(0));
                for (unsigned jj = 1; jj < sizes[ii]; ++jj)
                    squared_norm += real(group(jj)) * real(group(jj)) + imag(group(jj)) * imag(group(jj));
                if (!(squared_norm > 0))
                    throw InvalidArgument("Patch::ConjugateAt: variable group " + std::to_string(ii)
                        + " of the point is zero, which is no point of projective space");
                real_mp const size = sqrt(squared_norm);

                coefficients[ii].resize(sizes[ii]);
                for (unsigned jj = 0; jj < sizes[ii]; ++jj)
                    coefficients[ii](jj) = conj(group(jj)) / size;
                offset += sizes[ii];
            }
            return Patch(sizes, coefficients);
        }


        /**
        \brief Construct a patch from given coefficients: for a loader restoring an archived patch
        exactly (the canonical-encoding reader), and for ConjugateAt.  Never for a fresh random one
        (use Random).

        \param sizes The sizes of the variable groups, including homogenizing variables.
        \param coefficients One coefficient vector per group, each of that group's size; every
               entry is kept at its own precision.
        */
        Patch(std::vector<unsigned> const& sizes, std::vector<Vec<complex_mp>> const& coefficients)
            : variable_group_sizes_(sizes), precision_(DefaultPrecision())
        {
            if (coefficients.size() != sizes.size())
                throw InvalidArgument("Patch: " + std::to_string(coefficients.size())
                    + " coefficient vectors for " + std::to_string(sizes.size()) + " variable groups");

            std::vector<Vec<complex_mp> >& coefficients_mpfr = std::get<std::vector<Vec<complex_mp> > >(coefficients_working_);
            std::vector<Vec<complex_dbl> >& coefficients_dbl = std::get<std::vector<Vec<complex_dbl> > >(coefficients_working_);

            coefficients_highest_precision_.resize(sizes.size());
            coefficients_dbl.resize(sizes.size());
            coefficients_mpfr.resize(sizes.size());

            for (size_t ii=0; ii<sizes.size(); ++ii)
            {
                if (static_cast<size_t>(coefficients[ii].size()) != sizes[ii])
                    throw InvalidArgument("Patch: group " + std::to_string(ii) + " has "
                        + std::to_string(coefficients[ii].size()) + " coefficients for "
                        + std::to_string(sizes[ii]) + " variables");

                coefficients_highest_precision_[ii].resize(sizes[ii]);
                coefficients_dbl[ii].resize(sizes[ii]);
                coefficients_mpfr[ii].resize(sizes[ii]);
                for (unsigned jj=0; jj<sizes[ii]; ++jj)
                {
                    // set the precision first so the copy is exact at the source's precision
                    coefficients_highest_precision_[ii](jj).precision(coefficients[ii](jj).precision());
                    coefficients_highest_precision_[ii](jj) = coefficients[ii](jj);
                    coefficients_dbl[ii](jj) = complex_dbl(coefficients_highest_precision_[ii](jj));
                    coefficients_mpfr[ii](jj) = coefficients_highest_precision_[ii](jj);
                    coefficients_mpfr[ii](jj).precision(precision_);
                }
            }
        }


        /**
        \brief Construct a random complex patch on a space
        */
        static Patch Random(std::vector<unsigned> const& sizes)
        {
            return Patch(sizes);
        }


        /**
        \brief Construct random REAL patch on a space.
        */
        static Patch RandomReal(std::vector<unsigned> const& sizes)
        {
            using bertini::multiprecision::RandomReal;
            using bertini::Precision;

            Patch p;

            p.variable_group_sizes_ = sizes;



            std::vector<Vec<complex_mp> >& coefficients_mpfr = std::get<std::vector<Vec<complex_mp> > >(p.coefficients_working_);
            std::vector<Vec<complex_dbl> >& coefficients_dbl = std::get<std::vector<Vec<complex_dbl> > >(p.coefficients_working_);

            p.coefficients_highest_precision_.resize(sizes.size());
            coefficients_mpfr.resize(sizes.size());
            coefficients_dbl.resize(sizes.size());

            for (size_t ii=0; ii<sizes.size(); ++ii)
            {
                p.coefficients_highest_precision_[ii].resize(sizes[ii]);
                for (unsigned jj=0; jj<sizes[ii]; ++jj)
                    // real bounded-modulus draw: away from 0 and infinity (same recipe as the complex
                    // patch / start systems) but kept REAL, so a real patch keeps a real path real.
                    multiprecision::RandomRealBoundedModulusAssign(p.coefficients_highest_precision_[ii](jj), MaxPrecisionAllowed());

                coefficients_mpfr[ii] = p.coefficients_highest_precision_[ii];
                Precision(coefficients_mpfr[ii],DefaultPrecision());
                assert(Precision(coefficients_mpfr[ii](0))==DefaultPrecision());

                coefficients_dbl[ii].resize(sizes[ii]);
                for (unsigned jj=0; jj<sizes[ii]; ++jj)
                    coefficients_dbl[ii](jj) = complex_dbl(p.coefficients_highest_precision_[ii](jj));
            }

            return p;
        }


        /**
        \brief Get the current precision of the patch.

        \return The current precision, in digits.
        */
        unsigned Precision() const
        {
            return precision_;
        }

        /// Materialize the working coefficients at the precision of the point being evaluated.
        /// Every evaluable type self-aligns this way, so no caller and no owning System has to
        /// fan a precision out beforehand -- ADR-0057.  Precision() short-circuits when already
        /// there, so the steady state is one integer compare.  No-op for double.
        template <typename T>
        void SyncPrecision(Vec<T> const& x) const
        {
            if constexpr (IsVariablePrecision<T>::value)
            {
                if (x.size() > 0)
                {
                    const unsigned p = bertini::Precision(x(0));
                    if (p != precision_)
                        Precision(p);
                }
            }
            if constexpr (IsInterval<T>::value)
                EnsureIntervalCoefficients<T>();
        }

        /**
        \brief Set the precision of the patch.

        Copies the patch coefficients into correct precision for subsequent precision.

        \param new_precision The precision to change to.
        */
        void Precision(unsigned new_precision) const
        {
            if (precision_==new_precision)
                return;

            precision_ = new_precision;
            RoundWorkingCoefficients();
        }







        /**
        \brief Evaluate the patch at a point, in place.

        \param function_values The vector to populate.  Must be at least as long as the number of variable groups.
        \param x The current space point at which to evaluate.

        \todo Rewrite this code to use Eigen sub-vectors, if possible.  If not, take this off the todo list.  See
        http://eigen.tuxfamily.org/dox/group__TutorialBlockOperations.html

        */
        template<typename Derived, typename T>
        void EvalInPlace(Eigen::MatrixBase<Derived> & function_values, Vec<T> const& x) const
        {
            static_assert(std::is_same<typename Derived::Scalar,T>::value,"scalar types must match");

            SyncPrecision(x);

            #ifndef BERTINI_DISABLE_ASSERTS
            if (! (function_values.size()>=NumVariableGroups()) )
            {
                std::stringstream ss;
                ss << "container for function values must be of length at least as long as the number of variable groups.  the input vector into which to write is of length " << function_values.size();
                throw InvalidArgument(ss.str());
            }
            // Formerly an assert that the input's precision MATCHED the patch's -- disabled long
            // ago because it could not be honoured.  A patch is an evaluable type, so it now
            // self-aligns instead of demanding to be aligned for: ADR-0057.
//                );
            #endif

            // unpack from the tuple of working coefficients
            const std::vector<Vec<T> >& coefficients = std::get<std::vector<Vec<T> > >(coefficients_working_);

            unsigned offset(static_cast<unsigned>(function_values.size() - NumVariableGroups())); // by precondition this number is at least 0.  the precondition is ensured by the public wrapper
            unsigned counter(0);
            for (unsigned ii = 0; ii < NumVariableGroups(); ++ii)
            {
                T& value = function_values(ii+offset);
                value = T(-1);
                for (unsigned jj=0; jj<variable_group_sizes_[ii]; ++jj)
                {
                    value += x(counter)*coefficients[ii](jj);
                    counter++;
                }
            }
        }

        /**
        \brief Evaluate the patch at a point.

        \return The values of the patch at the point.
        \param x The current space point at which to evaluate.
        */
        template<typename T>
        Vec<T> Eval(Vec<T> const& x) const
        {
            Vec<T> function_values = Vec<T>::Zero(NumVariableGroups());
            EvalInPlace(function_values, x);
            return function_values;
        }

        /**
        \brief Evaluate the Jacobian matrix, in place.

        \param jacobian Matrix to populate with the Jacobian.  Must be large enough (NumVariableGroups x NumVariables).
        \param x Point at which to evaluate.  Not technically needed, because the Jacobian is simply the matrix of coefficients.

        \todo Rewrite this code to use Eigen sub-vectors, if possible.  If not, take this off the todo list.  See
        http://eigen.tuxfamily.org/dox/group__TutorialBlockOperations.html

        */
        template<typename Derived, typename T>
        void JacobianInPlace(Eigen::MatrixBase<Derived> & jacobian, Vec<T> const& x) const
        {
            static_assert(std::is_same<typename Derived::Scalar,T>::value,"scalar types must match");

            SyncPrecision(x);   // the jacobian is constant in x, but it is written FROM the
                                // working coefficients, so they must be at x's precision


            #ifndef BERTINI_DISABLE_ASSERTS
            assert(jacobian.rows()>=NumVariableGroups() && "input jacobian must have at least as many rows as variable groups");
            assert(jacobian.cols()==NumVariables() && "input jacobian must have as many columns as the patch has variables");
            assert(
                   (bertini::Precision(x(0))==DoublePrecision() || bertini::Precision(x(0)) == Precision())
                        && "precision of input vector must match current working precision of patch during evaluation"
                   );
            #endif

            const std::vector<Vec<T> >& coefficients = std::get<std::vector<Vec<T> > >(coefficients_working_);

            unsigned offset(static_cast<unsigned>(jacobian.rows() - NumVariableGroups())); // by precondition this number is at least 0.  the precondition is ensured by the public wrapper

            // A patch row is sparse -- one block of coefficients per variable group, zero elsewhere.
            // Zero the rows the patch owns before writing those coefficients, so the patch FULLY
            // defines its own rows and the caller need not pre-zero the matrix.  The block-composed
            // Jacobian path allocates J uninitialized and assigns only the block (function) rows;
            // without this the patch rows' off-coefficient entries are read uninitialized -- benign
            // (zeroed pages) on Linux/macOS, but garbage on Windows, where a degree-2 homotopy's
            // Jacobian "evaluated" to ~1e252 and wrecked the AMP condition-number estimate.
            jacobian.block(offset, 0, NumVariableGroups(), jacobian.cols()).setZero();

            unsigned counter(0);
            for (unsigned ii = 0; ii < NumVariableGroups(); ++ii)
                for (unsigned jj=0; jj<variable_group_sizes_[ii]; ++jj)
                    jacobian(ii+offset,counter++) = coefficients[ii](jj);
        }

        /**
        \brief Evaluate the Jacobian matrix, in place.

        \param x Point at which to evaluate.  Not technically needed, because the Jacobian is simply the matrix of coefficients.
        \return Jacobian matrix, of size (NumVariableGroups x NumVariables).
        */
        template<typename T>
        Mat<T> Jacobian(Vec<T> const& x) const
        {
            Mat<T> jacobian = Mat<T>::Zero(NumVariableGroups(), NumVariables());
            JacobianInPlace(jacobian, x);
            return jacobian;
        }


        /**
        \brief Rescale a point so that it satisfies the patch equations herein contained.

        The point must be as long as there are total variables.

        This function modifies the vector in place, so ensure you have a copy stored somewhere else if you feel it necessary to still have the pre-rescaled vector around.

        \param x The point to rescale
        \tparam T The number type.
        */
        template<typename T>
        void RescalePointToFitInPlace(Vec<T> & x) const
        {
            // Self-align to the point, exactly as EvalInPlace and the Jacobian do -- ADR-0057.
            // Without this, rescaling read whatever precision the working coefficients happened to
            // be left at by the last evaluation, and the rescaled point came back REPORTING the
            // requested precision while carrying only the older one's correct digits.  Nothing
            // downstream could see it: the assert that used to stand here demanded the caller align
            // the precisions beforehand, and asserts are compiled out of a release build, so the
            // one check that could have caught it was absent exactly where it mattered (b2#461).
            SyncPrecision(x);

            #ifndef BERTINI_DISABLE_ASSERTS
                assert(x.size() == NumVariables() && "input point for rescaling to fit a patch must have same length as total number of variables being patched, in all variable groups.");
            #endif

            const std::vector<Vec<T> >& coefficients = std::get<std::vector<Vec<T> > >(coefficients_working_);

            unsigned starting_index_counter(0);
            for (unsigned ii=0; ii<NumVariableGroups(); ii++)
            {
                auto subvec = x.segment(starting_index_counter,variable_group_sizes_[ii]);
                subvec /= subvec.transpose() * coefficients[ii];
                starting_index_counter += variable_group_sizes_[ii];
            }
        }

        /**
        \brief Rescale a point so that it satisfies the patch equations herein contained.

        \return Point \f$x\f$ rescaled to fit the patch.  \f$x\f$ cannot be the zero vector -- zero is a degenerate point in projective space.
        \param x The point to rescale.
        \tparam T The number type.
        */
        template <typename T>
        Vec<T> RescalePoint(Vec<T> const& x) const
        {
            Vec<T> x_rescaled = x;
            RescalePointToFitInPlace(x_rescaled);
            return x_rescaled;
        }

        /**
        \brief Get the number of variable groups

        \return The number of variable groups in the problem.
        */
        unsigned NumVariableGroups() const
        {
            return static_cast<unsigned>(variable_group_sizes_.size());
        }


        /**
        \brief Get the number of variables in the patch.
        */
        unsigned NumVariables() const
        {
            unsigned num_vars(0);
            for (auto v : variable_group_sizes_)
                num_vars += v;
            return num_vars;
        }

        /**
        \brief The patch's highest-precision coefficients, one vector per variable group.

        Coefficient `Coefficients()[ii](jj)` multiplies the jj-th variable of group ii (in the
        system's variable ordering).  The patch function for group ii is
        `sum_jj Coefficients()[ii](jj) * x_jj - 1`, so these are exactly the constant entries of
        the patch's (symbolic) Jacobian rows.
        */
        std::vector< Vec< complex_mp > > const& Coefficients() const
        {
            return coefficients_highest_precision_;
        }

        /// \brief Whether the patch holds a copy of its coefficients for interval type T.  The
        /// interval copies are made by the first evaluation over intervals.
        /// \return Whether there is such a copy.
        template <typename T>
        bool HoldsIntervalCoefficients() const { return !std::get<std::vector<Vec<T> > >(coefficients_working_).empty(); }

        /// \brief The number of variables in each variable group (homogenizing variable included).
        std::vector<unsigned> const& VariableGroupSizes() const
        {
            return variable_group_sizes_;
        }


        /// \brief Stream-insertion for a Patch, summarizing its variable groups and coefficients.
        friend std::ostream& operator<<(std::ostream & out, Patch const& p)
        {
            out << p.NumVariableGroups() << " variable groups being patched\n";
            unsigned counter(0);
            for (auto& c : p.coefficients_highest_precision_)
            {
                out << "patch " << counter++ << " has " << c.size() << " coefficients:\n";
                out << c << "\n";
            }
            out << "current patch precision: " << p.Precision() << "\n";
            return out;
        }

        /**
        \brief Check whether two patches are the same.

        \return true If have the same variable structure and coefficients.  Otherwise, false.
        */
        bool operator==(Patch const& rhs) const
        {
            if (NumVariableGroups()!=rhs.NumVariableGroups())
                return false;
            if (NumVariables()!=rhs.NumVariables())
                return false;
            for (unsigned ii=0; ii<NumVariableGroups(); ii++)
                if (variable_group_sizes_[ii]!=rhs.variable_group_sizes_[ii])
                    return false;
            for (unsigned ii=0; ii<NumVariableGroups(); ii++)
                if (coefficients_highest_precision_[ii]!=rhs.coefficients_highest_precision_[ii])
                    return false;


            return true;
        }

        /**
        \brief Check whether two patches are different.
        */
        bool operator!=(Patch const& rhs) const
        {
            return !(*this==rhs);
        }

    private:

        /////////////////
        //
        //    Data members
        //
        //////////////////

        /**
        \brief Make the multiprecision working coefficients the highest-precision ones rounded to the
        working precision.

        Rounded once, from the highest-precision coefficients, whatever precision the working ones held
        before.  Lowering the precision used to round the working coefficients in place, so a patch
        that had been at a higher precision on the way held other digits than one that had not, and
        evaluated differently (#673).
        */
        /// \brief Make the double and multiprecision working coefficients from the highest-precision
        /// ones: the doubles are them converted, the multiprecision ones them rounded once to the
        /// working precision.  What a loaded patch does, as its archive holds the highest-precision
        /// coefficients alone (#708, ADR-0132).
        void BuildWorkingCoefficients() const
        {
            auto& coefficients_dbl = std::get<std::vector<Vec<complex_dbl> > >(coefficients_working_);
            auto& coefficients_mpfr = std::get<std::vector<Vec<complex_mp> > >(coefficients_working_);
            coefficients_dbl.resize(coefficients_highest_precision_.size());
            coefficients_mpfr.resize(coefficients_highest_precision_.size());
            for (size_t ii = 0; ii < coefficients_highest_precision_.size(); ++ii)
            {
                const auto n = coefficients_highest_precision_[ii].size();
                coefficients_dbl[ii].resize(n);
                coefficients_mpfr[ii].resize(n);
                for (Eigen::Index jj = 0; jj < n; ++jj)
                    coefficients_dbl[ii](jj) = complex_dbl(coefficients_highest_precision_[ii](jj));
            }
            RoundWorkingCoefficients();
        }

        void RoundWorkingCoefficients() const
        {
            auto& coefficients_mpfr = std::get<std::vector<Vec<complex_mp> > >(coefficients_working_);
            for (unsigned ii = 0; ii < NumVariableGroups(); ++ii)
                for (unsigned jj=0; jj<variable_group_sizes_[ii]; ++jj)
                {
                    coefficients_mpfr[ii](jj) = coefficients_highest_precision_[ii](jj);  // assignment keeps the source's precision
                    coefficients_mpfr[ii](jj).precision(precision_);                     // then one rounding
                }
        }

        std::vector< Vec< complex_mp > > coefficients_highest_precision_; ///< the highest-precision coefficients for the patch

        mutable std::tuple< std::vector< Vec< complex_mp > >, std::vector< Vec< complex_dbl > >, std::vector< Vec< complex_iv_mp > >, std::vector< Vec< complex_iv_dbl > > > coefficients_working_; ///< the current working coefficients of the patch.  (The double interval coefficients enclose the highest-precision ones, rounded outward to doubles; made with the multiprecision interval ones.)  changing precision affects these, particularly the complex_mp coefficients, which are down-sampled from the highest_precision coefficients.  the doubles are only down-sampled at time of creation or modification.  the interval coefficients are the highest-precision coefficients exactly, each a box that is one point, working at the patch's precision; they are made by the first evaluation over intervals, and are not archived.

        /// \brief Make the copy of the coefficients for interval type T if there is none, and set the precision it works at.
        ///
        /// A multiprecision interval entry is the exact point the highest-precision coefficient
        /// holds, never rounded to the working precision: the enclosure is of the patch as it is
        /// defined, and setting an interval's working precision rounds nothing.  A double interval entry
        /// encloses that coefficient, its parts rounded outward to doubles.  Only the copy for the
        /// family being evaluated over is made.
        template <typename T>
        void EnsureIntervalCoefficients() const
        {
            auto& coefficients_interval = std::get<std::vector<Vec<T> > >(coefficients_working_);
            if (coefficients_interval.size() != coefficients_highest_precision_.size())
            {
                coefficients_interval.resize(coefficients_highest_precision_.size());
                for (size_t ii = 0; ii < coefficients_highest_precision_.size(); ++ii)
                {
                    coefficients_interval[ii].resize(coefficients_highest_precision_[ii].size());
                    for (Eigen::Index jj = 0; jj < coefficients_highest_precision_[ii].size(); ++jj)
                        coefficients_interval[ii](jj) = T(coefficients_highest_precision_[ii](jj));
                }
            }
            if constexpr (IsVariablePrecision<T>::value)
            {
                for (auto& group : coefficients_interval)
                    for (Eigen::Index jj = 0; jj < group.size(); ++jj)
                        if (group(jj).precision() != precision_)
                            group(jj).working_precision(precision_);
            }
        }

        std::vector<unsigned> variable_group_sizes_; ///< the sizes of the groups.  In principle, these must be at least 2.

        mutable unsigned precision_; ///< the current working precision of the patch.

        // add serialization support through boost.

        friend class boost::serialization::access;

        // Version 1 archives the highest-precision coefficients alone: every working copy is
        // derived from them, and made again on load.  Version 0 archived the multiprecision and
        // double working copies after them; they are read and dropped (#708, ADR-0132).
        template <typename Archive>
        void serialize(Archive& ar, const unsigned version) {
            ar & precision_;

            ar & coefficients_highest_precision_;

            if (Archive::is_loading::value && version < 1)
            {
                std::vector< Vec< complex_mp > > archived_multiple;
                std::vector< Vec< complex_dbl > > archived_double;
                ar & archived_multiple;
                ar & archived_double;
            }
            ar & variable_group_sizes_;

            // The interval copies are derived from the highest-precision coefficients and are not
            // archived: a loaded patch makes each again at its first evaluation over that family.
            if (Archive::is_loading::value)
            {
                BuildWorkingCoefficients();   // the working copies are made from the highest-precision coefficients (#673)
                std::get<2>(coefficients_working_).clear();
                std::get<3>(coefficients_working_).clear();
            }

        }

    };


}


/// \cond BOOST_CLASS_VERSION
BOOST_CLASS_VERSION(bertini::Patch, 1)
/// \endcond

#endif  // re: include guards
