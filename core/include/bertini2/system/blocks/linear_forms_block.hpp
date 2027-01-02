//This file is part of Bertini 2.
//
//linear_forms_block.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//linear_forms_block.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with linear_forms_block.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/blocks/linear_forms_block.hpp

\brief A System evaluation block whose functions are linear forms: f(x) = M x + b.

This is the linear-algebra workhorse for the block-composed System: a stack of affine
linear forms evaluated as one matrix-vector product, rather than as expanded scalar
function-tree expressions.  It is the natural home for linear slices, randomization /
linear projections, and the linear conditions emitted by the bertini.linalg layer when
the coefficients are concrete (multiprecision) numbers rather than symbolic.

Each function is

    f_i(x) = ( c_{i} . [x ; 1] )

i.e. a single linear form whose last coefficient (the column past the variables) carries
the constant term, so x is evaluated augmented with a trailing 1 -- exactly the augmented
convention of ProductsOfLinearsBlock, but with one factor per function instead of a
product.  Evaluation is a single matrix-vector multiply; the Jacobian is the constant
coefficient matrix (its variable columns).

Mirrors the multiprecision-coefficient pattern of ProductsOfLinearsBlock: an mpfr master
plus per-type working copies, with Precision() recasting the mpfr copy.  bertini::Slice
(system/slice.hpp) is a thin wrapper around this block.
*/

#pragma once

#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>

#include "bertini2/num_traits.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/eigen_extensions.hpp"
#include "bertini2/interval_mp.hpp"
#include "bertini2/interval_dbl.hpp"
#include "bertini2/system/blocks/describe.hpp"
#include "bertini2/system/blocks/optionally_named.hpp"

namespace bertini {
namespace blocks {

/**
\brief A block of system functions, each an affine linear form f_i(x) = c_i . [x ; 1].

Value-in / value-out: evaluation takes the variable vector and writes into a caller-
provided segment, so the block is self-contained and unit-testable without a System.

**As a slice of a System.**  A block marked `IsParameter` is a slice of the System it is in, and
its coefficients are a parameter of that System: `System::Specialize` gives it another slice's,
through `SetCoefficients`, and the System's parameterized digest holds its shape and not its
numbers.  `System::AddSlice` makes such a block.  A block added as linear forms
(`System::AddBlock`) is not marked: its rows are equations of the problem, with coefficients
that stay.

**With no coefficients yet.**  A slice may be added before any slice is known
(`WithNoCoefficients`, through `System::AddSliceOfDimension`).  It has a shape and no numbers:
`HasCoefficients()` is false, `Coefficients()` and every evaluation refuse, and
`SetCoefficients` gives it its first.
*/
class LinearFormsBlock : public OptionallyNamed
{
public:
    /// \brief What kind of block this is, for messages and printing.
    static constexpr std::string_view kind = "linear-forms";

    LinearFormsBlock() : num_vars_(0), precision_(DefaultPrecision()) {}

    /**
    \param num_vars The number of variables (n).  The coefficient matrix has n+1 columns
    (the trailing column multiplies the augmenting 1 -- the constant term of each form).
    \param coefficients The augmented coefficient matrix: one row per function, shape
    (number-of-functions) x (num_vars + 1).
    \throws InvalidArgument if the matrix has another number of columns.
    */
    LinearFormsBlock(size_t num_vars, Mat<complex_mp> coefficients)
        : LinearFormsBlock(num_vars, std::move(coefficients), false)
    {}

    /**
    \brief Construct a block in a stated homogenization state -- for a loader restoring an
    archived block as it was, without re-running Homogenize.

    \param num_vars The number of variables the block reads (the homogenizing variable
           included when `homogenized`).
    \param coefficients The coefficient matrix exactly as the block held it: `num_vars + 1`
           columns (the last the constant term) when affine, `num_vars` columns when homogenized.
    \param homogenized Whether the constant column has already been folded onto a
           homogenizing variable.
    */
    LinearFormsBlock(size_t num_vars, Mat<complex_mp> coefficients, bool homogenized)
        : num_vars_(num_vars), coefficients_highest_precision_(std::move(coefficients)),
          precision_(DefaultPrecision())
    {
        homogeneous_ = homogenized;
        if (static_cast<size_t>(coefficients_highest_precision_.cols()) != num_vars_ + (homogenized ? 0 : 1))
            throw InvalidArgument("LinearFormsBlock: the coefficient matrix has "
                + std::to_string(coefficients_highest_precision_.cols()) + " columns, but a block on "
                + std::to_string(num_vars_) + " variables that " + (homogenized ? "is" : "is not")
                + " homogenized needs " + std::to_string(num_vars_ + (homogenized ? 0 : 1)));
        BuildWorking();
    }

    /**
    \brief A block that is a slice of a System and has no coefficients yet: a shape to be given
    them by `SetCoefficients`.

    \param num_vars The number of variables the block reads (the homogenizing variable included
           when `homogenized`).
    \param num_forms The number of linear forms.
    \param homogenized Whether the block is in the homogenized state, for a loader restoring one
           as it was; a new block is not, and is homogenized with `Homogenize`.
    \return The block, marked `IsParameter`.
    */
    static LinearFormsBlock WithNoCoefficients(size_t num_vars, size_t num_forms, bool homogenized = false)
    {
        LinearFormsBlock block(num_vars,
                               Mat<complex_mp>::Zero(static_cast<Eigen::Index>(num_forms),
                                                     static_cast<Eigen::Index>(num_vars + (homogenized ? 0 : 1))),
                               homogenized);
        block.has_coefficients_ = false;
        block.is_parameter_ = true;
        return block;
    }

    /// \brief Whether the block has coefficients.  Only a slice added with none answers false.
    /// \return Whether it can be evaluated.
    bool HasCoefficients() const { return has_coefficients_; }

    /// \brief The number of columns of the coefficient matrix: one per variable, and one more
    /// for the constant terms while the block is not homogenized.
    /// \return The count.
    size_t NumColumns() const { return static_cast<size_t>(coefficients_highest_precision_.cols()); }

    /// Number of functions (rows the block contributes to the system).
    size_t NumFunctions() const { return static_cast<size_t>(coefficients_highest_precision_.rows()); }

    /// Linear forms are degree 1.
    std::vector<int> Degrees() const { return std::vector<int>(NumFunctions(), 1); }
    /// \brief Per-function degrees with respect to a given variable group (all 1).
    std::vector<int> Degrees(VariableGroup const&) const { return Degrees(); }

    /// Linear forms are polynomial.
    bool IsPolynomial(VariableGroup const&) const { return true; }
    /// \brief Whether the block holds a copy of its coefficients for interval type T.  It holds
    /// one from its first evaluation over T until its coefficients change.
    /// \return Whether there is such a copy.
    template <typename T>
    bool HoldsIntervalCopy() const { return std::get<Mat<T>>(coefficients_working_).size() != 0; }

    /// Linear forms have no branch cut.
    bool HasBranchCutOperation() const { return false; }
    /// \brief Always false: a linear form is sums and products.
    bool HasTranscendentalOperation() const { return false; }
    /// \brief Always false: a linear form has no branch cut to meet.
    bool IntervalEvaluationMetBranchCut() const { return false; }
    /// An affine form a.x + b is inhomogeneous (it carries a constant); once homogenized the
    /// constant has become a homogenizing-variable coefficient, so it is degree-1 homogeneous.
    bool IsHomogeneous(VariableGroup const&) const { return homogeneous_; }

    /// Homogenize: fold the constant column onto the homogenizing variable.  An augmented form
    /// a.x + b (last column = constant) becomes the homogeneous a.x + b*h, where the
    /// homogenizing variable h is prepended to the variable ordering -- so its column is the
    /// old constant column.  The block then evaluates M*[vars] directly (no augmenting 1).
    /// Currently supports a single affine variable group (the dominant bertini.linalg case);
    /// a second call (a second affine group) throws.
    void Homogenize(VariableGroup const& /*group*/, std::shared_ptr<node::Variable> const& /*hom_var*/)
    {
        if (homogeneous_)
            throw NotSupported("LinearFormsBlock::Homogenize: block is already homogenized "
                "(multiple affine variable groups are not yet supported for linear-forms blocks)");
        const auto& M = coefficients_highest_precision_;
        Mat<complex_mp> Mh(M.rows(), M.cols());                                   // same #cols: n+1
        Mh.col(0) = M.col(static_cast<Eigen::Index>(num_vars_));                    // constant -> h column (front)
        Mh.rightCols(static_cast<Eigen::Index>(num_vars_)) =
            M.leftCols(static_cast<Eigen::Index>(num_vars_));                       // original variable columns
        coefficients_highest_precision_ = Mh;
        num_vars_ += 1;          // h is now a real variable; all n+1 columns are variable columns
        homogeneous_ = true;
        BuildWorking();
    }

    /// Number of variables the block expects in the input vector.
    size_t NumVariables() const { return num_vars_; }

    /// The master coefficient matrix (one row per form).  Affine: num_vars+1 columns, the last being
    /// the constant term.  Homogeneous (post-Homogenize): num_vars columns, all variable columns.
    /// Exposed for the function-tree expansion (System::NaturalFunctionsAsNodes).
    /// \throws InvalidOperation if the block has no coefficients yet.
    Mat<complex_mp> const& Coefficients() const
    {
        RequireCoefficients();
        return coefficients_highest_precision_;
    }
    /// Whether Homogenize has folded the constant column onto a homogenizing variable.
    bool IsHomogenized() const { return homogeneous_; }

    /// \brief Whether the block is a slice of the System it is in, so that its coefficients are a
    /// parameter of that System.
    /// \return Whether it is.
    bool IsParameter() const { return is_parameter_; }

    /// \brief Say whether the block is a slice of the System it is in.
    /// \param is_parameter Whether it is.
    void IsParameter(bool is_parameter) { is_parameter_ = is_parameter; }

    /**
    \brief Replace the coefficients, keeping the block's shape, its homogenization state and
    its working precision.  A block with none yet has them from here on.

    The working copies are derived again from the new master, never from the old copies.

    \param coefficients The new master matrix, as `Coefficients()` returns it: the same number
           of rows and columns.
    \throws InvalidArgument if the shape differs.
    */
    void SetCoefficients(Mat<complex_mp> const& coefficients)
    {
        auto const& M = coefficients_highest_precision_;
        if (coefficients.rows() != M.rows() || coefficients.cols() != M.cols())
            throw InvalidArgument("LinearFormsBlock::SetCoefficients: the block's coefficients are "
                + std::to_string(M.rows()) + " by " + std::to_string(M.cols()) + ", and the new ones are "
                + std::to_string(coefficients.rows()) + " by " + std::to_string(coefficients.cols()));
        coefficients_highest_precision_ = coefficients;
        has_coefficients_ = true;
        BuildWorking();
        if (precision_ > DoublePrecision())
        {
            auto& wm = std::get<Mat<complex_mp>>(coefficients_working_);
            for (Eigen::Index r = 0; r < wm.rows(); ++r)
                for (Eigen::Index c = 0; c < wm.cols(); ++c)
                    wm(r, c).precision(precision_);
        }
    }

    /// Human-facing description: each form prints as the placeholder 'f_k = c.[x, y, 1]' (structure
    /// stays legible) followed by its actual coefficient row in a 'c =' legend below -- short (4
    /// significant figures) in terse, full precision in verbose.  Terse truncates after kTerseRowCap
    /// forms so a large slice does not flood the terminal.
    void Describe(std::ostream& out, size_t& row, VariableGroup const& vars, bool verbose) const
    {
        auto const& M = coefficients_highest_precision_;
        const Eigen::Index n = M.rows();
        if (n == 0)
            return;
        if (!has_coefficients_)
        {
            // a shape and no numbers: one line per form, and a line saying why there is no legend
            for (Eigen::Index r = 0; r < n; ++r)
            {
                out << "  f_" << row++ << " = c.";
                describe_detail::PrintAugmentedVars(out, vars, num_vars_, homogeneous_);
                out << "\n";
            }
            out << "    c has no value yet\n";
            return;
        }
        const Eigen::Index cap   = static_cast<Eigen::Index>(describe_detail::kTerseRowCap);
        const Eigen::Index shown = (verbose || n <= cap) ? n : cap;

        // placeholder line per form: f_k = c.[x, y, 1]
        for (Eigen::Index r = 0; r < shown; ++r)
        {
            out << "  f_" << row++ << " = c.";
            describe_detail::PrintAugmentedVars(out, vars, num_vars_, homogeneous_);
            out << "\n";
        }

        // the actual coefficients below, as a named-expression-style legend (row r <-> f_k above)
        const int sig = describe_detail::CoeffSig(verbose);
        out << "    c =\n";
        for (Eigen::Index r = 0; r < shown; ++r)
        {
            out << "      [ ";
            for (Eigen::Index c = 0; c < M.cols(); ++c)
            {
                if (c) out << ", ";
                describe_detail::PrintCoeff(out, M(r, c), sig);
            }
            out << " ]\n";
        }

        if (shown < n)
        {
            row += static_cast<size_t>(n - shown);     // keep the global row index correct
            out << "    ... (" << (n - shown) << " more form" << (n - shown == 1 ? "" : "s")
                << "; describe(verbose=True) for all)\n";
        }
    }

    /// Linear forms do not depend on the path variable.
    bool DependsOnPathVariable() const { return false; }

    /// The Jacobian is the (constant) coefficient matrix, independent of x and t.
    bool HasConstantJacobian() const { return true; }

    /// Analytic block: nothing symbolic to differentiate.
    void Differentiate() const {}

    /// \brief Get the block's current working precision.
    unsigned Precision() const { return precision_; }

    /// Set the working precision; recasts the mpfr working coefficients from the master.
    void Precision(unsigned new_precision) const
    {
        // short-circuit when already materialized here.  Each holder of mp values keeps its
        // own "materialized at" tag; System deliberately keeps none and simply fans out on
        // every evaluation, which is cheap precisely because of this early return (ADR-0057).
        if (precision_==new_precision)
            return;
        precision_ = new_precision;
        RoundWorking();
        // The interval copy stays the exact master; only the precision its entries work at moves
        // (WorkingPrecision: the ball is not rounded).
        auto& wi = std::get<Mat<complex_iv_mp>>(coefficients_working_);
        for (Eigen::Index r = 0; r < wi.rows(); ++r)
            for (Eigen::Index c = 0; c < wi.cols(); ++c)
                wi(r, c).working_precision(new_precision);
    }

    /**
    \brief Evaluate the block's function values into a caller-provided segment.

    The path variable is ignored (linear forms are autonomous).

    \param result Length-NumFunctions() segment to write into.
    \param vars   Length-NumVariables() current variable values.
    */
    template <typename T>
    void EvalInPlace(Eigen::Ref<Vec<T>> result, Vec<T> const& vars, T const& /*path_value*/) const
    {
        RequireCoefficients();
        RequireOneValuePerVariable(vars);
        SyncPrecision(vars);
        // affine: f(x) = W * [x ; 1] (the trailing 1 carries each row's constant in the last
        // column).  homogeneous (post-Homogenize): every column is a variable column, so it is
        // just W * vars (the old constant is now the homogenizing variable's coefficient).
        if (homogeneous_)
            result.noalias() = Working<T>() * vars;
        else
            result.noalias() = Working<T>() * Augment<T>(vars);
    }

    /**
    \brief Evaluate the block's Jacobian (d f_i / d x_j) into a caller-provided block.

    The Jacobian of f(x) = M x + b is simply M (its variable columns) -- constant in x.
    The path variable is unused (autonomous).

    \param J  A NumFunctions() x NumVariables() block to write into.
    \param vars Length-NumVariables() current variable values.  The Jacobian does not depend
                on them, but they carry the PRECISION to evaluate at: the block materializes
                its working coefficients to match before writing them out (ADR-0057).
    */
    template <typename T>
    void JacobianInPlace(Eigen::Ref<Mat<T>> J, Vec<T> const& vars, T const& /*path_value*/) const
    {
        RequireCoefficients();
        RequireOneValuePerVariable(vars);
        SyncPrecision(vars);
        // homogeneous: every column is d f / d x.  affine: drop the trailing constant column.
        if (homogeneous_)
            J = Working<T>();
        else
            J = Working<T>().leftCols(static_cast<Eigen::Index>(num_vars_));
    }

    /**
    \brief Time-derivative into a caller-provided segment.  Linear forms are autonomous
    (no path-variable dependence), so this is identically zero.
    */
    template <typename T>
    void TimeDerivInPlace(Eigen::Ref<Vec<T>> result, Vec<T> const& /*vars*/, T const& /*path_value*/) const
    {
        result.setZero();
    }

private:
    /// A slice added with no coefficients has nothing to evaluate or to hand over until it is given some.
    void RequireCoefficients() const
    {
        if (!has_coefficients_)
            throw InvalidOperation(std::string("the slice") + (HasName() ? " '" + Name() + "'" : "")
                + " has no coefficients yet.  Give it a slice with Specialize or SetParameterValues");
    }

    /// A block for another number of variables than its system has would read past the point (#593).
    template <typename T>
    void RequireOneValuePerVariable(Vec<T> const& vars) const
    {
        if (static_cast<size_t>(vars.size()) != num_vars_)
            throw InvalidArgument("LinearFormsBlock: a block on " + std::to_string(num_vars_)
                + " variables cannot be evaluated at a point of " + std::to_string(vars.size()));
    }

public:
    /// Materialize the working coefficients at the precision of the point being evaluated.
    /// Every evaluable type self-aligns this way (blend_block established the pattern), so no
    /// caller and no owning System has to fan a precision out beforehand -- ADR-0057.
    /// Precision() short-circuits when already there, so the steady state is one integer
    /// compare.  No-op for double, which carries no precision.
    template <typename T>
    void SyncPrecision(Vec<T> const& vars) const
    {
        if constexpr (IsVariablePrecision<T>::value)
        {
            if (vars.size() > 0)
            {
                const unsigned p = bertini::Precision(vars(0));
                if (p != precision_)
                    Precision(p);
            }
        }
        if constexpr (IsInterval<T>::value)
            EnsureIntervalWorking<T>();
    }

private:

    template <typename T>
    const Mat<T>& Working() const
    {
        return std::get<Mat<T>>(coefficients_working_);
    }

    template <typename T>
    Vec<T> Augment(Vec<T> const& vars) const
    {
        Vec<T> aug(static_cast<Eigen::Index>(num_vars_ + 1));
        aug.head(static_cast<Eigen::Index>(num_vars_)) = vars;
        T one(1);
        if constexpr (IsVariablePrecision<T>::value)
            one.precision(precision_);
        aug(static_cast<Eigen::Index>(num_vars_)) = one;
        return aug;
    }

    void BuildWorking() const
    {
        const auto& M = coefficients_highest_precision_;
        auto& wd = std::get<Mat<complex_dbl>>(coefficients_working_);
        auto& wm = std::get<Mat<complex_mp>>(coefficients_working_);
        wd.resize(M.rows(), M.cols());
        wm.resize(M.rows(), M.cols());
        for (Eigen::Index r = 0; r < M.rows(); ++r)
            for (Eigen::Index c = 0; c < M.cols(); ++c)
                wd(r, c) = complex_dbl(M(r, c));
        RoundWorking();
        ForgetIntervalWorking();     // the master changed: copies made from the old one are not its
    }

    /// \brief Make the multiprecision working copy the master rounded to the working precision.
    ///
    /// Rounded once, from the master, whatever precision the copy held before: rounding the working
    /// copy in place, or keeping the master's digits until the first change of precision, made an
    /// evaluation depend on the precisions the block had been at before (#673).
    void RoundWorking() const
    {
        const auto& M = coefficients_highest_precision_;
        auto& wm = std::get<Mat<complex_mp>>(coefficients_working_);
        for (Eigen::Index r = 0; r < M.rows(); ++r)
            for (Eigen::Index c = 0; c < M.cols(); ++c)
            {
                wm(r, c) = M(r, c);                  // the master's digits (assignment keeps the source's precision)
                wm(r, c).precision(precision_);      // then one rounding to the working precision
            }
    }

    /// Make the copy of the master matrix for interval type T, if there is none.
    ///
    /// The copies for the interval types are made by the first evaluation over that type, so a
    /// block never evaluated over intervals holds none.  A multiprecision interval entry is the
    /// exact point the master holds, working at the block's precision.  A double interval entry
    /// encloses the master's: its ends are the master's parts rounded outward to doubles.  Both
    /// are derived from the master and are not archived.
    template <typename T>
    void EnsureIntervalWorking() const
    {
        const auto& M = coefficients_highest_precision_;
        auto& w = std::get<Mat<T>>(coefficients_working_);
        if (w.rows() == M.rows() && w.cols() == M.cols())
            return;
        w.resize(M.rows(), M.cols());
        for (Eigen::Index r = 0; r < M.rows(); ++r)
            for (Eigen::Index c = 0; c < M.cols(); ++c)
            {
                w(r, c) = T(M(r, c));
                if constexpr (IsVariablePrecision<T>::value)
                    w(r, c).working_precision(precision_);
            }
    }

    /// Drop the interval copies: the master they were made from is no longer the master.
    void ForgetIntervalWorking() const
    {
        std::get<Mat<complex_iv_mp>>(coefficients_working_).resize(0, 0);
        std::get<Mat<complex_iv_dbl>>(coefficients_working_).resize(0, 0);
    }

    size_t num_vars_;
    bool homogeneous_ = false; ///< false: augmented affine (M*[x;1]); true: post-Homogenize (M*x)
    bool is_parameter_ = false; ///< whether the block is a slice of the System it is in, its coefficients a parameter
    bool has_coefficients_ = true; ///< false only for a slice added with no coefficients, until it is given some
    Mat<complex_mp> coefficients_highest_precision_; ///< master: rows = functions, cols = num_vars (homogeneous) or num_vars+1 (affine)
    mutable std::tuple<Mat<complex_dbl>, Mat<complex_mp>, Mat<complex_iv_mp>, Mat<complex_iv_dbl>> coefficients_working_;  ///< the working copies: double, multiprecision (the master rounded to the working precision), multiprecision interval (the master exactly), double interval (the master enclosed, rounded outward)
    mutable unsigned precision_;

    friend class boost::serialization::access;

    template <typename Archive>
    void serialize(Archive& ar, const unsigned /*version*/)
    {
        ar & name_;
        ar & is_parameter_;
        ar & has_coefficients_;
        ar & num_vars_;
        ar & homogeneous_;
        ar & precision_;
        ar & coefficients_highest_precision_;
        ar & std::get<0>(coefficients_working_);
        ar & std::get<1>(coefficients_working_);
        if (Archive::is_loading::value)
        {
            RoundWorking();           // what the archive holds may be from a version that rounded differently (#673)
            ForgetIntervalWorking();  // derived from the master, not archived: made again by the first evaluation over intervals
        }
    }
};

} // namespace blocks
} // namespace bertini
