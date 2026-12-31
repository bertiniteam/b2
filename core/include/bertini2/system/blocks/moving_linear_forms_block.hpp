//This file is part of Bertini 2.
//
//moving_linear_forms_block.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//moving_linear_forms_block.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with moving_linear_forms_block.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/blocks/moving_linear_forms_block.hpp

\brief A System evaluation block for a slice that moves from one slice to another along a path.
*/

#pragma once

#include <string>
#include <string_view>
#include <vector>

#include <boost/serialization/vector.hpp>

#include "bertini2/num_traits.hpp"
#include "bertini2/eigen_extensions.hpp"
#include "bertini2/function_tree.hpp"
#include "bertini2/function_tree/reintern.hpp"
#include "bertini2/system/blocks/describe.hpp"
#include "bertini2/system/blocks/linear_forms_block.hpp"
#include "bertini2/system/blocks/optionally_named.hpp"
#include "bertini2/system/blocks/polynomial_block.hpp"

namespace bertini {
namespace blocks {

/**
\brief A slice in a parameter homotopy: linear forms that are one slice at t = 1 and another at
t = 0.

It holds a start and a target, each a block of linear forms of the same shape.  A row
that is the same at both ends is held: it is evaluated as the row itself, with no gamma and no
dependence on t.  A row that differs is the blend

    gamma * p(t) * (row at the start)  +  q(t) * (row at the target)

with `gamma` left out when the homotopy has none.  The weights are p(t) = t and q(t) = 1 - t, so at
t = 1 a moving row is gamma times the start's, which has the start's zeros, and at t = 0 it is the
target's.  The blend is bounded by the two rows and divides by nothing.

**The weights are expressions in the path variable**, held as nodes and compiled into a small
program of t alone, which gives them and their derivatives; the rows' coefficients are numbers.
So the path variable can be substituted (System::SubstitutePathVariable): a substitution replaces
t in the weights, and the time derivative, p'(w) * gamma * start + q'(w) * target, comes from the
program of the new weights, the chain rule included.  The Cauchy endgame goes around its circles
this way, t = c + e^w (#694).  Every block whose functions depend on the path variable holds that
dependence as nodes, as this one and BlendBlock do: never as arithmetic on the path variable's
value, which no substitution can reach.

The start and target, and gamma when there is one, are values: a ParameterHomotopy sets them on its own copy
before a path is tracked, and until then the block refuses to be evaluated.  Which rows are held
is decided when the start and target are set, by comparing the coefficients as they were given, exactly.

The block is not evaluated over intervals: a homotopy is tracked, and what is certified is the
system at its end.
*/
class MovingLinearFormsBlock : public OptionallyNamed
{
public:
    /// \brief What kind of block this is, for messages and printing.
    static constexpr std::string_view kind = "moving-linear-forms";

    using Nd = std::shared_ptr<node::Node>;       ///< Shorthand for a shared pointer to a generic node.
    using Var = std::shared_ptr<node::Variable>;  ///< Shorthand for a shared pointer to a variable node.

    /// \brief Construct an empty block.
    MovingLinearFormsBlock() : precision_(DefaultPrecision()) {}

    /**
    \brief Construct the moving counterpart of a slice of a family, with no start and target yet,
    and the weights t and 1 - t.

    \param slice_of_the_family The slice's block in the family: its shape, its homogenization
           state and its name are taken; its coefficients are not.
    \param has_gamma Whether the homotopy this block is in has a gamma.
    \param path_variable The homotopy's path variable t.
    \throws InvalidArgument if the path variable is not given.
    */
    MovingLinearFormsBlock(LinearFormsBlock const& slice_of_the_family, bool has_gamma, Var const& path_variable)
        : MovingLinearFormsBlock(slice_of_the_family, has_gamma, path_variable,
                                 Nd(path_variable), path_variable ? 1 - Nd(path_variable) : Nd())
    {}

    /**
    \brief Construct the moving counterpart of a slice of a family, with no start and target yet,
    and the weights given.

    \param slice_of_the_family The slice's block in the family: its shape, its homogenization
           state and its name are taken; its coefficients are not.
    \param has_gamma Whether the homotopy this block is in has a gamma.
    \param path_variable The path variable the weights are expressions in.
    \param start_weight p, the weight of the start's row: 1 where the path starts, 0 where it ends.
    \param target_weight q, the weight of the target's row: 0 where the path starts, 1 where it ends.
    \throws InvalidArgument if something is not given, or a weight uses a variable other than the
            path variable.
    */
    MovingLinearFormsBlock(LinearFormsBlock const& slice_of_the_family, bool has_gamma, Var const& path_variable,
                           Nd const& start_weight, Nd const& target_weight)
        : start_(LinearFormsBlock::WithNoCoefficients(slice_of_the_family.NumVariables(),
                                                      slice_of_the_family.NumFunctions(),
                                                      slice_of_the_family.IsHomogenized())),
          target_(start_),
          has_gamma_(has_gamma),
          held_(slice_of_the_family.NumFunctions(), 0),
          precision_(DefaultPrecision())
    {
        Name(slice_of_the_family.Name());
        SetWeights(path_variable, start_weight, target_weight);
    }

    /// \brief The number of functions (rows the block contributes to the system).
    /// \return The number of linear forms.
    size_t NumFunctions() const { return start_.NumFunctions(); }

    /// \brief The number of variables the block expects in the input vector.
    /// \return The count.
    size_t NumVariables() const { return start_.NumVariables(); }

    /// \brief The number of columns of each end's coefficient matrix.
    /// \return One per variable, and one more for the constant terms while not homogenized.
    size_t NumColumns() const { return start_.NumColumns(); }

    /// \brief Whether the constant terms have been folded onto a homogenizing variable.
    /// \return Whether the block is homogenized.
    bool IsHomogenized() const { return start_.IsHomogenized(); }

    /// \brief Whether the homotopy this block is in has a gamma.
    /// \return False for the straight segment.
    bool HasGamma() const { return has_gamma_; }

    /// \brief Whether the gamma the block needs has been given.
    /// \return True for a block with no gamma, and for one whose gamma was set.
    bool HasGammaValue() const { return !has_gamma_ || has_gamma_value_; }

    /// \brief Whether the start and target have been given.
    /// \return Whether SetStartAndTarget was called.
    bool HasStartAndTarget() const { return start_.HasCoefficients() && target_.HasCoefficients(); }

    /// \brief Whether the block can be evaluated: it has its start and target, and its gamma if it has one.
    /// \return Whether nothing is missing.
    bool HasEveryValue() const { return HasStartAndTarget() && HasGammaValue(); }

    /**
    \brief Give the block its start and target.

    \param start The coefficients at t = 1, as a linear-forms block in this homogenization state
           holds them: the same shape as this block's.
    \param target The coefficients at t = 0, likewise.
    \throws InvalidArgument if a shape differs.
    */
    void SetStartAndTarget(Mat<complex_mp> const& start, Mat<complex_mp> const& target)
    {
        start_.SetCoefficients(start);
        target_.SetCoefficients(target);
        for (Eigen::Index r = 0; r < start.rows(); ++r)
        {
            bool same = true;
            for (Eigen::Index c = 0; c < start.cols() && same; ++c)
                same = start(r, c) == target(r, c);
            held_[static_cast<size_t>(r)] = same ? 1 : 0;
        }
    }

    /**
    \brief Give the block its gamma.

    \param gamma The number, kept as given; working copies are derived from it.
    \throws InvalidOperation if the block has no gamma.
    */
    void SetGamma(complex_mp const& gamma)
    {
        if (!has_gamma_)
            throw InvalidOperation("MovingLinearFormsBlock::SetGamma: this homotopy has no gamma");
        gamma_highest_precision_ = gamma;
        has_gamma_value_ = true;
        BuildWorkingGamma();
    }

    /// \brief The coefficients at t = 1.
    /// \return The start's master matrix.
    /// \throws InvalidOperation if the start and target have not been given.
    Mat<complex_mp> const& StartCoefficients() const { return start_.Coefficients(); }

    /// \brief The coefficients at t = 0.
    /// \return The target's master matrix.
    /// \throws InvalidOperation if the start and target have not been given.
    Mat<complex_mp> const& TargetCoefficients() const { return target_.Coefficients(); }

    /// \brief The gamma, as given.
    /// \return The number.
    /// \throws InvalidOperation if the block has no gamma, or it has not been given.
    complex_mp const& Gamma() const
    {
        if (!has_gamma_ || !has_gamma_value_)
            throw InvalidOperation("MovingLinearFormsBlock::Gamma: the gamma has not been given");
        return gamma_highest_precision_;
    }

    /// \brief Whether a row is held: the same at both ends, so it does not move.
    /// \param row The row.
    /// \return Whether it is held.  False for every row until the start and target are given.
    bool IsHeld(size_t row) const { return held_[row] != 0; }

    /// \brief The rows that move.
    /// \return Their indices, in order.
    std::vector<unsigned> MovingRows() const
    {
        std::vector<unsigned> rows;
        for (size_t r = 0; r < held_.size(); ++r)
            if (!held_[r])
                rows.push_back(static_cast<unsigned>(r));
        return rows;
    }

    /// \brief The path variable the weights are expressions in.
    /// \return The variable; null for a block made with no arguments.
    Var const& PathVariable() const { return path_variable_; }

    /// \brief The weight of a moving row's start, before gamma: p, an expression in the path variable.
    /// \return The node; null for a block made with no arguments.
    Nd StartWeight() const { return weights_.NumFunctions() == 2 ? weights_.Functions()[0] : Nd(); }

    /// \brief The weight of a moving row's target: q, an expression in the path variable.
    /// \return The node; null for a block made with no arguments.
    Nd TargetWeight() const { return weights_.NumFunctions() == 2 ? weights_.Functions()[1] : Nd(); }

    /**
    \brief A copy of this block whose weights have the path variable substituted.

    p(t) and q(t) become p(t(w)) and q(t(w)); their derivatives are taken again, in w.  The rows,
    the gamma and which rows are held are copied unchanged.
    \param new_path_variable The path variable of the result.
    \param substitution The old path variable's name, mapped to its expression in the new one.
    \return The substituted block.
    */
    MovingLinearFormsBlock WithPathVariableSubstituted(Var const& new_path_variable,
                                                       SubstitutionMap const& substitution) const
    {
        RequireWeights();
        MovingLinearFormsBlock result(*this);
        result.SetWeights(new_path_variable, StartWeight()->Subs(substitution), TargetWeight()->Subs(substitution));
        return result;
    }

    /// \brief Linear forms are degree 1.
    /// \return A 1 for each function.
    std::vector<int> Degrees() const { return std::vector<int>(NumFunctions(), 1); }

    /// \brief Per-function degrees with respect to a variable group (all 1).
    /// \return A 1 for each function.
    std::vector<int> Degrees(VariableGroup const&) const { return Degrees(); }

    /// \brief Linear forms are polynomial.
    /// \return True.
    bool IsPolynomial(VariableGroup const&) const { return true; }

    /// \brief Whether the weights apply an operation with a branch cut to the path variable;
    /// the linear forms have none.
    /// \return False for the weights t and 1 - t.
    bool HasBranchCutOperation() const
    {
        if (weights_.NumFunctions() == 0)
            return false;
        weights_.Differentiate();
        return weights_.HasBranchCutOperation();
    }

    /// \brief Whether the weights have an operation outside the field operations, as the
    /// exponential of a log-polar substitution does; the linear forms are sums and products.
    /// \return False for the weights t and 1 - t.
    bool HasTranscendentalOperation() const
    {
        if (weights_.NumFunctions() == 0)
            return false;
        weights_.Differentiate();
        return weights_.HasTranscendentalOperation();
    }

    /// \brief A linear form has no branch cut to meet.
    /// \return False.
    bool IntervalEvaluationMetBranchCut() const { return false; }

    /// \brief Whether the forms are homogeneous: after Homogenize they are.
    /// \param group The variable group asked about.
    /// \return Whether the block is homogenized.
    bool IsHomogeneous(VariableGroup const& group) const { return start_.IsHomogeneous(group); }

    /// \brief Fold each end's constant terms onto the homogenizing variable.
    /// \param group The variable group being homogenized.
    /// \param hom_var Its homogenizing variable.
    void Homogenize(VariableGroup const& group, std::shared_ptr<node::Variable> const& hom_var)
    {
        start_.Homogenize(group, hom_var);
        target_.Homogenize(group, hom_var);
    }

    /// \brief The block depends on the path variable.
    /// \return True.
    bool DependsOnPathVariable() const { return true; }

    /// \brief The Jacobian changes with t.
    /// \return False.
    bool HasConstantJacobian() const { return false; }

    /// \brief Compile the weights' program, if it is not compiled; the rows are numbers.
    void Differentiate() const
    {
        if (weights_.NumFunctions() != 0)
            weights_.Differentiate();
    }

    /// \brief Re-intern the path variable and the weights after a load (ADR-0042); their
    /// program is compiled again when it is next used.
    /// \param memo The memo the whole system's re-interning shares.
    void Reintern(node::ReinternMemo& memo)
    {
        if (path_variable_)
            path_variable_ = std::static_pointer_cast<node::Variable>(node::Reintern(path_variable_, memo));
        weights_.Reintern(memo);
    }

    /// \brief The block's current working precision.
    /// \return The precision, in digits.
    unsigned Precision() const { return precision_; }

    /// \brief Set the working precision of both ends and of gamma.
    /// \param new_precision The precision, in digits.
    void Precision(unsigned new_precision) const
    {
        if (precision_ == new_precision)
            return;
        start_.Precision(new_precision);
        target_.Precision(new_precision);
        if (weights_.NumFunctions() != 0)
            weights_.Precision(new_precision);
        precision_ = new_precision;
        if (has_gamma_ && has_gamma_value_ && new_precision > DoublePrecision())
        {
            gamma_working_mp_ = gamma_highest_precision_;
            gamma_working_mp_.precision(new_precision);
        }
    }

    /// \brief Bring the working copies to the precision of the point being evaluated (ADR-0057).
    /// \param vars The point.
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
    }

    /**
    \brief Evaluate the block's function values into a caller-provided segment.

    \param result Length-NumFunctions() segment to write into.
    \param vars Length-NumVariables() current variable values.
    \param path_value The value of the path variable.
    */
    template <typename T>
    void EvalInPlace(Eigen::Ref<Vec<T>> result, Vec<T> const& vars, T const& path_value) const
    {
        RequireEveryValue();
        SyncPrecision(vars);
        const auto n = static_cast<Eigen::Index>(NumFunctions());
        Vec<T> at_start(n), at_target(n);
        start_.template EvalInPlace<T>(at_start, vars, path_value);
        target_.template EvalInPlace<T>(at_target, vars, path_value);
        const Vec<T> weights = WeightsAt(path_value);
        const T start_weight = WithGamma(weights(0));
        const T& target_weight = weights(1);
        for (Eigen::Index r = 0; r < n; ++r)
            result(r) = held_[static_cast<size_t>(r)] ? at_start(r)
                                                      : start_weight * at_start(r) + target_weight * at_target(r);
    }

    /**
    \brief Evaluate the block's Jacobian (d f_i / d x_j) into a caller-provided block.

    \param J A NumFunctions() x NumVariables() block to write into.
    \param vars Length-NumVariables() current variable values.
    \param path_value The value of the path variable.
    */
    template <typename T>
    void JacobianInPlace(Eigen::Ref<Mat<T>> J, Vec<T> const& vars, T const& path_value) const
    {
        RequireEveryValue();
        SyncPrecision(vars);
        const auto n = static_cast<Eigen::Index>(NumFunctions());
        const auto num_vars = static_cast<Eigen::Index>(NumVariables());
        Mat<T> at_start(n, num_vars), at_target(n, num_vars);
        start_.template JacobianInPlace<T>(at_start, vars, path_value);
        target_.template JacobianInPlace<T>(at_target, vars, path_value);
        const Vec<T> weights = WeightsAt(path_value);
        const T start_weight = WithGamma(weights(0));
        const T& target_weight = weights(1);
        for (Eigen::Index r = 0; r < n; ++r)
            for (Eigen::Index c = 0; c < num_vars; ++c)
                J(r, c) = held_[static_cast<size_t>(r)] ? at_start(r, c)
                                                        : start_weight * at_start(r, c) + target_weight * at_target(r, c);
    }

    /**
    \brief The derivative with respect to the path variable into a caller-provided segment: zero
    for a held row, and gamma * p' * (row at the start) + q' * (row at the target) for a moving one,
    which is gamma * (row at the start) - (row at the target) for the weights t and 1 - t.

    \param result Length-NumFunctions() segment to write into.
    \param vars Length-NumVariables() current variable values.
    \param path_value The value of the path variable.
    */
    template <typename T>
    void TimeDerivInPlace(Eigen::Ref<Vec<T>> result, Vec<T> const& vars, T const& path_value) const
    {
        RequireEveryValue();
        SyncPrecision(vars);
        const auto n = static_cast<Eigen::Index>(NumFunctions());
        Vec<T> at_start(n), at_target(n);
        start_.template EvalInPlace<T>(at_start, vars, path_value);
        target_.template EvalInPlace<T>(at_target, vars, path_value);
        const Vec<T> derivatives = WeightDerivativesAt(path_value);
        const T start_derivative = WithGamma(derivatives(0));
        const T& target_derivative = derivatives(1);
        for (Eigen::Index r = 0; r < n; ++r)
        {
            if (held_[static_cast<size_t>(r)])
            {
                result(r) = at_start(r);
                result(r) -= at_start(r);     // a zero at the precision of the row
            }
            else
                result(r) = start_derivative * at_start(r) + target_derivative * at_target(r);
        }
    }

    /// \brief Print the rows: a held row as its linear form, a moving one as the blend of its start and its target.
    /// \param out The stream.
    /// \param row The running row index, advanced by the rows printed.
    /// \param vars The system's variables, for the bracketed list.
    /// \param verbose Whether to print the coefficients at full precision.
    void Describe(std::ostream& out, size_t& row, VariableGroup const& vars, bool verbose) const
    {
        const auto n = static_cast<Eigen::Index>(NumFunctions());
        const bool homogenized = IsHomogenized();
        const bool has_start_and_target = HasStartAndTarget();
        for (Eigen::Index r = 0; r < n; ++r)
        {
            out << "  f_" << row++ << " = ";
            if (has_start_and_target && held_[static_cast<size_t>(r)])
            {
                out << "c.";
                describe_detail::PrintAugmentedVars(out, vars, NumVariables(), homogenized);
                out << "   (held)\n";
            }
            else
            {
                PrintWeight(out, TargetWeight());
                out << "*c_target.";
                describe_detail::PrintAugmentedVars(out, vars, NumVariables(), homogenized);
                out << " + " << (has_gamma_ ? "gamma*" : "");
                PrintWeight(out, StartWeight());
                out << "*c_start.";
                describe_detail::PrintAugmentedVars(out, vars, NumVariables(), homogenized);
                out << "\n";
            }
        }
        if (!has_start_and_target)
        {
            out << "    c_start and c_target have no values yet\n";
            return;
        }
        const int sig = describe_detail::CoeffSig(verbose);
        auto print_matrix = [&](char const* label, Mat<complex_mp> const& M)
        {
            out << "    " << label << " =\n";
            for (Eigen::Index r = 0; r < M.rows(); ++r)
            {
                out << "      [ ";
                for (Eigen::Index c = 0; c < M.cols(); ++c)
                {
                    if (c) out << ", ";
                    describe_detail::PrintCoeff(out, M(r, c), sig);
                }
                out << " ]\n";
            }
        };
        print_matrix("c_start", start_.Coefficients());
        print_matrix("c_target", target_.Coefficients());
        if (has_gamma_)
        {
            out << "    gamma = ";
            if (has_gamma_value_)
                describe_detail::PrintCoeff(out, gamma_highest_precision_, sig);
            else
                out << "(no value yet)";
            out << "\n";
        }
    }

private:
    /// A weight as a factor: bracketed, unless it is a variable alone.
    static void PrintWeight(std::ostream& out, Nd const& weight)
    {
        if (std::dynamic_pointer_cast<node::Variable>(weight))
            out << weight;
        else
            out << "(" << weight << ")";
    }

    /// A block without its start and target, or without the gamma it needs, has nothing to evaluate.
    void RequireEveryValue() const
    {
        RequireWeights();
        if (!HasStartAndTarget())
            throw InvalidOperation(std::string("the moving slice") + (HasName() ? " '" + Name() + "'" : "")
                + " has no start and target yet.  A parameter homotopy is given them with SetStartAndTarget");
        if (!HasGammaValue())
            throw InvalidOperation(std::string("the moving slice") + (HasName() ? " '" + Name() + "'" : "")
                + " has no gamma yet.  A parameter homotopy with a random gamma is given it with SetGamma");
    }

    /// A block made with no arguments has no weights, and nothing to evaluate them in.
    void RequireWeights() const
    {
        if (weights_.NumFunctions() != 2)
            throw InvalidOperation(std::string("the moving slice") + (HasName() ? " '" + Name() + "'" : "")
                + " has no weights.  It is made from a slice of a family, with the homotopy's path variable");
    }

    /// Give the block its path variable and its weights, and the program that evaluates them: the
    /// path variable is that program's one variable, so its Jacobian is the weights' derivatives.
    void SetWeights(Var const& path_variable, Nd const& start_weight, Nd const& target_weight)
    {
        if (!path_variable || !start_weight || !target_weight)
            throw InvalidArgument("a moving slice needs its path variable and the two weights");
        for (auto const& weight : {start_weight, target_weight})
            for (auto const& v : node::GatherVariables(std::static_pointer_cast<const node::Node>(weight)))
                if (v->name() != path_variable->name())
                    throw InvalidArgument("a weight of a moving slice is an expression in the path variable \""
                                          + path_variable->name() + "\" alone, and it uses \"" + v->name() + "\"");
        path_variable_ = path_variable;
        PolynomialBlock weights;
        weights.AddFunction(start_weight);
        weights.AddFunction(target_weight);
        weights.SetVariableOrdering(VariableGroup{path_variable});
        weights_ = std::move(weights);
    }

    /// The weights p and q at the given time.
    template <typename T>
    Vec<T> WeightsAt(T const& path_value) const
    {
        Vec<T> time(1);
        time(0) = path_value;
        Vec<T> weights(2);
        weights_.template EvalInPlace<T>(weights, time, path_value);
        return weights;
    }

    /// The derivatives p' and q' at the given time: the weights' Jacobian, whose one column is the path variable's.
    template <typename T>
    Vec<T> WeightDerivativesAt(T const& path_value) const
    {
        Vec<T> time(1);
        time(0) = path_value;
        Mat<T> jacobian(2, 1);
        weights_.template JacobianInPlace<T>(jacobian, time, path_value);
        return jacobian.col(0);
    }

    /// A weight of the start times gamma, when the homotopy has one.
    template <typename T>
    T WithGamma(T const& weight) const
    {
        if (has_gamma_)
            return WorkingGamma<T>() * weight;
        return weight;
    }

    /// The gamma at the working precision of type T.
    template <typename T>
    T WorkingGamma() const
    {
        if constexpr (IsVariablePrecision<T>::value)
            return gamma_working_mp_;
        else
            return gamma_working_dbl_;
    }

    void BuildWorkingGamma() const
    {
        gamma_working_dbl_ = complex_dbl(gamma_highest_precision_);
        gamma_working_mp_ = gamma_highest_precision_;
        if (precision_ > DoublePrecision())
            gamma_working_mp_.precision(precision_);
    }

    LinearFormsBlock start_;          ///< the slice at t = 1
    LinearFormsBlock target_;         ///< the slice at t = 0
    bool has_gamma_ = false;          ///< whether the homotopy has a gamma
    bool has_gamma_value_ = false;    ///< whether that gamma has been given
    complex_mp gamma_highest_precision_;      ///< the gamma, as given
    mutable complex_dbl gamma_working_dbl_;   ///< the gamma in double
    mutable complex_mp gamma_working_mp_;     ///< the gamma at the working precision
    std::vector<char> held_;          ///< per row: whether it is the same at both ends
    Var path_variable_;               ///< the variable the weights are expressions in
    PolynomialBlock weights_;         ///< the weights p and q, as functions of the path variable alone, and their program
    mutable unsigned precision_;      ///< the working precision

    friend class boost::serialization::access;

    template <typename Archive>
    void serialize(Archive& ar, const unsigned /*version*/)
    {
        ar & name_;
        ar & start_;
        ar & target_;
        ar & has_gamma_;
        ar & has_gamma_value_;
        ar & gamma_highest_precision_;
        ar & held_;
        ar & path_variable_;
        ar & weights_;
        ar & precision_;
        if (Archive::is_loading::value && has_gamma_ && has_gamma_value_)
            BuildWorkingGamma();
    }
};

} // namespace blocks
} // namespace bertini
