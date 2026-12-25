//This file is part of Bertini 2.
//
//block.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//block.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with block.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/blocks/block.hpp

\brief The evaluation-block contract for the block-composed System.

A System is composed of evaluation blocks held in a std::variant and dispatched by
std::visit -- closed set, no type erasure.  Each block contributes a contiguous range
of rows to the system's function vector / Jacobian.  Every block must provide, for each
point type T in {complex_dbl, complex_mp}:

    template<typename T> void EvalInPlace(Eigen::Ref<Vec<T>> seg, Vec<T> const& vars, T const& t) const;
    template<typename T> void JacobianInPlace(Eigen::Ref<Mat<T>> blk, Vec<T> const& vars, T const& t) const;
    template<typename T> void TimeDerivInPlace(Eigen::Ref<Vec<T>> seg, Vec<T> const& vars, T const& t) const;

plus the non-templated metadata / precision surface:

    size_t  NumFunctions() const;          // rows this block contributes
    bool    DependsOnPathVariable() const; // false => TimeDerivInPlace writes zeros, and dH/dt can skip it
    unsigned Precision() const;
    void     Precision(unsigned) const;

and the structural surface the owning System routes through every block (degrees +
homogenization), so a block can be homogenized and degree-counted uniformly:

    std::vector<int> Degrees() const;
    std::vector<int> Degrees(VariableGroup const&) const;
    bool IsHomogeneous(VariableGroup const&) const;
    bool IsPolynomial(VariableGroup const&) const;
    bool HasBranchCutOperation() const;
    bool HasTranscendentalOperation() const;
    bool IntervalEvaluationMetBranchCut() const;
    void Homogenize(VariableGroup const&, std::shared_ptr<node::Variable> const&); // non-const

`seg`/`blk` are caller-provided sub-ranges of the system's storage (the block writes its
own rows; the caller owns segmentation, the patch, etc.).  `vars` is the full system
variable vector; `t` is the path-variable value (ignored by blocks that don't depend on
it).  The contract is value-in / value-out so blocks are self-contained and testable
without a System.

We are on C++17, so the contract is enforced structurally (std::visit + the is_block
detection trait below + static_assert), not via a C++20 concept.

**Interval types** (`complex_iv_mp`) are opt-in per block: a block that evaluates over them says
so by specializing `EvaluatesOverIntervals`, and then its three entry points must also compile
and enclose for an interval T.  The System never instantiates the entry points of a block that
has not opted in; it throws instead, naming the block (`BlockName`).
*/

#pragma once

#include <type_traits>
#include <variant>

#include "bertini2/num_traits.hpp"
#include "bertini2/eigen_extensions.hpp"

#include "bertini2/system/blocks/polynomial_block.hpp"
#include "bertini2/system/blocks/products_of_linears_block.hpp"
#include "bertini2/system/blocks/linear_forms_block.hpp"
#include "bertini2/system/blocks/blend_block.hpp"
#include "bertini2/system/blocks/randomization_block.hpp"

namespace bertini {
namespace blocks {

/**
\brief Detection trait: does B satisfy the evaluation-block contract?

Checks the complex_dbl instantiation of the templated eval entry points plus the metadata
methods.  Adding a non-conforming type to the block variant then fails a one-line
static_assert instead of producing a deep template error at the visit site.
*/
template <typename, typename = void>
struct is_block : std::false_type {};

template <typename B>
struct is_block<B, std::void_t<
    decltype(std::declval<const B&>().NumFunctions()),
    decltype(std::declval<const B&>().DependsOnPathVariable()),
    decltype(std::declval<const B&>().Precision()),
    decltype(std::declval<const B&>().Precision(0u)),                 // the precision setter
    decltype(std::declval<const B&>().SyncPrecision(std::declval<Vec<complex_mp> const&>())),   // align to a point (ADR-0057)
    decltype(std::declval<const B&>().Degrees()),
    decltype(std::declval<const B&>().Degrees(std::declval<VariableGroup const&>())),
    decltype(std::declval<const B&>().IsHomogeneous(std::declval<VariableGroup const&>())),
    decltype(std::declval<const B&>().IsPolynomial(std::declval<VariableGroup const&>())),
    decltype(std::declval<const B&>().HasBranchCutOperation()),
    decltype(std::declval<const B&>().HasTranscendentalOperation()),
    decltype(std::declval<const B&>().IntervalEvaluationMetBranchCut()),
    // Homogenize mutates (e.g. LinearFormsBlock folds its constant column onto the hom var), so
    // it is detected on a non-const B&.
    decltype(std::declval<B&>().Homogenize(
        std::declval<VariableGroup const&>(), std::declval<std::shared_ptr<node::Variable> const&>())),
    decltype(std::declval<const B&>().template EvalInPlace<complex_dbl>(
        std::declval<Eigen::Ref<Vec<complex_dbl>>>(), std::declval<Vec<complex_dbl> const&>(), std::declval<complex_dbl const&>())),
    decltype(std::declval<const B&>().template JacobianInPlace<complex_dbl>(
        std::declval<Eigen::Ref<Mat<complex_dbl>>>(), std::declval<Vec<complex_dbl> const&>(), std::declval<complex_dbl const&>())),
    decltype(std::declval<const B&>().template TimeDerivInPlace<complex_dbl>(
        std::declval<Eigen::Ref<Vec<complex_dbl>>>(), std::declval<Vec<complex_dbl> const&>(), std::declval<complex_dbl const&>()))
>> : std::true_type {};

/// \brief Convenience variable template: true iff B satisfies the polynomial-block evaluation interface.
template <typename B>
inline constexpr bool is_block_v = is_block<B>::value;

// As blocks are added, extend this static_assert list (and, later, the Block variant).
static_assert(is_block_v<PolynomialBlock>,
              "PolynomialBlock must satisfy the evaluation-block contract");
static_assert(is_block_v<ProductsOfLinearsBlock>,
              "ProductsOfLinearsBlock must satisfy the evaluation-block contract");
static_assert(is_block_v<LinearFormsBlock>,
              "LinearFormsBlock must satisfy the evaluation-block contract");

/**
\brief Whether block type B evaluates over the interval number types.

False unless specialized.  A System evaluated over intervals throws for a block whose type has not
opted in, without instantiating its evaluation for an interval type.
*/
template <typename B>
struct EvaluatesOverIntervals : std::false_type {};

/// \brief The polynomial block evaluates over intervals, through its straight-line program.
template <>
struct EvaluatesOverIntervals<PolynomialBlock> : std::true_type {};

/// \brief The randomization block evaluates over intervals, with an exact interval copy of its matrix.
template <typename SystemT>
struct EvaluatesOverIntervals<RandomizationBlock<SystemT>> : std::true_type {};

/// \brief The linear-forms block evaluates over intervals, with an exact interval copy of its coefficients.
template <>
struct EvaluatesOverIntervals<LinearFormsBlock> : std::true_type {};

/// \brief The products-of-linears block evaluates over intervals, with exact interval copies of its factors' coefficients.
template <>
struct EvaluatesOverIntervals<ProductsOfLinearsBlock> : std::true_type {};

/// \brief The blend block evaluates over intervals: it has no coefficients of its own, and its operands and its coefficient system are Systems.
template <typename SystemT>
struct EvaluatesOverIntervals<BlendBlock<SystemT>> : std::true_type {};

/// \brief What to call a polynomial block in a message.
inline char const* BlockName(PolynomialBlock const&) { return "polynomial"; }
/// \brief What to call a products-of-linears block in a message.
inline char const* BlockName(ProductsOfLinearsBlock const&) { return "products-of-linears"; }
/// \brief What to call a linear-forms block in a message.
inline char const* BlockName(LinearFormsBlock const&) { return "linear-forms"; }
/// \brief What to call a blend block in a message.
template <typename SystemT>
char const* BlockName(BlendBlock<SystemT> const&) { return "blend"; }
/// \brief What to call a randomization block in a message.
template <typename SystemT>
char const* BlockName(RandomizationBlock<SystemT> const&) { return "randomization"; }

} // namespace blocks

// Forward declaration: BlendBlock and RandomizationBlock hold their operands by
// shared_ptr<System>, and a System contains Blocks -- the template parameter keeps System a
// dependent name so the recursive type closes without System being complete here.  (For the
// same reason these two block types are absent from the is_block_v static_assert list above:
// detecting the contract instantiates their templated eval entry points, which need System
// complete; that check happens structurally at the std::visit site instead.)
class System;

/// The closed set of evaluation blocks a System can be composed of.  Grows as block
/// types are added (eventually a PolynomialBlock so the polynomial part is uniform too).
using Block = std::variant<blocks::PolynomialBlock, blocks::ProductsOfLinearsBlock, blocks::LinearFormsBlock, blocks::BlendBlock<System>, blocks::RandomizationBlock<System>>;

} // namespace bertini
