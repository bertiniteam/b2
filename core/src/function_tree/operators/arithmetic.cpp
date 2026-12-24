//This file is part of Bertini 2.
//
//arithmetic.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//arithmetic.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with arithmetic.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include <stdexcept>
#include "bertini2/function_tree/operators/arithmetic.hpp"
#include "bertini2/common/error.hpp"

#include <map>
#include <vector>
#include <cstdlib>




namespace bertini{
    namespace node{

namespace {
// A degree that is exponent * base_degree, refused when it does not fit an int: the product
// wrapped around (x^(2^40) reported degree 2^31 - 1, (x^2)^(2^30) a negative one), and a
// double exponent outside the range of int made its cast undefined.
int CheckedDegreeProduct(long long exponent, int base_degree)
{
    const long long degree = exponent * static_cast<long long>(base_degree);
    if (exponent > std::numeric_limits<int>::max() || exponent < std::numeric_limits<int>::min()
        || degree > std::numeric_limits<int>::max() || degree < std::numeric_limits<int>::min())
        throw NotSupported("the degree of this power does not fit an int: its exponent is too large to treat as a polynomial");
    return static_cast<int>(degree);
}

// The integer a double exponent equals, refused when it is outside the range of an int.
long long IntegerExponent(double exponent)
{
    const double rounded = std::round(exponent);
    if (!(rounded <= static_cast<double>(std::numeric_limits<int>::max()) && rounded >= static_cast<double>(std::numeric_limits<int>::min())))
        throw NotSupported("the degree of this power does not fit an int: its exponent is too large to treat as a polynomial");
    return static_cast<long long>(rounded);
}
} // namespace

        using ::pow;

///////////////////////
//
//  Sum Operator definitions
//
//////////////////////





namespace{
    // print an operand, wrapping in parentheses only when its precedence is
    // too low for the position it occupies
    void PrintOperand(std::ostream& target, std::shared_ptr<Node> const& n, bool needs_parens)
    {
        if (needs_parens)
            target << "(";
        n->print(target);
        if (needs_parens)
            target << ")";
    }
}


std::shared_ptr<Node> SimplifiedNegate(std::shared_ptr<Node> const& n)
{
    if (n->IsLiteralZero())
        return n;
    return NegateOperator::Make(n);
}


namespace{
    // split a term into (rational coefficient, core).  the core is the term with a leading
    // constant factor stripped, so 3*x*y and 2*x*y share the core x*y and combine to 5*x*y.  a
    // null core means the term was a pure exact constant (whose value is the coefficient).
    std::pair<mpq_rational, std::shared_ptr<Node>> SplitTerm(std::shared_ptr<Node> const& t)
    {
        if (auto as_int = std::dynamic_pointer_cast<Integer>(t))
            return { mpq_rational(as_int->GetValue()), nullptr };
        if (auto as_rat = std::dynamic_pointer_cast<Rational>(t))
            if (as_rat->GetValueImag() == 0)
                return { as_rat->GetValueReal(), nullptr };

        if (auto as_mult = std::dynamic_pointer_cast<MultOperator>(t))
        {
            auto const& ops = as_mult->Operands();
            auto const& flags = as_mult->GetMultOrDiv();
            if (!ops.empty() && flags[0])    // canonical order puts a constant coefficient first
            {
                mpq_rational coeff(1);
                bool have = false;
                if (auto as_int = std::dynamic_pointer_cast<Integer>(ops[0]))
                {
                    coeff = as_int->GetValue();
                    have = true;
                }
                else if (auto as_rat = std::dynamic_pointer_cast<Rational>(ops[0]))
                {
                    if (as_rat->GetValueImag() == 0)
                    {
                        coeff = as_rat->GetValueReal();
                        have = true;
                    }
                }
                if (have)
                {
                    std::vector<std::pair<std::shared_ptr<Node>, bool>> rest;
                    for (std::size_t ii = 1; ii < ops.size(); ++ii)
                        rest.emplace_back(ops[ii], flags[ii]);
                    std::shared_ptr<Node> core = (rest.size() == 1 && rest[0].second)
                        ? rest[0].first
                        : std::static_pointer_cast<Node>(MultOperator::Make(rest));
                    return { coeff, core };
                }
            }
        }
        return { mpq_rational(1), t };
    }

    std::shared_ptr<Node> RationalToNode(mpq_rational const& v)
    {
        if (denominator(v) == 1)
            return std::static_pointer_cast<Node>(Integer::Make(numerator(v)));
        return std::static_pointer_cast<Node>(Rational::Make(v, mpq_rational(0)));
    }

    // If `base` is an exact literal number, return base^exp folded to a single literal node; else
    // nullptr (the caller keeps the power node).  Handles Integer and real Rational (exactly) and
    // Complex (so the imaginary unit Complex(0,1) squares to -1).  Callers handle exponents 0 and 1;
    // negative exponents and very large ones (a guard against pathological blow-up of a purely
    // cosmetic fold) are left unfolded.
    constexpr int kMaxFoldExponent = 1000;
    std::shared_ptr<Node> FoldConstantPower(std::shared_ptr<Node> const& base, int exp)
    {
        if (exp < 2 || exp > kMaxFoldExponent)
            return nullptr;

        if (auto as_int = std::dynamic_pointer_cast<Integer>(base))
        {
            mpz_int const& v = as_int->GetValue();
            mpz_int r = v;
            for (int ii = 1; ii < exp; ++ii) r *= v;
            return Integer::Make(r);
        }
        if (auto as_rat = std::dynamic_pointer_cast<Rational>(base))
        {
            if (as_rat->GetValueImag() != 0)
                return nullptr;   // a complex rational -- leave unfolded
            mpq_rational const& v = as_rat->GetValueReal();
            mpq_rational r = v;
            for (int ii = 1; ii < exp; ++ii) r *= v;
            return RationalToNode(r);
        }
        if (auto as_cplx = std::dynamic_pointer_cast<Complex>(base))
        {
            complex_mp const& v = as_cplx->GetValue();
            complex_mp r = v;
            for (int ii = 1; ii < exp; ++ii) r *= v;
            return Complex::Make(r);
        }
        return nullptr;
    }

    // PowerOperator variant: fold base^exp when the exponent node is a small non-negative literal
    // Integer (delegates to FoldConstantPower); else nullptr.
    std::shared_ptr<Node> FoldConstantIntPower(std::shared_ptr<Node> const& base, std::shared_ptr<Node> const& exp)
    {
        auto as_int_exp = std::dynamic_pointer_cast<Integer>(exp);
        if (!as_int_exp)
            return nullptr;
        mpz_int const& e = as_int_exp->GetValue();
        if (e < 2 || e > kMaxFoldExponent)
            return nullptr;
        return FoldConstantPower(base, static_cast<int>(e));
    }
}

std::shared_ptr<Node> SimplifiedSum(std::vector<std::pair<std::shared_ptr<Node>, bool>> const& terms)
{
    // combine like terms: group by core identity (the term sans constant coefficient) and sum the
    // signed coefficients, so x+x -> 2*x, 3*x+2*x -> 5*x, x-x -> 0; pure constants fold together.
    mpq_rational constant_sum(0);
    std::vector<std::shared_ptr<Node>> cores;            // representative core, first-seen order
    std::map<Node const*, std::size_t> core_index;
    std::vector<mpq_rational> coeffs;
    for (auto const& t : terms)
    {
        if (t.first->IsLiteralZero())
            continue;
        auto split = SplitTerm(t.first);
        mpq_rational coeff = t.second ? split.first : -split.first;
        if (!split.second)               // a pure constant term
        {
            constant_sum += coeff;
            continue;
        }
        auto it = core_index.find(split.second.get());
        if (it == core_index.end())
        {
            core_index.emplace(split.second.get(), cores.size());
            cores.push_back(split.second);
            coeffs.push_back(coeff);
        }
        else
            coeffs[it->second] += coeff;
    }

    std::vector<std::pair<std::shared_ptr<Node>, bool>> out;
    out.reserve(cores.size() + 1);
    for (std::size_t ii = 0; ii < cores.size(); ++ii)
    {
        mpq_rational c = coeffs[ii];
        if (c == 0)                      // x - x -> 0 (the term cancels)
            continue;
        const bool positive = c > 0;
        mpq_rational mag = positive ? c : -c;
        std::shared_ptr<Node> term = (mag == 1)
            ? cores[ii]
            : SimplifiedMult({ {RationalToNode(mag), true}, {cores[ii], true} });
        out.emplace_back(term, positive);
    }
    if (constant_sum != 0)
    {
        const bool positive = constant_sum > 0;
        out.emplace_back(RationalToNode(positive ? constant_sum : -constant_sum), positive);
    }

    if (out.empty())
        return Zero();
    if (out.size() == 1)
        return out[0].second ? out[0].first : SimplifiedNegate(out[0].first);

    return SumOperator::Make(out);
}


namespace{
    // flatten nested Mult factors into one list so constants can meet and fold
    // (3*(2*x) -> {3,2,x} -> 6*x).  reads the nested node's operands; never
    // modifies it.  a divided nested Mult inverts its flags: x/(a/b) = x/a*b.
    void FlattenFactor(std::vector<std::pair<std::shared_ptr<Node>, bool>>& out,
                       std::shared_ptr<Node> const& n, bool mult)
    {
        if (auto as_mult = std::dynamic_pointer_cast<MultOperator>(n))
        {
            auto const& ops = as_mult->Operands();
            auto const& flags = as_mult->GetMultOrDiv();
            for (size_t ii = 0; ii < ops.size(); ++ii)
                FlattenFactor(out, ops[ii], mult ? flags[ii] : !flags[ii]);
            return;
        }
        out.emplace_back(n, mult);
    }
}

std::shared_ptr<Node> SimplifiedMult(std::vector<std::pair<std::shared_ptr<Node>, bool>> const& factors_in)
{
    std::vector<std::pair<std::shared_ptr<Node>, bool>> factors;
    factors.reserve(factors_in.size());
    for (auto const& f : factors_in)
        FlattenFactor(factors, f.first, f.second);

    mpq_rational constant(1);
    bool have_constant = false;
    std::vector<std::pair<std::shared_ptr<Node>, bool>> remaining;
    remaining.reserve(factors.size());

    for (auto const& f : factors)
    {
        auto const& n = f.first;
        const bool mult = f.second;

        if (n->IsLiteralZero())
        {
            if (mult)
                return Zero();
            remaining.push_back(f);  // division by a literal zero stays visible
            continue;
        }
        if (n->IsLiteralOne())
            continue;

        // fold exact constants together; Floats are deliberately NOT folded
        if (auto as_int = std::dynamic_pointer_cast<Integer>(n))
        {
            mpq_rational val(as_int->GetValue());
            if (mult)
                constant *= val;
            else
                constant /= val;
            have_constant = true;
            continue;
        }
        if (auto as_rat = std::dynamic_pointer_cast<Rational>(n))
        {
            if (as_rat->GetValueImag() == 0)
            {
                if (mult)
                    constant *= as_rat->GetValueReal();
                else
                    constant /= as_rat->GetValueReal();
                have_constant = true;
                continue;
            }
        }
        remaining.push_back(f);
    }

    // combine like factors into powers: x*x -> x^2, x^a * x^b -> x^(a+b); because identical
    // subexpressions are one interned node, this also folds e.g. (x+y)*(x+y) -> (x+y)^2.  group
    // the non-constant factors by base identity (pointer), summing exponents (division counts
    // negative), then re-emit one power per base.
    std::vector<std::shared_ptr<Node>> bases;            // representative base, first-seen order
    std::map<Node const*, std::size_t> base_index;
    std::vector<long> exponents;
    for (auto const& f : remaining)
    {
        std::shared_ptr<Node> base;
        long e;
        if (auto as_pow = std::dynamic_pointer_cast<IntegerPowerOperator>(f.first))
        {
            base = as_pow->Operand();
            e = as_pow->exponent();
        }
        else
        {
            base = f.first;
            e = 1;
        }
        if (!f.second)                  // a divided factor lowers the exponent
            e = -e;

        auto it = base_index.find(base.get());
        if (it == base_index.end())
        {
            base_index.emplace(base.get(), bases.size());
            bases.push_back(base);
            exponents.push_back(e);
        }
        else
            exponents[it->second] += e;
    }

    std::vector<std::pair<std::shared_ptr<Node>, bool>> combined;
    combined.reserve(bases.size());
    for (std::size_t ii = 0; ii < bases.size(); ++ii)
    {
        const long e = exponents[ii];
        if (e == 0)                     // x/x -> 1 (the factor drops out)
            continue;
        const long mag = std::labs(e);
        std::shared_ptr<Node> factor = (mag == 1)
            ? bases[ii]
            : std::static_pointer_cast<Node>(IntegerPowerOperator::Make(bases[ii], static_cast<int>(mag)));
        combined.emplace_back(factor, e > 0);
    }

    std::shared_ptr<Node> constant_node = nullptr;
    if (have_constant && constant != 1)
    {
        if (denominator(constant) == 1)
            constant_node = Integer::Make(numerator(constant));
        else
            constant_node = Rational::Make(constant, mpq_rational(0));
    }

    if (combined.empty())
        return constant_node ? constant_node : std::shared_ptr<Node>(One());

    std::vector<std::pair<std::shared_ptr<Node>, bool>> finals;
    if (constant_node)
        finals.emplace_back(constant_node, true);  // canonical order: constant first
    finals.insert(finals.end(), combined.begin(), combined.end());

    if (finals.size() == 1 && finals[0].second)
        return finals[0].first;

    // for a leading divisor, materialize the canonical '1/...' form
    if (!finals[0].second)
        finals.insert(finals.begin(), {One(), true});

    return MultOperator::Make(finals);  // build the complete product, then intern once
}

// ---- functional Simplified() (non-mutating successors to Eliminate*/ReduceDepth) ----
// Each recurses on children (which return fresh simplified subtrees, sharing what they
// didn't change) and re-assembles through the Simplified* factories, so literal zeros/ones
// vanish, exact constants fold, and nested same-type operators flatten.

std::shared_ptr<Node> SumOperator::Simplified() const
{
    std::vector<std::pair<std::shared_ptr<Node>, bool>> terms;
    terms.reserve(operands_.size());
    for (size_t ii = 0; ii < operands_.size(); ++ii)
        terms.emplace_back(operands_[ii]->Simplified(), signs_[ii]);
    return SimplifiedSum(terms);
}

std::shared_ptr<Node> MultOperator::Simplified() const
{
    std::vector<std::pair<std::shared_ptr<Node>, bool>> factors;
    factors.reserve(operands_.size());
    for (size_t ii = 0; ii < operands_.size(); ++ii)
        factors.emplace_back(operands_[ii]->Simplified(), mult_or_div_[ii]);
    return SimplifiedMult(factors);
}

std::shared_ptr<Node> NegateOperator::Simplified() const
{
    return SimplifiedNegate(operand_->Simplified());
}

std::shared_ptr<Node> PowerOperator::Simplified() const
{
    auto base_s = base_->Simplified();
    auto exp_s  = exponent_->Simplified();
    if (exp_s->IsLiteralZero()) return Integer::Make(1);   // x^0 -> 1
    if (exp_s->IsLiteralOne())  return base_s;             // x^1 -> x
    if (auto folded = FoldConstantIntPower(base_s, exp_s)) return folded;   // constant^constant
    return PowerOperator::Make(base_s, exp_s);
}

std::shared_ptr<Node> IntegerPowerOperator::Simplified() const
{
    if (exponent_ == 0) return Integer::Make(1);           // x^0 -> 1
    auto op_s = operand_->Simplified();
    if (exponent_ == 1) return op_s;                       // x^1 -> x
    if (auto folded = FoldConstantPower(op_s, exponent_)) return folded;    // constant^n -> constant
    return IntegerPowerOperator::Make(op_s, exponent_);
}

std::shared_ptr<Node> SqrtOperator::Simplified() const
{
    return SqrtOperator::Make(operand_->Simplified());
}

std::shared_ptr<Node> ExpOperator::Simplified() const
{
    return ExpOperator::Make(operand_->Simplified());
}

std::shared_ptr<Node> LogOperator::Simplified() const
{
    return LogOperator::Make(operand_->Simplified());
}

// Subs (variable -> node substitution) mirrors Simplified, but recurses with ->Subs(m) so it
// replaces Variable leaves along the way, reassembling through the same Simplified* factories so
// the substituted tree comes out folded.

std::shared_ptr<Node> SumOperator::Subs(SubstitutionMap const& m) const
{
    std::vector<std::pair<std::shared_ptr<Node>, bool>> terms;
    terms.reserve(operands_.size());
    for (size_t ii = 0; ii < operands_.size(); ++ii)
        terms.emplace_back(operands_[ii]->Subs(m), signs_[ii]);
    return SimplifiedSum(terms);
}

std::shared_ptr<Node> MultOperator::Subs(SubstitutionMap const& m) const
{
    std::vector<std::pair<std::shared_ptr<Node>, bool>> factors;
    factors.reserve(operands_.size());
    for (size_t ii = 0; ii < operands_.size(); ++ii)
        factors.emplace_back(operands_[ii]->Subs(m), mult_or_div_[ii]);
    return SimplifiedMult(factors);
}

std::shared_ptr<Node> NegateOperator::Subs(SubstitutionMap const& m) const
{
    return SimplifiedNegate(operand_->Subs(m));
}

std::shared_ptr<Node> PowerOperator::Subs(SubstitutionMap const& m) const
{
    auto base_s = base_->Subs(m);
    auto exp_s  = exponent_->Subs(m);   // substitute into the exponent too (variable exponents)
    if (exp_s->IsLiteralZero()) return Integer::Make(1);   // x^0 -> 1
    if (exp_s->IsLiteralOne())  return base_s;             // x^1 -> x
    if (auto folded = FoldConstantIntPower(base_s, exp_s)) return folded;   // constant^constant
    return PowerOperator::Make(base_s, exp_s);
}

std::shared_ptr<Node> IntegerPowerOperator::Subs(SubstitutionMap const& m) const
{
    if (exponent_ == 0) return Integer::Make(1);           // x^0 -> 1
    auto op_s = operand_->Subs(m);
    if (exponent_ == 1) return op_s;                       // x^1 -> x
    if (auto folded = FoldConstantPower(op_s, exponent_)) return folded;    // constant^n -> constant
    return IntegerPowerOperator::Make(op_s, exponent_);
}

std::shared_ptr<Node> SqrtOperator::Subs(SubstitutionMap const& m) const
{
    return SqrtOperator::Make(operand_->Subs(m));
}

std::shared_ptr<Node> ExpOperator::Subs(SubstitutionMap const& m) const
{
    return ExpOperator::Make(operand_->Subs(m));
}

std::shared_ptr<Node> LogOperator::Subs(SubstitutionMap const& m) const
{
    return LogOperator::Make(operand_->Subs(m));
}

void SumOperator::print(std::ostream & target) const
{
    // Print a positive term first.  Canonical ordering sorts by degree, which can put
    // a subtracted term ahead of a constant ("1-t" -> operands t,1), and leading with that minus
    // reads as an extra negation ("-t+1").  Leading with a '+' term gives the natural, fewer-ops
    // form ("1-t", "x-(y+z)").  (Print order only; the canonical operand order is unchanged.  An
    // all-negative sum still leads with '-', e.g. "-x-y".)
    size_t lead = 0;
    for (size_t ii = 0; ii < operands_.size(); ++ii)
        if (signs_[ii]) { lead = ii; break; }

    auto print_one = [&](size_t ii, bool is_lead)
    {
        const bool plus = signs_[ii];
        if (is_lead)
        {
            if (!plus)
                target << "-";
        }
        else
            target << (plus ? "+" : "-");

        const auto prec = operands_[ii]->Precedence();
        // after '-', wrap sums (grouping) and anything printing a leading '-'
        // (avoids "--"); after '+' or in the lead, wrap only leading-'-' printers
        bool needs_parens;
        if (is_lead)
            needs_parens = plus ? false : (prec <= PrecNegate);
        else
            needs_parens = plus ? (prec == PrecNegate) : (prec <= PrecNegate);
        PrintOperand(target, operands_[ii], needs_parens);
    };

    print_one(lead, true);
    for (size_t ii = 0; ii < operands_.size(); ++ii)
        if (ii != lead)
            print_one(ii, false);
}


std::shared_ptr<Node> SumOperator::DifferentiateImpl(std::shared_ptr<Variable> const& v) const
{
    std::vector<std::pair<std::shared_ptr<Node>, bool>> terms;
    terms.reserve(operands_.size());
    for (size_t ii = 0; ii < operands_.size(); ++ii)
    {
        if (std::dynamic_pointer_cast<Number>(operands_[ii]))
            continue;  // constants differentiate to 0; don't even build it

        terms.emplace_back(operands_[ii]->Differentiate(v), signs_[ii]);
    }
    return SimplifiedSum(terms);
}

int SumOperator::DegreeImpl(std::shared_ptr<Variable> const& v) const
{
    int deg = 0;

    for (auto iter: operands_)
    {
        auto curr_deg = iter->Degree(v);
        if (curr_deg<0)
            return curr_deg;

        deg = std::max(deg, curr_deg);
    }
    return deg;
}

int SumOperator::Degree(VariableGroup const& vars) const
{
    auto deg = 0;
    for (auto iter = operands_.begin(); iter!=operands_.end(); iter++)
    {
        auto term_degree = (*iter)->Degree(vars);
        if (term_degree<0)
            return term_degree;

        deg = std::max(deg, term_degree);

    }

    return deg;
}


std::vector<int> SumOperator::MultiDegreeImpl(VariableGroup const& vars) const
{
    std::vector<int> deg(vars.size(),0);
    for (auto iter : operands_)
    {
        auto term_deg = iter->MultiDegree(vars);

        for (auto iter = term_deg.begin(); iter!= term_deg.end(); ++iter)
        {
            *(deg.begin()+(iter-term_deg.begin())) = std::max(*(deg.begin()+(iter-term_deg.begin())), *iter);
        }
    }
    return deg;
}

std::shared_ptr<Node> SumOperator::Homogenized(VariableGroup const& vars, std::shared_ptr<Variable> const& homvar) const
{
    // homogenize each summand functionally (fresh subtrees), measure degrees, then pad
    // degree-deficient summands with powers of homvar -- all into a freshly-built sum.
    // the input is never touched, and the throw below happens before anything is built,
    // so a non-polynomial term can't leave a half-homogenized tree behind.
    std::vector<std::shared_ptr<Node>> new_ops;
    new_ops.reserve(operands_.size());
    for (auto const& op : operands_)
        new_ops.push_back(op->Homogenized(vars, homvar));

    int maxdegree = 0;
    std::vector<int> term_degrees;
    term_degrees.reserve(new_ops.size());
    for (auto const& op : new_ops)
    {
        auto local_degree = op->Degree(vars);
        if (local_degree < 0)
            throw UnsuitableSystem("asking for homogenization on non-polynomial node");
        term_degrees.push_back(local_degree);
        maxdegree = std::max(maxdegree, local_degree);
    }

    for (size_t ii = 0; ii < new_ops.size(); ++ii)
    {
        auto degree_deficiency = maxdegree - term_degrees[ii];
        if (degree_deficiency == 1)
            new_ops[ii] = MultOperator::Make(homvar, new_ops[ii]);
        else if (degree_deficiency > 1)
            new_ops[ii] = MultOperator::Make(
                IntegerPowerOperator::Make(std::static_pointer_cast<Node>(homvar), degree_deficiency),
                new_ops[ii]);
    }

    std::vector<std::pair<std::shared_ptr<Node>, bool>> terms;
    terms.reserve(new_ops.size());
    for (size_t ii = 0; ii < new_ops.size(); ++ii)
        terms.emplace_back(new_ops[ii], signs_[ii]);
    return SumOperator::Make(terms);  // complete sum, interned once
}


bool SumOperator::IsHomogeneous(std::shared_ptr<Variable> const& v) const
{

    for (auto iter : operands_)
    {
        if (!iter->IsHomogeneous(v))
            return false;
    }

    // the only hope this has of being homogeneous, is that each factor is homogeneous
    int deg;

    deg = (*(operands_.begin()))->Degree(v) ;

    if (deg < 0)
        return false;

    for (auto iter = operands_.begin()+1; iter!= operands_.end(); iter++)
    {
        auto local_degree = (*iter)->Degree(v);
        if (local_degree!=deg)
            return false;
    }

    return true;
}

bool SumOperator::IsHomogeneous(VariableGroup const& v) const
{

    for (auto iter : operands_)
    {
        if (!iter->IsHomogeneous(v))
            return false;
    }

    // the only hope this has of being homogeneous, is that each factor is homogeneous
    int deg;

    deg = (*(operands_.begin()))->Degree(v) ;

    if (deg < 0)
        return false;

    for (auto iter = operands_.begin()+1; iter!= operands_.end(); iter++)
    {
        auto local_degree = (*iter)->Degree(v);
        if (local_degree!=deg)
            return false;
    }

    return true;
}




























//////////////////////
//
//  Negate operator definitions
//
////////////////////////

void NegateOperator::print(std::ostream & target) const
{
    target << "-";
    PrintOperand(target, operand_, operand_->Precedence() <= PrecNegate);
}

std::shared_ptr<Node> NegateOperator::DifferentiateImpl(std::shared_ptr<Variable> const& v) const
{
    return SimplifiedNegate(operand_->Differentiate(v));
}




























///////////////////////
//
//  Mult Operator definitions
//
//////////////////////









void MultOperator::print(std::ostream & target) const
{
    for (size_t ii = 0; ii < operands_.size(); ++ii)
    {
        const bool mult = mult_or_div_[ii];
        if (ii == 0)
        {
            if (!mult)
                target << "1/";
        }
        else
            target << (mult ? "*" : "/");

        const auto prec = operands_[ii]->Precedence();
        // multiplied positions: wrap below-mult precedence (sums, leading-'-'
        // printers); divided positions: also wrap other mults (grouping)
        const bool needs_parens = mult ? (prec < PrecMult) : (prec <= PrecMult);
        PrintOperand(target, operands_[ii], needs_parens);
    }
}




std::shared_ptr<Node> MultOperator::DifferentiateImpl(std::shared_ptr<Variable> const& v) const
{
    std::vector<std::pair<std::shared_ptr<Node>, bool>> sum_terms;
    // this loop implements the generic product rule, perhaps inefficiently.
    for (size_t ii = 0; ii < operands_.size(); ++ii)
    {
        auto local_derivative = operands_[ii]->Differentiate(v);
        if (local_derivative->IsLiteralZero())
            continue;

        // the product of the derivative with the remaining factors
        std::vector<std::pair<std::shared_ptr<Node>, bool>> factors;
        factors.reserve(operands_.size() + 1);
        factors.emplace_back(local_derivative, true);
        for (size_t jj = 0; jj < operands_.size(); ++jj)
            if (jj != ii)
                factors.emplace_back(operands_[jj], mult_or_div_[jj]);

        // if is division, need this for the quotient rule
        if ( !(mult_or_div_[ii]) )
            factors.emplace_back(pow(operands_[ii],2), false); // draw a line and square below

        // a divided factor's term enters subtracted (quotient rule)
        sum_terms.emplace_back(SimplifiedMult(factors), mult_or_div_[ii]);
    } // re: for ii

    return SimplifiedSum(sum_terms);
}

int MultOperator::DegreeImpl(std::shared_ptr<Variable> const& v) const
{
    int deg = 0;
    for (auto iter = operands_.begin(); iter!= operands_.end(); iter++)
    {
        // if the operand node is a differential coming from another variable, then this degree should be 0, end of story.

        auto factor_deg = (*iter)->Degree(v);

        auto is_it_a_differential = std::dynamic_pointer_cast<Differential>(*iter);
        if (is_it_a_differential)
            if (is_it_a_differential->GetVariable()!=v)
            {
                return 0;
            }





        if (factor_deg<0)
            return factor_deg;
        else if (factor_deg!=0 && !*(mult_or_div_.begin() + (iter-operands_.begin()) ) )
            return -1;
        else
            deg+=factor_deg;
    }
    return deg;
}


int MultOperator::Degree(VariableGroup const& vars) const
{

    auto deg = 0;

    for (auto iter = operands_.begin(); iter!=operands_.end(); iter++)
    {
        auto factor_deg = (*iter)->Degree(vars);

        if (factor_deg<0)
            return factor_deg;
        else if (factor_deg!=0 && !*(mult_or_div_.begin() + (iter-operands_.begin()) ) )
            return -1;
        else
            deg+=factor_deg;
    }


    return deg;
}

std::vector<int> MultOperator::MultiDegreeImpl(VariableGroup const& vars) const
{
    std::vector<int> deg(vars.size(),0);
    for (auto iter : operands_)
    {
        auto term_deg = iter->MultiDegree(vars);

        for (auto iter = term_deg.begin(); iter!= term_deg.end(); ++iter)
        {
            *(deg.begin()+(iter-term_deg.begin())) += *iter;
        }
    }
    return deg;
}



std::shared_ptr<Node> MultOperator::Homogenized(VariableGroup const& vars, std::shared_ptr<Variable> const& homvar) const
{
    // product of homogenized factors, preserving the multiply/divide flags (no simplification).
    std::vector<std::shared_ptr<Node>> ops;
    ops.reserve(operands_.size());
    for (auto const& op : operands_)
        ops.push_back(op->Homogenized(vars, homvar));

    std::vector<std::pair<std::shared_ptr<Node>, bool>> factors;
    factors.reserve(ops.size() + 1);
    if (!mult_or_div_[0])
        factors.emplace_back(One(), true);   // leading divisor -> canonical 1/...
    for (size_t ii = 0; ii < ops.size(); ++ii)
        factors.emplace_back(ops[ii], mult_or_div_[ii]);
    return MultOperator::Make(factors);  // complete product, interned once
}


bool MultOperator::IsHomogeneous(std::shared_ptr<Variable> const& v) const
{
    // the only hope this has of being homogeneous, is that each factor is homogeneous
    for (auto iter : operands_)
    {
        if (! iter->IsHomogeneous(v))
        {
            return false;
        }
    }
    return true;
}

bool MultOperator::IsHomogeneous(VariableGroup const& v) const
{
    // the only hope this has of being homogeneous, is that each factor is homogeneous
    for (auto iter : operands_)
    {
        if (! iter->IsHomogeneous(v))
        {
            return false;
        }
    }
    return true;
}








////////////
//
//  Power Operator definitions
//
/////////////////




void PowerOperator::print(std::ostream & target) const
{
    // '^' is right-associative and binds tightest, so wrap anything that is
    // not an atom -- including other powers, to keep x^y^z unambiguous
    PrintOperand(target, base_, base_->Precedence() <= PrecPower);
    target << PowerSymbol(DialectOf(target));
    PrintOperand(target, exponent_, exponent_->Precedence() <= PrecPower);
}


std::shared_ptr<Node> PowerOperator::DifferentiateImpl(std::shared_ptr<Variable> const& v) const
{
    // d/dv (base^exp) = exp * base^(exp-1) * base'  +  base^exp * log(base) * exp'.
    //
    // The first term, the base's.  When the exponent is an integer literal, fold exp-1 to a
    // literal Integer (e.g. 4 -> 3) instead of leaving a computed `exponent - 1` node --
    // otherwise the derivative is base^(4-1), a power with a non-literal exponent, which the SLP
    // compiler cannot lower to multiplications and must evaluate with a general (allocation-heavy)
    // pow.  Non-integer exponents keep the symbolic exp-1.
    std::shared_ptr<Node> exp_minus_one;
    if (auto exp_as_int = std::dynamic_pointer_cast<Integer const>(exponent_))
        exp_minus_one = Integer::Make(exp_as_int->GetValue() - 1);
    else
        exp_minus_one = exponent_-1;
    const std::shared_ptr<Node> from_the_base = SimplifiedMult({
        {base_->Differentiate(v), true},
        {exponent_, true},
        {PowerOperator::Make(base_, exp_minus_one), true}
    });

    // The second term, the exponent's, present only when the exponent depends on v (2^x, x^x).
    // An exponent whose derivative is the literal zero (every polynomial and every root) leaves
    // the first term alone, exactly as it was.
    auto is_literal_zero = [](std::shared_ptr<Node> const& n)
    {
        auto as_integer = std::dynamic_pointer_cast<Integer const>(n);
        return as_integer && as_integer->GetValue() == 0;
    };
    const std::shared_ptr<Node> exponent_derivative = exponent_->Differentiate(v);
    if (is_literal_zero(exponent_derivative))
        return from_the_base;
    const std::shared_ptr<Node> from_the_exponent = SimplifiedMult({
        {exponent_derivative, true},
        {LogOperator::Make(base_), true},
        {PowerOperator::Make(base_, exponent_), true}
    });
    if (is_literal_zero(from_the_base))
        return from_the_exponent;               // a base that does not depend on v
    return SimplifiedSum({ {from_the_base, true}, {from_the_exponent, true} });
}


namespace {
    // The double value of a constant (degree-0) exponent node, for testing whether a PowerOperator's
    // constant exponent is a non-negative integer.  Returns NaN for anything that is not a plain
    // numeric literal, so the integer test fails (the conservative answer).  Node evaluation is gone,
    // so this reads the literal directly rather than evaluating.
    complex_dbl ConstantExponentValue(std::shared_ptr<Node> const& n)
    {
        if (auto i = std::dynamic_pointer_cast<Integer const>(n))  return complex_dbl(double(i->GetValue()), 0);
        if (auto f = std::dynamic_pointer_cast<Complex const>(n))    return complex_dbl(f->GetValue());
        if (auto r = std::dynamic_pointer_cast<Rational const>(n)) return r->Value<complex_dbl>();
        return complex_dbl(std::numeric_limits<double>::quiet_NaN(), 0);
    }
}

int PowerOperator::DegreeImpl(std::shared_ptr<Variable> const& v) const
{

    auto base_deg = base_->Degree(v);
    auto exp_deg = exponent_->Degree(v);

    if (exp_deg==0)
    {
        complex_dbl exp_val = ConstantExponentValue(exponent_);
        bool exp_is_int = false;

        if (fabs(imag(exp_val))< 10*std::numeric_limits<double>::epsilon()) // so a real thresholding step
            if (fabs(real(exp_val) - std::round(real(exp_val))) < 10*std::numeric_limits<double>::epsilon()) // then check that the real part is close to an integer
                exp_is_int = true;

        if (exp_is_int)
        {
            if (abs(exp_val-complex_dbl(0.0))< 10*std::numeric_limits<double>::epsilon())
                return 0;
            else if (real(exp_val)<0)
                return base_->Variables().empty() ? 0 : -1;   // a negative power of a constant is a constant
            else  // positive integer.
            {
                if (base_deg<0)
                    return -1;
                else
                    return CheckedDegreeProduct(IntegerExponent(real(exp_val)), base_deg);
            }

        }
        else
        {
            if (base_deg==0)
                return 0;
            else
                return -1;
        }

    }
    else
    {
        // there may be an edge case here where the base is the number 0 or 1.  but that would be stupid, wouldn't it.
        return -1;
    }
}

int PowerOperator::Degree(VariableGroup const& vars) const
{
    // TOTAL degree with respect to the group -- NOT the sum of the per-variable degrees,
    // which is what this used to compute.  Summing is valid only for a monomial: for
    // (x+y)^2 the degree in x is 2 and the degree in y is 2, but the TOTAL degree is 2,
    // not 4.  The error scales with the number of variables in the base -- measured
    // (x^2+y^2+z^2+3)^2 reported 12 instead of 4 -- and it reaches AMP through
    // System::DegreeBound(), which calls Degrees(Variables()).
    //
    // It stayed hidden because the two ways of building the same expression take different
    // paths: an integer exponent written in C++ or Python builds an IntegerPowerOperator,
    // whose Degree(VariableGroup) is base_deg*exponent and always was right, while the
    // classic-input parser builds this generic PowerOperator.  So a system round-tripped
    // through classic input tracked with a different degree bound than the original.
    //
    // Same shape as Degree(v) above, with the base's group degree in place of its degree in
    // one variable.
    auto base_deg = base_->Degree(vars);
    auto exp_deg = exponent_->Degree(vars);

    if (exp_deg!=0)
        return -1;   // a variable exponent is not polynomial

    complex_dbl exp_val = ConstantExponentValue(exponent_);
    bool exp_is_int = false;
    if (fabs(imag(exp_val)) < 10*std::numeric_limits<double>::epsilon())
        if (fabs(real(exp_val) - std::round(real(exp_val))) < 10*std::numeric_limits<double>::epsilon())
            exp_is_int = true;

    if (!exp_is_int)
        return base_deg==0 ? 0 : -1;

    if (abs(exp_val-complex_dbl(0.0)) < 10*std::numeric_limits<double>::epsilon())
        return 0;
    if (real(exp_val)<0)
        return base_->Variables().empty() ? 0 : -1;   // a negative power of a constant is a constant
    if (base_deg<0)
        return -1;
    return CheckedDegreeProduct(IntegerExponent(real(exp_val)), base_deg);
}


std::vector<int> PowerOperator::MultiDegreeImpl(VariableGroup const& vars) const
{
    std::vector<int> deg(vars.size(),0);
    for (auto iter = vars.begin(); iter!= vars.end(); ++iter)
    {
        *(deg.begin()+(iter-vars.begin())) = this->DegreeImpl(*iter);   // never Degree(): this node's record is being made from this
    }
    return deg;
}



std::shared_ptr<Node> PowerOperator::Homogenized(VariableGroup const& vars, std::shared_ptr<Variable> const& homvar) const
{
    if (exponent_->Degree(vars) == 0)
        return PowerOperator::Make(base_->Homogenized(vars, homvar), exponent_);
    // non-constant exponent -> non-polynomial; throw before building anything.
    throw UnsuitableSystem("asking for homogenization on non-polynomial node");
}

// ---- unary operators: rebuild the same op type from the homogenized operand ----
std::shared_ptr<Node> NegateOperator::Homogenized(VariableGroup const& vars, std::shared_ptr<Variable> const& homvar) const
{
    return NegateOperator::Make(operand_->Homogenized(vars, homvar));
}

std::shared_ptr<Node> IntegerPowerOperator::Homogenized(VariableGroup const& vars, std::shared_ptr<Variable> const& homvar) const
{
    return IntegerPowerOperator::Make(operand_->Homogenized(vars, homvar), exponent_);
}

std::shared_ptr<Node> SqrtOperator::Homogenized(VariableGroup const& vars, std::shared_ptr<Variable> const& homvar) const
{
    return SqrtOperator::Make(operand_->Homogenized(vars, homvar));
}

std::shared_ptr<Node> ExpOperator::Homogenized(VariableGroup const& vars, std::shared_ptr<Variable> const& homvar) const
{
    return ExpOperator::Make(operand_->Homogenized(vars, homvar));
}

std::shared_ptr<Node> LogOperator::Homogenized(VariableGroup const& vars, std::shared_ptr<Variable> const& homvar) const
{
    return LogOperator::Make(operand_->Homogenized(vars, homvar));
}

// ---- structural hash / equality ----
// Order-sensitive; operands folded in by Hash() for the hash, compared by pointer for IsSame.

std::size_t SumOperator::HashImpl() const
{
    std::size_t h = typeid(SumOperator).hash_code();
    for (size_t ii = 0; ii < operands_.size(); ++ii)
    {
        Node::HashCombine(h, operands_[ii]->Hash());
        Node::HashCombine(h, signs_[ii] ? 1u : 0u);
    }
    return h;
}
bool SumOperator::IsSame(Node const& other) const
{
    auto o = dynamic_cast<SumOperator const*>(&other);
    if (!o || operands_.size() != o->operands_.size() || signs_ != o->signs_)
        return false;
    for (size_t ii = 0; ii < operands_.size(); ++ii)
        if (operands_[ii].get() != o->operands_[ii].get())
            return false;
    return true;
}

std::size_t MultOperator::HashImpl() const
{
    std::size_t h = typeid(MultOperator).hash_code();
    for (size_t ii = 0; ii < operands_.size(); ++ii)
    {
        Node::HashCombine(h, operands_[ii]->Hash());
        Node::HashCombine(h, mult_or_div_[ii] ? 1u : 0u);
    }
    return h;
}
bool MultOperator::IsSame(Node const& other) const
{
    auto o = dynamic_cast<MultOperator const*>(&other);
    if (!o || operands_.size() != o->operands_.size() || mult_or_div_ != o->mult_or_div_)
        return false;
    for (size_t ii = 0; ii < operands_.size(); ++ii)
        if (operands_[ii].get() != o->operands_[ii].get())
            return false;
    return true;
}

std::size_t PowerOperator::HashImpl() const
{
    std::size_t h = typeid(PowerOperator).hash_code();
    Node::HashCombine(h, base_->Hash());
    Node::HashCombine(h, exponent_->Hash());
    return h;
}
bool PowerOperator::IsSame(Node const& other) const
{
    auto o = dynamic_cast<PowerOperator const*>(&other);
    return o && base_.get() == o->base_.get() && exponent_.get() == o->exponent_.get();
}

std::size_t IntegerPowerOperator::HashImpl() const
{
    std::size_t h = typeid(IntegerPowerOperator).hash_code();
    Node::HashCombine(h, operand_->Hash());
    Node::HashCombine(h, std::hash<int>{}(exponent_));
    return h;
}
bool IntegerPowerOperator::IsSame(Node const& other) const
{
    auto o = dynamic_cast<IntegerPowerOperator const*>(&other);
    return o && exponent_ == o->exponent_ && operand_.get() == o->operand_.get();
}

bool PowerOperator::IsHomogeneous(std::shared_ptr<Variable> const& v) const
{
    // A power involving no variable at all is a constant, hence homogeneous of degree 0,
    // whatever its exponent: 5^(1/2) is as constant as sqrt(5).  Degree() already answers 0
    // for it, and the two verdicts must agree -- disagreeing left Homogenize() with nothing
    // to do and AutoPatch() refusing the result (b2#419, an algebraic constant as coefficient).
    if (Degree(v) == 0)
        return true;
    // otherwise the only hope this has of being homogeneous, is that the degree of the exponent is 0 (it's constant), and that it's an integer
    if (exponent_->Degree(v)==0)
    {
        complex_dbl exp_val = ConstantExponentValue(exponent_);
        if (fabs(imag(exp_val)) < 10*std::numeric_limits<double>::epsilon())
            if (fabs(std::round(real(exp_val)) - real(exp_val)) < 10*std::numeric_limits<double>::epsilon())
                if (real(exp_val) >=0 )
                    return base_->IsHomogeneous(v);
    }
    return false;
}


bool PowerOperator::IsHomogeneous(VariableGroup const& v) const
{
    // a constant power is homogeneous whatever its exponent; see the single-variable overload
    if (Degree(v) == 0)
        return true;
    // otherwise the only hope this has of being homogeneous, is that the degree of the exponent is 0 (it's constant), and that it's an integer
    if (exponent_->Degree(v)==0)
    {
        complex_dbl exp_val = ConstantExponentValue(exponent_);
        if (fabs(imag(exp_val)) < 10*std::numeric_limits<double>::epsilon())
            if (fabs(std::round(real(exp_val)) - real(exp_val)) < 10*std::numeric_limits<double>::epsilon())
                if (real(exp_val) >=0 )
                    return base_->IsHomogeneous(v);
    }
    return false;
}





















/////////////////
//
//  IntegerPowerOperator definitions
//
////////////////////

void IntegerPowerOperator::print(std::ostream & target) const
{
    PrintOperand(target, operand_, operand_->Precedence() <= PrecPower);
    target << PowerSymbol(DialectOf(target));
    if (exponent() < 0)
        target << "(" << exponent() << ")";
    else
        target << exponent();
}



std::shared_ptr<Node> IntegerPowerOperator::DifferentiateImpl(std::shared_ptr<Variable> const& v) const
{
    if (exponent_==0)
        return Integer::Make(0);
    else if (exponent_==1)
        return operand_->Differentiate(v);
    else{
        std::shared_ptr<Node> power_part = (exponent_==2) ? operand_ : std::shared_ptr<Node>(IntegerPowerOperator::Make(operand_, exponent_-1));
        return SimplifiedMult({
            {Integer::Make(exponent_), true},
            {power_part, true},
            {operand_->Differentiate(v), true}
        });
    }
}




// A negative exponent on a base with a variable is not a polynomial, so it answers -1 in every
// variable, one it does not contain included, as PowerOperator does.  It answered exponent *
// degree: -2 for x^-2 in x, and 0 in any other variable, as if it were a polynomial there.  A
// negative power of a constant (2^-1, pi^-2) is a constant, degree 0, a coefficient like any
// other.  pow(x, Integer(-2)) builds this node now, as pow(x, -2) always did (#639).
int IntegerPowerOperator::DegreeImpl(std::shared_ptr<Variable> const& v) const
{
    if (exponent_ < 0)
        return operand_->Variables().empty() ? 0 : -1;
    auto base_deg = operand_->Degree(v);
    if (base_deg<0)
        return base_deg;
    else
        return CheckedDegreeProduct(exponent_, base_deg);

}


// The total degree of base^exponent is exponent * degree(base).  We must override the
// group-degree here rather than inherit UnaryOperator's default (which sums the multidegree):
// summing per-variable degrees only equals the total degree for a single monomial, so a power of
// a *sum* -- e.g. (y+z)^2 -- would otherwise report degree 4 instead of 2, which in turn makes a
// genuinely homogeneous function (a homogenized (y-1)^2 term) look inhomogeneous.
int IntegerPowerOperator::Degree(VariableGroup const& vars) const
{
    if (exponent_ < 0)
        return operand_->Variables().empty() ? 0 : -1;   // see DegreeImpl
    auto base_deg = operand_->Degree(vars);
    if (base_deg<0)
        return base_deg;
    else
        return CheckedDegreeProduct(exponent_, base_deg);
}












//////////////
//
//  Square Root Operator definitions
//
/////////////////

void SqrtOperator::print(std::ostream & target) const
{
    target << "sqrt(";
    operand_->print(target);
    target << ")";
}



std::shared_ptr<Node> SqrtOperator::DifferentiateImpl(std::shared_ptr<Variable> const& v) const
{
    return SimplifiedMult({
        {Rational::Make(mpq_rational(1,2),0), true},
        {PowerOperator::Make(operand_, Rational::Make(mpq_rational(-1,2),0)), true},
        {operand_->Differentiate(v), true}
    });
}






















///////////////
//
//  ExpOperator definitions
//
//////////////

void ExpOperator::print(std::ostream & target) const
{
    target << "exp(";
    operand_->print(target);
    target << ")";
}




std::shared_ptr<Node> ExpOperator::DifferentiateImpl(std::shared_ptr<Variable> const& v) const
{
    return SimplifiedMult({
        {exp(operand_), true},
        {operand_->Differentiate(v), true}
    });
}


















///////////////
//
//  LogOperator definitions
//
//////////////

void LogOperator::print(std::ostream & target) const
{
    target << "log(";
    operand_->print(target);
    target << ")";
}



std::shared_ptr<Node> LogOperator::DifferentiateImpl(std::shared_ptr<Variable> const& v) const
{
    return SimplifiedMult({
        {operand_->Differentiate(v), true},
        {operand_, false}
    });
}









    } // re: namespace node
} // re: namespace bertini
