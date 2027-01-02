//This file is part of Bertini 2.
//
//parameter_homotopy.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//parameter_homotopy.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with parameter_homotopy.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include "bertini2/system/parameter_homotopy.hpp"

#include <algorithm>
#include <set>
#include <sstream>

#include "bertini2/function_tree/gather.hpp"

namespace bertini {

namespace {

    using Nd = std::shared_ptr<node::Node>;
    using Var = std::shared_ptr<node::Variable>;

    /// Whether an integer is a power of two (and positive).
    bool IsAPowerOfTwo(mpz_int const& n)
    {
        return n > 0 && (n & (n - 1)) == 0;
    }

    /// The real and imaginary parts of an integer or a rational.
    std::pair<mpq_rational, mpq_rational> RationalParts(ExactNumber const& n)
    {
        if (n.kind == ExactNumber::Kind::Integer)
            return {mpq_rational(n.int_value), mpq_rational(0)};
        return {n.rat_real, n.rat_imag};
    }

    /// Whether a rational equals a multiprecision number, exactly.  A rational whose denominator
    /// is not a power of two is no binary number; one whose denominator is has an exact binary
    /// form, made here at enough digits to hold it.
    bool RationalEqualsLiteral(mpq_rational const& rational, real_mp const& literal)
    {
        mpz_int const numerator = boost::multiprecision::numerator(rational);
        mpz_int const denominator = boost::multiprecision::denominator(rational);
        if (!IsAPowerOfTwo(denominator))
            return false;
        // bits to hold the numerator and the shift, in decimal digits, with room to spare
        unsigned const bits = (numerator == 0 ? 1u : static_cast<unsigned>(msb(abs(numerator))) + 1u)
                              + static_cast<unsigned>(msb(denominator)) + 1u;
        unsigned const digits = std::max<unsigned>(bertini::Precision(literal), bits / 3u + 10u);
        const ScopedDefaultPrecision enough_digits(digits);
        real_mp exact(numerator);
        exact /= real_mp(denominator);     // a division by a power of two is exact
        return exact == literal;
    }

    /// Whether two exact numbers are the same number, however each is held.  An integer equals
    /// the rational and the multiprecision number of its value; nothing is rounded to decide.
    bool SameValue(ExactNumber const& a, ExactNumber const& b)
    {
        using K = ExactNumber::Kind;
        if (a.kind == K::Pi || a.kind == K::E || b.kind == K::Pi || b.kind == K::E)
            return a.kind == b.kind;
        const bool a_is_literal = a.kind == K::Complex;
        const bool b_is_literal = b.kind == K::Complex;
        if (a_is_literal && b_is_literal)
            return a.float_value.real() == b.float_value.real() && a.float_value.imag() == b.float_value.imag();
        if (!a_is_literal && !b_is_literal)
            return RationalParts(a) == RationalParts(b);
        ExactNumber const& literal = a_is_literal ? a : b;
        auto const parts = RationalParts(a_is_literal ? b : a);
        return RationalEqualsLiteral(parts.first, literal.float_value.real())
            && RationalEqualsLiteral(parts.second, literal.float_value.imag());
    }

    /// Whether an exact number is real and negative.
    bool IsANegativeReal(ExactNumber const& n)
    {
        switch (n.kind)
        {
            case ExactNumber::Kind::Integer:  return n.int_value < 0;
            case ExactNumber::Kind::Rational: return n.rat_imag == 0 && n.rat_real < 0;
            case ExactNumber::Kind::Complex:  return n.float_value.imag() == 0 && n.float_value.real() < 0;
            default:                          return false;
        }
    }

    /// Whether an exact number is zero.
    bool IsZero(ExactNumber const& n)
    {
        switch (n.kind)
        {
            case ExactNumber::Kind::Integer:  return n.int_value == 0;
            case ExactNumber::Kind::Rational: return n.rat_imag == 0 && n.rat_real == 0;
            case ExactNumber::Kind::Complex:  return n.float_value.imag() == 0 && n.float_value.real() == 0;
            default:                          return false;
        }
    }

    /// A name built on `base` that nothing in `taken` has; it is added to `taken`.
    std::string UniqueName(std::set<std::string>& taken, std::string const& base)
    {
        std::string candidate = base;
        for (unsigned long k = 1; taken.count(candidate); ++k)
            candidate = base + "_" + std::to_string(k);
        taken.insert(candidate);
        return candidate;
    }

    /// A slice of a system in words, for a message.
    std::string InWords(SliceValuedParameter const& slice)
    {
        return slice.HasName() ? "the slice '" + slice.Name() + "'"
                               : "the slice at place " + std::to_string(slice.Place());
    }

    /// Whether two rows of two matrices of one shape hold the same numbers.
    bool SameRow(Mat<complex_mp> const& A, Mat<complex_mp> const& B, Eigen::Index row)
    {
        for (Eigen::Index c = 0; c < A.cols(); ++c)
            if (!(A(row, c) == B(row, c)))
                return false;
        return true;
    }

} // anonymous namespace


bool HaveTheSameValues(ParameterValues const& a, ParameterValues const& b)
{
    if (a.Entries().size() != b.Entries().size() || a.SliceEntries().size() != b.SliceEntries().size())
        return false;
    for (auto const& entry : a.Entries())
        if (!b.HasValue(entry.first) || !SameValue(entry.second, b.Value(entry.first)))
            return false;
    for (auto const& entry : a.SliceEntries())
    {
        if (!b.HasValue(entry.first))
            return false;
        Slice const& in_a = entry.second;
        Slice const& in_b = b.Value(entry.first);
        if (in_a.Variables() != in_b.Variables() || in_a.IsHomogeneous() != in_b.IsHomogeneous()
            || in_a.Coefficients().rows() != in_b.Coefficients().rows()
            || in_a.Coefficients().cols() != in_b.Coefficients().cols())
            return false;
        for (Eigen::Index r = 0; r < in_a.Coefficients().rows(); ++r)
            if (!SameRow(in_a.Coefficients(), in_b.Coefficients(), r))
                return false;
    }
    return true;
}


std::ostream& operator<<(std::ostream& out, MovingParameters const& moving)
{
    if (moving.IsEmpty())
        return out << "nothing moves";
    out << "moving: ";
    bool first = true;
    for (auto const& symbol : moving.symbols)
    {
        out << (first ? "" : "; ") << symbol->name();
        first = false;
    }
    for (auto const& entry : moving.rows_of_slices)
    {
        out << (first ? "" : "; ") << (entry.second.size() == 1 ? "row " : "rows ");
        for (size_t ii = 0; ii < entry.second.size(); ++ii)
            out << (ii ? ", " : "") << entry.second[ii];
        out << " of " << InWords(entry.first);
        first = false;
    }
    return out;
}


ParameterHomotopy::ParameterHomotopy(System const& family, System prepared, Gamma const& gamma, bool is_projectivized)
    : family_(family), prepared_(std::move(prepared)), gamma_(gamma), is_projectivized_(is_projectivized)
{
    // ---- what cannot be the family of a parameter homotopy
    if (prepared_.HavePathVariable())
        throw InvalidArgument("a parameter homotopy is made from a family, and this system has a path variable: "
                              "it is a homotopy already");
    for (auto const& block : prepared_.blocks_)
        if (std::holds_alternative<blocks::BlendBlock<System>>(block)
            || std::holds_alternative<blocks::MovingLinearFormsBlock>(block))
            throw InvalidArgument("a parameter homotopy is made from a family, and this system is a homotopy already");

    symbols_ = prepared_.Parameters();
    auto const slices = prepared_.Slices();
    if (symbols_.empty() && slices.empty())
        throw InvalidArgument("a parameter homotopy needs something to move, and this system has no parameters "
                              "and no slices.  Give a variable the parameter role with AddParameter, or add a "
                              "slice with AddSlice");

    // every parameter symbol is mentioned by a function of the system
    {
        auto const mentioned = node::GatherVariables(prepared_.PolyFunctions());
        for (auto const& symbol : symbols_)
        {
            if (std::find(mentioned.begin(), mentioned.end(), symbol) != mentioned.end())
                continue;
            bool in_an_operand = false;
            for (auto const& block : prepared_.blocks_)
                if (auto const* randomization = std::get_if<blocks::RandomizationBlock<System>>(&block))
                {
                    auto const inside = node::GatherVariables(randomization->Operand()->NaturalFunctionsAsNodes());
                    in_an_operand = in_an_operand
                                    || std::find(inside.begin(), inside.end(), symbol) != inside.end();
                }
            if (in_an_operand)
                throw NotSupported("the parameter '" + symbol->name() + "' is mentioned only inside a randomized "
                                   "block, and a parameter homotopy does not yet reach into one.  Make the "
                                   "parameter homotopy of the system before it is randomized");
            throw InvalidArgument("no function of this system mentions the parameter '" + symbol->name()
                                  + "', so moving it would move nothing.  Remove it from the family, or use it");
        }
    }

    if (gamma_.IsStated())
        RequireAGammaTheSymbolsCanTake(gamma_.StatedValue());

    // ---- names nothing in the system has, for the path variable and the start and target of each symbol
    std::set<std::string> taken = prepared_.VariableNameSet();
    for (auto const& symbol : symbols_)
        taken.insert(symbol->name());
    for (auto const& block : prepared_.blocks_)
        std::visit([&taken](auto const& b) {
            using B = std::decay_t<decltype(b)>;
            if constexpr (!std::is_same_v<B, blocks::PolynomialBlock>)
                if (b.HasName())
                    taken.insert(b.Name());
        }, block);

    auto const t = node::Variable::Make(UniqueName(taken, "t"));
    const bool has_gamma = !gamma_.IsNone();
    if (has_gamma && !symbols_.empty())
        gamma_symbol_ = node::Variable::Make(UniqueName(taken, "gamma"));

    SubstitutionMap curve_of;
    {
        Nd const t_node = t;
        // How far a symbol is from its target value toward its start value: tau, which is 1 at
        // t = 1 and 0 at t = 0.  With no gamma it is t.  With one it is
        // tau(t) = gamma*t / (gamma*t + (1-t)), equation (6.4) of Bates, Hauenstein, Sommese and
        // Wampler, "Numerically Solving Polynomial Systems with Bertini" (SIAM, 2013), page 104
        // (`bertinibook` in doc_resources/bertini2.bib), whose denominator is written there as
        // 1 + (gamma-1)*t.
        //
        // What is divided is 1 - tau = (1-t) / (gamma*t + (1-t)), and tau is one minus that.  The
        // quotient is then 0/gamma at t = 1 and 1/1 at t = 0, exact however a division rounds,
        // where gamma/gamma need not be exactly 1.  It is one node shared by every symbol, so a
        // homotopy divides once however many symbols it has.
        Nd tau = t_node;
        Nd one_minus_tau = 1 - t_node;
        if (gamma_symbol_)
        {
            Nd const g = gamma_symbol_;
            one_minus_tau = (1 - t_node) / (g * t_node + (1 - t_node));
            tau = 1 - one_minus_tau;
        }
        for (auto const& symbol : symbols_)
        {
            auto const at_start = node::Variable::Make(UniqueName(taken, symbol->name() + "_start"));
            auto const at_target = node::Variable::Make(UniqueName(taken, symbol->name() + "_target"));
            starts_.push_back(at_start);
            targets_.push_back(at_target);
            Nd const a = at_start;
            Nd const b = at_target;
            // written as the two values weighted, never as b + tau*(a - b): this is a exactly
            // where tau is 1 and b exactly where it is 0, whatever the sizes of a and b
            curve_of[symbol->name()] = tau * a + one_minus_tau * b;
        }
    }

    // ---- the homotopy: the prepared family, each symbol replaced by its curve, each slice by a
    // block that holds its start and target
    homotopy_ = prepared_;                      // an unsealed copy
    homotopy_.pre_homogenization_functions_.clear();   // the functions as written are the family's, not the homotopy's
    homotopy_.ForgetParameters();
    for (size_t index = 0; index < homotopy_.blocks_.size(); ++index)
    {
        auto& block = homotopy_.blocks_[index];
        if (auto* polynomial = std::get_if<blocks::PolynomialBlock>(&block))
        {
            if (!curve_of.empty())
            {
                for (auto& f : polynomial->Functions())
                    f = f->Subs(curve_of);
                polynomial->Invalidate();
            }
        }
        else if (auto const* linear = std::get_if<blocks::LinearFormsBlock>(&block))
        {
            if (linear->IsParameter())
            {
                blocks::MovingLinearFormsBlock moving(*linear, has_gamma, t);
                block = std::move(moving);
                moving_blocks_.push_back(index);
            }
        }
    }
    homotopy_.AddPathVariable(t);
    {
        VariableGroup parameters_of_the_homotopy;
        for (size_t ii = 0; ii < symbols_.size(); ++ii)
        {
            parameters_of_the_homotopy.push_back(starts_[ii]);
            parameters_of_the_homotopy.push_back(targets_[ii]);
        }
        if (gamma_symbol_)
            parameters_of_the_homotopy.push_back(gamma_symbol_);
        if (!parameters_of_the_homotopy.empty())
            homotopy_.AddParameters(parameters_of_the_homotopy);
    }

    if (gamma_.IsStated())
        PutGammaInPlace(gamma_.StatedValue());
}


void ParameterHomotopy::RequireAGammaTheSymbolsCanTake(ExactNumber const& gamma) const
{
    if (IsZero(gamma))
        throw InvalidArgument("gamma is zero, which would remove the start from the homotopy");
    if (!symbols_.empty() && IsANegativeReal(gamma))
        throw InvalidArgument("gamma is a negative real number, and this family has parameter symbols: along the "
                              "path each follows (gamma*t*start + (1-t)*target) / (gamma*t + (1-t)), whose "
                              "denominator is then zero at a time between 0 and 1.  Choose a gamma off the "
                              "negative real axis");
}


void ParameterHomotopy::PutGammaInPlace(ExactNumber const& gamma)
{
    if (gamma_symbol_)
        homotopy_.SetParameterValues(ParameterValues{{gamma_symbol_, gamma}});
    complex_mp const as_a_number = gamma.AtPrecision(MaxPrecisionAllowed());
    for (auto const index : moving_blocks_)
        std::get<blocks::MovingLinearFormsBlock>(homotopy_.blocks_[index]).SetGamma(as_a_number);
}


void ParameterHomotopy::SetGamma(ExactNumber const& gamma)
{
    if (!gamma_.IsRandom())
        throw InvalidOperation("SetGamma: this homotopy was not built with a random gamma, so there is none to give it");
    RequireAGammaTheSymbolsCanTake(gamma);
    PutGammaInPlace(gamma);
    has_random_gamma_value_ = true;
}


void ParameterHomotopy::SetStartAndTarget(ParameterValues const& start, ParameterValues const& target)
{
    auto const slices = prepared_.Slices();

    auto is_a_symbol = [this](Var const& v)
    {
        return std::find(symbols_.begin(), symbols_.end(), v) != symbols_.end();
    };
    auto whole_slice = [&slices](SliceValuedParameter const& handle) -> SliceValuedParameter const*
    {
        auto const whole = handle.Whole();
        for (auto const& s : slices)
            if (s == whole)
                return &s;
        return nullptr;
    };

    // ---- refuse the whole request before taking any of it
    for (auto const* values : {&start, &target})
    {
        for (auto const& entry : values->Entries())
            if (!is_a_symbol(entry.first))
                throw InvalidArgument("SetStartAndTarget: '" + entry.first->name() + "' is not a parameter of this family");
        for (auto const& entry : values->SliceEntries())
            if (!whole_slice(entry.first))
                throw InvalidArgument("SetStartAndTarget: " + InWords(entry.first) + " is not a slice of this family");
    }
    for (auto const& symbol : symbols_)
        if (!start.HasValue(symbol))
            throw InvalidArgument("SetStartAndTarget: the start gives every parameter a value, and it has none for '"
                                  + symbol->name() + "'");
    for (auto const& entry : start.SliceEntries())
        if (entry.first.IsPart())
            throw InvalidArgument("SetStartAndTarget: the start gives each slice whole, and it gives only some rows of "
                                  + InWords(entry.first));
    for (auto const& slice : slices)
        if (!start.HasValue(slice))
            throw InvalidArgument("SetStartAndTarget: the start gives every slice a value, and it has none for " + InWords(slice));

    // ---- each slice at the start and target: over the user's variables, and as the homotopy's block holds it
    bertini::MovingParameters moving;
    ParameterValues every_value_at_the_start, every_value_at_the_target;
    std::vector<Mat<complex_mp>> start_blocks, target_blocks;
    for (auto const& slice : slices)
    {
        Slice const& at_start = start.Value(slice);
        if (at_start.Dimension() != slice.Dimension())
            throw InvalidArgument("SetStartAndTarget: " + InWords(slice) + " takes a slice of " + std::to_string(slice.Dimension())
                                  + " linear forms, and the start gives one of " + std::to_string(at_start.Dimension()));
        if (at_start.Variables() != prepared_.VariablesOfASlice())
            throw InvalidArgument("SetStartAndTarget: " + InWords(slice) + " takes a slice of this family's variables, in "
                                  "their order, and the start gives a slice of other variables");

        Mat<complex_mp> target_coefficients = at_start.Coefficients();   // what the target does not name is held
        for (auto const& entry : target.SliceEntries())
        {
            if (!(entry.first.Whole() == slice))
                continue;
            Slice const& given = entry.second;
            if (given.Variables() != prepared_.VariablesOfASlice())
                throw InvalidArgument("SetStartAndTarget: " + InWords(slice) + " takes a slice of this family's variables, in "
                                      "their order, and the target gives a slice of other variables");
            if (!entry.first.IsPart())
            {
                if (given.Dimension() != slice.Dimension())
                    throw InvalidArgument("SetStartAndTarget: " + InWords(slice) + " takes a slice of "
                                          + std::to_string(slice.Dimension()) + " linear forms, and the target gives one of "
                                          + std::to_string(given.Dimension()));
                target_coefficients = given.Coefficients();
            }
            else
            {
                auto const& rows = entry.first.PartRows();
                if (given.Dimension() != rows.size())
                    throw InvalidArgument("SetStartAndTarget: the target names " + std::to_string(rows.size()) + " rows of "
                                          + InWords(slice) + ", and gives a slice of "
                                          + std::to_string(given.Dimension()) + " linear forms for them");
                for (size_t ii = 0; ii < rows.size(); ++ii)
                    target_coefficients.row(static_cast<Eigen::Index>(rows[ii])) =
                        given.Coefficients().row(static_cast<Eigen::Index>(ii));
            }
        }

        std::vector<unsigned> moving_rows;
        for (Eigen::Index r = 0; r < target_coefficients.rows(); ++r)
            if (!SameRow(at_start.Coefficients(), target_coefficients, r))
                moving_rows.push_back(static_cast<unsigned>(r));
        if (!moving_rows.empty())
            moving.rows_of_slices.emplace_back(slice, moving_rows);

        auto const at_target = Slice::FromCoefficients(prepared_.VariablesOfASlice(), target_coefficients, /*homogeneous=*/false);
        start_blocks.push_back(prepared_.BlockOfASlice(at_start, "SetStartAndTarget").Coefficients());
        target_blocks.push_back(prepared_.BlockOfASlice(at_target, "SetStartAndTarget").Coefficients());
        every_value_at_the_start.Set(slice, at_start);
        every_value_at_the_target.Set(slice, at_target);
    }

    // ---- each symbol at the start and target
    ParameterValues values_of_the_symbols;
    for (size_t ii = 0; ii < symbols_.size(); ++ii)
    {
        ExactNumber const& at_start = start.Value(symbols_[ii]);
        ExactNumber const& at_target = target.HasValue(symbols_[ii]) ? target.Value(symbols_[ii]) : at_start;
        if (!SameValue(at_start, at_target))
            moving.symbols.push_back(symbols_[ii]);
        values_of_the_symbols.Set(starts_[ii], at_start).Set(targets_[ii], at_target);
        every_value_at_the_start.Set(symbols_[ii], at_start);
        every_value_at_the_target.Set(symbols_[ii], at_target);
    }

    if (moving.IsEmpty())
        throw InvalidArgument("SetStartAndTarget: nothing moves.  Every parameter has, at the target, the value it has at the "
                              "start, so every path of this homotopy would stand still.  The target names what "
                              "moves: give it the values that differ");

    // ---- take it
    if (values_of_the_symbols.NumValues() != 0)
        homotopy_.SetParameterValues(values_of_the_symbols);
    for (size_t ii = 0; ii < moving_blocks_.size(); ++ii)
        std::get<blocks::MovingLinearFormsBlock>(homotopy_.blocks_[moving_blocks_[ii]])
            .SetStartAndTarget(start_blocks[ii], target_blocks[ii]);
    moving_parameters_ = std::move(moving);
    start_parameters_ = std::move(every_value_at_the_start);
    target_parameters_ = std::move(every_value_at_the_target);
    has_start_and_target_ = true;
}


ParameterHomotopy ParameterHomotopy::Specialize(ParameterValues const& start, ParameterValues const& target) const
{
    ParameterHomotopy specialized(*this);
    specialized.SetStartAndTarget(start, target);
    return specialized;
}


ParameterHomotopy ParameterHomotopy::Specialize(ParameterValues const& start, ParameterValues const& target,
                                                ExactNumber const& gamma) const
{
    ParameterHomotopy specialized(*this);
    specialized.SetGamma(gamma);
    specialized.SetStartAndTarget(start, target);
    return specialized;
}


bertini::MovingParameters const& ParameterHomotopy::MovingParameters() const
{
    if (!has_start_and_target_)
        throw InvalidOperation("MovingParameters: this homotopy has no start and target yet, so nothing can be said to move.  Give it "
                               "a start and a target with SetStartAndTarget");
    return moving_parameters_;
}


void ParameterHomotopy::RequireStartAndTarget(std::string const& what) const
{
    if (!has_start_and_target_)
        throw InvalidOperation(what + ": this homotopy has no start and target yet.  Give it them with "
                               "SetStartAndTarget, or make a copy that has them with Specialize");
}


ParameterValues const& ParameterHomotopy::StartParameters() const
{
    RequireStartAndTarget("StartParameters");
    return start_parameters_;
}


ParameterValues const& ParameterHomotopy::TargetParameters() const
{
    RequireStartAndTarget("TargetParameters");
    return target_parameters_;
}


System ParameterHomotopy::StartSystem() const
{
    RequireStartAndTarget("StartSystem");
    return prepared_.Specialize(start_parameters_);
}


System ParameterHomotopy::TargetSystem() const
{
    RequireStartAndTarget("TargetSystem");
    return prepared_.Specialize(target_parameters_);
}


namespace {

    /// The name the parameterized text gives a kind of gamma.
    char const* KindOfGamma(Gamma const& gamma)
    {
        if (gamma.IsNone())
            return "none";
        if (gamma.IsRandom())
            return "random";
        return "stated";
    }

    /// Reads the parameterized text of a parameter homotopy: lines, and systems of stated lengths.
    class ParameterizedHomotopyReader
    {
    public:
        explicit ParameterizedHomotopyReader(std::string const& text) : text_(text) {}

        /// Whether the next line is exactly `line`; if so it is read.
        bool TryExactLine(std::string const& line)
        {
            if (text_.compare(position_, line.size() + 1, line + '\n') != 0)
                return false;
            position_ += line.size() + 1;
            return true;
        }

        /// The rest of the line after `word` and a space, which the line must begin with.
        std::string Line(std::string const& word)
        {
            auto const end = text_.find('\n', position_);
            if (end == std::string::npos || text_.compare(position_, word.size() + 1, word + ' ') != 0)
                Fail("expected a line beginning \"" + word + " \"");
            auto const rest = text_.substr(position_ + word.size() + 1, end - position_ - word.size() - 1);
            position_ = end + 1;
            return rest;
        }

        /// The line `name <bytes>`, then that many bytes.
        std::string TextOfASystem(std::string const& name)
        {
            auto const length_text = Line(name);
            std::size_t length = 0;
            try
            {
                std::size_t used = 0;
                length = std::stoull(length_text, &used);
                if (used != length_text.size())
                    Fail("the length of the " + name + " is not a number");
            }
            catch (std::logic_error const&)
            {
                Fail("the length of the " + name + " is not a number");
            }
            if (length > text_.size() - position_)
                Fail("the " + name + " is shorter than its stated length");
            auto const system = text_.substr(position_, length);
            position_ += length;
            return system;
        }

        /// Whether every byte has been read.
        bool AtEnd() const { return position_ == text_.size(); }

        /// Refuse the text.
        [[noreturn]] void Fail(std::string const& what) const
        {
            throw ParseError("the parameterized text of a parameter homotopy: " + what + ", at byte " + std::to_string(position_));
        }

    private:
        std::string const& text_;
        std::size_t position_ = 0;
    };

} // anonymous namespace


std::string ParameterHomotopy::ParameterizedHomotopyEncodingText() const
{
    std::ostringstream out;
    out << ParameterHomotopyEncodingVersion << '\n';
    out << "projectivized " << (is_projectivized_ ? 1 : 0) << '\n';
    out << "gamma " << KindOfGamma(gamma_) << '\n';
    for (auto const& named : {std::make_pair("family", &family_), std::make_pair("prepared", &prepared_),
                              std::make_pair("homotopy", &homotopy_)})
    {
        auto const text = named.second->ParameterizedSystemEncodingText();
        out << named.first << ' ' << text.size() << '\n' << text;
    }
    return out.str();
}


detail::Digest256 ParameterHomotopy::ParameterizedHomotopyDigest() const
{
    return detail::Sha256(ParameterizedHomotopyEncodingText());
}


ParameterHomotopy ParameterHomotopy::FromParameterizedHomotopyEncoding(std::string const& text, Gamma const& gamma)
{
    ParameterizedHomotopyReader reader(text);
    if (!reader.TryExactLine(ParameterHomotopyEncodingVersion))
        reader.Fail("it does not begin with the line " + std::string(ParameterHomotopyEncodingVersion)
                    + ", the version this build reads");
    auto const projectivized = reader.Line("projectivized");
    if (projectivized != "0" && projectivized != "1")
        reader.Fail("whether it was projectivized is 0 or 1");
    auto const kind_of_gamma = reader.Line("gamma");
    if (kind_of_gamma != "none" && kind_of_gamma != "random" && kind_of_gamma != "stated")
        reader.Fail("its kind of gamma is none, random or stated");
    auto const family_text = reader.TextOfASystem("family");
    auto const prepared_text = reader.TextOfASystem("prepared");
    auto const homotopy_text = reader.TextOfASystem("homotopy");
    if (!reader.AtEnd())
        reader.Fail("there are bytes after the homotopy");

    if (kind_of_gamma != KindOfGamma(gamma))
        throw InvalidArgument("this parameter homotopy was built with a gamma that is " + kind_of_gamma
                              + ", and the gamma given to make it again is " + KindOfGamma(gamma)
                              + ".  Give Gamma::None(), Gamma::Random() or Gamma::Value(g) to match");

    ParameterHomotopy remade(System::FromParameterizedSystemEncoding(family_text),
                             System::FromParameterizedSystemEncoding(prepared_text), gamma, projectivized == "1");
    if (remade.homotopy_.ParameterizedSystemEncodingText() != homotopy_text)
        throw ParseError("the parameterized text of a parameter homotopy: the homotopy built from its prepared family "
                         "is not the homotopy it holds, so it was written by a build that builds homotopies "
                         "differently");
    return remade;
}


ParameterHomotopy MakeParameterHomotopyAsGiven(System const& family, Gamma const& gamma)
{
    return ParameterHomotopy(family, System(family), gamma, /*is_projectivized=*/false);
}


ParameterHomotopy MakeParameterHomotopyProjectivized(System const& family, Gamma const& gamma)
{
    System prepared(family);      // an unsealed copy: the family the caller holds is untouched
    if (prepared.NumVariableGroups() == 0 && prepared.NumHomVariableGroups() != 0)
        return ParameterHomotopy(family, std::move(prepared), gamma, /*is_projectivized=*/false);   // projective already

    char const* const as_given = "  MakeParameterHomotopyAsGiven makes the homotopy over the coordinates the "
                                 "family is given in.";
    if (!prepared.IsPolynomial())
        throw UnsuitableSystem(std::string("this family cannot be projectivized: it is not polynomial, and "
                                           "homogenizing is about degrees.") + as_given);
    try
    {
        prepared.Homogenize();
    }
    catch (std::exception const& reason)
    {
        throw UnsuitableSystem(std::string("this family cannot be projectivized: ") + reason.what() + "." + as_given);
    }
    if (!prepared.IsPatched())
        prepared.AutoPatch();
    return ParameterHomotopy(family, std::move(prepared), gamma, /*is_projectivized=*/true);
}

} // namespace bertini
