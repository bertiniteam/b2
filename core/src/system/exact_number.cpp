//This file is part of Bertini 2.
//
//exact_number.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//exact_number.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with exact_number.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include "bertini2/system/exact_number.hpp"

#include "bertini2/common/error.hpp"
#include "bertini2/function_tree.hpp"
#include "bertini2/interval_mp.hpp"
#include "bertini2/interval_dbl.hpp"

#include "canonical_text_parts.hpp"

#include <boost/math/constants/constants.hpp>

#include <algorithm>
#include <functional>
#include <sstream>

namespace bertini {

    ExactNumber::ExactNumber(complex_mp const& literal)
        : kind(Kind::Complex), float_value(literal, bertini::Precision(literal))
    {}


    namespace {
        // The double nearest an exact rational or integer, ties to even: what a literal of the same
        // value gives, so a value computes the same whatever form holds it.  GMP's own conversions
        // (mpq_get_d, mpz_get_d) truncate.  The number is rounded once, to 53 bits, in MPFR's
        // default exponent range, which holds every double.
        double NearestDouble(mpq_rational const& value)
        {
            mpfr_t rounded;
            mpfr_init2(rounded, 53);
            mpfr_set_q(rounded, value.backend().data(), MPFR_RNDN);
            double const nearest = mpfr_get_d(rounded, MPFR_RNDN);
            mpfr_clear(rounded);
            return nearest;
        }

        double NearestDouble(mpz_int const& value)
        {
            mpfr_t rounded;
            mpfr_init2(rounded, 53);
            mpfr_set_z(rounded, value.backend().data(), MPFR_RNDN);
            double const nearest = mpfr_get_d(rounded, MPFR_RNDN);
            mpfr_clear(rounded);
            return nearest;
        }
    }

    // Produce a number's value directly from what is held --- no function-tree node, no node
    // evaluation (ADR-0027), at the ambient working precision (ThreadPrecision).  Every kind gives
    // the number nearest its exact value: a value computes the same whether it is held as a
    // rational, an integer or a literal (the canonical text of parameter values writes one form
    // for all of them, and a value read back from it must give the same bits).
    template<>
    complex_dbl ExactNumber::Produce<complex_dbl>() const {
        switch (kind) {
            case Kind::Integer:  return complex_dbl(NearestDouble(int_value), 0);
            case Kind::Rational: return complex_dbl(NearestDouble(rat_real), NearestDouble(rat_imag));
            case Kind::Complex:    return complex_dbl(float_value);
            case Kind::Pi:       return complex_dbl(boost::math::constants::pi<double>(), 0);
            case Kind::E:        return complex_dbl(exp(1.0), 0.0);
        }
        throw InternalError("unrecognized ExactNumber kind in Produce<complex_dbl>");
    }

    template<>
    complex_mp ExactNumber::Produce<complex_mp>() const {
        using boost::multiprecision::mpfr_float;
        switch (kind) {
            case Kind::Integer:  return complex_mp(int_value, 0, ThreadPrecision());
            case Kind::Rational: return complex_mp(real_mp(rat_real, ThreadPrecision()), real_mp(rat_imag, ThreadPrecision()));
            case Kind::Complex:    return complex_mp(float_value, ThreadPrecision());
            case Kind::Pi:       return complex_mp(boost::math::constants::pi<real_mp>());
            case Kind::E:        return complex_mp(real_mp(exp(real_mp(1))));
        }
        throw InternalError("unrecognized ExactNumber kind in Produce<complex_mp>");
    }

    // Real companion of Produce (ADR-0034): the real value of a number whose slot was inferred
    // NumType::Real.  Only the real part is used; IsReal() guarantees the imaginary part is zero, so
    // this matches the real part of Produce<complex>() bit-for-bit.
    template<>
    real_dbl ExactNumber::ProduceReal<real_dbl>() const {
        switch (kind) {
            case Kind::Integer:  return NearestDouble(int_value);
            case Kind::Rational: return NearestDouble(rat_real);
            case Kind::Complex:  return double(float_value.real());
            case Kind::Pi:       return boost::math::constants::pi<double>();
            case Kind::E:        return exp(1.0);
        }
        throw InternalError("unrecognized ExactNumber kind in ProduceReal<real_dbl>");
    }

    template<>
    real_mp ExactNumber::ProduceReal<real_mp>() const {
        switch (kind) {
            case Kind::Integer:  return real_mp(int_value, ThreadPrecision());
            case Kind::Rational: return real_mp(rat_real, ThreadPrecision());
            case Kind::Complex:  return real_mp(float_value.real(), ThreadPrecision());
            case Kind::Pi:       return boost::math::constants::pi<real_mp>();
            case Kind::E:        return real_mp(exp(real_mp(1)));
        }
        throw InternalError("unrecognized ExactNumber kind in ProduceReal<real_mp>");
    }

    // The interval forms ENCLOSE the number rather than round it.  An integer is a point.  A
    // Complex literal is the point it is stored as, at its authored precision: the system being
    // evaluated is the one with the numbers it holds, so the literal is not rounded to the working
    // precision (its working precision is set, which governs later operations, not its value).  A
    // rational, Pi and E are enclosed at the working precision.
    template<>
    complex_iv_mp ExactNumber::Produce<complex_iv_mp>() const {
        const unsigned digits = ThreadPrecision();
        switch (kind) {
            case Kind::Integer: {
                complex_iv_mp value(int_value);
                value.working_precision(digits);
                return value;
            }
            case Kind::Rational: return complex_iv_mp(real_iv_mp(rat_real, digits), real_iv_mp(rat_imag, digits));
            case Kind::Complex: {
                complex_iv_mp value(float_value);
                value.working_precision(digits);
                return value;
            }
            case Kind::Pi:       return complex_iv_mp(PiInterval(digits));
            case Kind::E:        return complex_iv_mp(EInterval(digits));
        }
        throw InternalError("unrecognized ExactNumber kind in Produce<complex_iv_mp>");
    }

    template<>
    real_iv_mp ExactNumber::ProduceReal<real_iv_mp>() const {
        const unsigned digits = ThreadPrecision();
        switch (kind) {
            case Kind::Integer: {
                real_iv_mp value(int_value);
                value.working_precision(digits);
                return value;
            }
            case Kind::Rational: return real_iv_mp(rat_real, digits);
            case Kind::Complex: {
                real_iv_mp value(float_value.real());
                value.working_precision(digits);
                return value;
            }
            case Kind::Pi:       return PiInterval(digits);
            case Kind::E:        return EInterval(digits);
        }
        throw InternalError("unrecognized ExactNumber kind in ProduceReal<real_iv_mp>");
    }


    // The double interval forms enclose the number too: the multiprecision enclosure, made at
    // twenty digits, with its ends moved outward to doubles by FLINT.  An integer or a literal a
    // double holds comes out as that point; anything else as a narrow interval around it.
    template<>
    complex_iv_dbl ExactNumber::Produce<complex_iv_dbl>() const {
        const ScopedThreadPrecision enclose_at(20);
        return complex_iv_dbl(Produce<complex_iv_mp>());
    }

    template<>
    real_iv_dbl ExactNumber::ProduceReal<real_iv_dbl>() const {
        const ScopedThreadPrecision enclose_at(20);
        return real_iv_dbl(ProduceReal<real_iv_mp>());
    }


    complex_mp ExactNumber::AtPrecision(unsigned digits) const
    {
        const ScopedThreadPrecision produce_at(digits);
        complex_mp value = Produce<complex_mp>();
        bertini::Precision(value, digits);
        return value;
    }


    bool ExactNumber::IsIdenticalTo(ExactNumber const& other) const
    {
        return kind == other.kind
            && int_value == other.int_value
            && rat_real == other.rat_real
            && rat_imag == other.rat_imag
            && float_value.real() == other.float_value.real()
            && float_value.imag() == other.float_value.imag()
            && float_value.precision() == other.float_value.precision();
    }


    namespace {
        // boost::hash_combine recipe (same as Node::HashCombine; that one is protected).
        inline void CombineHash(std::size_t& seed, std::size_t value)
        {
            seed ^= value + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
        }

        inline std::size_t StringHash(std::string const& s)
        {
            return std::hash<std::string>{}(s);
        }
    }

    std::size_t ExactNumber::Hash() const
    {
        std::size_t h = static_cast<std::size_t>(static_cast<int>(kind));
        CombineHash(h, StringHash(int_value.str()));
        CombineHash(h, StringHash(rat_real.str()));
        CombineHash(h, StringHash(rat_imag.str()));
        CombineHash(h, StringHash(float_value.real().str()));
        CombineHash(h, StringHash(float_value.imag().str()));
        CombineHash(h, float_value.precision());
        return h;
    }


    std::string ExactNumber::CanonicalText() const
    {
        std::ostringstream out;
        switch (kind) {
            case Kind::Integer:  out << "int " << int_value.str(); break;
            case Kind::Rational: out << "rat " << rat_real.str() << ' ' << rat_imag.str(); break;
            case Kind::Complex:
                // stored precision + full digits in pinned scientific format, as every exact
                // multiprecision entry of the encoding is written (ADR-0042)
                out << "lit " << float_value.precision() << ' '
                    << float_value.real().str(0, std::ios::scientific) << ' '
                    << float_value.imag().str(0, std::ios::scientific);
                break;
            case Kind::Pi:       out << "pi"; break;
            case Kind::E:        out << "e"; break;
        }
        return out.str();
    }


    ExactNumber ExactNumber::FromCanonicalText(std::string const& text)
    {
        node::DecodingCursor cur(text);
        auto number = canonical_text::ReadExactNumber(cur);
        if (!cur.AtEnd())
            cur.Fail("trailing bytes after an exact number");
        return number;
    }


    mpq_rational ExactRational(real_mp const& x)
    {
        if (!mpfr_number_p(x.backend().data()))
            throw InvalidArgument("the exact value of a multiprecision number: it is not a finite number, "
                                  "and has no exact value");
        if (mpfr_zero_p(x.backend().data()))
            return mpq_rational(0);
        mpz_int mantissa;
        auto const exponent = mpfr_get_z_2exp(mantissa.backend().data(), x.backend().data());
        mpz_int power_of_two(1);
        if (exponent >= 0)
        {
            mpz_mul_2exp(power_of_two.backend().data(), power_of_two.backend().data(), static_cast<mp_bitcnt_t>(exponent));
            return mpq_rational(mantissa * power_of_two);
        }
        mpz_mul_2exp(power_of_two.backend().data(), power_of_two.backend().data(), static_cast<mp_bitcnt_t>(-exponent));
        return mpq_rational(mantissa) / mpq_rational(power_of_two);
    }


    std::string ExactDecimalOrFractionText(mpq_rational const& q)
    {
        mpz_int remaining = boost::multiprecision::denominator(q);
        unsigned twos = 0, fives = 0;
        while (remaining % 2 == 0) { remaining /= 2; ++twos; }
        while (remaining % 5 == 0) { remaining /= 5; ++fives; }
        if (remaining != 1)
            return q.str();
        auto const digits_after_the_point = std::max(twos, fives);
        mpz_int ten_to_the_digits(1);
        for (unsigned ii = 0; ii < digits_after_the_point; ++ii)
            ten_to_the_digits *= 10;
        mpz_int const scaled = boost::multiprecision::numerator(q) * (ten_to_the_digits / boost::multiprecision::denominator(q));
        bool const is_negative = scaled < 0;
        std::string digits = (is_negative ? mpz_int(-scaled) : scaled).str();
        if (digits_after_the_point > 0)
        {
            if (digits.size() <= digits_after_the_point)
                digits.insert(0, digits_after_the_point + 1 - digits.size(), '0');
            digits.insert(digits.size() - digits_after_the_point, 1, '.');
            while (digits.back() == '0')
                digits.pop_back();
            if (digits.back() == '.')
                digits.pop_back();
        }
        return is_negative ? "-" + digits : digits;
    }


    /// Decimal digits as an integer: in base 10 always, where GMP would read a leading 0 as octal.
    static mpz_int IntegerInBaseTen(std::string const& digits)
    {
        mpz_int integer;
        if (mpz_set_str(integer.backend().data(), digits.c_str(), 10) != 0)
            throw ParseError("'" + digits + "' is not an integer in base 10");
        return integer;
    }


    mpq_rational RationalFromExactText(std::string const& text)
    {
        auto const refuse = [&text]()
        {
            throw ParseError("'" + text + "' is not an exact number as the records write one: an optional minus sign "
                             "and digits with at most one point, or a fraction p/q");
        };
        if (text.find('/') != std::string::npos)
        {
            auto const slash = text.find('/');
            auto const is_integer = [](std::string const& s, bool may_be_signed)
            {
                std::size_t first = (may_be_signed && !s.empty() && s[0] == '-') ? 1 : 0;
                if (s.size() <= first)
                    return false;
                return std::all_of(s.begin() + static_cast<std::ptrdiff_t>(first), s.end(),
                                   [](char c){ return c >= '0' && c <= '9'; });
            };
            auto const numerator = text.substr(0, slash), denominator = text.substr(slash + 1);
            if (!is_integer(numerator, true) || !is_integer(denominator, false) || IntegerInBaseTen(denominator) == 0)
                refuse();
            return mpq_rational(IntegerInBaseTen(numerator)) / mpq_rational(IntegerInBaseTen(denominator));
        }
        std::size_t position = (!text.empty() && text[0] == '-') ? 1 : 0;
        std::string digits;
        std::size_t digits_after_the_point = 0;
        bool has_point = false;
        for (; position < text.size(); ++position)
        {
            char const c = text[position];
            if (c == '.' && !has_point)
                has_point = true;
            else if (c >= '0' && c <= '9')
            {
                digits.push_back(c);
                if (has_point)
                    ++digits_after_the_point;
            }
            else
                refuse();
        }
        if (digits.empty())
            refuse();
        mpz_int ten_to_the_digits(1);
        for (std::size_t ii = 0; ii < digits_after_the_point; ++ii)
            ten_to_the_digits *= 10;
        mpq_rational const value = mpq_rational(IntegerInBaseTen(digits)) / mpq_rational(ten_to_the_digits);
        return text[0] == '-' ? mpq_rational(-value) : value;
    }


    std::pair<std::string, std::string> ExactNumber::ExactParts() const
    {
        switch (kind) {
            case Kind::Integer:  return {int_value.str(), "0"};
            case Kind::Rational: return {ExactDecimalOrFractionText(rat_real), ExactDecimalOrFractionText(rat_imag)};
            case Kind::Complex:  return {ExactDecimalOrFractionText(ExactRational(float_value.real())),
                                         ExactDecimalOrFractionText(ExactRational(float_value.imag()))};
            case Kind::Pi:       return {"pi", "0"};
            case Kind::E:        return {"e", "0"};
        }
        throw InternalError("unrecognized ExactNumber kind in ExactParts");
    }


    ExactNumber ExactNumber::FromExactParts(std::string const& real, std::string const& imaginary)
    {
        if (real == "pi" || real == "e")
        {
            if (imaginary != "0")
                throw ParseError("the exact parts of a number: " + real + " is written with the imaginary part 0, "
                                 "and here it is '" + imaginary + "'");
            return real == "pi" ? Pi() : E();
        }
        auto const real_part = RationalFromExactText(real);
        auto const imaginary_part = RationalFromExactText(imaginary);
        if (imaginary_part == 0 && boost::multiprecision::denominator(real_part) == 1)
            return ExactNumber(mpz_int(boost::multiprecision::numerator(real_part)));
        return ExactNumber(real_part, imaginary_part);
    }


    std::pair<std::string, std::string> ExactNumber::DisplayParts() const
    {
        switch (kind) {
            case Kind::Integer:  return {int_value.str(), "0"};
            case Kind::Rational: return {rat_real.str(), rat_imag.str()};
            case Kind::Complex:  return {float_value.real().str(), float_value.imag().str()};
            case Kind::Pi:       return {"pi", "0"};
            case Kind::E:        return {"e", "0"};
        }
        throw InternalError("unrecognized ExactNumber kind in DisplayParts");
    }


    ExactNumber ExactNumber::FromNode(std::shared_ptr<const node::Node> const& number)
    {
        if (auto const integer = std::dynamic_pointer_cast<const node::Integer>(number))
            return ExactNumber(integer->GetValue());
        if (auto const rational = std::dynamic_pointer_cast<const node::Rational>(number))
            return ExactNumber(rational->GetValueReal(), rational->GetValueImag());
        if (auto const literal = std::dynamic_pointer_cast<const node::Complex>(number))
            return ExactNumber(literal->GetValue());
        if (std::dynamic_pointer_cast<const node::special_number::Pi>(number))
            return Pi();
        if (std::dynamic_pointer_cast<const node::special_number::E>(number))
            return E();
        throw InvalidArgument("an exact number is an integer, a rational, a multiprecision number, pi or e; "
                              "this is an expression, or nothing at all");
    }


    std::shared_ptr<node::Node> ExactNumber::AsNode() const
    {
        switch (kind) {
            case Kind::Integer:  return node::Integer::Make(int_value);
            case Kind::Rational: return node::Rational::Make(rat_real, rat_imag);
            case Kind::Complex:  return node::Complex::Make(float_value);
            case Kind::Pi:       return node::Pi();
            case Kind::E:        return node::E();
        }
        throw InternalError("unrecognized ExactNumber kind in AsNode");
    }

} // namespace bertini
