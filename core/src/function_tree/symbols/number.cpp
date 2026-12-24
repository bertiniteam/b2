//This file is part of Bertini 2.
//
//src/function_tree/symbols/number.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//src/function_tree/symbols/number.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with src/function_tree/symbols/number.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include "bertini2/function_tree/symbols/number.hpp"
#include "bertini2/common/error.hpp"

#include <sstream>
#include <string>




namespace bertini{
    namespace node{
        using ::pow;

std::shared_ptr<Node> Number::DifferentiateImpl(std::shared_ptr<Variable> const& /*v*/) const
{
    return Integer::Make(0);
}

///////////////////
//
//  INTEGERS
//
////////////////////////


void Integer::print(std::ostream & target) const
{
    target << true_value_;
}


/////////////
//
//  Floats
//
////////////////


namespace {

    // The number of significant decimal digits in v's exact value, which is finite: v = z * 2^e
    // with z odd, so v is the integer z * 2^e when e >= 0, and z * 5^-e * 10^e otherwise, and the
    // digits are those of that integer.  May be one too many (mpz_sizeinbase), never too few.
    // Zero, an infinity and a NaN have no digits to count; for them it returns 0.
    std::streamsize ExactSignificantDigits(real_mp const& v)
    {
        mpfr_srcptr x = v.backend().data();
        if (!mpfr_number_p(x) || mpfr_zero_p(x))
            return 0;

        mpz_t z;
        mpz_init(z);
        mpfr_exp_t e = mpfr_get_z_2exp(z, x);
        auto const twos = mpz_scan1(z, 0);
        mpz_tdiv_q_2exp(z, z, twos);
        e += static_cast<mpfr_exp_t>(twos);
        if (e >= 0)
            mpz_mul_2exp(z, z, static_cast<mp_bitcnt_t>(e));
        else
        {
            mpz_t five_power;
            mpz_init(five_power);
            mpz_ui_pow_ui(five_power, 5, static_cast<unsigned long>(-e));
            mpz_mul(z, z, five_power);
            mpz_clear(five_power);
        }
        auto const digits = static_cast<std::streamsize>(mpz_sizeinbase(z, 10));
        mpz_clear(z);
        return digits;
    }

    // Every digit of the binary value v holds: its exact decimal expansion (b2#494).  Streaming the
    // number would use the stream's precision, 6 digits by default, and str(0) gives the fewest
    // digits that read back to v at v's own precision; read back at a higher precision, either is
    // another number.  The exact expansion reads back to v at any precision at which v is
    // representable, and is correctly rounded at any lower one.
    std::string AllDigits(real_mp const& v)
    {
        return v.str(ExactSignificantDigits(v));
    }

    // A multiprecision real in the exact Python dialect: bare when a Python literal holds it
    // exactly (an integer, or a value a double represents exactly, such as 0.5), otherwise
    // real_mp('digits', precision) so eval rebuilds it at the stored precision.
    std::string ExactPythonReal(real_mp const& v)
    {
        if (real_mp(static_cast<double>(v)) == v)
            return AllDigits(v);
        return "real_mp('" + AllDigits(v) + "', " + std::to_string(v.precision()) + ")";
    }

    // (re+im*I) or (re-im*I): self-delimiting, and the only complex spelling Bertini 1 reads.
    void PrintComplexPair(std::ostream& target, std::string const& re, std::string const& im, bool im_negative)
    {
        target << "(" << re << (im_negative ? "-" : "+") << im << "*I)";
    }

} // unnamed namespace


void Complex::print(std::ostream & target) const
{
    auto const dialect = DialectOf(target);
    auto const& re = highest_precision_value_.real();
    auto const& im = highest_precision_value_.imag();

    // real-valued floats print bare; the complex form is reserved for genuinely complex values
    if (im == 0)
    {
        target << (dialect == PrintDialect::PythonExact ? ExactPythonReal(re) : AllDigits(re));
        return;
    }

    if (dialect == PrintDialect::PythonExact)
    {
        // one node, not an expression on I: Complex('re', 'im', precision) rebuilds this very
        // leaf at its stored precision, where real_mp(re) + real_mp(im)*I would build a tree
        target << "Complex('" << AllDigits(re) << "', '" << AllDigits(im) << "', "
               << highest_precision_value_.precision() << ")";
        return;
    }
    PrintComplexPair(target, AllDigits(re), AllDigits(im < 0 ? real_mp(-im) : im), im < 0);
}


//
//  Rational
//



mpq_rational Rational::ExactDecimal(std::string const& text)
{
    auto refuse = [&]() -> mpq_rational
    {
        throw ParseError("\"" + text + "\" is not a decimal numeral");
    };

    std::size_t at = 0;
    bool negative = false;
    if (at < text.size() && (text[at] == '-' || text[at] == '+'))
        negative = text[at++] == '-';

    std::string digits;                 // every digit of the significand, the point dropped
    long long after_point = 0;          // how many of them follow the point
    bool seen_point = false;
    for (; at < text.size(); ++at)
    {
        char const c = text[at];
        if (c >= '0' && c <= '9')
        {
            digits += c;
            if (seen_point)
                ++after_point;
        }
        else if (c == '.' && !seen_point)
            seen_point = true;
        else
            break;
    }
    if (digits.empty())
        return refuse();

    long long exponent = 0;
    if (at < text.size() && (text[at] == 'e' || text[at] == 'E'))
    {
        ++at;
        bool exponent_negative = false;
        if (at < text.size() && (text[at] == '-' || text[at] == '+'))
            exponent_negative = text[at++] == '-';
        std::size_t const exponent_start = at;
        for (; at < text.size() && text[at] >= '0' && text[at] <= '9'; ++at)
        {
            exponent = 10 * exponent + (text[at] - '0');
            if (exponent > MaxDecimalExponent)
                throw ParseError("the exponent of \"" + text + "\" is larger than "
                                 + std::to_string(MaxDecimalExponent)
                                 + ", the largest a decimal may be written with");
        }
        if (at == exponent_start)
            return refuse();
        if (exponent_negative)
            exponent = -exponent;
    }
    if (at != text.size())
        return refuse();

    // GMP reads a leading 0 as the mark of an octal numeral ("0375" is 253), so drop them.
    std::size_t const first_nonzero = digits.find_first_not_of('0');
    digits = first_nonzero == std::string::npos ? std::string("0") : digits.substr(first_nonzero);

    using boost::multiprecision::mpz_int;
    mpz_int const significand(digits);
    long long const scale = exponent - after_point;
    mpz_int const power = boost::multiprecision::pow(mpz_int(10), static_cast<unsigned>(scale < 0 ? -scale : scale));
    mpq_rational value = scale < 0 ? mpq_rational(significand, power) : mpq_rational(significand * power);
    return negative ? mpq_rational(-value) : value;
}


void Rational::print(std::ostream & target) const
{
    auto const dialect = DialectOf(target);
    auto rational_text = [&](mpq_rational const& q) -> std::string
    {
        std::ostringstream s;
        s << q;
        if (dialect == PrintDialect::PythonExact && boost::multiprecision::denominator(q) != 1)
            return "Rational('" + s.str() + "')";   // 1/3 is a double in Python; Rational('1/3') is exact
        return s.str();
    };

    // real-valued rationals print bare (p/q, textually a division -- see the precedence they
    // report); the complex form is reserved for genuinely complex values
    if (true_value_imag_ == 0)
    {
        target << rational_text(true_value_real_);
        return;
    }
    bool const im_negative = true_value_imag_ < 0;
    mpq_rational const im_abs = im_negative ? mpq_rational(-true_value_imag_) : true_value_imag_;
    PrintComplexPair(target, rational_text(true_value_real_), rational_text(im_abs), im_negative);
}


    } // re: namespace node
} // re: namespace bertini
