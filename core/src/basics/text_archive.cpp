//This file is part of Bertini 2.
//
//b2/core/src/basics/text_archive.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//b2/core/src/basics/text_archive.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with b2/core/src/basics/text_archive.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

// Reading a subnormal floating-point number from a text archive as its value (#708, ADR-0132).

#include "bertini2/text_archive.hpp"

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

#if defined(_WIN32)
    #include <locale.h>
#else
    #include <locale.h>
    #if defined(__APPLE__)
        #include <xlocale.h>
    #endif
#endif

namespace bertini {

namespace {

#if defined(_WIN32)
    using CLocale = _locale_t;
    CLocale TheCLocale()
    {
        static CLocale c = _create_locale(LC_ALL, "C");
        return c;
    }
    float ToFloating(char const* s, char** end, float*)             { return _strtof_l(s, end, TheCLocale()); }
    double ToFloating(char const* s, char** end, double*)           { return _strtod_l(s, end, TheCLocale()); }
    long double ToFloating(char const* s, char** end, long double*) { return _strtold_l(s, end, TheCLocale()); }
#else
    using CLocale = locale_t;
    CLocale TheCLocale()
    {
        static CLocale c = newlocale(LC_ALL_MASK, "C", static_cast<locale_t>(0));
        return c;
    }
    float ToFloating(char const* s, char** end, float*)             { return strtof_l(s, end, TheCLocale()); }
    double ToFloating(char const* s, char** end, double*)           { return strtod_l(s, end, TheCLocale()); }
    long double ToFloating(char const* s, char** end, long double*) { return strtold_l(s, end, TheCLocale()); }
#endif

    bool IsDigit(char c) { return c >= '0' && c <= '9'; }

    // Read a decimal floating-point number: [sign] digits [point digits] [(e|E) [sign] digits],
    // with at least one digit before the exponent, consuming only the characters that belong to
    // it.  The stream's decimal point is written as '.' in what is converted.
    template <typename T>
    std::num_get<char>::iter_type GetFloating(std::num_get<char>::iter_type in, std::num_get<char>::iter_type end,
                                              std::ios_base& str, std::ios_base::iostate& err, T& v)
    {
        const char point = std::use_facet<std::numpunct<char>>(str.getloc()).decimal_point();
        std::string text;
        bool mantissa_digits = false;

        if (in != end && (*in == '+' || *in == '-'))
            text += *in++;
        while (in != end && IsDigit(*in))
        {
            text += *in++;
            mantissa_digits = true;
        }
        if (in != end && *in == point)
        {
            text += '.';
            ++in;
            while (in != end && IsDigit(*in))
            {
                text += *in++;
                mantissa_digits = true;
            }
        }
        bool complete = mantissa_digits;
        if (mantissa_digits && in != end && (*in == 'e' || *in == 'E'))
        {
            text += *in++;
            if (in != end && (*in == '+' || *in == '-'))
                text += *in++;
            bool exponent_digits = false;
            while (in != end && IsDigit(*in))
            {
                text += *in++;
                exponent_digits = true;
            }
            complete = exponent_digits;
        }

        err = std::ios_base::goodbit;
        if (in == end)
            err |= std::ios_base::eofbit;
        if (!complete)
        {
            v = T(0);
            err |= std::ios_base::failbit;
            return in;
        }

        errno = 0;
        char* stop = nullptr;
        T value = ToFloating(text.c_str(), &stop, static_cast<T*>(nullptr));
        if (stop != text.c_str() + text.size())
        {
            v = T(0);
            err |= std::ios_base::failbit;
            return in;
        }
        if (errno == ERANGE && std::isinf(value))
        {
            // too large for the type: as std::num_get does, the largest value, and failure
            v = std::signbit(value) ? -std::numeric_limits<T>::max() : std::numeric_limits<T>::max();
            err |= std::ios_base::failbit;
            return in;
        }
        // ERANGE with a finite value is an underflow: a subnormal (or zero) is the value written
        v = value;
        return in;
    }

} // namespace


SubnormalReadingNumGet::iter_type SubnormalReadingNumGet::do_get(iter_type in, iter_type end, std::ios_base& str,
                                                                 std::ios_base::iostate& err, float& v) const
{
    return GetFloating(in, end, str, err, v);
}

SubnormalReadingNumGet::iter_type SubnormalReadingNumGet::do_get(iter_type in, iter_type end, std::ios_base& str,
                                                                 std::ios_base::iostate& err, double& v) const
{
    return GetFloating(in, end, str, err, v);
}

SubnormalReadingNumGet::iter_type SubnormalReadingNumGet::do_get(iter_type in, iter_type end, std::ios_base& str,
                                                                 std::ios_base::iostate& err, long double& v) const
{
    return GetFloating(in, end, str, err, v);
}


namespace detail {

    ImbueSubnormalReading::ImbueSubnormalReading(std::istream& in)
        : stream_(in), previous_(in.getloc())
    {
        in.imbue(std::locale(previous_, new SubnormalReadingNumGet));
    }

    ImbueSubnormalReading::~ImbueSubnormalReading()
    {
        stream_.imbue(previous_);
    }

} // namespace detail

} // namespace bertini
