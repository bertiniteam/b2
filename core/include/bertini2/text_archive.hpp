//This file is part of Bertini 2.
//
//b2/core/include/bertini2/text_archive.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//b2/core/include/bertini2/text_archive.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with b2/core/include/bertini2/text_archive.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file include/bertini2/text_archive.hpp

\brief The text archive b2 reads with: Boost's, reading a subnormal floating-point number as its
value (#708, ADR-0132).

Boost's text archive reads a number with `stream >> value`, and libc++'s `std::num_get` sets
`failbit` on a subnormal double (one smaller in magnitude than about 2.2e-308), which the archive
reports as `archive_exception::input_stream_error`: an archive holding one could be written but
not read.  `TextIArchive` is a `boost::archive::text_iarchive` whose stream reads floating-point
numbers through `SubnormalReadingNumGet`, which takes a subnormal for the value it is.  Every text
archive b2 reads is a `TextIArchive`.
*/

#ifndef BERTINI_TEXT_ARCHIVE_HPP
#define BERTINI_TEXT_ARCHIVE_HPP

#pragma once

#include <istream>
#include <locale>

#include <boost/archive/text_iarchive.hpp>

namespace bertini {

    /**
    \brief A `std::num_get` that reads a subnormal floating-point number as its value.

    Integers and booleans are read as by `std::num_get<char>`.  A floating-point number is read
    from the characters of a decimal number (sign, digits, decimal point, exponent), converted as
    C's `strtod` converts in the "C" locale, with the stream's decimal point; a value too small
    for a normal number is taken as the subnormal (or zero) the conversion gives, and only a value
    too large to represent sets `failbit`.
    */
    class SubnormalReadingNumGet : public std::num_get<char>
    {
    public:
        /// \brief A facet, owned by the locale it is put into.
        /// \param refs As for `std::locale::facet`: 0 lets the locale delete it.
        explicit SubnormalReadingNumGet(std::size_t refs = 0) : std::num_get<char>(refs) {}

    protected:
        /// \brief Read a float.
        /// \param in Where to start.
        /// \param end Where the input ends.
        /// \param str The stream's formatting state (its locale gives the decimal point).
        /// \param err Set to failbit when no number is read, eofbit at the end of the input.
        /// \param v The value read.
        /// \return Where reading stopped.
        iter_type do_get(iter_type in, iter_type end, std::ios_base& str, std::ios_base::iostate& err, float& v) const override;

        /// \brief Read a double.
        /// \param in Where to start.
        /// \param end Where the input ends.
        /// \param str The stream's formatting state (its locale gives the decimal point).
        /// \param err Set to failbit when no number is read, eofbit at the end of the input.
        /// \param v The value read.
        /// \return Where reading stopped.
        iter_type do_get(iter_type in, iter_type end, std::ios_base& str, std::ios_base::iostate& err, double& v) const override;

        /// \brief Read a long double.
        /// \param in Where to start.
        /// \param end Where the input ends.
        /// \param str The stream's formatting state (its locale gives the decimal point).
        /// \param err Set to failbit when no number is read, eofbit at the end of the input.
        /// \param v The value read.
        /// \return Where reading stopped.
        iter_type do_get(iter_type in, iter_type end, std::ios_base& str, std::ios_base::iostate& err, long double& v) const override;

        // the other overloads are std::num_get's
        using std::num_get<char>::do_get;
    };


    namespace detail {
        /**
        \brief Imbues a stream with a locale whose `num_get` is `SubnormalReadingNumGet`, and
        restores the stream's locale when destroyed.

        A base of `TextIArchive` ahead of Boost's archive, so the stream is imbued before the
        archive is made from it (Boost's archive keeps the stream's locale and only adds a
        codecvt facet), and restored after the archive is done with it.
        */
        class ImbueSubnormalReading
        {
        public:
            /// \brief Imbue the stream.
            /// \param in The stream.
            explicit ImbueSubnormalReading(std::istream& in);
            /// \brief Give the stream back its locale.
            ~ImbueSubnormalReading();
            ImbueSubnormalReading(ImbueSubnormalReading const&) = delete;
            ImbueSubnormalReading& operator=(ImbueSubnormalReading const&) = delete;
        private:
            std::istream& stream_;   ///< the stream imbued
            std::locale previous_;   ///< its locale before
        };
    } // namespace detail


    /**
    \brief Boost's text input archive, reading a subnormal floating-point number as its value.

    Use it wherever b2 reads a text archive, in place of `boost::archive::text_iarchive`; every
    serialization function is still instantiated for `text_iarchive`, so nothing else changes.
    */
    class TextIArchive : private detail::ImbueSubnormalReading, public boost::archive::text_iarchive
    {
    public:
        /**
        \brief An archive reading from a stream.
        \param in The stream, which has its locale back when the archive is destroyed.
        \param flags As for `boost::archive::text_iarchive`.
        */
        explicit TextIArchive(std::istream& in, unsigned int flags = 0)
            : detail::ImbueSubnormalReading(in), boost::archive::text_iarchive(in, flags)
        {}
    };

} // namespace bertini

#endif
