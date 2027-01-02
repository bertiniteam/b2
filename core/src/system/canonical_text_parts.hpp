//This file is part of Bertini 2.
//
//canonical_text_parts.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//canonical_text_parts.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with canonical_text_parts.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file canonical_text_parts.hpp

\brief The pieces that the canonical texts of a System (`b2sysenc`) and of parameter values
(`b2valenc`) are written and read with: names, groups of variables, exact multiprecision entries
and matrices, and exact numbers.  Internal to the library.

Every byte these write is part of a digest preimage: a change to one is a change to both
encodings, and needs their versions and golden fixtures moved in the same commit.
*/

#pragma once

#include <ostream>
#include <string>

#include "bertini2/mpfr_complex.hpp"
#include "bertini2/eigen_extensions.hpp"
#include "bertini2/function_tree.hpp"
#include "bertini2/function_tree/canonical_decoding.hpp"
#include "bertini2/system/exact_number.hpp"

namespace bertini {
namespace canonical_text {

    /// A name as a netstring, matching the node encoder's convention.
    inline void EmitName(std::ostream& out, std::string const& name)
    {
        out << name.size() << ':' << name;
    }

    /// One exact complex_mp entry: stored precision + full digits (pinned scientific format).
    /// Value-equal entries at different precisions encode differently by design (ADR-0042).
    inline void EmitComplexEntry(std::ostream& out, complex_mp const& z)
    {
        out << z.precision() << ' '
            << z.real().str(0, std::ios::scientific) << ' '
            << z.imag().str(0, std::ios::scientific);
    }

    /// An exact matrix: dims then entries in row-major order.
    inline void EmitComplexMatrix(std::ostream& out, Mat<complex_mp> const& m)
    {
        out << m.rows() << 'x' << m.cols();
        for (Eigen::Index r = 0; r < m.rows(); ++r)
            for (Eigen::Index c = 0; c < m.cols(); ++c)
            {
                out << ' ';
                EmitComplexEntry(out, m(r, c));
            }
    }

    /// A group of variables, by name, in stored (FIFO-semantic) order.
    inline void EmitVariableGroup(std::ostream& out, VariableGroup const& group)
    {
        out << group.size();
        for (auto const& v : group)
        {
            out << ' ';
            EmitName(out, v->name());
        }
    }

    /// A group of variables, by name: `<count> <name> <name> ...` (names are netstrings).
    inline VariableGroup ReadVariableGroup(node::DecodingCursor& cur)
    {
        auto const count = cur.ReadUnsigned();
        VariableGroup group;
        group.reserve(static_cast<std::size_t>(count));
        for (unsigned long long ii = 0; ii < count; ++ii)
        {
            cur.Expect(' ');
            group.push_back(node::Variable::Make(cur.ReadNetstring()));
        }
        return group;
    }

    /// One exact complex_mp entry: `<precision> <re> <im>`, rebuilt at its stored precision.
    inline complex_mp ReadComplexEntry(node::DecodingCursor& cur)
    {
        auto const precision = static_cast<unsigned>(cur.ReadUnsigned());
        cur.Expect(' ');
        auto const re = cur.ReadWord();
        cur.Expect(' ');
        auto const im = cur.ReadWord();
        real_mp const real_part(re, precision);
        real_mp const imag_part(im, precision);
        complex_mp z;
        z.precision(precision);
        z.real(real_part);
        z.imag(imag_part);
        return z;
    }

    /// An exact number, as ExactNumber::CanonicalText writes one: `int <n>`, `rat <real> <imaginary>`,
    /// `lit <digits> <real> <imaginary>`, `pi` or `e`.
    inline ExactNumber ReadExactNumber(node::DecodingCursor& cur)
    {
        auto const kind = cur.ReadWord();
        if (kind == "int")
        {
            cur.Expect(' ');
            return ExactNumber(mpz_int(cur.ReadWord()));
        }
        if (kind == "rat")
        {
            cur.Expect(' ');
            auto const real = cur.ReadWord();
            cur.Expect(' ');
            auto const imaginary = cur.ReadWord();
            return ExactNumber(mpq_rational(real), mpq_rational(imaginary));
        }
        if (kind == "lit")
        {
            cur.Expect(' ');
            return ExactNumber(ReadComplexEntry(cur));
        }
        if (kind == "pi")
            return ExactNumber::Pi();
        if (kind == "e")
            return ExactNumber::E();
        cur.Fail("expected an exact number: int, rat, lit, pi or e");
    }

    /// An exact matrix: `<rows>x<cols>` then the entries in row-major order.
    inline Mat<complex_mp> ReadComplexMatrix(node::DecodingCursor& cur)
    {
        auto const rows = cur.ReadUnsigned();
        cur.Expect('x');
        auto const cols = cur.ReadUnsigned();
        Mat<complex_mp> m(static_cast<Eigen::Index>(rows), static_cast<Eigen::Index>(cols));
        for (Eigen::Index r = 0; r < m.rows(); ++r)
            for (Eigen::Index c = 0; c < m.cols(); ++c)
            {
                cur.Expect(' ');
                m(r, c) = ReadComplexEntry(cur);
            }
        return m;
    }

} // namespace canonical_text
} // namespace bertini
