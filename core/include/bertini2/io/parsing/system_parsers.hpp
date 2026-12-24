//This file is part of Bertini 2.
//
//bertini2/io/parsers.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/io/parsing/system_parsers.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/io/parsing/system_parsers.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
 \file bertini2/io/parsing/system_parsers.hpp

 \brief Parsing a polynomial system from text: the entry points, compiled once in the library.
 */

#pragma once

#include <string>

#include "bertini2/system/system.hpp"

// The grammar these functions run (SystemParser, and the rules under it) is in
// bertini2/io/parsing/system_rules.hpp.  Nothing here includes Spirit: parsing a system
// is compiled once, in the library (src/io/parsing/system_parsers.cpp), so a file that
// only parses a system -- or calls System(std::string) -- does not instantiate the grammar.

namespace bertini {
    namespace parsing {

        namespace classic {

            /**
             \brief Parse a polynomial system from the iterator range into a System.

             The range must hold the INPUT-section body of a classic input file, and nothing
             else: a false return means the grammar did not match the whole range.  Defined
             for the iterators of std::string; for a whole classic file (CONFIG/INPUT wrappers,
             comments, a UTF-8 byte-order mark) use System(std::string) instead.

             \param first The start of the text.
             \param last One past the end of the text.
             \param sys Receives the parsed system, when the whole range parsed.
             \return Whether the whole range parsed.
             */
            template <typename Iterator>
            bool parse(Iterator first, Iterator last, System& sys);

            /// \cond INTERNAL
            // Instantiated in src/io/parsing/system_parsers.cpp, the one place the grammar compiles.
            extern template bool parse(std::string::iterator, std::string::iterator, System&);
            extern template bool parse(std::string::const_iterator, std::string::const_iterator, System&);
            /// \endcond

        } // re: namespace classic

    }// re: namespace parsing

}// re: namespace bertini
