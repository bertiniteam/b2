//This file is part of Bertini 2.
//
//src/basics/flint_version.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//src/basics/flint_version.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with src/basics/flint_version.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include "bertini2/flint_version.hpp"

#include <flint/flint.h>

// flint.h blanks __attribute__ on a compiler without __GNUC__ (clang-cl) and leaves it blank;
// see interval_mp.hpp for what that breaks.  Take it back.
#ifdef __attribute__
# undef __attribute__
#endif

namespace bertini {

std::string FlintVersion()
{
    return std::string(flint_version);
}

} // namespace bertini
