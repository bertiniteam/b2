//This file is part of Bertini 2.
//
//src/version.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//src/version.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with src/version.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.



/**
\file src/version.cpp

\brief bertini::Version(), from the build-time generated producer header (#623): the version moves
with every commit, so it lives in one source file rather than on every file's command line.
*/

#include "bertini2/io/splash.hpp"
#include "bertini2/records/producer.hpp"

namespace bertini {

std::string Version()
{
    return records::ProducerVersion();
}

} // namespace bertini
