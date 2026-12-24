//This file is part of Bertini 2.
//
//stored_files.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//stored_files.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with stored_files.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file stored_files.hpp

\brief Reading a records file that other writers may be moving into place at the same moment
(#596).  Private to the records sources.
*/

#pragma once

#include <chrono>
#include <filesystem>
#include <string>

namespace bertini {
namespace records {

/// How long a records writer or reader keeps trying a file that another program holds for a
/// moment.  On Windows a file just written or renamed can be held by the program that moved it
/// or by a scanner (a virus scanner, the search indexer), and an open or a rename of it then
/// fails; POSIX has no such state.  Retrying is for that moment only, so the window is short
/// beside any solve that writes a definition, and long beside a scan of one file.
constexpr auto kHeldFileRetryWindow = std::chrono::seconds(2);

/// Read a whole file that is never changed once in place (a definition).  On Windows the file
/// is opened so that it may be renamed or deleted while it is read, and an open refused because
/// another handle holds the file is retried for kHeldFileRetryWindow.  Throws
/// `std::filesystem::filesystem_error` if the file cannot be read.
std::string ReadStoredFile(std::filesystem::path const& path);

} // namespace records
} // namespace bertini
